use super::model::{Form, source_label};
use crate::platform::analysis::NativeAnalysisSession;
use collagene_core::{
    cloning::golden_gate::{GoldenGateOptions, plan_reaction as native, prepared::Selection},
    planning::plan::{DesignPlan, Operation, Source},
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;

struct Evidence {
    parent_revision: String,
    invalidation: u64,
    form: Form,
    sources: Vec<Source>,
    request: native::Request,
    target: Molecule,
    report: native::Report,
}
impl Evidence {
    fn product_rows(
        &self,
        page: usize,
        selected: RwSignal<Option<usize>>,
        pending: RwSignal<bool>,
    ) -> AnyView {
        let Some(pool) = &self.report.pool else {
            return ().into_any();
        };
        pool.candidates
            .iter()
            .enumerate()
            .skip(page * 10)
            .take(10)
            .map(|(index, candidate)| {
                let selectable = candidate.cleavage.complete && candidate.restriction_site_free;
                let path = candidate.path.iter().map(|part| {
                    let fragment = &pool.fragments[part.fragment];
                    let source = &self.report.templates[fragment.source_index];
                    format!(
                        "{} · fragment {} {}",
                        source_label(source),
                        fragment.fragment_index + 1,
                        if part.reverse { "←" } else { "→" },
                    )
                }).collect::<Vec<_>>().join(" → ");
                let title = format!(
                    "Product {} · {} bp · {:?}",
                    index + 1, candidate.duplex.top.len(), candidate.duplex.topology,
                );
                let status = if selectable {
                    "Recognition-site-free under the declared model".to_string()
                } else {
                    format!(
                        "Not a selected cycling product · {} retained sites · recut scan complete {}",
                        candidate.recut_sites.len(), candidate.cleavage.complete,
                    )
                };
                view! {
                    <label class="live-reaction-product">
                        <input type="radio" name="live-reaction-product"
                            disabled=move || pending.get() || !selectable
                            prop:checked=move || selected.get() == Some(index)
                            on:change=move |_| selected.set(Some(index))/>
                        <strong>{title}</strong>
                        <span>{path}</span>
                        <small>{status}</small>
                    </label>
                }
            })
            .collect_view()
            .into_any()
    }

    fn findings(&self) -> AnyView {
        let diagnostics = self
            .report
            .diagnostics
            .iter()
            .take(30)
            .map(|finding| {
                view! {<p>{finding.message.clone()}</p>}
            })
            .collect_view();
        let warnings = self
            .report
            .pool
            .iter()
            .flat_map(|pool| pool.truncation_reasons.iter().chain(&pool.warnings))
            .take(30)
            .map(|message| view! {<p>{message.clone()}</p>})
            .collect_view();
        view! {<details><summary>"Preparation and search findings"</summary>{diagnostics}{warnings}</details>}.into_any()
    }
}
fn numeric_field(
    form: RwSignal<Form>,
    label: &'static str,
    read: fn(&Form) -> &str,
    write: fn(&mut Form, String),
) -> AnyView {
    view! {
        <label>
            {label}
            <input inputmode="numeric" maxlength="20"
                prop:value=move || form.with(|value| read(value).to_string())
                on:input=move |event| form.update(|value| write(value, event_target_value(&event)))/>
        </label>
    }.into_any()
}
#[component]
pub(crate) fn GoldenGateStepEditor(
    options: GoldenGateOptions,
    index: usize,
    insert: bool,
    sources: RwSignal<Vec<Source>>,
    current_plan: Callback<(), Result<DesignPlan, String>>,
    bind_target: Callback<native::Request, Result<(native::Request, Molecule), String>>,
    invalidation: RwSignal<u64>,
    stale: Memo<bool>,
    on_commit: Callback<Operation, Result<(), String>>,
) -> impl IntoView {
    let form = RwSignal::new(Form::capture(&options));
    let evidence = RwSignal::new(None::<Arc<Evidence>>);
    let selected = RwSignal::new(None::<usize>);
    let page = RwSignal::new(0usize);
    let pending = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cancel = Callback::new(move |()| {
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        pending.set(false);
        evidence.set(None);
        selected.set(None);
        page.set(0);
    });
    Effect::new(move |_| {
        let _ = (form.get(), sources.get(), invalidation.get(), stale.get());
        cancel.run(());
    });
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    let guard = Callback::new(move |held: Arc<Evidence>| -> Result<(), String> {
        if stale.get_untracked()
            || held.invalidation != invalidation.get_untracked()
            || held.form != form.get_untracked()
            || held.sources != sources.get_untracked()
            || held.parent_revision != current_plan.run(())?.revision()
        {
            return Err("Plan sources or settings changed; inspect this reaction again".into());
        }
        Ok(())
    });
    let inspect_alive = alive.clone();
    let inspect = move |_| {
        if pending.get_untracked() || stale.get_untracked() {
            return;
        }
        cancel.run(());
        let captured = (|| -> Result<_, String> {
            let form = form.get_untracked();
            let source_list = sources.get_untracked();
            let (parent, request) =
                form.proposal(current_plan.run(())?, index, insert, source_list.clone())?;
            let (request, target) = bind_target.run(request)?;
            let revision = request
                .revision(&target)
                .map_err(|error| error.to_string())?;
            let worker = Rc::new(NativeAnalysisSession::new()?);
            Ok((parent, request, target, revision, form, source_list, worker))
        })();
        let (parent, request, target, revision, settings, source_list, w) = match captured {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let nonce = generation.get_untracked();
        let version = invalidation.get_untracked();
        worker.set_value(Some(w.clone()));
        pending.set(true);
        status.set(
            "Reconstructing actual upstream preparations and the complete requested reaction pool…"
                .into(),
        );
        let job = Request {
            id: 1,
            revision: revision.clone(),
            job: AnalysisJob::InspectLiveGoldenGate {
                target: target.clone(),
                request: request.clone(),
            },
        };
        let live = inspect_alive.clone();
        spawn_local(async move {
            let response = w.ask(job).await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            pending.set(false);
            let result = (|| -> Result<Arc<Evidence>, String> {
                let report = match response?.result {
                    AnalysisResult::LiveGoldenGate(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected reaction inspection response".into()),
                };
                report
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if report.plan_revision != request.plan.revision() || report.step_index != index {
                    return Err("Reaction inspection belongs to another plan step".into());
                }
                let held = Arc::new(Evidence {
                    parent_revision: parent,
                    invalidation: version,
                    form: settings,
                    sources: source_list,
                    request,
                    target,
                    report,
                });
                guard.run(held.clone())?;
                Ok(held)
            })();
            match result {
                Ok(held) => {
                    let available = held.report.pool.is_some();
                    evidence.set(Some(held));
                    status.set(if available{"Choose the intended physical product path. The independent final target has not selected it."}else{"Reaction pool unavailable. Review the upstream preparation findings."}.into());
                }
                Err(error) => status.set(error),
            }
        });
    };
    let commit_alive = alive.clone();
    let apply = move |_| {
        if pending.get_untracked() || stale.get_untracked() {
            return;
        }
        let prepared = (|| -> Result<_, String> {
            let held = evidence
                .get_untracked()
                .ok_or("Inspect the current reaction first")?;
            guard.run(held.clone())?;
            let index = selected
                .get_untracked()
                .ok_or("Choose an intended product path")?;
            let candidate = held
                .report
                .pool
                .as_ref()
                .and_then(|pool| pool.candidates.get(index))
                .ok_or("Selected product path unavailable")?;
            if !candidate.cleavage.complete || !candidate.restriction_site_free {
                return Err(
                    "A cycling product needs established absence of retained recognition sites"
                        .into(),
                );
            }
            let selection = Selection {
                context_revision: held.report.context_revision.clone(),
                candidate_index: index,
                directed_sequence_key: candidate.directed_sequence_key.clone(),
                physical_sequence_key: candidate.physical_sequence_key.clone(),
            };
            let revision = held
                .request
                .selection_revision(&held.target, &selection)
                .map_err(|error| error.to_string())?;
            let w = worker.get_value().ok_or("Inspect the reaction again")?;
            Ok((held, selection, revision, w))
        })();
        let (held, selection, revision, w) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let nonce = generation.get_untracked();
        let job = Request {
            id: 2,
            revision: revision.clone(),
            job: AnalysisJob::SelectLiveGoldenGate {
                target: held.target.clone(),
                request: held.request.clone(),
                selection,
            },
        };
        pending.set(true);
        status
            .set("Rechecking the exact selected path against fresh native reconstruction…".into());
        let live = commit_alive.clone();
        spawn_local(async move {
            let response = w.ask(job).await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            pending.set(false);
            let result = (|| -> Result<Operation, String> {
                guard.run(held.clone())?;
                let selected = match response?.result {
                    AnalysisResult::LiveGoldenGateSelected(selected) => selected,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected reaction selection response".into()),
                };
                selected
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if selected.step_index != held.request.step_index
                    || selected.parent_context != held.report.context_revision
                {
                    return Err("Selected product belongs to another reaction".into());
                }
                selected
                    .plan
                    .steps
                    .get(selected.step_index)
                    .cloned()
                    .ok_or_else(|| "Selected operation is unavailable".into())
            })();
            match result.and_then(|operation| on_commit.run(operation)) {
                Ok(()) => {}
                Err(error) => status.set(error),
            }
        });
    };
    view! {
        <section class="live-reaction-editor">
            <h4>"Golden Gate reaction"</h4>
            <p class="helper">"Use bound original sources or products of earlier steps. Substrate order does not choose the intended product; inspect the actual pool and choose its physical path."</p>
            <div class="plan-edit-grid">
                <label>"Enzyme"<select prop:value=move||form.with(|value|value.enzyme.clone()) on:change=move|event|form.update(|value|value.enzyme=event_target_value(&event))>
                    {["BsaI","BsmBI","BbsI","SapI"].into_iter().map(|enzyme|view!{<option value=enzyme>{enzyme}</option>}).collect_view()}
                </select></label>
                <label class="checkbox-label"><input type="checkbox" prop:checked=move||form.with(|value|value.circular) on:change=move|event|form.update(|value|value.circular=event_target_checked(&event))/>"Circular product paths"</label>
                <label class="checkbox-label"><input type="checkbox" prop:checked=move||form.with(|value|value.both_orientations) on:change=move|event|form.update(|value|value.both_orientations=event_target_checked(&event))/>"Include both fragment orientations"</label>
            </div>
            <details><summary>"Finite search limits"</summary><div class="plan-edit-grid">
                {numeric_field(form,"Minimum fragments",|value|&value.minimum,|value,text|value.minimum=text)}
                {numeric_field(form,"Maximum fragments",|value|&value.maximum,|value,text|value.maximum=text)}
                {numeric_field(form,"Retained products",|value|&value.products,|value,text|value.products=text)}
                {numeric_field(form,"Search states",|value|&value.states,|value,text|value.states=text)}
            </div></details>
            <button class="button secondary" disabled=move||pending.get()||stale.get() on:click=inspect>"Inspect reaction"</button>
            <Show when=move||pending.get()><button class="text-tool" on:click=move|_|cancel.run(())>"Cancel inspection"</button></Show>
            {move||evidence.get().map(|held| {
                let pool=held.report.pool.as_ref();
                let count=pool.map_or(0,|pool|pool.candidates.len());
                let complete=pool.is_some_and(|pool|pool.enumeration_complete);
                let carryover=pool.map_or(0,|pool|pool.carryover_sources.len());
                let rows = held.product_rows(page.get(), selected, pending);
                let findings = held.findings();
                view! {
                    <p>{format!("{count} retained paths · finite enumeration complete {complete} · {carryover} intact circular carryover sources")}</p>
                    <p class="helper">"One-copy fragment and orientation bounds do not establish a unique real mixture or experimental success. Recuttable and unsearched products remain explicit."</p>
                    {rows}
                    <div class="plan-edit-actions"><button class="text-tool" disabled=move||page.get()==0 on:click=move|_|page.update(|value|*value=value.saturating_sub(1))>"Previous products"</button>
                    <button class="text-tool" disabled=move|| { (page.get()+1)*10>=count } on:click=move|_|page.update(|value|*value+=1)>"Next products"</button></div>
                    {findings}
                }
            })}
            <button class="button primary" disabled=move||pending.get()||stale.get()||selected.get().is_none() on:click=apply>"Use selected product path"</button>
            <p role="status">{move||status.get()}</p>
        </section>
    }
}

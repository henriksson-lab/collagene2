//! Single explicitly formatted source-part inspection against a pinned grammar.
use crate::{platform::analysis::NativeAnalysisSession, sources::identity::SourceInfo};
mod controls;
mod model;
use collagene_core::{
    cloning::assembly::standards as native,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::Molecule;
use leptos::prelude::*;
use model::Draft;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
#[derive(Clone)]
struct Capture {
    source: SourceInfo,
    epoch: u64,
    generation: u32,
    draft: Draft,
    revision: String,
    profile_identity: String,
    items: Vec<collagene_assembly_standards::input::Item>,
    contexts: Vec<collagene_assembly_standards::input::Context>,
    limits: collagene_assembly_standards::assessment::Limits,
}
#[component]
pub fn AssemblyStandardsPanel(
    source: Memo<SourceInfo>,
    get_molecule: Callback<(), Molecule>,
    epoch: RwSignal<u64>,
    on_select: Callback<Vec<(usize, usize)>>,
) -> impl IntoView {
    let catalogue = StoredValue::new(native::catalogue().map_err(|e| e.to_string()));
    let draft = RwSignal::new(Draft::new(0));
    let profiles = StoredValue::new(catalogue.get_value().unwrap_or_default());
    let source_length = Memo::new(move |_| source.get().length);
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let generation = RwSignal::new(0u32);
    let report = RwSignal::new(None::<(Capture, Arc<native::Report>)>);
    let page = RwSignal::new(0usize);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    Effect::new(move |_| {
        let s = source.get();
        epoch.get();
        draft.set(Draft::new(s.length));
    });
    Effect::new(move |_| {
        let _ = (source.get(), epoch.get(), draft.get());
        generation.update(|n| *n = n.wrapping_add(1));
        if let Some(w) = worker.get_value() {
            w.close();
        }
        worker.set_value(None);
        busy.set(false);
        report.set(None);
        page.set(0);
        status.set(
            "Choose a profile and phase, then declare parts and any required contexts.".into(),
        );
    });
    {
        let alive = alive.clone();
        on_cleanup(move || {
            alive.store(false, Ordering::Relaxed);
            if let Some(w) = worker.get_value() {
                w.close();
            }
        });
    }
    let run = {
        let alive = alive.clone();
        Callback::new(move |(): ()| {
            if busy.get_untracked() {
                return;
            }
            let prepared = (|| {
                let d = draft.get_untracked();
                let c = catalogue.get_value()?;
                let pin = source.get_untracked();
                let molecule = get_molecule.run(());
                if molecule.revision() != pin.binding.revision {
                    return Err("The current source changed. Select the document again.".into());
                }
                let request = d.request(molecule, &c)?;
                let revision = native::revision(&request).map_err(|e| e.to_string())?;
                Ok::<_, String>((pin, d, request, revision))
            })();
            let (pin, d, request, revision) = match prepared {
                Ok(v) => v,
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            let w = match NativeAnalysisSession::new() {
                Ok(w) => Rc::new(w),
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            if let Some(old) = worker.get_value() {
                old.close();
            }
            worker.set_value(Some(w.clone()));
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            let capture = Capture {
                source: pin,
                epoch: epoch.get_untracked(),
                generation: token,
                draft: d,
                revision,
                profile_identity: request.profile_identity.clone(),
                items: request.items.clone(),
                contexts: request.contexts.clone(),
                limits: request.limits.clone(),
            };
            busy.set(true);
            report.set(None);
            status.set("Inspecting the declared formatted part…".into());
            let alive = alive.clone();
            wasm_bindgen_futures::spawn_local(async move {
                let result = w
                    .ask(Request {
                        id: token,
                        revision: capture.revision.clone(),
                        job: AnalysisJob::InspectAssemblyStandard { request },
                    })
                    .await;
                w.close();
                if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                    return;
                }
                busy.set(false);
                worker.set_value(None);
                if source.get_untracked() != capture.source
                    || epoch.get_untracked() != capture.epoch
                    || draft.get_untracked() != capture.draft
                    || get_molecule.run(()).revision() != capture.source.binding.revision
                {
                    status.set("Source or part declarations changed; discard this result.".into());
                    return;
                }
                let result = result.and_then(|r| match r.result {
                    AnalysisResult::AssemblyStandard(r) => {
                        r.validate_binding(&capture.revision)
                            .map_err(|e| e.to_string())?;
                        if r.evaluation.sources.len() != 1
                            || r.evaluation.sources[0].id != "active-source"
                            || r.evaluation.sources[0].revision != capture.source.binding.revision
                            || r.evaluation.sources[0].source_length != capture.source.length
                            || r.evaluation.sources[0].topology != capture.source.topology
                            || r.profile.profile_id != capture.draft.profile
                            || r.profile.profile_identity != capture.profile_identity
                            || r.evaluation.assessment.phase_id != capture.draft.phase
                            || r.evaluation.assessment.input.items != capture.items
                            || r.evaluation.assessment.input.contexts != capture.contexts
                            || r.evaluation.assessment.limits != capture.limits
                        {
                            return Err(
                                "Standard report belongs to another source or declaration.".into(),
                            );
                        }
                        Ok(r)
                    }
                    AnalysisResult::Error(e) => Err(e),
                    _ => Err("Unexpected assembly-standard result.".into()),
                });
                match result {
                    Ok(r) => {
                        report.set(Some((capture, Arc::new(r))));
                        status.set("Documentary format findings ready. No assembly or experimental success is inferred.".into());
                    }
                    Err(e) => status.set(e),
                }
            });
        })
    };
    view! {
        <section class = "inspector-content assembly-standards" aria - label = "Assembly standard format">
            <h3>"Assembly standard format"</h3>
            <p class = "helper">"Check explicit parts and contexts against a selected format phase. Findings are advisory; physical compatibility, biological function and full-toolkit compliance are not inferred."</p>
            <p role = "alert"> {catalogue.with_value(|value| value.as_ref().err().cloned().unwrap_or_default())}</p>
            <controls::Controls draft = draft profiles = profiles source_length = source_length/>
            <button class = "button secondary full" disabled = move || busy.get() on:click=move |_| run.run(())>
                {move || if busy.get() {"Inspecting…"} else {"Inspect declared phase"}}
            </button>
            <p class = "helper" role = "status"> {move || status.get()}</p>
            {
                move || report.with(|value| value.as_ref().map(|(capture, r)| {
                    let captured = capture.clone();
                    let retained = r.clone();
                    let click_alive = alive.clone();
                    let select = Callback::new(move | index: usize| {
                        if !click_alive.load(Ordering::Relaxed)
                        || generation.get_untracked() != captured.generation
                        || source.get_untracked() != captured.source
                        || epoch.get_untracked() != captured.epoch
                        || draft.get_untracked() != captured.draft
                        || get_molecule.run(()).revision() != captured.source.binding.revision {
                            status.set("This finding is stale; inspect the current declarations again.".into());
                            return;
                        }
                    match retained.map_finding(index) {
                        Ok(spans) if !spans.is_empty() && spans.iter().all(|s| s.axis_id == "active-source") =>
                            on_select.run(spans.into_iter().map(|s|(s.start, s.end)).collect()),
                        Ok(_) => status.set("This finding has no mapped source interval.".into()),
                        Err(e) => status.set(e.to_string()),
                    }
                    });
                    view! {
                    <p> {format!("{:?} · phase {} · complete {} · {} comparisons", r.evaluation.assessment.outcome, r.evaluation.assessment.phase_id, r.evaluation.assessment.complete,
                        r.evaluation.assessment.comparisons)}</p>
                    <p class = "helper"> {format!("Observed violations {} · unresolved {} · advisories {}", r.evaluation.assessment.violations_observed,
                        r.evaluation.assessment.indeterminate_observed, r.evaluation.assessment.advisories_observed)}</p>
                    {r.evaluation.assessment.findings.iter().enumerate().skip(page.get()*25).take(25)
                        .map(|(index, finding)| view! {
                        <details><summary> {format!("{:?} · part {:?}", finding.severity, finding.part_index
                            .map(|i| i + 1))}</summary>
                            <p> {format!("{:?}", finding.kind)}</p>
                            <button class = "text-tool" on:click=move |_| select.run(index)>"Select source coordinates"</button>
                        </details>
                    }).collect_view()}
                    <p class = "helper"> {format!("Allowed next slots: {} · may finish {} · {}", r.evaluation.successors.allowed_slots.join(", "), r.evaluation.successors.may_finish,
                        r.evaluation.successors.scope)}</p>
                    <p class = "helper"> {format!("{} retained findings · limits {:?}", r.evaluation.assessment.findings.len(), r.evaluation.assessment.budgets_hit)}</p>
                }
                }))
            }
            <Show when = move || report.with(Option::is_some)>
                <button class = "text-tool" disabled = move || page.get() == 0
                    on:click=move |_| page.update(|p| *p = p.saturating_sub(1))>"Previous findings"</button>
                <button class = "text-tool" disabled = move || report.with(|r| r.as_ref()
                    .is_none_or(|(_, r)|(page.get() + 1)*25 >= r.evaluation.assessment.findings.len()))
                    on:click=move |_| page.update(|p| *p += 1)>"Next findings"</button>
            </Show>
        </section>
    }
}

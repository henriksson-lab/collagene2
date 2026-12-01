use super::{fields::StageFields, model::Form};
use crate::platform::analysis::NativeAnalysisSession;
use collagene_core::{
    cloning::restriction::{catalog, stages},
    documents::transfer::Candidate,
    planning::plan::{DesignPlan, Operation, Source},
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    verification::evidence::PhysicalProcessingEvidence,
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
    form: Form,
    source: Source,
    report: stages::Report,
}

#[component]
pub(crate) fn StagedDigestEditor(
    request: stages::Request,
    index: usize,
    insert: bool,
    sources: RwSignal<Vec<Source>>,
    current_plan: Callback<(), Result<DesignPlan, String>>,
    capture_plan: Callback<DesignPlan, Result<(Candidate, Molecule), String>>,
    invalidation: RwSignal<u64>,
    stale: Memo<bool>,
    on_commit: Callback<Operation, Result<(), String>>,
) -> impl IntoView {
    let catalogue = StoredValue::new(
        catalog::browsing_catalog()
            .map(Arc::new)
            .map_err(|error| error.to_string()),
    );
    let form = RwSignal::new(Form::capture(&request));
    let active = RwSignal::new(0usize);
    let selected =
        RwSignal::new((!request.selected_path.is_empty()).then_some(request.selected_path));
    let report = RwSignal::new(None::<Arc<Evidence>>);
    let page = RwSignal::new(0usize);
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let ticket = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    Effect::new(move |_| {
        form.with(|_| ());
        sources.with(|_| ());
        invalidation.get();
        stale.get();
        ticket.update(|ticket| *ticket = ticket.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        busy.set(false);
        report.set(None);
        selected.set(None);
        page.set(0);
    });
    let inspect = Callback::new(move |commit: bool| {
        if busy.get_untracked() || stale.get_untracked() {
            return;
        }
        let prepared = (|| -> Result<_, String> {
            let source = sources.with_untracked(|sources| match sources.as_slice() {
                [source] => Ok(source.clone()),
                _ => Err("Choose exactly one digest substrate".to_string()),
            })?;
            let form = form.get_untracked();
            let catalogue = catalogue.get_value()?;
            let mut request = form.request(catalogue.as_ref())?;
            request.selected_path = if commit {
                selected
                    .get_untracked()
                    .ok_or("Choose an intended final product")?
            } else {
                Vec::new()
            };
            request.validate().map_err(|error| error.to_string())?;
            let operation = Operation::StagedDigest {
                template: source.clone(),
                request,
            };
            let parent = current_plan.run(())?;
            let parent_revision = parent.revision();
            if commit {
                let held = report
                    .get_untracked()
                    .ok_or("Inspect the current stages first")?;
                if held.parent_revision != parent_revision
                    || held.form != form
                    || held.source != source
                {
                    return Err("Stages or source changed; inspect again".into());
                }
                let path = selected.get_untracked().ok_or("Choose a final product")?;
                if !held.report.complete
                    || !held
                        .report
                        .products
                        .iter()
                        .any(|product| product.fragment.path == path)
                {
                    return Err("This final path is not in the determined pool".into());
                }
            }
            let plan = if insert {
                parent.inserted(index, operation.clone())
            } else {
                parent.replaced(index, operation.clone())
            }
            .map_err(|error| error.to_string())?;
            let (candidate, target) = capture_plan.run(plan)?;
            Ok((
                parent_revision,
                form,
                source,
                operation,
                candidate.plan,
                target,
            ))
        })();
        let (parent_revision, captured, source, operation, plan, target) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let executor = match NativeAnalysisSession::new() {
            Ok(worker) => Rc::new(worker),
            Err(error) => {
                status.set(error);
                return;
            }
        };
        worker.set_value(Some(executor.clone()));
        busy.set(true);
        ticket.update(|ticket| *ticket = ticket.wrapping_add(1));
        let expected = ticket.get_untracked();
        let generation = invalidation.get_untracked();
        let alive = alive.clone();
        status.set("Reviewing the full digest pool…".into());
        spawn_local(async move {
            let result = async {
                let revision = target.revision();
                let response = executor.ask(Request {id:1, revision:revision.clone(), job:AnalysisJob::Verify {target, plan:plan.clone()}}).await?;
                if response.id!=1 || response.revision!=revision {
                    return Err("Digest response binding changed".into());
                }
                let verification = match response.result {
                    AnalysisResult::Verification(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected digest response".into()),
                };
                if verification.plan_revision!=plan.revision() {
                    return Err("Digest plan binding changed".into());
                }
                verification.validate_for_plan(&plan).map_err(|error|error.to_string())?;
                let report = verification.physical_processing_reports.into_iter().find_map(|evidence| {
                    if evidence.step_index!=index {
                        return None;
                    }
                    match evidence.evidence {PhysicalProcessingEvidence::StagedDigest(report) => Some(report), _ => None}
                }).ok_or("No staged digest pool was produced; review source chemistry and stage declarations")?;
                report.validate_documentary().map_err(|error|error.to_string())?;
                let Operation::StagedDigest {request, ..} = &operation else {
                    return Err("Digest operation changed".into());
                };
                report.validate_request(&report.source_revision, request).map_err(|error|error.to_string())?;
                Ok::<_, String>(report)
            }.await;
            executor.close();
            if !alive.load(Ordering::Relaxed) || ticket.try_get_untracked() != Some(expected) {
                return;
            }
            worker.set_value(None);
            busy.set(false);
            if stale.get_untracked()
                || invalidation.get_untracked() != generation
                || form.get_untracked() != captured
                || sources.with_untracked(|sources| {
                    sources.len() != 1 || sources.first() != Some(&source)
                })
            {
                status.set("Digest settings changed; inspect again".into());
                return;
            }
            let guard = current_plan.run(()).and_then(|plan| {
                if plan.revision() != parent_revision {
                    return Err("Plan changed; inspect again".into());
                }
                // The same host callback rechecks exact retained source events/origins and independent target.
                capture_plan
                    .run(
                        if insert {
                            plan.inserted(index, operation.clone())
                        } else {
                            plan.replaced(index, operation.clone())
                        }
                        .map_err(|error| error.to_string())?,
                    )
                    .map(|_| ())
            });
            if let Err(error) = guard {
                status.set(error);
                return;
            }
            match result {
                Err(error) => status.set(error),
                Ok(value) => {
                    if commit && value.complete && value.selected.is_some() {
                        match on_commit.run(operation) {
                            Ok(()) => return,
                            Err(error) => {
                                status.set(error);
                                return;
                            }
                        }
                    }
                    let total = value.products.len();
                    report.set(Some(Arc::new(Evidence {
                        parent_revision,
                        form: captured,
                        source,
                        report: value,
                    })));
                    page.set(0);
                    status.set(format!(
                        "{total} final product alternatives reviewed. Choose an intended path."
                    ));
                }
            }
        });
    });
    view! {
            <section class = "staged-digest-editor">
                <label><input type = "checkbox" prop:checked = move || form.with(|form|form.checked) on:change = move |event| form.update(|form|form.checked = event_target_checked(&event))/>"Check positional modification susceptibility"</label>
                <p class = "helper">"Each stage processes every incoming DNA fragment. The selected path identifies the intended final product; it does not isolate it."</p>
                <div class = "digest-actions">
                    {move || (0..form.with(|form|form.stages.len())).map(|index|view! {<button class = "text-tool" on:click = move |_| active.set(index)>{format!("Stage {}", index+1)}</button>}).collect_view()}
                    <button class = "text-tool" disabled = move || busy.get() || form.with(|form|form.stages.len()>=8) on:click = move |_| {
                        let mut next = form.get_untracked();
                        match next.add_stage() {Ok(()) => {active.set(next.stages.len()-1);
    form.set(next);
                        }, Err(error) => status.set(error)}
                    }>"Add stage"</button>
                    <button class = "text-tool" disabled = move || busy.get() || form.with(|form|form.stages.len()<=1) on:click = move |_| form.update(|form| {
                        let index = active.get_untracked();
                        if index<form.stages.len() && form.stages.len()>1 {form.stages.remove(index);
    form.path.clear();
    active.set(index.min(form.stages.len()-1));
                        }
                    })>"Remove active stage"</button>
                </div>
                <For each = move || vec![active.get()] key = |index|*index children = move |index|view! {<StageFields form index catalogue/>}/>
                <button class = "button secondary" disabled = move || busy.get() || stale.get() on:click = move |_| inspect.run(false)>"Review final product alternatives"</button>
                <button class = "text-tool" disabled = move || !busy.get() on:click = move |_| {
                    ticket.update(|ticket|*ticket = ticket.wrapping_add(1));
                    if let Some(worker) = worker.get_value() {worker.close();
                    }
                    worker.set_value(None);
    busy.set(false);
    status.set("Digest review cancelled".into());
                }>"Cancel review"</button>
                {move || report.get().map(|held| {
                    let count = held.report.products.len();
                    let complete = held.report.complete;
                    view! {
                        <p>{format!("{} final products · pool {} · conditions {}", count, if complete {"determined"}else{"incomplete"}, if held.report.conditions_resolved {"resolved under declared assay contexts"}else{"unknown or unresolved"})}</p>
                        {held.report.products.iter().enumerate().skip(page.get()*10).take(10).map(|(index, product)| {
                            let path = product.fragment.path.clone();
                            let checked = path.clone();
                            let choose = path.clone();
                            let label = path.iter().map(|index|(index+1).to_string()).collect::<Vec<_>>().join(" → ");
                            view! {
                                <label><input type = "radio" name = "staged-digest-product" disabled = move || busy.get() || !complete prop:checked = move || selected.get().as_ref()==Some(&checked) on:change = move |_| selected.set(Some(choose.clone()))/>
                                    {format!("Product {} · path {} · top {} nt / bottom {} nt", index+1, label, product.state.duplex.top.len(), product.state.duplex.bottom.len())}
                                </label>
                                {crate::cloning::preparation::end_view::summary(&product.fragment.duplex)}
                            }
                        }).collect_view()}
                        <button class = "text-tool" disabled = move || page.get()==0 on:click = move |_| page.update(|page|*page = page.saturating_sub(1))>"Previous products"</button>
                        <button class="text-tool"
                            disabled={move || (page.get() + 1) * 10 >= count}
                            on:click=move |_| page.update(|page| *page += 1)>"Next products"</button>
                        <details><summary>"Stage evidence and assumptions"</summary>
                            {held.report.protocol_lines().map(|lines|lines.into_iter().map(|line|view! {<p>{line}</p>}).collect_view().into_any()).unwrap_or_else(|error|view! {<p>{error.to_string()}</p>}.into_any())}
                        </details>
                    }
                })}
                <button class = "button primary" disabled = move || busy.get() || stale.get() || selected.get().is_none() on:click = move |_| inspect.run(true)>"Verify and use selected path"</button>
                <p role = "status">{move || status.get()}</p>
            </section>
        }
}

pub(crate) fn evidence(step_index: usize, report: &stages::Report) -> AnyView {
    let lines = match report.protocol_lines() {
        Ok(lines) => lines,
        Err(error) => return view! {<p>{error.to_string()}</p>}.into_any(),
    };
    view! {
        <details class = "assembly-product-details">
            <summary>{format!("Step {} · staged full-pool digest", step_index+1)}</summary>
            {lines.into_iter().map(|line|view! {<p>{line}</p>}).collect_view()}
        </details>
    }
    .into_any()
}

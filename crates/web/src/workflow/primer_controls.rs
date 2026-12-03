//! Guided primer overrides stay part of the enabled builder declaration.
use super::view::Handle;
use collagene_core::{
    planning::{
        plan::{Operation, Source},
        workflow::{
            Workflow,
            preparation::{Preparation, PrimerPair},
            primer_analysis,
        },
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::analysis::Primer,
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::spawn_local;

fn original_input(workflow: &Workflow, source: &Source, before: usize) -> Option<String> {
    match source {
        Source::Input(id) => Some(id.clone()),
        Source::Step(index) if *index < before => {
            let sources = workflow.plan.steps.get(*index)?.sources();
            (sources.len() == 1)
                .then(|| original_input(workflow, sources[0], *index))
                .flatten()
        }
        _ => None,
    }
}
fn pairs(workflow: &Workflow) -> Vec<(String, PrimerPair)> {
    let mut pairs: Vec<_> = workflow
        .plan
        .steps
        .iter()
        .enumerate()
        .filter_map(|(index, operation)| {
            let Operation::Pcr {
                template,
                forward,
                reverse,
                ..
            } = operation
            else {
                return None;
            };
            let component = original_input(workflow, template, index)?;
            let method = workflow
                .builder
                .as_ref()
                .filter(|builder| builder.enabled)?
                .method
                .as_ref()?;
            let preparation = method
                .preparations()?
                .iter()
                .find(|entry| entry.component == component)?;
            matches!(preparation.preparation, Preparation::Pcr { .. }).then(|| {
                (
                    component,
                    PrimerPair {
                        forward: forward.clone(),
                        reverse: reverse.clone(),
                    },
                )
            })
        })
        .collect();
    if let Some(preparations) = workflow
        .builder
        .as_ref()
        .filter(|builder| builder.enabled)
        .and_then(|builder| builder.method.as_ref())
        .and_then(|method| method.preparations())
    {
        for entry in preparations {
            if let Preparation::Pcr {
                primers: Some(pair),
                ..
            } = &entry.preparation
            {
                if !pairs.iter().any(|(id, _)| id == &entry.component) {
                    pairs.push((entry.component.clone(), pair.clone()));
                }
            }
        }
    }
    pairs
}
fn generated_pairs(workflow: &Workflow) -> Vec<(usize, Source, PrimerPair)> {
    let editable = pairs(workflow);
    workflow
        .plan
        .steps
        .iter()
        .enumerate()
        .filter_map(|(index, operation)| {
            let (template, forward, reverse) = match operation {
                Operation::Pcr {
                    template,
                    forward,
                    reverse,
                    ..
                }
                | Operation::PcrWithMismatches {
                    template,
                    forward,
                    reverse,
                    ..
                } => (template, forward, reverse),
                _ => return None,
            };
            if original_input(workflow, template, index)
                .is_some_and(|source| editable.iter().any(|(id, _)| id == &source))
            {
                return None;
            }
            Some((
                index,
                template.clone(),
                PrimerPair {
                    forward: forward.clone(),
                    reverse: reverse.clone(),
                },
            ))
        })
        .collect()
}

#[component]
pub(super) fn PrimerControls(handle: Handle) -> impl IntoView {
    view! {<Show when=move || !pairs(&handle.data()).is_empty() || !generated_pairs(&handle.data()).is_empty()>
        <details class="wf-primer-review"><summary>"Primers"</summary>
            <For each={move || pairs(&handle.data()).into_iter().map(|(id,_)|id).collect::<Vec<_>>()} key=|id|id.clone()
                children={move |id|view!{<PairControls handle id/>}}/>
            <For each={move ||generated_pairs(&handle.data()).into_iter().map(|(index,_,_)|index).collect::<Vec<_>>()} key=|index|*index
                children=move |index|view! {<GeneratedPair handle index/>}/>
        </details>
    </Show>}
}
#[component]
pub(super) fn ComponentPrimers(handle: Handle, id: String) -> impl IntoView {
    let id = StoredValue::new(id);
    let editable = move || {
        pairs(&handle.data())
            .iter()
            .any(|(component, _)| component == &id.get_value())
    };
    let generated = move || {
        let workflow = handle.data();
        let component = id.get_value();
        generated_pairs(&workflow)
            .into_iter()
            .filter(|(index, source, _)| {
                original_input(&workflow, source, *index).as_deref() == Some(component.as_str())
            })
            .map(|(index, _, _)| index)
            .collect::<Vec<_>>()
    };
    view! {
        <Show when=move ||editable() || !generated().is_empty()>
            <Show when=editable><PairControls handle id=id.get_value()/></Show>
            <For each=generated key=|index|*index children=move |index|view! {<GeneratedPair handle index/>}/>
        </Show>
    }
}

#[component]
fn PairControls(handle: Handle, id: String) -> impl IntoView {
    let id = StoredValue::new(id);
    let current = move || {
        pairs(&handle.data())
            .into_iter()
            .find(|(component, _)| component == &id.get_value())
            .map(|(_, pair)| pair)
    };
    let edit_error = RwSignal::new(String::new());
    let update = move |forward: bool, field: &'static str, input: web_sys::HtmlInputElement| {
        let Some(mut pair) = current() else { return };
        let original = pair.clone();
        let text = input.value();
        let caret = input.selection_start().ok().flatten();
        let primer = if forward {
            &pair.forward
        } else {
            &pair.reverse
        };
        let name = if field == "name" {
            text.clone()
        } else {
            primer.name.clone()
        };
        let annealing = if field == "annealing" {
            text.clone()
        } else {
            primer.annealing.as_str().into()
        };
        let tail = if field == "tail" {
            text
        } else {
            primer.tail.clone()
        };
        let previous = match field {
            "name" => primer.name.clone(),
            "annealing" => primer.annealing.as_str().to_owned(),
            _ => primer.tail.clone(),
        };
        let result = Primer::new(name, &annealing, &tail)
            .map_err(|error| error.to_string())
            .and_then(|next| {
                if forward {
                    pair.forward = next;
                } else {
                    pair.reverse = next;
                }
                pair.validate()?;
                let selected = if forward {
                    &pair.forward
                } else {
                    &pair.reverse
                };
                let accepted = match field {
                    "name" => selected.name.clone(),
                    "annealing" => selected.annealing.as_str().to_owned(),
                    _ => selected.tail.clone(),
                };
                if pair.forward == original.forward && pair.reverse == original.reverse {
                    return Ok(accepted);
                }
                handle.builder_edit(|workflow| {
                    let entries = workflow
                        .builder
                        .as_mut()
                        .and_then(|builder| builder.method.as_mut())
                        .and_then(|method| method.preparations_mut())
                        .ok_or("Choose a preparation.")?;
                    let entry = entries
                        .iter_mut()
                        .find(|entry| entry.component == id.get_value())
                        .ok_or("Preparation unavailable.")?;
                    let Preparation::Pcr { primers, .. } = &mut entry.preparation else {
                        return Err("Choose PCR preparation.".into());
                    };
                    *primers = Some(pair);
                    Ok(())
                })?;
                Ok(accepted)
            });
        let accepted = match result {
            Ok(value) => {
                edit_error.set(String::new());
                value
            }
            Err(error) => {
                edit_error.set(error);
                previous
            }
        };
        // Rejected or normalized input must never remain visibly different from
        // the primer whose current workflow/product and analysis are displayed.
        if input.value() != accepted {
            input.set_value(&accepted);
            if let Some(caret) = caret {
                let caret = caret.min(accepted.len() as u32);
                let _ = input.set_selection_range(caret, caret);
            }
        }
    };
    let reset = move |_| {
        edit_error.set(String::new());
        handle.builder_apply(|workflow| {
            let entries = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
                .and_then(|method| method.preparations_mut())
                .ok_or("Preparation unavailable.")?;
            let entry = entries
                .iter_mut()
                .find(|entry| entry.component == id.get_value())
                .ok_or("Preparation unavailable.")?;
            if let Preparation::Pcr { primers, .. } = &mut entry.preparation {
                *primers = None;
            }
            Ok(())
        })
    };
    view! {<section class="wf-primer-pair">
        <strong>{move ||handle.data().component(&id.get_value()).map(|component|component.label.clone()).unwrap_or_default()}</strong>
        <button class="text-tool" on:click=reset>"Reset primers"</button>
        {[true,false].into_iter().map(move |forward|view! {
            <div class="wf-controls"><span>{if forward {"Forward"} else {"Reverse"}}</span>
                <input aria-label="Primer name" maxlength="256" prop:value=move ||current().map(|pair|if forward {pair.forward.name} else {pair.reverse.name}).unwrap_or_default()
                    on:input=move |event|update(forward,"name",event_target::<web_sys::HtmlInputElement>(&event))/>
                <label>"Annealing "<input aria-label="Primer annealing sequence" maxlength="200" spellcheck="false"
                    prop:value=move ||current().map(|pair|if forward {pair.forward.annealing} else {pair.reverse.annealing}).map(|sequence|sequence.as_str().to_owned()).unwrap_or_default()
                    on:input=move |event|update(forward,"annealing",event_target::<web_sys::HtmlInputElement>(&event))/></label>
                <label>"Tail "<input aria-label="Primer tail" maxlength="100" spellcheck="false"
                    prop:value=move ||current().map(|pair|if forward {pair.forward.tail} else {pair.reverse.tail}).unwrap_or_default()
                    on:input=move |event|update(forward,"tail",event_target::<web_sys::HtmlInputElement>(&event))/></label>
            </div>
        }).collect_view()}
        <Show when=move ||!edit_error.get().is_empty()><p class="error">{edit_error}</p></Show>
        <PrimerAnalysis handle selection=Signal::derive(move ||current().map(|pair|(Source::Input(id.get_value()),pair)))/>
    </section>}
}

#[component]
fn GeneratedPair(handle: Handle, index: usize) -> impl IntoView {
    let selection = Signal::derive(move || {
        generated_pairs(&handle.data())
            .into_iter()
            .find(|(step, _, _)| *step == index)
            .map(|(_, source, pair)| (source, pair))
    });
    view! {<section class="wf-primer-pair"><strong>{format!("Step {} primers",index+1)}</strong>
        {move ||selection.get().map(|(_,pair)|[pair.forward,pair.reverse].into_iter().map(|primer|view! {<div class="wf-controls"><span>{primer.name}</span>
            <label>"Annealing "<code>{primer.annealing.as_str().to_owned()}</code></label><label>"Tail "<code>{primer.tail}</code></label></div>}).collect_view())}
        <PrimerAnalysis handle selection/>
    </section>}
}

#[derive(Clone, PartialEq, Eq)]
struct PrimerAnalysisIdentity {
    connection: (u64, bool),
    workflow_revision: Option<u64>,
    // Native fingerprint includes source, both primers, complete workflow and
    // analysis options. Revision/session additionally prevent edit/login ABA.
    request: Option<Result<String, String>>,
}

#[derive(Default)]
struct PrimerAnalysisTask {
    timer: Option<(i32, Closure<dyn FnMut()>)>,
    alive: Option<Arc<AtomicBool>>,
}
impl PrimerAnalysisTask {
    fn cancel(&mut self) {
        if let Some(alive) = self.alive.take() {
            alive.store(false, Ordering::Relaxed);
        }
        if let Some((timer, _callback)) = self.timer.take() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(timer);
            }
        }
    }
}

#[component]
fn PrimerAnalysis(
    handle: Handle,
    selection: Signal<Option<(Source, PrimerPair)>>,
) -> impl IntoView {
    let evidence = RwSignal::new(None::<(PrimerAnalysisIdentity, primer_analysis::Report)>);
    let error = RwSignal::new(None::<(PrimerAnalysisIdentity, String)>);
    let busy = RwSignal::new(None::<PrimerAnalysisIdentity>);
    let task = StoredValue::new_local(PrimerAnalysisTask::default());
    let request = move || {
        let workflow = handle
            .controller
            .entries
            .try_with(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == handle.id)
                    .map(|entry| entry.data.clone())
            })
            .flatten()?;
        let (source, pair) = selection.try_get().flatten()?;
        Some(primer_analysis::Request {
            workflow,
            source,
            forward: pair.forward,
            reverse: pair.reverse,
            conditions: Default::default(),
            binding_options: Default::default(),
        })
    };
    let identity = Memo::new(move |_| PrimerAnalysisIdentity {
        connection: crate::library::library_client::analysis_connection(),
        workflow_revision: handle
            .controller
            .entries
            .try_with(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == handle.id)
                    .map(|entry| entry.revision)
            })
            .flatten(),
        request: request().map(|request| request.revision()),
    });
    Effect::new(move |_| {
        let expected = identity.get();
        task.update_value(PrimerAnalysisTask::cancel);
        evidence.set(None);
        error.set(None);
        busy.set(None);
        if !expected.connection.1 || expected.workflow_revision.is_none() {
            return;
        }
        let revision = match expected.request.as_ref() {
            Some(Ok(revision)) => revision.clone(),
            Some(Err(message)) => {
                error.set(Some((expected.clone(), message.clone())));
                return;
            }
            None => return,
        };
        let Some(request) = untrack(request) else {
            return;
        };
        if request.revision().ok().as_ref() != Some(&revision) {
            return;
        }
        let Some(window) = web_sys::window() else {
            return;
        };
        let alive = Arc::new(AtomicBool::new(true));
        task.update_value(|task| task.alive = Some(alive.clone()));
        busy.set(Some(expected.clone()));
        let callback = Closure::<dyn FnMut()>::new(move || {
            if !alive.load(Ordering::Relaxed)
                || identity.try_get_untracked() != Some(expected.clone())
            {
                return;
            }
            let request = request.clone();
            let revision = revision.clone();
            let expected = expected.clone();
            let alive = alive.clone();
            spawn_local(async move {
                let response = crate::platform::analysis::analyze_cancellable(
                    Request {
                        id: 0,
                        revision,
                        job: AnalysisJob::WorkflowPrimers {
                            request: request.clone(),
                        },
                    },
                    alive.clone(),
                )
                .await;
                if !alive.load(Ordering::Relaxed)
                    || identity.try_get_untracked() != Some(expected.clone())
                {
                    return;
                }
                busy.set(None);
                let result = response.and_then(|response| match response.result {
                    AnalysisResult::WorkflowPrimers(report) => {
                        report.validate_for(&request).map(|()| report)
                    }
                    AnalysisResult::Error(error) => Err(error),
                    _ => Err("Unexpected primer result.".into()),
                });
                match result {
                    Ok(report) => evidence.set(Some((expected, report))),
                    Err(message) => error.set(Some((expected, message))),
                }
            });
        });
        match window.set_timeout_with_callback_and_timeout_and_arguments_0(
            callback.as_ref().unchecked_ref(),
            300,
        ) {
            Ok(timer) => task.update_value(|task| task.timer = Some((timer, callback))),
            Err(_) => {
                task.update_value(PrimerAnalysisTask::cancel);
                busy.set(None);
                error.set(Some((
                    identity.get_untracked(),
                    "Could not update primer analysis.".into(),
                )));
            }
        }
    });
    on_cleanup(move || task.update_value(PrimerAnalysisTask::cancel));
    view! {
        <Show when=move ||busy.get().as_ref()==Some(&identity.get())><span class="wf-analysis-pending" role="status">"Updating primers…"</span></Show>
        {move ||evidence.get().filter(|(key,_)|key==&identity.get()).map(|(_,report)|view! {
            <table><thead><tr><th>"Primer"</th><th>"Tm"</th><th>"GC"</th><th>"Reference hits"</th><th>"Hairpin"</th><th>"Self-dimer"</th><th>"Homopolymer"</th></tr></thead>
                <tbody>{report.primers.into_iter().map(|row|view! {<tr>
                    <td>{row.analysis.name}</td>
                    <td>{row.analysis.tm.map(|tm|format!("{:.1} °C",tm.tm_c)).unwrap_or_else(||"—".into())}</td>
                    <td>{if row.analysis.annealing_gc.minimum_fraction==row.analysis.annealing_gc.maximum_fraction {format!("{:.0}%",row.analysis.annealing_gc.minimum_fraction*100.)}else{format!("{:.0}–{:.0}%",row.analysis.annealing_gc.minimum_fraction*100.,row.analysis.annealing_gc.maximum_fraction*100.)}}</td>
                    <td>{format!("{}{}",row.bindings.hits.len(),if row.bindings.truncated{"+"}else{""})}</td>
                    <td>{format!("{} bp",row.analysis.hairpin.max_run)}</td><td>{format!("{} bp",row.analysis.homodimer.max_run)}</td><td>{format!("{} bp",row.analysis.homopolymer_run)}</td>
                </tr>}).collect_view()}</tbody>
            </table>
            <p>{format!("Primer dimer: {} bp ({} at 3′)",report.heterodimer.max_run,report.heterodimer.max_three_prime_run)}</p>
        })}
        {move ||error.get().filter(|(key,_)|key==&identity.get()).map(|(_,message)|view! {<p class="error">{message}</p>})}
    }
}

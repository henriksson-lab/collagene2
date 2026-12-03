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
    let update = move |forward: bool, field: &'static str, text: String| {
        let Some(mut pair) = current() else { return };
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
        let result = Primer::new(name, &annealing, &tail)
            .map_err(|error| error.to_string())
            .and_then(|next| {
                if forward {
                    pair.forward = next;
                } else {
                    pair.reverse = next;
                }
                pair.validate()?;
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
                })
            });
        if let Err(error) = result {
            handle.error(error);
        }
    };
    let reset = move |_| {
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
                    on:change=move |event|update(forward,"name",event_target_value(&event))/>
                <label>"Annealing "<input aria-label="Primer annealing sequence" maxlength="200" spellcheck="false"
                    prop:value=move ||current().map(|pair|if forward {pair.forward.annealing} else {pair.reverse.annealing}).map(|sequence|sequence.as_str().to_owned()).unwrap_or_default()
                    on:change=move |event|update(forward,"annealing",event_target_value(&event))/></label>
                <label>"Tail "<input aria-label="Primer tail" maxlength="100" spellcheck="false"
                    prop:value=move ||current().map(|pair|if forward {pair.forward.tail} else {pair.reverse.tail}).unwrap_or_default()
                    on:change=move |event|update(forward,"tail",event_target_value(&event))/></label>
            </div>
        }).collect_view()}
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

#[component]
fn PrimerAnalysis(
    handle: Handle,
    selection: Signal<Option<(Source, PrimerPair)>>,
) -> impl IntoView {
    let evidence = RwSignal::new(None::<primer_analysis::Report>);
    let error = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let identity = Memo::new(move |_| {
        (
            handle.data().fingerprint(),
            crate::library::library_client::analysis_connection(),
        )
    });
    Effect::new(move |_| {
        let _ = identity.get();
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
        evidence.set(None);
        busy.set(false);
        error.set(String::new());
    });
    on_cleanup(move || {
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
    });
    let analyze = move |_| {
        let Some((source, pair)) = selection.get_untracked() else {
            return;
        };
        let request = primer_analysis::Request {
            workflow: handle.data(),
            source,
            forward: pair.forward,
            reverse: pair.reverse,
            conditions: Default::default(),
            binding_options: Default::default(),
        };
        let revision = match request.revision() {
            Ok(value) => value,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        let expected = identity.get_untracked();
        let alive = Arc::new(AtomicBool::new(true));
        if let Some(old) = task.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        task.set_value(Some(alive.clone()));
        busy.set(true);
        error.set(String::new());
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
            if !alive.load(Ordering::Relaxed) || identity.try_get_untracked() != Some(expected) {
                return;
            }
            busy.set(false);
            let result = response.and_then(|response| match response.result {
                AnalysisResult::WorkflowPrimers(report) => {
                    report.validate_for(&request).map(|()| report)
                }
                AnalysisResult::Error(error) => Err(error),
                _ => Err("Unexpected primer result.".into()),
            });
            match result {
                Ok(report) => evidence.set(Some(report)),
                Err(message) => error.set(message),
            }
        });
    };
    view! {<button class="button secondary" disabled=move ||busy.get() on:click=analyze>{move ||if busy.get(){"Analyzing…"}else{"Analyze primers"}}</button>
        {move ||evidence.get().map(|report|view! {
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
        <Show when=move ||!error.get().is_empty()><p class="error">{error}</p></Show>
    }
}

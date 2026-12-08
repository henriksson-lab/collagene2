//! Compact full-oligo editing and source-bound automatic native analysis.
use super::super::view::Handle;
use super::{generated_pairs, original_input, pairs};
use collagene_core::{
    planning::{
        plan::{Operation, PcrBinding, Source},
        workflow::{
            preparation::{OrderedPrimer, Preparation, PrimerPair},
            primer_analysis,
        },
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(in crate::workflow) fn PrimerControls(handle: Handle) -> impl IntoView {
    view! {<Show when=move || !handle.with(pairs).is_empty() || !handle.with(generated_pairs).is_empty()>
        <details class="wf-primer-review"><summary>"Primers"</summary>
            <For each={move || handle.with(pairs).into_iter().map(|(id,_)|id).collect::<Vec<_>>()} key=|id|id.clone()
                children={move |id|view!{<PairControls handle id/>}}/>
            <For each={move ||handle.with(generated_pairs).into_iter().map(|(index,_,_)|index).collect::<Vec<_>>()} key=|index|*index
                children=move |index|view! {<GeneratedPair handle index/>}/>
        </details>
    </Show>}
}
#[component]
pub(in crate::workflow) fn ComponentPrimers(handle: Handle, id: String) -> impl IntoView {
    let id = StoredValue::new(id);
    let editable = move || {
        handle
            .with(pairs)
            .iter()
            .any(|(component, _)| component == &id.get_value())
    };
    let generated = move || {
        handle.with(|workflow| {
            let component = id.get_value();
            generated_pairs(&workflow)
                .into_iter()
                .filter(|(index, source, _)| {
                    workflow.plan.steps[*index]
                        .pcr_binding()
                        .and_then(|binding| binding.component.as_deref())
                        == Some(component.as_str())
                        || workflow.plan.steps[*index].pcr_binding().is_none()
                            && original_input(&workflow, source, *index).as_deref()
                                == Some(component.as_str())
                })
                .map(|(index, _, _)| index)
                .collect::<Vec<_>>()
        })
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
        handle
            .with(pairs)
            .into_iter()
            .find(|(component, _)| component == &id.get_value())
            .map(|(_, pair)| pair)
    };
    let selection = Signal::derive(move || {
        current().and_then(|pair| {
            handle.with(|workflow| {
                let id = id.get_value();
                let component = workflow.component(&id).ok()?;
                let source = workflow.source_input(&id).ok()?;
                Some((
                    Source::Input(source.into()),
                    Some(PcrBinding {
                        component: Some(id),
                        start: component.start,
                        end: component.end,
                    }),
                    pair,
                ))
            })
        })
    });
    let analysis = analyze_pair(handle, selection);
    let edit_error = RwSignal::new(String::new());
    let update = move |forward: bool, name_field: bool, text: String| {
        let Some(mut pair) = current() else {
            return text;
        };
        let primer = if forward {
            pair.forward.clone()
        } else {
            pair.reverse.clone()
        };
        let previous = if name_field {
            primer.name.clone()
        } else {
            primer.sequence.as_str().to_owned()
        };
        let name = if name_field {
            text.clone()
        } else {
            primer.name.clone()
        };
        let sequence = if name_field {
            primer.sequence.as_str().to_owned()
        } else {
            text
        };
        let result = OrderedPrimer::new(name, &sequence).and_then(|next| {
            let accepted = if name_field {
                next.name.clone()
            } else {
                next.sequence.as_str().to_owned()
            };
            if next.name == primer.name && next.sequence == primer.sequence {
                return Ok(accepted);
            }
            if forward {
                pair.forward = next;
            } else {
                pair.reverse = next;
            }
            pair.validate()?;
            handle.edit(|workflow| {
                let builder = workflow.builder.as_mut().ok_or("No builder")?;
                let components = builder
                    .arrangement
                    .iter()
                    .filter_map(|placement| match placement {
                        collagene_core::planning::workflow::Placement::Component {
                            component,
                            ..
                        } => Some(component.clone()),
                        _ => None,
                    })
                    .collect::<Vec<_>>();
                let method = builder.method.as_mut().ok_or("Choose a preparation.")?;
                method.prepare_components(&components);
                let entry = method
                    .preparations_mut()
                    .and_then(|entries| {
                        entries
                            .iter_mut()
                            .find(|entry| entry.component == id.get_value())
                    })
                    .ok_or("Preparation unavailable.")?;
                let Preparation::Pcr { primers, .. } = &mut entry.preparation else {
                    return Err("Choose PCR preparation.".into());
                };
                *primers = Some(pair);
                Ok(())
            })?;
            Ok(accepted)
        });
        match result {
            Ok(accepted) => {
                edit_error.set(String::new());
                accepted
            }
            Err(message) => {
                edit_error.set(message);
                previous
            }
        }
    };
    let reset = move |_| {
        edit_error.set(String::new());
        handle.apply(|workflow| {
            let entry = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
                .and_then(|method| method.preparations_mut())
                .and_then(|entries| {
                    entries
                        .iter_mut()
                        .find(|entry| entry.component == id.get_value())
                });
            if let Some(entry) = entry {
                if let Preparation::Pcr { primers, .. } = &mut entry.preparation {
                    *primers = None;
                }
            }
            Ok(())
        })
    };
    view! {<section class="wf-primer-pair">
        <div class="wf-primer-tools"><button class="text-tool" on:click=reset>"Reset primers"</button></div>
        {[true,false].into_iter().map(move |forward|view! {
            <div class="wf-primer-card">
                <input class="wf-primer-name" aria-label="Primer name" maxlength="256"
                    prop:value=move ||current().map(|pair|if forward {pair.forward.name} else {pair.reverse.name}).unwrap_or_default()
                    on:input=move |event| {
                        let input=event_target::<web_sys::HtmlInputElement>(&event);
                        let accepted=update(forward,true,input.value());
                        if input.value()!=accepted {input.set_value(&accepted);}
                    }/>
                <PrimerSequenceInput analysis index=if forward {0} else {1}
                    sequence=Signal::derive(move ||current().map(|pair|if forward {pair.forward.sequence} else {pair.reverse.sequence}).unwrap_or_default())
                    on_edit=Callback::new(move |text|update(forward,false,text))/>
                <PrimerMetrics analysis index=if forward {0} else {1}/>
            </div>
        }).collect_view()}
        <Show when=move ||!edit_error.get().is_empty()><p class="error">{edit_error}</p></Show>
        <AnnealingControls handle analysis/>
        <PairAnalysisStatus analysis/>
    </section>}
}

#[component]
fn GeneratedPair(handle: Handle, index: usize) -> impl IntoView {
    let selection = Signal::derive(move || {
        handle
            .with(generated_pairs)
            .into_iter()
            .find(|(step, _, _)| *step == index)
            .map(|(index, source, pair)| {
                let binding = handle.with(|workflow| {
                    workflow
                        .plan
                        .steps
                        .get(index)
                        .and_then(Operation::pcr_binding)
                        .cloned()
                });
                (source, binding, pair)
            })
    });
    let analysis = analyze_pair(handle, selection);
    view! {<section class="wf-primer-pair">
        {[true,false].into_iter().map(move |forward| view! {<div class="wf-primer-card">
            {move ||selection.get().map(|(_,_,pair)| {
                let primer=if forward {pair.forward} else {pair.reverse};
                let sequence=primer.sequence;
                view! {<strong class="wf-primer-name">{primer.name}</strong><code class="wf-primer-sequence"><PrimerSequenceContent analysis index=if forward {0} else {1} sequence=Signal::derive(move ||sequence.clone())/></code>}
            })}
            <PrimerMetrics analysis index=if forward {0} else {1}/>
        </div>}).collect_view()}
        <AnnealingControls handle analysis/>
        <PairAnalysisStatus analysis/>
    </section>}
}

/// Paint native-derived binding behind the editable full oligo. No second
/// sequence field or independent client-side binding calculation is involved.
#[component]
pub(in crate::workflow) fn PrimerSequenceInput(
    sequence: Signal<String>,
    analysis: PairAnalysis,
    index: usize,
    on_edit: Callback<String, String>,
) -> impl IntoView {
    let paint = NodeRef::<leptos::html::Div>::new();
    view! {<div class="wf-primer-editor">
        <div class="wf-primer-sequence wf-primer-paint" node_ref=paint aria-hidden="true"><PrimerSequenceContent sequence analysis index/></div>
        <textarea class="wf-primer-sequence wf-primer-input" aria-label="Primer sequence, 5′ to 3′" maxlength="200" rows="2" spellcheck="false"
            prop:value=move ||sequence.get()
            on:scroll=move |event| {
                let input=event_target::<web_sys::HtmlTextAreaElement>(&event);
                if let Some(paint)=paint.get() {paint.set_scroll_top(input.scroll_top());paint.set_scroll_left(input.scroll_left());}
            }
            on:input=move |event| {
                let input=event_target::<web_sys::HtmlTextAreaElement>(&event);
                let caret=input.selection_start().ok().flatten();
                let accepted=on_edit.run(input.value());
                if input.value()!=accepted {
                    input.set_value(&accepted);
                    if let Some(caret)=caret {let caret=caret.min(accepted.len() as u32);let _=input.set_selection_range(caret,caret);}
                }
            }/>
    </div>}
}

#[component]
fn PrimerSequenceContent(
    sequence: Signal<String>,
    analysis: PairAnalysis,
    index: usize,
) -> impl IntoView {
    move || {
        let sequence = sequence.get();
        let binding = analysis
            .report
            .get()
            .and_then(|report| report.primers.get(index).cloned())
            .filter(|row| row.analysis.ordered_sequence == sequence);
        if let Some(row) = binding {
            view! {<span class="wf-primer-tail">{row.analysis.tail}</span><mark class="wf-primer-binding" title="Template-binding bases">{row.analysis.annealing}</mark>}.into_any()
        } else {
            sequence.into_any()
        }
    }
}

#[component]
pub(in crate::workflow) fn AnnealingControls(
    handle: Handle,
    analysis: PairAnalysis,
) -> impl IntoView {
    let temperature = move || {
        analysis.report.get().and_then(|report| {
            handle.with(|workflow| report.annealing_temperature(&workflow.lab_settings))
        })
    };
    let edit = move |event| {
        let input = event_target::<web_sys::HtmlInputElement>(&event);
        let previous = temperature()
            .map(|value| format!("{}", f64::from(value.deci_c) / 10.))
            .unwrap_or_default();
        let Some(key) = analysis
            .report
            .get_untracked()
            .and_then(|report| report.annealing_key())
        else {
            input.set_value(&previous);
            return;
        };
        let value = input.value();
        let parsed = if value.trim().is_empty() {
            Ok(None)
        } else {
            value
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite() && (20.0..=80.0).contains(v))
                .map(|v| Some((v * 10.).round() as i16))
                .ok_or_else(|| "Use an annealing temperature from 20 to 80 °C.".to_string())
        };
        let result = parsed.and_then(|value| {
            handle.edit(|workflow| workflow.lab_settings.set_pcr_temperature(key, value))
        });
        if let Err(error) = result {
            input.set_value(&previous);
            handle.error(error);
        }
    };
    view! {<div class="wf-pcr-temperature">
        <label>"Annealing"<input type="number" min="20" max="80" step="0.1" aria-label="PCR annealing temperature" on:change=edit
            disabled=move ||analysis.report.get().is_none()
            prop:value=move ||temperature().map(|value|format!("{}",f64::from(value.deci_c)/10.)).unwrap_or_default()
            title=move ||temperature().map(|value|if value.overridden {"Custom annealing temperature"}else if value.estimated {"Estimated annealing temperature"}else{"Polymerase default annealing temperature"}).unwrap_or("Annealing temperature required")/>
            "°C"
        </label>
        <Show when=move ||temperature().is_some_and(|value|value.overridden)><button class="text-tool" title="Use automatic annealing temperature" aria-label="Reset annealing temperature"
            on:click=move |_|{if let Some(key)=analysis.report.get_untracked().and_then(|report|report.annealing_key()){handle.apply(|workflow|workflow.lab_settings.set_pcr_temperature(key,None));}}>"↺"</button></Show>
        {move ||handle.with(|workflow|workflow.lab_settings.pcr_polymerase.calculator_url()).map(|url|view!{<a href=url target="_blank" rel="noopener noreferrer">{if url.contains("neb.com") {"NEB Tm Calculator"}else{"Tm calculator"}}</a>})}
    </div>}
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

#[derive(Clone, Copy)]
pub(in crate::workflow) struct PairAnalysis {
    pub(in crate::workflow) report: Signal<Option<primer_analysis::Report>>,
    pub(in crate::workflow) error: Signal<String>,
    pub(in crate::workflow) busy: Signal<bool>,
}

pub(in crate::workflow) fn analyze_pair(
    handle: Handle,
    selection: Signal<Option<(Source, Option<PcrBinding>, PrimerPair)>>,
) -> PairAnalysis {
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
        let (source, binding, pair) = selection.try_get().flatten()?;
        let binding_options = workflow
            .plan
            .steps
            .iter()
            .find_map(|operation| {
                let Operation::PcrWithMismatches {
                    template,
                    forward,
                    reverse,
                    options,
                } = operation
                else {
                    return None;
                };
                (template == &source
                    && forward.ordered_sequence() == pair.forward.sequence.as_str()
                    && reverse.ordered_sequence() == pair.reverse.sequence.as_str())
                .then(|| options.binding.clone())
            })
            .unwrap_or_default();
        let conditions = workflow.lab_settings.primer_conditions.clone();
        Some(primer_analysis::Request {
            workflow,
            source,
            binding,
            forward: pair.forward,
            reverse: pair.reverse,
            conditions,
            binding_options,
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
    PairAnalysis {
        report: Signal::derive(move || {
            evidence
                .get()
                .filter(|(key, _)| key == &identity.get())
                .map(|(_, report)| report)
        }),
        error: Signal::derive(move || {
            error
                .get()
                .filter(|(key, _)| key == &identity.get())
                .map(|(_, message)| message)
                .unwrap_or_default()
        }),
        busy: Signal::derive(move || busy.get().as_ref() == Some(&identity.get())),
    }
}

#[component]
pub(in crate::workflow) fn PrimerMetrics(analysis: PairAnalysis, index: usize) -> impl IntoView {
    view! { {move ||analysis.report.get().and_then(|report|report.primers.get(index).cloned()).map(|row| {
        let tm=row.analysis.tm.as_ref().map(|tm|format!("Tm {:.1} °C",tm.tm_c)).unwrap_or_else(||"Tm —".into());
        let gc=&row.analysis.annealing_gc;
        let gc=if gc.minimum_fraction==gc.maximum_fraction {format!("GC {:.0}%",gc.minimum_fraction*100.)}else{format!("GC {:.0}–{:.0}%",gc.minimum_fraction*100.,gc.maximum_fraction*100.)};
        let binding=format!("{} nt binding",row.analysis.annealing.len());
        let extension=(!row.analysis.tail.is_empty()).then(||format!("{} nt added",row.analysis.tail.len()));
        let sites=format!("{}{} {}",row.bindings.hits.len(),if row.bindings.truncated{"+"}else{""},if row.bindings.hits.len()==1 {"site"} else {"sites"});
        view! {<div class="wf-primer-metrics"><span title=row.analysis.tm_unavailable.unwrap_or_default()>{tm}</span><span>{gc}</span><span title=row.analysis.annealing>{binding}</span>{extension.map(|text|view!{<span title=row.analysis.tail>{text}</span>})}<span>{sites}</span>
            <span>{format!("Hairpin {} bp",row.analysis.hairpin.max_run)}</span><span>{format!("Self-dimer {} bp",row.analysis.homodimer.max_run)}</span>
        </div>}
    })} }
}

#[component]
fn PairAnalysisStatus(analysis: PairAnalysis) -> impl IntoView {
    view! {
        <Show when=move ||analysis.busy.get()><span class="wf-analysis-pending" role="status">"Updating primers…"</span></Show>
        {move ||analysis.report.get().filter(|report|report.heterodimer.max_run>0).map(|report|view! {<div class="wf-primer-metrics wf-pair-metrics"><span>{format!("Pair dimer {} bp ({} at 3′)",report.heterodimer.max_run,report.heterodimer.max_three_prime_run)}</span></div>})}
        <Show when=move ||!analysis.error.get().is_empty()><p class="error">{move ||analysis.error.get()}</p></Show>
    }
}

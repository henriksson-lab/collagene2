//! Source-bound maps and automatically populated, native-resolved digest ends.
use super::{
    linear_map::{LinearMap, MapView},
    view::Handle,
};
use collagene_core::{
    planning::workflow::{
        BuilderChoices, BuilderMethod,
        enzyme_selection::{
            EndChoice, EndSelection, Report, Request as EnzymeRequest, Settings, Site,
            endpoint_distance,
        },
        preparation::Preparation,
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
use wasm_bindgen_futures::spawn_local;

fn preparation(handle: Handle, id: &str) -> Option<Preparation> {
    handle.with(|workflow| {
        workflow
            .builder
            .as_ref()?
            .method
            .as_ref()?
            .preparations()?
            .iter()
            .find(|entry| entry.component == id)
            .map(|entry| entry.preparation.clone())
    })
}

fn end_key(end: &EndChoice) -> String {
    match end {
        EndChoice::SourceStart => "start".into(),
        EndChoice::SourceEnd => "end".into(),
        EndChoice::Cut {
            enzyme_id,
            recognition_start,
            reverse,
            cut_index,
        } => format!("{enzyme_id}:{recognition_start}:{reverse}:{cut_index}"),
    }
}
fn options(report: &Report, five: bool, linear: bool) -> Vec<(EndChoice, String)> {
    let mut choices = Vec::new();
    if linear {
        let end = if five ^ report.reverse {
            EndChoice::SourceStart
        } else {
            EndChoice::SourceEnd
        };
        choices.push((
            end,
            if five {
                "Source 5′ end"
            } else {
                "Source 3′ end"
            }
            .into(),
        ));
    }
    let length = (report.end - report.start) as i64;
    for site in &report.sites {
        if !site.certain {
            continue;
        }
        for (cut, projected) in site
            .cuts
            .iter()
            .filter(|cut| cut.require_pair().is_ok())
            .zip(&site.projected_cuts)
        {
            let distance = endpoint_distance(
                projected.top,
                if five { 0 } else { length },
                report.source_length,
                !linear,
            );
            if distance.unsigned_abs() > 5000 {
                continue;
            }
            choices.push((
                EndChoice::Cut {
                    enzyme_id: site.enzyme_id.clone(),
                    recognition_start: site.recognition_start,
                    reverse: site.reverse ^ report.reverse,
                    cut_index: cut.cut_index,
                },
                format!(
                    "{} · {distance:+} bp · site {}{}",
                    site.enzyme,
                    site.recognition_start + 1,
                    if site.unique_count_complete && site.paired_breaks == 1 {
                        " · unique"
                    } else {
                        ""
                    }
                ),
            ));
        }
    }
    choices
}
fn selection_from_recipe(handle: Handle, id: &str, report: &Report) -> Option<EndSelection> {
    let Preparation::Digest {
        enzymes,
        fragment_index,
        pcr: None,
        ..
    } = preparation(handle, id)?
    else {
        return None;
    };
    handle.with(|workflow| {
        let fragment = handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .and_then(|entry| entry.choices.as_ref())
                .and_then(|choices| match choices {
                    BuilderChoices::Preparations(rows) => rows
                        .iter()
                        .find(|row| row.component == id)
                        .and_then(|row| {
                            row.choices
                                .iter()
                                .find(|choice| choice.fragment_index == fragment_index)
                        })
                        .cloned(),
                    _ => None,
                })
        })?;
        let source = &workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == id)?
            .molecule;
        let n = source.sequence.len() as i64;
        let coordinate = |position: i64| {
            let base = position - report.start as i64;
            let candidates = if source.topology == collagene_model::Topology::Circular {
                vec![base - n, base, base + n, base + 2 * n]
            } else {
                vec![base]
            };
            let length = (report.end - report.start) as i64;
            let at = candidates
                .into_iter()
                .min_by_key(|at| {
                    if *at < 0 {
                        -*at
                    } else if *at > length {
                        *at - length
                    } else {
                        0
                    }
                })
                .unwrap_or(base);
            if report.reverse { length - at } else { at }
        };
        let find = |five: bool| {
            let boundary = if five ^ report.reverse {
                fragment.start
            } else {
                fragment.end
            };
            let wanted = coordinate(boundary as i64);
            for site in &report.sites {
                if !enzymes.contains(&site.enzyme_id) {
                    continue;
                }
                for (cut, projected) in site
                    .cuts
                    .iter()
                    .filter(|cut| cut.require_pair().is_ok())
                    .zip(&site.projected_cuts)
                {
                    if projected.top == wanted
                        || source.topology == collagene_model::Topology::Circular
                            && (projected.top - wanted).rem_euclid(n) == 0
                    {
                        return Some(EndChoice::Cut {
                            enzyme_id: site.enzyme_id.clone(),
                            recognition_start: site.recognition_start,
                            reverse: site.reverse ^ report.reverse,
                            cut_index: cut.cut_index,
                        });
                    }
                }
            }
            if source.topology == collagene_model::Topology::Linear && boundary == 0 {
                Some(EndChoice::SourceStart)
            } else if source.topology == collagene_model::Topology::Linear
                && boundary == source.sequence.len()
            {
                Some(EndChoice::SourceEnd)
            } else {
                None
            }
        };
        Some(EndSelection {
            five: find(true)?,
            three: find(false)?,
        })
    })
}

#[component]
pub(super) fn ComponentMap(
    handle: Handle,
    id: String,
    reverse: bool,
    #[prop(default=Signal::derive(||None))] scale_length: Signal<Option<usize>>,
) -> impl IntoView {
    let id = StoredValue::new(id);
    let report = RwSignal::new(None::<Report>);
    let selected = RwSignal::new((None::<EndChoice>, None::<EndChoice>));
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let generation = StoredValue::new(0u64);
    let digest = move || {
        matches!(
            preparation(handle, &id.get_value()),
            Some(Preparation::Digest { pcr: None, .. })
        )
    };
    let request = move || {
        handle.with(|workflow| {
            EnzymeRequest::from_workflow(
                workflow,
                &id.get_value(),
                reverse,
                Settings {
                    max_distance: 5000,
                    max_sites: 512,
                    ..Default::default()
                },
            )
        })
    };
    let source_identity = Memo::new(move |_| {
        (
            digest(),
            crate::library::library_client::analysis_connection(),
            request().and_then(|request| request.fingerprint()).ok(),
        )
    });
    let run = Callback::new(move |(ends, commit): (Option<EndSelection>, bool)| {
        let mut source = match untrack(request) {
            Ok(source) => source,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        source.selected_ends = ends.clone();
        let connection = untrack(crate::library::library_client::analysis_connection);
        if !connection.1 {
            return;
        }
        let fingerprint = match source.fingerprint() {
            Ok(value) => value,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        if let Some(old) = task.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        let alive = Arc::new(AtomicBool::new(true));
        task.set_value(Some(alive.clone()));
        generation.update_value(|value| *value = value.wrapping_add(1));
        let ticket = generation.get_value();
        let workflow_revision = handle.controller.entries.with_untracked(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| entry.revision)
        });
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = crate::platform::analysis::analyze_cancellable(
                Request {
                    id: 0,
                    revision: fingerprint,
                    job: AnalysisJob::WorkflowEnzymes {
                        request: source.clone(),
                    },
                },
                alive.clone(),
            )
            .await;
            if !alive.load(Ordering::Relaxed)
                || generation.try_get_value() != Some(ticket)
                || untrack(crate::library::library_client::analysis_connection) != connection
                || untrack(request)
                    .and_then(|request| request.fingerprint())
                    .ok()
                    != (EnzymeRequest {
                        selected_ends: None,
                        ..source.clone()
                    })
                    .fingerprint()
                    .ok()
            {
                return;
            }
            busy.set(false);
            if ends.is_some()
                && handle.controller.entries.with_untracked(|entries| {
                    entries
                        .iter()
                        .find(|entry| entry.id == handle.id)
                        .map(|entry| entry.revision)
                }) != workflow_revision
            {
                if commit {
                    error.set("Design changed. Choose cuts again.".into());
                }
                return;
            }
            let result = result.and_then(|reply| match reply.result {
                AnalysisResult::WorkflowEnzymes(value) => {
                    value.validate_receipt_for(&source).map(|()| value)
                }
                AnalysisResult::Error(message) => Err(message),
                _ => Err("Could not load restriction sites.".into()),
            });
            match result {
                Ok(value) => {
                    error.set(value.selection_error.clone().unwrap_or_default());
                    if commit {
                        if let Some(fragment) = &value.selected_fragment {
                            handle.builder_apply(|workflow| {
                                let preserve_core = matches!(
                                    workflow
                                        .builder
                                        .as_ref()
                                        .and_then(|builder| builder.method.as_ref()),
                                    Some(BuilderMethod::Overlap(_))
                                );
                                let entry = workflow
                                    .builder
                                    .as_mut()
                                    .and_then(|builder| builder.method.as_mut())
                                    .and_then(BuilderMethod::preparations_mut)
                                    .and_then(|rows| {
                                        rows.iter_mut().find(|row| row.component == id.get_value())
                                    })
                                    .ok_or("Choose digest preparation.")?;
                                let Preparation::Digest {
                                    enzymes,
                                    fragment_index,
                                    conditions,
                                    ..
                                } = &mut entry.preparation
                                else {
                                    return Err("Choose digest preparation.".into());
                                };
                                *enzymes = fragment.enzymes.clone();
                                *fragment_index = fragment.fragment_index;
                                *conditions = None;
                                if !preserve_core {
                                    let component = workflow
                                        .components
                                        .iter_mut()
                                        .find(|component| component.id == id.get_value())
                                        .ok_or("Component unavailable.")?;
                                    component.start = fragment.start;
                                    component.end = fragment.end;
                                    component.digest_capture = None;
                                }
                                Ok(())
                            });
                        }
                    }
                    if ends.is_some() {
                        report.update(|current| {
                            if let Some(current) = current {
                                current.selected_fragment = value.selected_fragment;
                                current.selection_error = value.selection_error;
                            }
                        });
                    } else {
                        report.set(Some(value));
                    }
                }
                Err(message) => error.set(message),
            }
        });
    });
    Effect::new(move |_| {
        let (active, connection, _) = source_identity.get();
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
        generation.update_value(|value| *value = value.wrapping_add(1));
        report.set(None);
        selected.set((None, None));
        busy.set(false);
        error.set(String::new());
        if active && connection.1 {
            run.run((None, false));
        }
    });
    Effect::new(move |_| {
        let current = report.get();
        let pair = selected.get();
        if pair.0.is_none() && pair.1.is_none() {
            if let Some(report) = current {
                if let Some(picked) = selection_from_recipe(handle, &id.get_value(), &report) {
                    selected.set((Some(picked.five.clone()), Some(picked.three.clone())));
                    run.run((Some(picked), false));
                }
            }
        }
    });
    on_cleanup(move || {
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
    });
    let choose = Callback::new(move |(five, key): (bool, String)| {
        let Some(current) = report.get_untracked() else {
            return;
        };
        let linear = handle.with(|workflow| {
            workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id.get_value())
                .is_some_and(|input| input.molecule.topology == collagene_model::Topology::Linear)
        });
        let choice = options(&current, five, linear)
            .into_iter()
            .find(|(choice, _)| end_key(choice) == key)
            .map(|(choice, _)| choice);
        // An edited selector is an unresolved draft until this exact new pair has
        // been resolved. Invalidate the previous product before starting any request.
        if handle
            .builder_edit(|workflow| {
                let preparation = workflow
                    .builder
                    .as_mut()
                    .filter(|builder| builder.enabled)
                    .and_then(|builder| builder.method.as_mut())
                    .and_then(BuilderMethod::preparations_mut)
                    .and_then(|rows| rows.iter_mut().find(|row| row.component == id.get_value()))
                    .ok_or("Choose digest preparation.")?;
                match &mut preparation.preparation {
                    Preparation::Digest {
                        enzymes, pcr: None, ..
                    } => {
                        enzymes.clear();
                        Ok(())
                    }
                    _ => Err("Choose digest preparation.".into()),
                }
            })
            .is_err()
        {
            return;
        }
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
        generation.update_value(|value| *value = value.wrapping_add(1));
        busy.set(false);
        error.set(String::new());
        report.update(|current| {
            if let Some(current) = current {
                current.selected_fragment = None;
                current.selection_error = None;
            }
        });
        selected.update(|pair| {
            if five {
                pair.0 = choice
            } else {
                pair.1 = choice
            }
        });
        if let (Some(five), Some(three)) = selected.get_untracked() {
            run.run((Some(EndSelection { five, three }), true));
        }
    });
    let on_enzyme = Callback::new(move |site: Site| {
        let Some(current) = report.get_untracked() else {
            return;
        };
        let five = selected.with_untracked(|pair| pair.0.is_none() || pair.1.is_some());
        if let Some((choice,_))=options(&current,five,false).into_iter().find(|(choice,_)|matches!(choice,EndChoice::Cut {enzyme_id,recognition_start,..}if enzyme_id==&site.enzyme_id&&*recognition_start==site.recognition_start)) {
            choose.run((five,end_key(&choice)));
        }
    });
    view! {
            {move||{
                handle.with(|workflow| {
                let map=if let Some(mut report)=report.get() {
                    let mut enzymes=selected.with(|pair|[pair.0.as_ref(),pair.1.as_ref()].into_iter()
                        .filter_map(|choice|match choice {Some(EndChoice::Cut {enzyme_id,..})=>Some(enzyme_id.clone()),_=>None}).collect::<Vec<_>>());
                    if enzymes.is_empty() {
                        if let Some(Preparation::Digest {enzymes:recipe,..})=preparation(handle,&id.get_value()) {enzymes=recipe;}
                    }
                    report.sites.retain(|site|enzymes.contains(&site.enzyme_id));
                    LinearMap::prepared_component(&workflow,&id.get_value(),reverse,&report)
                        .or_else(||LinearMap::component(&workflow,&id.get_value(),reverse).map(|map|map.with_enzyme_sites(&report)))
                } else {LinearMap::component(&workflow,&id.get_value(),reverse)};
                map.map(|map|view!{<MapView map label=id.get_value() scale_length on_enzyme/>})
            })
    }}
            <Show when=digest>
                <div class="wf-digest-ends">
                    {[true,false].into_iter().map(move|five|view!{
                        <label>{if five {"5′ "}else{"3′ "}}
                        <select aria-label=if five {"5′ restriction cut"}else{"3′ restriction cut"}
                            disabled=move||busy.get()
                            prop:value=move||selected.with(|pair|if five {pair.0.as_ref()}else{pair.1.as_ref()}.map(end_key).unwrap_or_default())
                            on:change=move|event|choose.run((five,event_target_value(&event)))>
                            <option value="">{move||if busy.get(){"Loading sites…"}else{"Choose cut…"}}</option>
                            {move||report.get().map(|report|{
                                let linear=handle.with(|workflow|workflow.plan.inputs.iter().find(|input|input.id==id.get_value()).is_some_and(|input|input.molecule.topology==collagene_model::Topology::Linear));
                                options(&report,five,linear).into_iter().map(|(choice,label)|view!{<option value=end_key(&choice)>{label}</option>}).collect_view()
                            })}
                        </select></label>
                    }).collect_view()}
                </div>
                <Show when=move||!error.get().is_empty()><p class="error">{move||error.get()}</p></Show>
                <Show when=move||report.get().is_some_and(|report|report.sites.is_empty())><span class="wf-local-issue">"No usable cut within 5 kb. Change preparation or component boundaries."</span></Show>
            </Show>
        }
}

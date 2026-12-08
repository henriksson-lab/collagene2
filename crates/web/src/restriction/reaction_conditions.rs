//! Opt-in documentary formulation/assay review inside Virtual digest.
use super::reaction_conditions_model::{Capture, Draft, celsius};
use crate::{
    history::run_origin_model::PinnedOrigin, platform::analysis::NativeAnalysisSession,
    sources::identity::SourceInfo,
};
use collagene_core::{
    cloning::restriction::{
        catalog::{CatalogSelection, catalog},
        conditions::{self, CommonCondition, ConditionsReport, EvidenceStatus, ReactionConditions},
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use leptos::prelude::*;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;
static NEXT_FORM: AtomicUsize = AtomicUsize::new(0);

fn update_draft(
    draft: Signal<Draft>,
    on_change: Callback<Draft, Result<(), String>>,
    update: impl FnOnce(&mut Draft),
) -> Result<(), String> {
    let mut next = draft.get_untracked();
    update(&mut next);
    on_change.run(next)
}
fn input_draft(
    event: &web_sys::Event,
    accepted: impl ToString,
    draft: Signal<Draft>,
    on_change: Callback<Draft, Result<(), String>>,
    status: RwSignal<String>,
    update: impl FnOnce(&mut Draft),
) {
    match update_draft(draft, on_change, update) {
        Ok(()) => status.set(String::new()),
        Err(error) => {
            crate::workspace::form::restore_control(event, accepted);
            status.set(error);
        }
    }
}

#[component]
pub(crate) fn ReactionConditionsPanel(
    catalog: StoredValue<Result<Arc<catalog::browsing::BrowsingCatalog>, String>>,
    selection: Memo<Result<CatalogSelection, String>>,
    source: Memo<Option<SourceInfo>>,
    epoch: RwSignal<u64>,
    origin: Memo<Option<PinnedOrigin>>,
    draft: Signal<Draft>,
    on_change: Callback<Draft, Result<(), String>>,
    conditions: RwSignal<Option<ReactionConditions>>,
    error: RwSignal<Option<String>>,
) -> impl IntoView {
    let buffer_list_id = StoredValue::new(format!(
        "reaction-buffer-options-{}",
        NEXT_FORM.fetch_add(1, Ordering::Relaxed)
    ));
    let report = RwSignal::new(None::<Arc<ConditionsReport>>);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let stop = Callback::new(move |()| {
        generation.update(|g| *g = g.wrapping_add(1));
        if let Some(w) = worker.get_value() {
            w.close();
        }
        worker.set_value(None);
        busy.set(false);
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
    Effect::new(move |_| {
        if let Ok(s) = selection.get() {
            let old = draft.get_untracked();
            let mut next = old.clone();
            next.keep_selected(&s);
            if next != old {
                if let Err(message) = on_change.run(next) {
                    status.set(message);
                }
            }
        }
    });
    let options = Memo::new(move |_| -> Result<Option<ReactionConditions>, String> {
        let d = draft.get();
        d.validate_raw()?;
        if !d.enabled {
            return Ok(None);
        }
        d.options(catalog.get_value()?.as_ref(), &selection.get()?)
    });
    Effect::new(move |_| match options.get() {
        Ok(value) => {
            error.set(None);
            conditions.set(value);
        }
        Err(message) => {
            error.set(Some(message));
            conditions.set(None);
        }
    });
    Effect::new(move |_| {
        let _ = (
            source.get(),
            epoch.get(),
            origin.get(),
            selection.get(),
            draft.get(),
        );
        stop.run(());
        report.set(None);
        status.set(String::new());
    });
    let run = {
        let alive = alive.clone();
        move |_| {
            let prepared = (|| -> Result<_, String> {
                let c = catalog.get_value()?;
                let selected = selection.get_untracked()?;
                let options = options
                    .get_untracked()?
                    .ok_or("Enable reaction conditions first.")?;
                let revision =
                    conditions::revision(&c, &selected, &options).map_err(|e| e.to_string())?;
                let capture = Capture {
                    source: source
                        .get_untracked()
                        .ok_or("The reaction source is unavailable.")?
                        .binding,
                    epoch: epoch.get_untracked(),
                    selection: selected,
                    options,
                };
                let source_snapshot = source.get_untracked();
                let origin_snapshot = origin.get_untracked();
                stop.run(());
                report.set(None);
                let w = Rc::new(NativeAnalysisSession::new()?);
                worker.set_value(Some(w.clone()));
                busy.set(true);
                Ok((
                    capture,
                    source_snapshot,
                    origin_snapshot,
                    revision,
                    w,
                    generation.get_untracked(),
                ))
            })();
            let (capture, source_snapshot, origin_snapshot, revision, w, expected_generation) =
                match prepared {
                    Ok(p) => p,
                    Err(e) => {
                        status.set(e);
                        return;
                    }
                };
            status.set("Updating enzyme properties…".into());
            let alive = alive.clone();
            spawn_local(async move {
                let response = w
                    .ask(Request {
                        id: 1,
                        revision: revision.clone(),
                        job: AnalysisJob::AssessRestrictionConditions {
                            selection: capture.selection.clone(),
                            options: capture.options.clone(),
                        },
                    })
                    .await;
                if !alive.load(Ordering::Relaxed)
                    || generation.try_get_untracked() != Some(expected_generation)
                    || source.get_untracked() != source_snapshot
                    || origin.get_untracked() != origin_snapshot
                    || !selection.get_untracked().is_ok_and(|selected| {
                        options.get_untracked().is_ok_and(|configured| {
                            configured.as_ref().is_some_and(|configured| {
                                source.get_untracked().as_ref().is_some_and(|source| {
                                    capture.current(
                                        &source.binding,
                                        epoch.get_untracked(),
                                        &selected,
                                        configured,
                                    )
                                })
                            })
                        })
                    })
                {
                    return;
                }
                w.close();
                worker.set_value(None);
                busy.set(false);
                let result = (|| -> Result<ConditionsReport, String> {
                    let response = response?;
                    if response.id != 1 || response.revision != revision {
                        return Err("Condition response does not match this request.".into());
                    }
                    let AnalysisResult::RestrictionConditions(result) = response.result else {
                        return Err("Unexpected reaction-condition response.".into());
                    };
                    result
                        .validate_binding(&revision)
                        .map_err(|e| e.to_string())?;
                    if result.selection != capture.selection || result.options != capture.options {
                        return Err("Condition response choices differ.".into());
                    }
                    Ok(result)
                })();
                match result {
                    Ok(value) => {
                        status.set("Enzyme properties updated.".into());
                        report.set(Some(Arc::new(value)));
                    }
                    Err(e) => status.set(e),
                }
            });
        }
    };
    let choose = Callback::new(move |value: CommonCondition| {
        let result = update_draft(draft, on_change, |d| {
            d.buffer = value.buffer;
            d.temperature = celsius(value.temperature_milli_c);
            d.activity_context = value.activity_context;
            d.temperature_context = value.temperature_context;
        });
        status.set(result.err().unwrap_or_default());
    });
    let setup_value = Signal::derive(move || draft.get().setup);
    let setup_change =
        Callback::new(move |setup| update_draft(draft, on_change, |draft| draft.setup = setup));
    view! {
        <details class="digest-reaction-conditions">
            <summary>
                "Reaction conditions"
            </summary>
            <label class="checkbox-label">
                <input
                    type="checkbox"
                    prop:checked=move ||draft.get().enabled
                    on:change=move |e|input_draft(&e, draft.get_untracked().enabled, draft, on_change, status, |d|d.enabled=event_target_checked(&e))/>
                <span>
                    "Set reaction conditions"
                </span>
            </label>
            <Show when=move ||draft.get().enabled>
                <p class="helper">
                    "Choose the enzyme product used."
                </p>
                {
                    move || selection.get().ok().map(|selection|selection.enzymes.into_iter().map(|enzyme| {
                        let enzyme_id = enzyme.id.clone();
                        let change = enzyme.id.clone();
                        let forms = catalog.with_value(|c|
                            c.as_ref()
                                .ok()
                                .map(|c|
                                    c.edition().formulations
                                        .iter()
                                        .filter(|f| f.enzyme == enzyme.id)
                                        .cloned()
                                        .collect::<Vec<_>>()
                                )
                                .unwrap_or_default()
                        );
                        view! {
                            <label>
                                {format!("{} product", enzyme.enzyme.name)}
                                <select
                                    prop:value=move ||draft.with(|d|d.formulations.get(&enzyme_id).cloned().flatten().unwrap_or_default())
                                    on:change=move|e| {
                                        let value = event_target_value(&e);
                                        let accepted = draft.with_untracked(|d| d.formulations.get(&change).cloned().flatten().unwrap_or_default());
                                        input_draft(&e, accepted, draft, on_change, status, |d| {
                                            d.formulations.insert(change.clone(), if value.is_empty() {None}
                                            else {Some(value)});
                                        });
                                    }
                                    >
                                    <option value="">
                                        "Not selected · unknown"
                                    </option>
                                    {
                                        forms.into_iter().map(|f|view! {
                                            <option value=f.id>
                                                {format!("{} · {} {}", f.name, f.vendor, f.product_code)}
                                            </option>
                                        }).collect_view()
                                    }
                                </select>
                            </label>
                        }
                    }).collect_view())
                }
                <label>
                    "Buffer"
                    <input
                        maxlength="128"
                        list=buffer_list_id.get_value()
                        prop:value=move ||draft.get().buffer
                        on:input=move |e|input_draft(&e, draft.get_untracked().buffer, draft, on_change, status, |d|d.buffer=event_target_value(&e))
                        placeholder="Choose a recorded buffer or enter its name"/>
                </label>
                <datalist id=buffer_list_id.get_value()>
                    {
                        move || catalog.with_value(|c|c.as_ref().ok().and_then(|c|selection.get().ok()
                        .map(|s|draft.get().buffers(c, &s))).unwrap_or_default().into_iter().map(|value|view! {
                            <option value=value/>
                        }).collect_view())
                    }
                </datalist>
                <label>
                    "Temperature (°C)"
                    <input
                        type="number"
                        min="0"
                        max="100"
                        step="0.001"
                        prop:value=move ||draft.get().temperature
                        on:input=move |e|input_draft(&e, draft.get_untracked().temperature, draft, on_change, status, |d|d.temperature=event_target_value(&e))/>
                </label>
                <label>
                    "Incubation (minutes)"
                    <input
                        type="number"
                        min="1"
                        max="100800"
                        step="1"
                        prop:value=move ||draft.get().minutes
                        on:input=move |e|input_draft(&e, draft.get_untracked().minutes, draft, on_change, status, |d|d.minutes=event_target_value(&e))/>
                </label>
                <label>
                    "Minimum recorded activity (%)"
                    <input
                        type="number"
                        min="1"
                        max="100"
                        step="1"
                        prop:value=move ||draft.get().minimum
                        on:input=move |e|input_draft(&e, draft.get_untracked().minimum, draft, on_change, status, |d|d.minimum=event_target_value(&e))/>
                </label>
                <details>
                    <summary>
                        "Advanced assay contexts"
                    </summary>
                    <p class="helper">
                        "Choose a context when several assays are available."
                    </p>
                    <label>
                        "Buffer-activity context"
                        <select
                            prop:value=move ||draft.get().activity_context
                            on:change=move |e|input_draft(&e, draft.get_untracked().activity_context, draft, on_change, status, |d|d.activity_context=event_target_value(&e))>
                            <option value="">
                                "Unspecified"
                            </option>
                            {move || context_options(catalog, selection, draft, false)}
                        </select>
                    </label>
                    <label>
                        "Incubation-temperature context"
                        <select
                            prop:value=move ||draft.get().temperature_context
                            on:change=move |e|input_draft(&e, draft.get_untracked().temperature_context, draft, on_change, status, |d|d.temperature_context=event_target_value(&e))>
                            <option value="">
                                "Unspecified"
                            </option>
                            {move || context_options(catalog, selection, draft, true)}
                        </select>
                    </label>
                </details>
                <p class="digest-warning">
                    {move || error.get().unwrap_or_default()}
                </p>
                <super::reaction_setup::view::SetupEditor
                    value=setup_value change=setup_change conditions=draft selection catalog/>
                <div class="digest-actions">
                    <button
                        class="button secondary"
                        disabled=move ||busy.get()||!matches!(options.get(),Ok(Some(_)))
                        on:click=run.clone()>
                        "Update enzyme properties"
                    </button>
                    <button
                        class="text-tool"
                        disabled=move ||!busy.get()
                        on:click=move|_| {
                            stop.run(());
                            status.set("Update cancelled.".into());
                        }
                        >
                        "Cancel update"
                    </button>
                </div>
                <p class="helper" role="status">
                    {move || status.get()}
                </p>
                {
                    move || report.get().map(|report|view! {
                        <ConditionsEvidence report on_choose=Some(choose)/>
                    })
                }
            </Show>
        </details>
    }
}
fn context_options(
    c: StoredValue<Result<Arc<catalog::browsing::BrowsingCatalog>, String>>,
    s: Memo<Result<CatalogSelection, String>>,
    d: Signal<Draft>,
    temperature: bool,
) -> impl IntoView {
    c.with_value(|c| {
        let draft = d.get();
        let current = if temperature {
            draft.temperature_context.clone()
        } else {
            draft.activity_context.clone()
        };
        let mut values = c
            .as_ref()
            .ok()
            .and_then(|c| s.get().ok().map(|s| draft.contexts(c, &s, temperature)))
            .unwrap_or_default();
        let unavailable = !current.is_empty() && !values.contains(&current);
        if unavailable {
            values.push(current.clone());
        }
        values
            .into_iter()
            .map(|value| {
                let label = if unavailable && value == current {
                    format!("{value} · not recorded for these choices")
                } else {
                    value.clone()
                };
                view! {
                    <option value=value>
                        {label}
                    </option>
                }
            })
            .collect_view()
    })
}
#[component]
pub(super) fn ConditionsEvidence(
    report: Arc<ConditionsReport>,
    on_choose: Option<Callback<CommonCondition>>,
) -> impl IntoView {
    let option_page = RwSignal::new(0usize);
    view! {
        <section class="digest-condition-results">
            <h4>"Enzyme properties"</h4>
            <p>{format!("{} · {} °C · {} min", report.options.buffer,
                celsius(report.options.temperature_milli_c), report.options.incubation_minutes)}</p>
            <div class="digest-properties-table" style="overflow-x:auto">
                <table>
                    <thead><tr>
                        <th>"Enzyme / product"</th><th>"Buffer activity"</th><th>"Temperature"</th>
                        <th>"Methylation sensitivity"</th><th>"Heat inactivation"</th><th>"Notes"</th>
                    </tr></thead>
                    <tbody>{report.formulations.iter().map(|row| {
                        let product = product_label(&report, &row.enzyme_id,
                            row.formulation.as_ref().map(|form| form.id.as_str()));
                        let supplier = row.formulation.as_ref().and_then(|form| {
                            form.citations.iter().find_map(|citation| report.sources.iter()
                                .find(|source| source.id == citation.source && source.url.starts_with("https://"))
                                .map(|source| source.url.clone()))
                        });
                        let notes = property_notes(row);
                        view! {
                            <tr>
                                <td><strong>{product}</strong>
                                    {supplier.map(|url| view! {<a href=url target="_blank" rel="noopener noreferrer">"Supplier"</a>})}
                                </td>
                                <td>{assessed_property(row, &row.activity)}</td>
                                <td>{assessed_property(row, &row.temperature)}</td>
                                <td>{methylation_property(row)}</td>
                                <td>{heat_property(row)}</td>
                                <td>{(!notes.is_empty()).then(|| view! {
                                    <details><summary>"Notes"</summary>
                                        {notes.into_iter().map(|note| view! {<p>{note}</p>}).collect_view()}
                                    </details>
                                })}</td>
                            </tr>
                        }
                    }).collect_view()}</tbody>
                </table>
            </div>
            <super::reaction_setup::results::SetupEvidence report=report.clone()/>
            <details>
                <summary>"Multi-enzyme reaction options"</summary>
                <p class="helper">{format!("{} common activity options · {} sequential alternatives. Search {}.", report.recommendations.simultaneous_count(), report.recommendations.sequential.len(), if report.recommendations.candidate_enumeration_complete { "complete" } else { "limited" })}</p>
                {let saved = report.clone(); move || saved.recommendations.options.iter().skip(option_page.get() * 10).take(10).map(|stage| {
                    let choice = stage.choice.clone();
                    view! {
                        <details>
                            <summary>{format!("{} · {} °C · {}", stage.buffer, celsius(stage.temperature_milli_c), stage.activity_status.label())}</summary>
                            {stage.products.iter().map(|product| view! {
                                <p>{format!("{} · {} · {}", product_label(&saved, &product.enzyme_id, product.formulation_id.as_deref()), product.activity.status.label(), product.activity_values())}</p>
                            }).collect_view()}
                            {choice.and_then(|choice| on_choose.map(|choose| view! {
                                <button class="text-tool" on:click=move |_| choose.run(choice.clone())>"Use this buffer and temperature"</button>
                            }))}
                        </details>
                    }
                }).collect_view()}
                <div class="digest-actions">
                    <button class="text-tool" disabled=move || option_page.get() == 0 on:click=move |_| option_page.update(|page| *page = page.saturating_sub(1))>"Previous conditions"</button>
                    <button class="text-tool" disabled={let count=report.recommendations.options.len();move || (option_page.get() + 1) * 10 >= count} on:click=move |_| option_page.update(|page| *page += 1)>"Next conditions"</button>
                </div>
                {report.recommendations.sequential.iter().enumerate().map(|(index, sequence)| view! {
                    <details>
                        <summary>{format!("Sequential alternative {} · {} stages", index + 1, sequence.stages.len())}</summary>
                        <ol>{sequence.stages.iter().map(|stage| {
                            let condition = &report.recommendations.options[stage.option_index];
                            view! { <li>{format!("{} at {} °C: {}", condition.buffer, celsius(condition.temperature_milli_c), stage.enzyme_indices.iter().filter_map(|index| report.formulations.get(*index)).filter_map(|form| form.formulation.as_ref()).map(|form| form.name.as_str()).collect::<Vec<_>>().join(", "))}</li> }
                        }).collect_view()}</ol>
                        {sequence.transitions.iter().map(|transition| view! {
                            <section>
                                <h5>{format!("After stage {} · {}", transition.after_stage + 1, match transition.status {conditions::recommendation::TransitionStatus::DocumentedActions => "available actions", conditions::recommendation::TransitionStatus::MissingEvidence => "transition information missing"})}</h5>
                                {transition.actions.iter().map(|action| view! {<p>{match action {
                                    conditions::recommendation::Action::HeatInactivate { enzyme_index, temperature_milli_c, minutes, .. } => format!("Heat {}: {} °C for {} min.", report.formulations.get(*enzyme_index).and_then(|form|form.formulation.as_ref()).map(|form|form.name.as_str()).unwrap_or("selected product"), celsius(*temperature_milli_c), minutes),
                                    conditions::recommendation::Action::CleanupAndRebuffer { buffer, .. } => format!("Cleanup and rebuffer into {buffer}."),
                                    conditions::recommendation::Action::SetTemperature { temperature_milli_c } => format!("Set the next stage to {} °C.", celsius(*temperature_milli_c)),
                                }}</p>}).collect_view()}
                                {transition.unresolved.iter().map(|message|view!{<p class="helper">{message.clone()}</p>}).collect_view()}
                            </section>
                        }).collect_view()}
                        <p class="helper">"To apply these stages, add a simultaneous / sequential digest in the plan editor."</p>
                    </details>
                }).collect_view()}
                {report.recommendations.limitations.iter().map(|message| view!{<p class="helper">{message.clone()}</p>}).collect_view()}
            </details>
        </section>
    }
}
fn product_label(
    report: &ConditionsReport,
    enzyme_id: &str,
    formulation_id: Option<&str>,
) -> String {
    if let Some(form) = report
        .formulations
        .iter()
        .find(|row| row.enzyme_id == enzyme_id)
        .and_then(|row| row.formulation.as_ref())
        .filter(|form| Some(form.id.as_str()) == formulation_id)
    {
        return format!("{} ({})", form.name, form.product_code);
    }
    report
        .selection
        .enzymes
        .iter()
        .find(|enzyme| enzyme.id == enzyme_id)
        .map(|enzyme| format!("{} · product unspecified", enzyme.enzyme.name))
        .unwrap_or_else(|| "Unknown enzyme product".into())
}

fn assessed_property(
    row: &conditions::FormulationAssessment,
    assessment: &conditions::EvidenceAssessment,
) -> AnyView {
    let values = row
        .formulation
        .as_ref()
        .map(|form| {
            assessment
                .evidence_indices
                .iter()
                .filter_map(|index| form.evidence.get(*index))
                .map(|fact| {
                    let value = value_label(&fact.value);
                    if matches!(
                        assessment.status,
                        EvidenceStatus::ContextRequired | EvidenceStatus::Conflict
                    ) {
                        format!("{value} · {}", fact.context)
                    } else {
                        value
                    }
                })
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    let status = match assessment.status {
        EvidenceStatus::Known => None,
        EvidenceStatus::BelowThreshold => Some("Below requested minimum"),
        EvidenceStatus::Unknown => Some("Unknown"),
        EvidenceStatus::Untested => Some("Untested"),
        EvidenceStatus::Conflict => Some("Conflicting records"),
        EvidenceStatus::ContextRequired => Some("Choose an assay context"),
        EvidenceStatus::TemperatureMismatch => Some("Different from selected temperature"),
    };
    view! {
        {status.map(|status| view! {<strong>{status}</strong>})}
        {values.into_iter().map(|value| view! {<div>{value}</div>}).collect_view()}
    }
    .into_any()
}

fn methylation_property(row: &conditions::FormulationAssessment) -> AnyView {
    let mut cells = Vec::new();
    for system in [
        catalog::MethylationSystem::Dam,
        catalog::MethylationSystem::Dcm,
        catalog::MethylationSystem::CpG,
    ] {
        let label = match &system {
            catalog::MethylationSystem::Dam => "Dam",
            catalog::MethylationSystem::Dcm => "Dcm",
            catalog::MethylationSystem::CpG => "CpG",
        };
        let facts = row.formulation.as_ref().map(|form| form.evidence.iter()
            .filter(|fact| matches!(&fact.condition, catalog::Condition::Methylation {system: actual} if actual == &system))
            .collect::<Vec<_>>()).unwrap_or_default();
        let values = if facts.is_empty() {
            "Unknown".into()
        } else {
            facts
                .iter()
                .map(|fact| {
                    let value = value_label(&fact.value);
                    if facts.len() > 1 {
                        format!("{value} ({})", fact.context)
                    } else {
                        value
                    }
                })
                .collect::<Vec<_>>()
                .join("; ")
        };
        cells.push(view! {<div>{format!("{label}: {values}")}</div>});
    }
    cells.into_iter().collect_view().into_any()
}

fn heat_property(row: &conditions::FormulationAssessment) -> AnyView {
    let instructions = row
        .formulation
        .as_ref()
        .and_then(|form| form.setup.as_ref())
        .map(|setup| setup.heat_inactivation.as_slice())
        .unwrap_or_default();
    if instructions.is_empty() {
        return view! {<span>"Unknown"</span>}.into_any();
    }
    instructions.iter().map(|instruction| view! {
        <div>{format!("{} °C · {} min", celsius(instruction.temperature_milli_c), instruction.minutes)}</div>
    }).collect_view().into_any()
}

fn property_notes(row: &conditions::FormulationAssessment) -> Vec<String> {
    let mut notes = Vec::new();
    if let Some(form) = &row.formulation {
        for (_, fact) in form.evidence.iter().enumerate().filter(|(index, fact)| {
            row.activity.evidence_indices.contains(index)
                || row.temperature.evidence_indices.contains(index)
                || matches!(&fact.condition, catalog::Condition::Methylation { .. })
        }) {
            for qualifier in &fact.qualifiers {
                if !notes.contains(qualifier) {
                    notes.push(qualifier.clone());
                }
            }
        }
    }
    for warning in &row.incubation_duration.warnings {
        if !notes.contains(&warning.message) {
            notes.push(warning.message.clone());
        }
    }
    notes
}

fn value_label(value: &catalog::FactValue) -> String {
    match value {
        catalog::FactValue::TemperatureMilliC(value) => format!("{} °C", celsius(*value)),
        catalog::FactValue::Percent(value) => format!("{value}%"),
        catalog::FactValue::LessThanPercent(value) => format!("<{value}%"),
        catalog::FactValue::Untested => "Untested".into(),
        catalog::FactValue::Unknown(reason) => format!("Unknown: {reason}"),
        catalog::FactValue::Methylation(value) => match value {
            catalog::Sensitivity::NotSensitive => "Not sensitive",
            catalog::Sensitivity::Blocked => "Blocked",
            catalog::Sensitivity::Impaired => "Impaired",
            catalog::Sensitivity::BlockedOverlapping => "Blocked by overlapping methylation",
            catalog::Sensitivity::ImpairedOverlapping => "Impaired by overlapping methylation",
            catalog::Sensitivity::BlockedSomeOverlappingCombinations => {
                "Blocked by some overlapping combinations"
            }
            catalog::Sensitivity::ImpairedSomeOverlappingCombinations => {
                "Impaired by some overlapping combinations"
            }
        }
        .into(),
    }
}

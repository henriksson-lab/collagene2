//! Explicit comparison requests, kept inside the existing cloning-plan editor.
use super::model::{Capture, Roster, Scope};
use crate::{platform::analysis::NativeAnalysisSession, protocol::plan_editing_view::parse_source};
use collagene_core::{
    documents::transfer::Candidate,
    planning::{
        controls as native,
        plan::{DesignPlan, Source},
    },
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

struct Evidence {
    capture: Capture,
    report: native::Report,
}

fn source_label(source: &Source, choices: &[(String, String)]) -> String {
    choices
        .iter()
        .find(|(key, _)| parse_source(key).ok().as_ref() == Some(source))
        .map(|(_, label)| label.clone())
        .unwrap_or_else(|| match source {
            Source::Input(_) => "Saved input reference".into(),
            Source::Step(index) => format!("Product from step {}", index + 1),
        })
}
fn purpose_label(purpose: &native::Purpose, choices: &[(String, String)]) -> String {
    match purpose {
        native::Purpose::UnmodifiedPcrTemplate { step_index } => {
            format!("Unmodified template of PCR step {}", step_index + 1)
        }
        native::Purpose::AssemblyInputBackground { input_id } => {
            format!(
                "Background input: {}",
                source_label(&Source::Input(input_id.clone()), choices)
            )
        }
        native::Purpose::DeclaredReference { source, rationale } => {
            format!("{} · {rationale}", source_label(source, choices))
        }
    }
}
fn outcome_label(outcome: &native::Outcome) -> String {
    match outcome {
        native::Outcome::Proposed { .. } => "Control reference proposed".into(),
        native::Outcome::EquivalentReference { .. } => {
            "Equivalent reference sequence/topology; no distinct control proposed.".into()
        }
        native::Outcome::Unavailable { reason } => reason.clone(),
    }
}
fn control_label(control: &native::Control, choices: &[(String, String)]) -> String {
    format!(
        "{} · {}",
        control.molecule.name,
        source_label(&control.source, choices)
    )
}
fn export_selection(format: &str, control_id: &str) -> Result<native::export::Selection, String> {
    use native::export::{ReviewFormat, Selection, SequenceFormat};
    Ok(match format {
        "tsv" => Selection::Review {
            format: ReviewFormat::Tsv,
        },
        "html" => Selection::Review {
            format: ReviewFormat::Html,
        },
        "pdf" => Selection::Review {
            format: ReviewFormat::Pdf,
        },
        "fasta" => Selection::ControlSequence {
            control_id: control_id.into(),
            format: SequenceFormat::Fasta,
        },
        "genbank" => Selection::ControlSequence {
            control_id: control_id.into(),
            format: SequenceFormat::Genbank,
        },
        _ => return Err("Choose an export format.".into()),
    })
}

#[component]
pub(crate) fn ControlProposals(
    current_plan: Callback<(), Result<DesignPlan, String>>,
    capture: Callback<DesignPlan, Result<(Candidate, Molecule), String>>,
    choices: Memo<Vec<(String, String)>>,
    pcr_steps: Memo<Vec<(usize, String)>>,
    epoch: RwSignal<u64>,
    invalidation: RwSignal<u64>,
    source_generation: RwSignal<u64>,
    stale: Memo<bool>,
    editing: Memo<bool>,
    validate_scope: Callback<(), Result<(), String>>,
) -> impl IntoView {
    let current_scope = Callback::new(move |()| Scope {
        epoch: epoch.get_untracked(),
        edit_generation: invalidation.get_untracked(),
        source_generation: source_generation.get_untracked(),
    });
    let roster = RwSignal::new(Roster::new(current_scope.run(())));
    let comparisons = Memo::new(move |_| roster.with(|roster| roster.rows.clone()));
    let purpose = RwSignal::new("pcr".to_string());
    let pcr_step = RwSignal::new(String::new());
    let source = RwSignal::new(String::new());
    let rationale = RwSignal::new(String::new());
    let name = RwSignal::new(String::new());
    let serial = RwSignal::new(1u64);
    let pending = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let reset_notice = RwSignal::new(String::new());
    let evidence = RwSignal::new(None::<Arc<Evidence>>);
    let format = RwSignal::new("html".to_string());
    let selected_control = RwSignal::new(String::new());
    let generation = RwSignal::new(0u32);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    Effect::new(move |_| {
        let scope = Scope {
            epoch: epoch.get(),
            edit_generation: invalidation.get(),
            source_generation: source_generation.get(),
        };
        if roster.with_untracked(|roster| roster.scope != scope) {
            let had_choices = comparisons.with_untracked(|rows| !rows.is_empty())
                || !source.get_untracked().is_empty()
                || !pcr_step.get_untracked().is_empty();
            roster.update(|roster| {
                roster.reset(scope);
            });
            source.set(String::new());
            pcr_step.set(String::new());
            if had_choices {
                reset_notice.set(
                    "Plan or source versions changed. Choose the requested comparisons again."
                        .into(),
                );
            }
        }
    });
    {
        let alive = alive.clone();
        on_cleanup(move || {
            alive.store(false, Ordering::Relaxed);
            if let Some(worker) = worker.get_value() {
                worker.close();
            }
        });
    }
    Effect::new(move |_| {
        let _ = (
            comparisons.get(),
            epoch.get(),
            invalidation.get(),
            source_generation.get(),
            editing.get(),
        );
        generation.update(|n| *n = n.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        evidence.set(None);
        selected_control.set(String::new());
        pending.set(false);
        status.set(String::new());
    });
    let add = move |_| {
        let result = (|| {
            let purpose = match purpose.get_untracked().as_str() {
                "pcr" => native::Purpose::UnmodifiedPcrTemplate {
                    step_index: pcr_step
                        .get_untracked()
                        .parse::<usize>()
                        .map_err(|_| "Choose an actual PCR step.")?,
                },
                "background" => match parse_source(&source.get_untracked())? {
                    Source::Input(input_id) => {
                        native::Purpose::AssemblyInputBackground { input_id }
                    }
                    Source::Step(_) => {
                        return Err(
                            "Choose an original input as the declared background.".to_string()
                        );
                    }
                },
                "reference" => native::Purpose::DeclaredReference {
                    source: parse_source(&source.get_untracked())?,
                    rationale: rationale.get_untracked(),
                },
                _ => return Err("Choose a comparison purpose.".into()),
            };
            let id = if name.get_untracked().trim().is_empty() {
                format!("comparison-{}", serial.get_untracked())
            } else {
                name.get_untracked()
            };
            let row = native::Comparison { id, purpose };
            let mut result = Ok(());
            roster.update(|roster| result = roster.add(current_scope.run(()), row));
            result?;
            reset_notice.set(String::new());
            serial.update(|n| *n = n.saturating_add(1));
            name.set(String::new());
            Ok::<(), String>(())
        })();
        if let Err(error) = result {
            status.set(error);
        }
    };
    let prepare = Callback::new(
        move |()| -> Result<(Candidate, Molecule, Capture), String> {
            validate_scope.run(())?;
            if editing.get_untracked() {
                return Err("Apply or cancel the open step edit first.".into());
            }
            if stale.get_untracked() {
                return Err("The plan editor changed; reopen it.".into());
            }
            let requested = roster.with_untracked(|roster| {
                roster
                    .current(current_scope.run(()))
                    .map(|rows| rows.to_vec())
            })?;
            let (candidate, target) = capture.run(current_plan.run(())?)?;
            let request = native::Request {
                expected_plan_revision: candidate.plan_revision.clone(),
                comparisons: requested,
            };
            let request_revision = request
                .revision(&candidate, &target)
                .map_err(|error| error.to_string())?;
            let capture = Capture {
                scope: current_scope.run(()),
                plan_revision: candidate.plan_revision.clone(),
                request_revision,
                request,
            };
            Ok((candidate, target, capture))
        },
    );
    let check = Callback::new(move |capture: Capture| -> Result<(), String> {
        // Re-resolve exact retained input events at publication/export time too.
        // Equal molecule content cannot replace a removed or changed source event.
        let (_, _, current) = prepare.run(())?;
        capture.guard(
            current.scope,
            &current.plan_revision,
            &current.request.comparisons,
        )?;
        if capture.request_revision != current.request_revision {
            return Err("Control request context changed; propose it again.".into());
        }
        Ok(())
    });
    let inspect = {
        let alive = alive.clone();
        move |_| {
            if pending.get_untracked() {
                return;
            }
            let (candidate, target, capture) = match prepare.run(()) {
                Ok(value) => value,
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            let current = match NativeAnalysisSession::new() {
                Ok(value) => Rc::new(value),
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            worker.set_value(Some(current.clone()));
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            evidence.set(None);
            pending.set(true);
            status.set("Reconstructing requested control sources…".into());
            let alive = alive.clone();
            wasm_bindgen_futures::spawn_local(async move {
                let result = current
                    .ask(Request {
                        id: token,
                        revision: capture.request_revision.clone(),
                        job: AnalysisJob::ProposeControlConstructs {
                            candidate,
                            target,
                            request: capture.request.clone(),
                        },
                    })
                    .await;
                current.close();
                if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                    return;
                }
                pending.set(false);
                worker.set_value(None);
                let result = (|| {
                    check.run(capture.clone())?;
                    match result?.result {
                        AnalysisResult::ControlConstructs(report) => {
                            capture.report(&report)?;
                            Ok(report)
                        }
                        AnalysisResult::Error(error) => Err(error),
                        _ => Err("Unexpected control proposal reply.".into()),
                    }
                })();
                match result {
                    Ok(report) => {
                        status.set(format!(
                            "{} requested comparisons · {} distinct source references.",
                            report.outcomes.len(),
                            report.controls.len()
                        ));
                        evidence.set(Some(Arc::new(Evidence { capture, report })));
                    }
                    Err(error) => status.set(error),
                }
            });
        }
    };
    let download = {
        let alive = alive.clone();
        move |_| {
            if pending.get_untracked() {
                return;
            }
            let prepared = (|| {
                let ready = evidence
                    .get_untracked()
                    .ok_or("Propose the requested controls first.")?;
                check.run(ready.capture.clone())?;
                let selection =
                    export_selection(&format.get_untracked(), &selected_control.get_untracked())?;
                let (candidate, target, capture) = prepare.run(())?;
                let request = native::export::Request {
                    expected_report_revision: ready.report.report_revision.clone(),
                    selection,
                };
                let revision = request
                    .revision(&candidate, &target, &capture.request)
                    .map_err(|e| e.to_string())?;
                Ok::<_, String>((candidate, target, capture, request, revision))
            })();
            let (candidate, target, capture, request, revision) = match prepared {
                Ok(value) => value,
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            let current = match NativeAnalysisSession::new() {
                Ok(value) => Rc::new(value),
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            worker.set_value(Some(current.clone()));
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            pending.set(true);
            status.set("Preparing the bound control export…".into());
            let alive = alive.clone();
            wasm_bindgen_futures::spawn_local(async move {
                let expected_selection = request.selection.clone();
                let expected_report = request.expected_report_revision.clone();
                let result = current
                    .ask(Request {
                        id: token,
                        revision: revision.clone(),
                        job: AnalysisJob::ExportControlConstructs {
                            candidate,
                            target,
                            proposal: capture.request.clone(),
                            request,
                        },
                    })
                    .await;
                current.close();
                if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                    return;
                }
                pending.set(false);
                worker.set_value(None);
                let result = (|| {
                    check.run(capture.clone())?;
                    if export_selection(&format.get_untracked(), &selected_control.get_untracked())?
                        != expected_selection
                    {
                        return Err("Control export selection changed; request it again.".into());
                    }
                    match result?.result {
                        AnalysisResult::ControlConstructsExport(output) => {
                            output
                                .validate_binding(&revision)
                                .map_err(|e| e.to_string())?;
                            if output.selection != expected_selection
                                || output.report_revision != expected_report
                            {
                                return Err("Control export reply names another selection.".into());
                            }
                            Ok(output)
                        }
                        AnalysisResult::Error(error) => Err(error),
                        _ => Err("Unexpected control export reply.".into()),
                    }
                })();
                match result {
                    Ok(output) => crate::io::download::download_with_completion_guarded(
                        &output.filename,
                        &output.mime,
                        &output.bytes,
                        move || {
                            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token
                            {
                                return Err("Control context changed; export cancelled.".into());
                            }
                            check.run(capture.clone())?;
                            if export_selection(
                                &format.get_untracked(),
                                &selected_control.get_untracked(),
                            )? != expected_selection
                            {
                                return Err(
                                    "Control export selection changed; export cancelled.".into()
                                );
                            }
                            Ok(())
                        },
                        move |result| {
                            if status.try_get_untracked().is_some() {
                                match result {
                                    Ok(()) => {
                                        status.set("Control reference export prepared.".into())
                                    }
                                    Err(error) => status.set(error),
                                }
                            }
                        },
                    ),
                    Err(error) => status.set(error),
                }
            });
        }
    };
    let cancel = move |_| {
        generation.update(|n| *n = n.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        pending.set(false);
        status.set("Control analysis cancelled.".into());
    };
    view! {
        <details class="control-proposals">
            <summary>"Control reference proposals"</summary>
            <p class="helper">
                "Request comparisons for this plan. Original inputs and reconstructed intermediate templates remain separate; no extra control combinations are created."
            </p>
            <p class="helper" role="status">{move || reset_notice.get()}</p>
            <Show when=move || editing.get()>
                <p class="helper">"Apply or cancel the open step edit before proposing controls."</p>
            </Show>
            <fieldset disabled=move || pending.get() || editing.get() || stale.get()>
                <label>"Comparison name"
                    <input maxlength="128" prop:value=move || name.get()
                        on:input=move |event| name.set(event_target_value(&event))/>
                </label>
                <label>"Purpose"
                    <select prop:value=move || purpose.get()
                        on:change=move |event| purpose.set(event_target_value(&event))>
                        <option value="pcr">"Unmodified PCR template"</option>
                        <option value="background">"Declared assembly background"</option>
                        <option value="reference">"User-stated reference comparison"</option>
                    </select>
                </label>
                <Show when=move || purpose.get() == "pcr">
                    <label>"PCR operation"
                        <select prop:value=move || pcr_step.get()
                            on:change=move |event| pcr_step.set(event_target_value(&event))>
                            <option value="">"Choose a PCR step…"</option>
                            {move || pcr_steps.get().into_iter().map(|(index, label)| view! {
                                <option value=index.to_string()>{label}</option>
                            }).collect_view()}
                        </select>
                    </label>
                </Show>
                <Show when=move || purpose.get() != "pcr">
                    <label>"Reference source"
                        <select prop:value=move || source.get()
                            on:change=move |event| source.set(event_target_value(&event))>
                            <option value="">"Choose a source…"</option>
                            {move || choices.get().into_iter()
                                .filter(|(key, _)| purpose.get() != "background" || key.starts_with("input:"))
                                .map(|(key, label)| view! {
                                    <option value=key>{label}</option>
                                }).collect_view()}
                        </select>
                    </label>
                </Show>
                <Show when=move || purpose.get() == "reference">
                    <label>"Why use this reference?"
                        <input maxlength="2048" prop:value=move || rationale.get()
                            on:input=move |event| rationale.set(event_target_value(&event))/>
                    </label>
                </Show>
                <button class="text-tool" on:click=add>"Add requested comparison"</button>
                <For each=move || comparisons.get() key=|row| row.id.clone() children=move |row| {
                    let id = row.id.clone();
                    view! {
                        <p>{format!("{} · {}", row.id, purpose_label(&row.purpose,&choices.get()))}
                            <button class="text-tool"
                                on:click=move |_| roster.update(|roster| roster.remove(&id))>
                                "Remove"
                            </button>
                        </p>
                    }
                }/>
                <button class="button secondary"
                    disabled=move || comparisons.with(Vec::is_empty) || stale.get()
                    on:click=inspect>
                    "Propose requested controls"
                </button>
            </fieldset>
            <Show when=move || pending.get()>
                <button class="text-tool" on:click=cancel>"Cancel"</button>
            </Show>
            <p class="helper" role="status">{move || status.get()}</p>
            {move || evidence.get().map(|ready| view! {
                <p class="helper">{format!(
                    "Intended route: {} · {} failed / {} blocked checks.",
                    ready.report.intended_status.label(),
                    ready.report.intended_failed_checks,
                    ready.report.intended_blocked_checks,
                )}</p>
                {ready.report.outcomes.iter().map(|row| view! {
                    <p>{format!("{} · {}", row.id, outcome_label(&row.outcome))}</p>
                }).collect_view()}
                <p class="helper">{native::STATEMENT}</p>
                {ready.report.controls.iter().map(|control| view! {
                    <details>
                        <summary>{format!(
                            "{} · {} bases · {:?}", control_label(control,&choices.get()),
                            control.molecule.sequence.len(), control.molecule.topology,
                        )}</summary>
                        <p>{source_label(&control.source,&choices.get())}</p>
                        <pre>{control.molecule.sequence.as_str().chars().take(180).collect::<String>()}</pre>
                        <p class="helper">"First 180 bases; use a sequence export for the complete reference."</p>
                    </details>
                }).collect_view()}
            })}
            <Show when=move || evidence.with(|e| e.is_some())>
                <details>
                    <summary>"Export control references"</summary>
                    <label>"Format"
                        <select disabled=move || pending.get() prop:value=move || format.get()
                            on:change=move |event| format.set(event_target_value(&event))>
                            <option value="html">"Review (HTML)"</option>
                            <option value="pdf">"Review (PDF)"</option>
                            <option value="tsv">"Comparisons (TSV)"</option>
                            <option value="genbank">"Selected DNA reference (GenBank)"</option>
                            <option value="fasta">"Selected DNA reference (FASTA)"</option>
                        </select>
                    </label>
                    <Show when=move || matches!(format.get().as_str(), "fasta" | "genbank")>
                        <label>"Control source"
                            <select disabled=move || pending.get() prop:value=move || selected_control.get()
                                on:change=move |event| selected_control.set(event_target_value(&event))>
                                <option value="">"Choose a control reference…"</option>
                                {move || evidence.get().map(|ready| {
                                    ready.report.controls.iter().map(|control| view! {
                                        <option value=control.id.clone()>{control_label(control,&choices.get())}</option>
                                    }).collect_view()
                                })}
                            </select>
                        </label>
                    </Show>
                    <button class="button secondary"
                        disabled=move || pending.get() || stale.get() || editing.get()
                        on:click=download.clone()>
                        "Download control reference or review"
                    </button>
                </details>
            </Show>
        </details>
    }
}

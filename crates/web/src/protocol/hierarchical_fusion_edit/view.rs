use super::model::{Form, Settings, Stamp, validate_staged};
use crate::platform::worker::CachedWorker;
use collagene_core::{
    cloning::{golden_gate::hierarchical_fusion as native, ligation::profiles},
    documents::workspace::Workspace,
    planning::plan::DesignPlan,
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
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;

struct Evidence {
    stamp: Stamp,
    report: native::Report,
}

#[component]
pub(crate) fn JointFusionEditor(
    current_plan: Callback<(), Result<DesignPlan, String>>,
    bind: Callback<(DesignPlan, Settings), Result<(Workspace, native::Request), String>>,
    stage: Callback<DesignPlan, Result<(), String>>,
    epoch: RwSignal<u64>,
    invalidation: RwSignal<u64>,
    source_generation: RwSignal<u64>,
    stale: Memo<bool>,
    validate_scope: Callback<(), Result<(), String>>,
    on_close: Callback<()>,
) -> impl IntoView {
    let initial = current_plan.run(());
    let initial_error = initial.as_ref().err().cloned().unwrap_or_default();
    let Some(initial) = initial.ok() else {
        return view! {<p role="alert">{initial_error}</p>}.into_any();
    };
    let initial_form = Form::new(&initial);
    let reaction_roster = StoredValue::new(
        initial_form
            .reactions
            .iter()
            .enumerate()
            .map(|(index, row)| (index, row.step))
            .collect::<Vec<_>>(),
    );
    let mutable_roster = StoredValue::new(
        initial_form
            .mutable
            .iter()
            .enumerate()
            .map(|(index, (step, _))| (index, *step))
            .collect::<Vec<_>>(),
    );
    let reaction_page = RwSignal::new(0usize);
    let mutable_page = RwSignal::new(0usize);
    let form = RwSignal::new(initial_form);
    let catalogue = profiles::list();
    let status = RwSignal::new(
        catalogue
            .as_ref()
            .err()
            .map(ToString::to_string)
            .unwrap_or_default(),
    );
    let catalogue = StoredValue::new(Arc::new(catalogue.unwrap_or_default()));
    let evidence = RwSignal::new(None::<Arc<Evidence>>);
    let selected = RwSignal::new(None::<usize>);
    let acknowledged = RwSignal::new(false);
    let page = RwSignal::new(0usize);
    let pending = RwSignal::new(false);
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<CachedWorker>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup_alive = alive.clone();
    on_cleanup(move || {
        cleanup_alive.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    Effect::new(move |_| {
        form.with(|_| ());
        epoch.get();
        invalidation.get();
        source_generation.get();
        generation.update(|value| *value = value.wrapping_add(1));
        evidence.set(None);
        selected.set(None);
        acknowledged.set(false);
        page.set(0);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        pending.set(false);
    });
    let stamp = Callback::new(move |()| -> Result<Stamp, String> {
        validate_scope.run(())?;
        if stale.get_untracked() {
            return Err("The editor source scope changed. Reopen it.".into());
        }
        Ok(Stamp {
            parent_revision: current_plan.run(())?.revision(),
            epoch: epoch.get_untracked(),
            source_generation: source_generation.get_untracked(),
            invalidation: invalidation.get_untracked(),
            form: form.get_untracked(),
        })
    });
    let guard = Callback::new(move |held: Arc<Evidence>| held.stamp.validate(&stamp.run(())?));
    let inspect_alive = alive.clone();
    let inspect = move |_| {
        if pending.get_untracked() {
            return;
        }
        let captured = (|| -> Result<_, String> {
            let held_stamp = stamp.run(())?;
            let settings = catalogue.with_value(|catalogue| held_stamp.form.settings(catalogue))?;
            let (workspace, request) = bind.run((current_plan.run(())?, settings))?;
            let revision =
                native::revision(&workspace, &request).map_err(|error| error.to_string())?;
            let worker = Rc::new(CachedWorker::new()?);
            Ok((held_stamp, workspace, request, revision, worker))
        })();
        let (held_stamp, workspace, request, revision, w) = match captured {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        worker.set_value(Some(w.clone()));
        pending.set(true);
        evidence.set(None);
        selected.set(None);
        acknowledged.set(false);
        let nonce = generation.get_untracked();
        let live = inspect_alive.clone();
        status.set("Checking intended paths and alternative junction placements…".into());
        spawn_local(async move {
            let response = w
                .ask(Request {
                    id: 1,
                    revision: revision.clone(),
                    job: AnalysisJob::InspectHierarchicalFusion { workspace, request },
                })
                .await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            pending.set(false);
            let result = (|| -> Result<Arc<Evidence>, String> {
                let report = match response?.result {
                    AnalysisResult::HierarchicalFusion(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected joint placement response.".into()),
                };
                report
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                let held = Arc::new(Evidence {
                    stamp: held_stamp,
                    report,
                });
                guard.run(held.clone())?;
                Ok(held)
            })();
            match result {
                Ok(held) => {
                    status.set(format!("{} retained alternatives. Choose an intended placement before staging changes.", held.report.candidates.len()));
                    evidence.set(Some(held));
                }
                Err(error) => status.set(error),
            }
        });
    };
    let apply_alive = alive.clone();
    let apply = move |_| {
        if pending.get_untracked() {
            return;
        }
        let captured = (|| -> Result<_, String> {
            let held = evidence
                .get_untracked()
                .ok_or("Inspect current settings first.")?;
            guard.run(held.clone())?;
            let candidate = selected
                .get_untracked()
                .and_then(|index| held.report.candidates.get(index))
                .ok_or("Choose an alternative.")?;
            let mut selection = candidate.selection.clone();
            selection.acknowledge_incomplete = acknowledged.get_untracked();
            let settings = catalogue.with_value(|catalogue| held.stamp.form.settings(catalogue))?;
            let (workspace, request) = bind.run((current_plan.run(())?, settings))?;
            let context =
                native::revision(&workspace, &request).map_err(|error| error.to_string())?;
            if context != held.report.context_revision {
                return Err("Workspace or source settings changed. Inspect again.".into());
            }
            let revision = native::selection_revision(&context, &selection)
                .map_err(|error| error.to_string())?;
            let w = Rc::new(CachedWorker::new()?);
            Ok((held, workspace, request, selection, revision, w))
        })();
        let (held, workspace, request, selection, revision, w) = match captured {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        worker.set_value(Some(w.clone()));
        pending.set(true);
        let nonce = generation.get_untracked();
        let live = apply_alive.clone();
        status.set("Reconstructing and verifying the selected placement…".into());
        spawn_local(async move {
            let response = w
                .ask(Request {
                    id: 2,
                    revision: revision.clone(),
                    job: AnalysisJob::MaterializeHierarchicalFusion {
                        workspace,
                        request,
                        selection,
                    },
                })
                .await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            pending.set(false);
            let result = (|| -> Result<(), String> {
                let result = match response?.result {
                    AnalysisResult::HierarchicalFusionMaterialized(result) => result,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected materialization response.".into()),
                };
                result
                    .validate_selection_binding(&revision)
                    .map_err(|error| error.to_string())?;
                guard.run(held.clone())?;
                validate_staged(&current_plan.run(())?, &result)?;
                stage.run(result.plan)?;
                Ok(())
            })();
            match result {
                Ok(()) => on_close.run(()),
                Err(error) => status.set(error),
            }
        });
    };
    let export = Callback::new(move |()| {
        let captured = (|| -> Result<_, String> {
            let held = evidence
                .get_untracked()
                .ok_or("Inspect current settings first.")?;
            guard.run(held.clone())?;
            collagene_core::encoding::bounded_json::preflight(
                &held.report,
                native::MAX_REPORT_BYTES,
            )
            .map_err(|error| error.to_string())?;
            let bytes = serde_json::to_vec(&held.report).map_err(|error| error.to_string())?;
            let artifact = crate::io::download::ExportArtifact::prepare(
                "joint-junction-placements.json",
                "application/json",
                &bytes,
            )?;
            Ok((held, artifact))
        })();
        match captured {
            Err(error) => status.set(error),
            Ok((held, artifact)) => {
                let check = move || {
                    if status.try_get_untracked().is_none() {
                        return Err("Junction review closed.".into());
                    }
                    guard.run(held.clone())
                };
                let complete = check.clone();
                artifact.complete_guarded(check, move |result| {
                    if complete().is_ok() {
                        status.set(match result {
                            Ok(()) => "Placement report saved.".into(),
                            Err(error) => error,
                        });
                    }
                });
            }
        }
    });
    view! {
        <section class="plan-edit-panel">
            <h3>"Review junction placements across stages"</h3>
            <p class="helper">"Choose reactions and PCR steps to edit. Intended paths and the independent target stay explicit. Empty windows inspect the current placement."</p>
            <fieldset
                disabled=move || pending.get() || stale.get()>
                {move || reaction_roster.with_value(|rows| rows.iter().copied().skip(reaction_page.get() * 8).take(8).map(|(index, step)| {
                    view! {
                        <details>
                            <summary>{format!("Golden Gate step {}", step + 1)}</summary>
                            <label><input type="checkbox"
                prop:checked=move || form.with(|form| form.reactions[index].enabled)
                on:change=move |event| form.update(|form| form.reactions[index].enabled = event_target_checked(&event))/>
                                "Include this reaction"</label>
                            <label>"Published pairing profile / formulation"
                                <select
                                    prop:value=move || form.with(|form| form.reactions[index].profile_id.clone())
                                    on:change=move |event| form.update(|form| form.reactions[index].profile_id = event_target_value(&event))>
                                    <option value="">"Choose explicitly…"</option>
                                    {catalogue.with_value(|catalogue| catalogue.iter().map(|profile| view! {
                                        <option value=profile.profile.profile_id.clone()>{format!("{} · {}", profile.name, profile.enzyme_formulation)}</option>
                                    }).collect_view())}
                                </select>
                            </label>
                            <label>"Junction windows (one per line: junction, minimum shift, maximum shift)"
                                <textarea maxlength="4096" rows="3"
                                    prop:value=move || form.with(|form| form.reactions[index].windows.clone())
                                    on:input=move |event| form.update(|form| form.reactions[index].windows = event_target_value(&event))/>
                            </label>
                            <p class="helper">"Junction numbers follow the native intended path shown after inspection; shifts are signed bases, −128…128."</p>
                            <details><summary>"Placement constraints and reaction weight"</summary>
                                <label>"Weight numerator"<input maxlength="20"
                                    prop:value=move || form.with(|form| form.reactions[index].weight_numerator.clone())
                                    on:input=move |event| form.update(|form| form.reactions[index].weight_numerator = event_target_value(&event))/></label>
                                <label>"Weight denominator"<input maxlength="20"
                                    prop:value=move || form.with(|form| form.reactions[index].weight_denominator.clone())
                                    on:input=move |event| form.update(|form| form.reactions[index].weight_denominator = event_target_value(&event))/></label>
                                <label><input type="checkbox"
                                    prop:checked=move || form.with(|form| form.reactions[index].reject_palindromes)
                                    on:change=move |event| form.update(|form| form.reactions[index].reject_palindromes = event_target_checked(&event))/>"Reject palindromes"</label>
                                <label><input type="checkbox"
                                    prop:checked=move || form.with(|form| form.reactions[index].distinct_reverse_complements)
                                    on:change=move |event| form.update(|form| form.reactions[index].distinct_reverse_complements = event_target_checked(&event))/>"Require distinct reverse-complement classes"</label>
                                <label>"Minimum Hamming distance"<input maxlength="20"
                                    prop:value=move || form.with(|form| form.reactions[index].minimum_hamming.clone())
                                    on:input=move |event| form.update(|form| form.reactions[index].minimum_hamming = event_target_value(&event))/></label>
                            </details>
                        </details>
                    }
                }).collect_view())}
                <div class="plan-edit-actions">
                    <button
                        disabled=move || reaction_page.get() == 0
                        on:click=move |_| reaction_page.update(|page| *page = page.saturating_sub(1))>"Previous reactions"</button>
                    <button
                        disabled=move || reaction_roster.with_value(|rows| (reaction_page.get() + 1) * 8 >= rows.len())
                        on:click=move |_| reaction_page.update(|page| *page += 1)>"Next reactions"</button>
                </div>
                <details><summary>"PCR steps allowed to change"</summary>
                    {move || mutable_roster.with_value(|rows| rows.iter().copied().skip(mutable_page.get() * 20).take(20).map(|(index, step)| {
                        let label = format!("PCR step {}", step + 1);
                        view! {<label><input type="checkbox"
                        prop:checked=move || form.with(|form| form.mutable[index].1)
                        on:change=move |event| form.update(|form| form.mutable[index].1 = event_target_checked(&event))/>{label}</label>}
                    }).collect_view())}
                </details>
                <div class="plan-edit-actions">
                    <button
                        disabled=move || mutable_page.get() == 0
                        on:click=move |_| mutable_page.update(|page| *page = page.saturating_sub(1))>"Previous PCR steps"</button>
                    <button
                        disabled=move || mutable_roster.with_value(|rows| (mutable_page.get() + 1) * 20 >= rows.len())
                        on:click=move |_| mutable_page.update(|page| *page += 1)>"Next PCR steps"</button>
                </div>
                <details><summary>"Search limits"</summary>{limit_controls(form)}</details>
                <button class="button secondary"
                    on:click=inspect>"Inspect placements"</button>
            </fieldset>
            <p role="status">{move || status.get()}</p>
            {move || evidence.get().map(|held| {
                let report = &held.report;
                let summary = format!("{} alternatives · domain complete {} · eligibility complete {} · objective complete {}", report.candidates.len(), report.domain_complete, report.eligibility_complete, report.known_objective_complete);
                let resources = format!(
                    "{} states · {} geometry work · {} scoring work · {} native evaluations · {} exact-PCR work · {} cleavage work · capture {:?} · limit {:?}",
                    report.counters.states, report.counters.geometry_work, report.counters.scoring_work,
                    report.native_evaluations, report.exact_pcr_work, report.cleavage_work, report.capture_work, report.limit,
                );
                let count = report.candidates.len();
                let statement = report.statement.clone();
                let diagnostics = report.diagnostics.iter().take(10).map(|diagnostic| {
                    let text = format!("{:?} · {:?}", diagnostic.kind, diagnostic.placements);
                    view! {<p>{text}</p>}
                }).collect_view();
                let diagnostic_scope = format!("{} retained diagnostics (up to 10 shown), {} omitted by native bounds", report.diagnostics.len(), report.diagnostics_omitted);
                let profile_rows = report.profiles.iter().map(|profile| {
                    view! {<p>{format!("{} · {} · profile {} · source SHA256 {}", profile.name, profile.enzyme_formulation, profile.profile.profile_revision, profile.source_sha256)}</p>}
                }).collect_view();
                let rows = report.candidates.iter().enumerate().skip(page.get() * 10).take(10).map(|(index, candidate)| {
                    let placements = candidate.selection.placements.iter()
                        .map(|placement| format!("step {}: {:?}", placement.assembly_step + 1, placement.shifts))
                        .collect::<Vec<_>>()
                        .join("; ");
                    let path = candidate.reactions.iter().map(|reaction| {
                        let path = reaction.scope.selected_path.iter().enumerate()
                            .map(|(ordinal, part)| format!(
                                "{}: source {} fragment {} {}", ordinal + 1, part.source_index + 1,
                                part.fragment_index + 1, if part.reverse { "←" } else { "→" },
                            ))
                            .collect::<Vec<_>>()
                            .join(" → ");
                        format!("Step {} · {} · {}", reaction.assembly_step + 1, if reaction.scope.circular { "circular" } else { "linear" }, path)
                    }).collect::<Vec<_>>().join("; ");
                    let objective = format!("Conditional pairing objective: {:?}", candidate.objective);
                    let status = format!("Alternative {} · {:?}", index + 1, candidate.status);
                    view! {
                        <div class="plan-edit-row">
                            <label><input type="radio" name="joint-placement"
                    disabled=move || pending.get()
                    prop:checked=move || selected.get() == Some(index)
                    on:change=move |_| {
                                        selected.set(Some(index));
                                        acknowledged.set(false);
                                    }/>{status}</label>
                            <p>{placements}</p><p>{path}</p>
                            <details><summary>"Conditional pairing comparison"</summary><p>{objective}</p><p class="helper">"Assay comparison under declared conditions; not an experimental success probability. Unscorable chemistry remains unknown."</p></details>
                        </div>
                    }
                }).collect_view();
                view! {
                    <p>{summary}</p><small>{resources}</small>{rows}
                    <div class="plan-edit-actions">
                        <button
                            disabled=move || page.get() == 0 || pending.get()
                            on:click=move |_| page.update(|page| *page = page.saturating_sub(1))>"Previous alternatives"</button>
                        <button
                            disabled=move || (page.get() + 1) * 10 >= count || pending.get()
                            on:click=move |_| page.update(|page| *page += 1)>"Next alternatives"</button>
                    </div>
                    <details><summary>"Search scope and documentary details"</summary>
                        <p>{diagnostic_scope}</p>{diagnostics}{profile_rows}
                        <p class="helper">{statement}</p>
                    </details>
                    <button class="text-tool"
                        disabled=move || pending.get()
                        on:click=move |_| export.run(())>"Export placement report"</button>
                    <label><input type="checkbox"
                        disabled=move || pending.get()
                        prop:checked=move || acknowledged.get()
                        on:change=move |event| acknowledged.set(event_target_checked(&event))/>"I acknowledge incomplete native verification if this alternative requires it."</label>
                }
            })}
            <div class="dialog-actions">
                <button class="button secondary"
                    on:click=move |_| on_close.run(())>"Close"</button>
                <button class="button"
                    disabled=move || pending.get() || selected.get().is_none() || stale.get()
                    on:click=apply>"Stage selected placement"</button>
            </div>
        </section>
    }.into_any()
}

fn limit_controls(form: RwSignal<Form>) -> impl IntoView {
    type Control = (&'static str, fn(&Form) -> String, fn(&mut Form, String));
    let controls: [Control; 7] = [
        (
            "Assignment states",
            |form| form.states.clone(),
            |form, value| form.states = value,
        ),
        (
            "Retained alternatives",
            |form| form.candidates.clone(),
            |form, value| form.candidates = value,
        ),
        (
            "Geometry work",
            |form| form.search_work.clone(),
            |form, value| form.search_work = value,
        ),
        (
            "Scoring work",
            |form| form.scoring_work.clone(),
            |form, value| form.scoring_work = value,
        ),
        (
            "Native evaluations",
            |form| form.native_evaluations.clone(),
            |form, value| form.native_evaluations = value,
        ),
        (
            "Capture bytes",
            |form| form.capture_bytes.clone(),
            |form, value| form.capture_bytes = value,
        ),
        (
            "Report bytes",
            |form| form.report_bytes.clone(),
            |form, value| form.report_bytes = value,
        ),
    ];
    controls.into_iter().map(|(label, get, set)| view! {
        <label>{label}<input maxlength="20"
                    prop:value=move || form.with(get)
                    on:input=move |event| form.update(|form| set(form, event_target_value(&event)))/></label>
    }).collect_view()
}

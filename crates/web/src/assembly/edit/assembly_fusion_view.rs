//! Native fusion placement discovery and explicit preparation materialization.
use crate::assembly::draft::model::CapturedSource;
use crate::assembly::draft::model::Draft;
use crate::assembly::edit::assembly_fusion_design::SearchForm;
use crate::assembly::edit::assembly_fusion_design::WindowForm;
use crate::platform::analysis::NativeAnalysisSession;
use collagene_core::{
    cloning::golden_gate::{fusion_design as fusion, junction_edit as golden_gate_junction_edit},
    planning::plan::PlanInput,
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

mod matrix_editor;

pub struct Capture {
    pub before: Draft,
    pub epoch: u64,
    pub inputs: Vec<PlanInput>,
    pub base: golden_gate_junction_edit::Request,
    pub sources: Vec<Arc<CapturedSource>>,
    pub regenerate: Vec<bool>,
}
struct SearchEvidence {
    capture: Arc<Capture>,
    form: SearchForm,
    request: fusion::Request,
    report: fusion::Report,
}
pub struct MaterializedEvidence {
    pub capture: Arc<Capture>,
    pub report: fusion::Materialized,
}
#[component]
pub fn AssemblyFusionView(
    epoch: RwSignal<u64>,
    invalidation: RwSignal<u32>,
    junction_labels: Memo<Vec<String>>,
    capture: Callback<(), Result<Capture, String>>,
    guard: Callback<Arc<Capture>, Result<(), String>>,
    on_apply: Callback<Arc<MaterializedEvidence>, Result<(), String>>,
) -> impl IntoView {
    let form = RwSignal::new(SearchForm::new(junction_labels.with_untracked(Vec::len)));
    let evidence = RwSignal::new(None::<Arc<SearchEvidence>>);
    let materialized = RwSignal::new(None::<Arc<MaterializedEvidence>>);
    let matrix = RwSignal::new(None::<Arc<collagene_core::cloning::ligation::fidelity::Dataset>>);
    let fidelity_candidate = RwSignal::new(None::<String>);
    let pending = RwSignal::new(false);
    let page = RwSignal::new(0usize);
    let status = RwSignal::new(String::new());
    let generation = RwSignal::new(0u32);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    let cancel = Callback::new(move |()| {
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        pending.set(false);
        evidence.set(None);
        materialized.set(None);
        fidelity_candidate.set(None);
        page.set(0);
    });
    Effect::new(move |_| {
        let _ = (epoch.get(), invalidation.get(), form.get());
        let count = junction_labels.get().len();
        cancel.run(());
        if form.with_untracked(|value| value.windows.len() != count) {
            form.update(|value| {
                value.windows = vec![
                    WindowForm::default();
                    count.min(collagene_core::planning::combinatorial::MAX_BINS)
                ]
            });
        }
    });
    let search_guard = Callback::new(move |saved: Arc<SearchEvidence>| -> Result<(), String> {
        guard.run(saved.capture.clone())?;
        if saved.form != form.get_untracked()
            || !evidence.with_untracked(|current| {
                current
                    .as_ref()
                    .is_some_and(|current| Arc::ptr_eq(current, &saved))
            })
        {
            return Err("Fusion settings or source context changed; search again.".into());
        }
        Ok(())
    });
    let search_alive = alive.clone();
    let search = move |_| {
        if pending.get_untracked() {
            return;
        }
        let result = (|| -> Result<_, String> {
            let bound = Arc::new(capture.run(())?);
            guard.run(bound.clone())?;
            let settings = form.get_untracked();
            let request = settings.request(bound.base.clone())?;
            let revision = fusion::inspect_revision(&bound.inputs, &request)
                .map_err(|error| error.to_string())?;
            let worker = Rc::new(NativeAnalysisSession::new()?);
            Ok((bound, settings, request, revision, worker))
        })();
        let (bound, settings, request, revision, w) = match result {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        cancel.run(());
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        pending.set(true);
        worker.set_value(Some(w.clone()));
        status.set("Searching declared fusion-position windows in Rust; no preparation or target has been changed.".into());
        let alive = search_alive.clone();
        spawn_local(async move {
            let response = w
                .ask(Request {
                    id: token,
                    revision: revision.clone(),
                    job: AnalysisJob::SearchGoldenGateFusions {
                        inputs: bound.inputs.clone(),
                        request: request.clone(),
                    },
                })
                .await;
            w.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            pending.set(false);
            worker.set_value(None);
            let outcome = (|| -> Result<Arc<SearchEvidence>, String> {
                guard.run(bound.clone())?;
                if form.get_untracked() != settings {
                    return Err("Fusion search settings changed.".into());
                }
                let response = response?;
                if response.id != token || response.revision != revision {
                    return Err("Fusion search response differs from its request.".into());
                }
                let report = match response.result {
                    AnalysisResult::GoldenGateFusions(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected fusion search response.".into()),
                };
                report
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                Ok(Arc::new(SearchEvidence {
                    capture: bound,
                    form: settings,
                    request,
                    report,
                }))
            })();
            match outcome {
                Ok(saved) => {
                    evidence.set(Some(saved));
                    status.set("Review candidate placements, then explicitly materialize one to check its original-source PCR and digest preparation.".into());
                }
                Err(error) => status.set(error),
            }
        });
    };
    let materialize_alive = alive.clone();
    let materialize = Callback::new(move |selection: fusion::Selection| {
        if pending.get_untracked() {
            return;
        }
        let prepared = (|| -> Result<_, String> {
            let saved = evidence
                .get_untracked()
                .ok_or("Search current fusion windows first.")?;
            search_guard.run(saved.clone())?;
            if selection.context_revision != saved.report.context_revision {
                return Err(
                    "The selected placement belongs to another source/settings context.".into(),
                );
            }
            // The native materializer validates the exact signed shifts against
            // current source geometry. Ranked best-found placements need not be
            // members of the unscored search's retained prefix.

            let revision =
                fusion::materialize_revision(&saved.capture.inputs, &saved.request, &selection)
                    .map_err(|error| error.to_string())?;
            Ok((
                saved,
                selection,
                revision,
                Rc::new(NativeAnalysisSession::new()?),
            ))
        })();
        let (saved, selection, revision, w) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        pending.set(true);
        materialized.set(None);
        worker.set_value(Some(w.clone()));
        status.set("Materializing the selected placement through native original-source primers and actual Type IIS digestion…".into());
        let alive = materialize_alive.clone();
        spawn_local(async move {
            let response = w
                .ask(Request {
                    id: token,
                    revision: revision.clone(),
                    job: AnalysisJob::MaterializeGoldenGateFusions {
                        inputs: saved.capture.inputs.clone(),
                        request: saved.request.clone(),
                        selection: selection.clone(),
                    },
                })
                .await;
            w.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            pending.set(false);
            worker.set_value(None);
            let outcome = (|| -> Result<Arc<MaterializedEvidence>, String> {
                search_guard.run(saved.clone())?;
                let response = response?;
                if response.id != token || response.revision != revision {
                    return Err("Fusion materialization response differs from its request.".into());
                }
                let report = match response.result {
                    AnalysisResult::GoldenGateFusionMaterialized(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected fusion materialization response.".into()),
                };
                report
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if report.parent_context != saved.report.context_revision
                    || report.selection.context_revision != selection.context_revision
                    || report.selection.candidate_id != selection.candidate_id
                    || report.selection.shifts != selection.shifts
                    || report.candidate.id != selection.candidate_id
                    || report.candidate.shifts != selection.shifts
                {
                    return Err(
                        "Materialized fusion differs from the explicitly selected candidate."
                            .into(),
                    );
                }
                Ok(Arc::new(MaterializedEvidence {
                    capture: saved.capture.clone(),
                    report,
                }))
            })();
            match outcome {
                Ok(value) => {
                    materialized.set(Some(value));
                    status.set("Materialized preparation ready for explicit Apply. Original source contributions and independent target remain unchanged.".into());
                }
                Err(error) => status.set(error),
            }
        });
    });
    let apply = move |_| {
        let result = (|| -> Result<(), String> {
            let selected = materialized
                .get_untracked()
                .ok_or("Materialize a fusion candidate first.")?;
            let saved = evidence
                .get_untracked()
                .ok_or("The parent fusion search is unavailable.")?;
            search_guard.run(saved.clone())?;
            guard.run(selected.capture.clone())?;
            if selected.report.parent_context != saved.report.context_revision {
                return Err("The materialized placement is stale.".into());
            }
            on_apply.run(selected)
        })();
        if let Err(error) = result {
            status.set(error);
        }
    };
    view!{<details class="assembly-fusion-design"><summary>"Explore Golden Gate fusion positions"</summary>
        <p class="helper">"Shift fusion positions within signed windows around the original junctions, or fix an exact shift. This changes preparation design while keeping the original intended DNA independent. Retained manual preparations stay literal. Optional empirical scoring uses supplied count data and remains separate from these sequence constraints."</p>
        {move||junction_labels.get().into_iter().enumerate().map(|(index,label)|view!{
            <fieldset><legend>{label}</legend>
                <label>"Minimum shift"<input type="number" aria-label=format!("Fusion minimum shift {}",index+1) prop:value=move||form.with(|value|value.windows.get(index).map(|window|window.minimum.clone()).unwrap_or_default()) on:input=move|event|form.update(|value|if let Some(window)=value.windows.get_mut(index){window.minimum=event_target_value(&event)})/></label>
                <label>"Maximum shift"<input type="number" aria-label=format!("Fusion maximum shift {}",index+1) prop:value=move||form.with(|value|value.windows.get(index).map(|window|window.maximum.clone()).unwrap_or_default()) on:input=move|event|form.update(|value|if let Some(window)=value.windows.get_mut(index){window.maximum=event_target_value(&event)})/></label>
                <label>"Fixed shift (optional)"<input type="number" aria-label=format!("Fusion fixed shift {}",index+1) prop:value=move||form.with(|value|value.windows.get(index).map(|window|window.fixed.clone()).unwrap_or_default()) on:input=move|event|form.update(|value|if let Some(window)=value.windows.get_mut(index){window.fixed=event_target_value(&event)})/></label>
            </fieldset>
        }).collect_view()}
        <p class="helper">"Negative shifts move toward upstream sequence; positive shifts move downstream. Coordinates are relative to the declared junction, not original source numbering."</p>
        <label><input type="checkbox" prop:checked=move||form.with(|value|value.reject_palindromes) on:change=move|event|form.update(|value|value.reject_palindromes=event_target_checked(&event))/>"Exclude palindromic fusion words"</label>
        <label><input type="checkbox" prop:checked=move||form.with(|value|value.distinct_reverse_complements) on:change=move|event|form.update(|value|value.distinct_reverse_complements=event_target_checked(&event))/>"Require distinct reverse-complement classes"</label>
        <label>"Minimum Hamming distance"<input type="number" min="0" prop:value=move||form.with(|value|value.minimum_hamming.clone()) on:input=move|event|form.update(|value|value.minimum_hamming=event_target_value(&event))/></label>
        <label>"Retained placement capacity"<input type="number" min="1" prop:value=move||form.with(|value|value.max_candidates.clone()) on:input=move|event|form.update(|value|value.max_candidates=event_target_value(&event))/></label>
        <p class="helper">"The unscored search retains a prefix. Published-profile search keeps the best found placements and continues beyond this retention capacity within its work limits."</p>
        <label>"Search-state budget"<input type="number" min="1" prop:value=move||form.with(|value|value.max_states.clone()) on:input=move|event|form.update(|value|value.max_states=event_target_value(&event))/></label>
        <button class="button secondary" disabled=move||pending.get() on:click=search>"Search fusion placements"</button>
        <button class="text-tool" disabled=move||!pending.get() on:click=move|_|{cancel.run(());status.set("Fusion design cancelled; no draft changed.".into());}>"Cancel fusion design"</button>
        {move||evidence.get().map(|saved|{
            let total=saved.report.candidates.len();let pages=total.max(1).div_ceil(20);let current=page.get().min(pages-1);
            let ranking_source=saved.clone();
            let ranking_capture=Callback::new(move|()|->Result<crate::assembly::draft::assembly_profile_view::Capture,String>{
                search_guard.run(ranking_source.clone())?;
                Ok(crate::assembly::draft::assembly_profile_view::Capture{inputs:ranking_source.capture.inputs.clone(),request:ranking_source.request.clone(),search_revision:ranking_source.report.context_revision.clone()})
            });
            let ranking_source=saved.clone();
            let ranking_guard=Callback::new(move|()|search_guard.run(ranking_source.clone()));
            let candidates=saved.report.candidates.iter().skip(current*20).take(20).map(|candidate|{
                let selection = fusion::Selection {
                    context_revision: saved.report.context_revision.clone(),
                    candidate_id: candidate.id.clone(),
                    shifts: candidate.shifts.clone(),
                };
                let score_id = candidate.id.clone();
                view!{<article><h4>"Candidate placement"</h4>
                    <p>{format!("Signed shifts {:?} · fusion words {}",candidate.shifts,candidate.fusions.join(" · "))}</p>
                    <button class="button secondary" disabled=move||pending.get() on:click=move|_|materialize.run(selection.clone())>"Materialize this placement"</button>
                    <button class="text-tool" disabled=move||pending.get() on:click=move|_|fidelity_candidate.set(Some(score_id.clone()))>"Review empirical score for this set"</button>
                </article>}
            }).collect_view();
            view!{<section>
                <p>{format!("Unscored placement search: {} states examined · {} feasible placements · {} retained",
                    saved.report.states_examined, saved.report.feasible_candidates, total)}</p>
                <p class="helper">{format!("Geometry search complete {} · retention {:?} · search work {} · stopping limit {:?}",
                    saved.report.search_complete, saved.report.retention, saved.report.search_work, saved.report.limit)}</p>
                <crate::assembly::draft::assembly_profile_view::FusionProfileView capture=ranking_capture guard=ranking_guard on_materialize=materialize/>
                {saved.report.limits.iter().chain(&saved.report.warnings).map(|warning|view!{<p>{warning.clone()}</p>}).collect_view()}{candidates}
                <p>{format!("Candidate page {} of {pages}",current+1)}</p>
                <button class="text-tool" disabled=current==0 on:click=move|_|page.set(current.saturating_sub(1))>"Previous placements"</button>
                <button class="text-tool" disabled={current+1>=pages} on:click=move|_|page.set(current+1)>"Next placements"</button>
            </section>}
        })}
        {move||fidelity_candidate.get().and_then(|id|evidence.get().and_then(|saved|saved.report.candidates.iter().find(|candidate|candidate.id==id).and_then(|candidate|fusion::end_scope(&saved.report,&candidate.id).ok()).map(|scope|{
            view!{<FidelityView saved=saved.clone() ends=scope.intended_junctions physical_competitors=scope.physical_competitors matrix guard=search_guard/>}
        })))}
        {move||materialized.get().map(|saved|view!{<section><h4>"Materialized original-source preparations"</h4>
            <p>{format!("Independent target: {} · {} bases",saved.report.original_intent.target.name,saved.report.original_intent.target.sequence.len())}</p>
            {saved.report.placements.iter().enumerate().map(|(index,placement)|view!{<p>{format!("Source row {}: {}–{}{} · prefix {} · suffix {}",index+1,placement.start+1,placement.end,if placement.reverse{" reverse"}else{" forward"},placement.prefix,placement.suffix)}</p>}).collect_view()}
            {saved.report.designs.iter().enumerate().filter_map(|(index,row)|row.as_ref().map(|row|(index,row))).map(|(index,row)|view!{<article><h5>{format!("Regenerated row {}",index+1)}</h5>
                <pre>{format!("{}: {}{}\n{}: {}{}",row.forward.name,row.forward.tail,row.forward.annealing.as_str(),row.reverse.name,row.reverse.tail,row.reverse.annealing.as_str())}</pre>
                <p>{format!("Pinned digest fragment {} · left {:?} {} · right {:?} {}",row.fragment_index+1,row.left.polarity,row.left.overhang,row.right.polarity,row.right.overhang)}</p>
            </article>}).collect_view()}
            {saved.report.warnings.iter().map(|warning|view!{<p>{warning.clone()}</p>}).collect_view()}
            <button class="button primary" disabled=move||pending.get() on:click=apply>"Apply fusion placement and selected primers"</button>
        </section>})}
        <p role="status">{move||status.get()}</p>
    </details>}.into_any()
}

#[component]
fn FidelityView(
    saved: Arc<SearchEvidence>,
    ends: Vec<String>,
    physical_competitors: Vec<String>,
    matrix: RwSignal<Option<Arc<collagene_core::cloning::ligation::fidelity::Dataset>>>,
    guard: Callback<Arc<SearchEvidence>, Result<(), String>>,
) -> impl IntoView {
    use collagene_core::cloning::ligation::fidelity;
    let saved = StoredValue::new(saved);
    let ends = StoredValue::new(ends);
    let physical_competitors = StoredValue::new(physical_competitors);
    let report = RwSignal::new(None::<Arc<fidelity::CompetitionReport>>);
    let pending = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let generation = RwSignal::new(0u32);
    let page = RwSignal::new(0usize);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    let cancel = Callback::new(move |()| {
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        pending.set(false);
        report.set(None);
        page.set(0);
    });
    Effect::new(move |_| {
        let _ = matrix.get();
        cancel.run(());
    });
    let imported = RwSignal::new(None::<Arc<ImportedMatrix>>);
    let upload_alive = alive.clone();
    let upload = move |event| {
        let input = event_target::<web_sys::HtmlInputElement>(&event);
        let Some(file) = input.files().and_then(|files| files.get(0)) else {
            return;
        };
        if file.size() > fidelity::MAX_BYTES as f64 {
            status.set("The matrix file exceeds 16 MiB.".into());
            return;
        }
        if let Err(error) = guard.run(saved.get_value()) {
            status.set(error);
            return;
        }
        cancel.run(());
        imported.set(None);
        let filename = file.name();
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        pending.set(true);
        status.set("Reading and validating the count matrix…".into());
        let alive = upload_alive.clone();
        spawn_local(async move {
            let value = wasm_bindgen_futures::JsFuture::from(file.text()).await;
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            pending.set(false);
            let result = (|| -> Result<Arc<ImportedMatrix>, String> {
                guard.run(saved.get_value())?;
                let text = value
                    .map_err(|_| "Could not read the selected matrix file.")?
                    .as_string()
                    .ok_or("Matrix file must contain text JSON.")?;
                if text.len() > fidelity::MAX_BYTES {
                    return Err("The matrix file exceeds 16 MiB.".into());
                }
                let dataset =
                    fidelity::decode(text.as_bytes()).map_err(|error| error.to_string())?;
                Ok(Arc::new(ImportedMatrix {
                    filename,
                    dataset: Arc::new(dataset),
                }))
            })();
            match result {
                Ok(value) => {
                    imported.set(Some(value));
                    status.set(
                        "Review the file’s counts, conditions and provenance before using it."
                            .into(),
                    );
                }
                Err(error) => status.set(error),
            }
        });
    };
    let score_alive = alive.clone();
    let score = move |_| {
        if pending.get_untracked() {
            return;
        }
        let prepared = (|| -> Result<_, String> {
            guard.run(saved.get_value())?;
            let dataset = matrix
                .get_untracked()
                .ok_or("Import and accept a count matrix first.")?;
            let requested = ends.get_value();
            let revision = fidelity::competition_revision(
                &dataset,
                &requested,
                &physical_competitors.get_value(),
            )
            .map_err(|error| error.to_string())?;
            Ok((
                dataset,
                requested,
                revision,
                Rc::new(NativeAnalysisSession::new()?),
            ))
        })();
        let (dataset, requested, revision, w) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        cancel.run(());
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        worker.set_value(Some(w.clone()));
        pending.set(true);
        status.set("Scoring the exact selected fusion set using the supplied directed counts and conditions…".into());
        let alive = score_alive.clone();
        spawn_local(async move {
            let response = w
                .ask(Request {
                    id: token,
                    revision: revision.clone(),
                    job: AnalysisJob::ScoreLigationCompetition {
                        dataset: dataset.as_ref().clone(),
                        ends: requested.clone(),
                        physical_competitors: physical_competitors.get_value(),
                    },
                })
                .await;
            w.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            pending.set(false);
            worker.set_value(None);
            let result = (|| -> Result<Arc<fidelity::CompetitionReport>, String> {
                guard.run(saved.get_value())?;
                if !matrix.with_untracked(|current| {
                    current
                        .as_ref()
                        .is_some_and(|current| Arc::ptr_eq(current, &dataset))
                }) {
                    return Err("The accepted matrix changed; score again.".into());
                }
                let response = response?;
                if response.id != token || response.revision != revision {
                    return Err("Empirical score response differs from its request.".into());
                }
                let scored = match response.result {
                    AnalysisResult::LigationCompetition(value) => value,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected empirical count score response.".into()),
                };
                scored
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if scored.dataset_revision != dataset.content_revision
                    || scored.requested_ends != requested
                    || scored.physical_competitors != physical_competitors.get_value()
                {
                    return Err("Score is bound to different counts or fusion ends.".into());
                }
                Ok(Arc::new(scored))
            })();
            match result {
                Ok(value) => {
                    report.set(Some(value));
                    status.set("Condition-specific count score ready. It does not select a winner or replace physical preparation checks.".into());
                }
                Err(error) => status.set(error),
            }
        });
    };
    view!{<details open class="ligation-fidelity"><summary>"Provided empirical count matrix"</summary>
        <p class="helper">"Enter counts or import an existing matrix. Missing cells stay unknown; scores do not predict experimental success."</p>
        <matrix_editor::MatrixEditor
            seed=matrix
            guard=Callback::new(move |()| guard.run(saved.get_value()))
            on_review=Callback::new(move |dataset| {
                cancel.run(());
                imported.set(Some(Arc::new(ImportedMatrix {
                    filename: "entered count data".into(),
                    dataset,
                })));
                status.set("Review the entered counts and conditions before accepting.".into());
            })
        />
        <p>{ends.with_value(|ends| format!("Intended junctions: {}", ends.join(" · ")))}</p>
        <p>{physical_competitors.with_value(|ends| format!("Competing ends: {}", ends.join(" · ")))}</p>
        <label>"Import count matrix"
            <input type="file" accept=".json,application/json" disabled=move || pending.get() on:change=upload/>
        </label>
        <p class="helper">"Existing matrix files retain their conditions and attribution. Import validates the complete file (up to 16 MiB); review it before accepting."</p>
        {move || imported.get().map(|candidate| {
            let reviewed = candidate.clone();
            view! {
                <section class="fidelity-import-review">
                    <h4>{format!("Review {}", candidate.filename)}</h4>
                    <MatrixReview dataset=candidate.dataset.clone()/>
                    <button class="button secondary" on:click=move |_| {
                        if let Err(error) = guard.run(saved.get_value()) {
                            status.set(error);
                            return;
                        }
                        if !imported.with_untracked(|current| current.as_ref().is_some_and(|current| Arc::ptr_eq(current, &reviewed))) {
                            status.set("The imported file changed; review it again.".into());
                            return;
                        }
                        cancel.run(());
                        matrix.set(Some(reviewed.dataset.clone()));
                        imported.set(None);
                        status.set("Matrix accepted. Score the selected fusion set when ready.".into());
                    }>"Use this matrix"</button>
                    <button class="text-tool" on:click=move |_| imported.set(None)>"Discard imported file"</button>
                </section>
            }
        })}
        {move || matrix.get().map(|dataset| view! {
            <details><summary>"Accepted matrix"</summary><MatrixReview dataset/></details>
        })}
        <button class="button secondary" disabled=move || pending.get() || matrix.with(Option::is_none) || imported.with(Option::is_some) on:click=score>"Score this selected set"</button>
        <button class="text-tool" disabled=move||!pending.get() on:click=move|_|{cancel.run(());imported.set(None);status.set("Empirical scoring cancelled.".into());}>"Cancel empirical scoring"</button>
        {move||report.get().map(|value|{
            let count=value.pairs.len();let pages=count.max(1).div_ceil(20);let current=page.get().min(pages-1);
            view!{<section><h4>{value.overall_fidelity.map(|score|format!("Count-model combined estimate {:.4}%",score*100.0)).unwrap_or_else(||"Combined estimate unknown".into())}</h4>
                <p>{format!("Model {} · natural log of combined estimate {:?}",value.model,value.log_overall_fidelity)}</p>
                <p>{format!("Ligase {} · buffer {} · temperature protocol {} · incubation {} · restriction enzymes {} · substrate context {}",value.conditions.ligase,value.conditions.buffer,value.conditions.temperature_protocol,value.conditions.incubation,value.conditions.restriction_enzymes.join(", "),value.conditions.substrate_context)}</p>
                <details><summary>"Dataset provenance and declared normalization"</summary><p>{value.provenance.source_url.clone()}</p><p>{value.provenance.citation.clone()}</p><p>{format!("License {} · attribution {}",value.provenance.license,value.provenance.attribution)}</p><p>{value.provenance.normalization.clone()}</p></details>
                {value.pairs.iter().skip(current*20).take(20).map(|pair|view!{<article><h5>{format!("{} ↔ {}",pair.canonical_end,pair.reverse_complement)}</h5>
                    <p>{match &pair.estimate{fidelity::Estimate::Known{correct_count,total_count,fidelity}=>format!("Correct directed observations {} / total {} · count-model estimate {:.4}%",correct_count,total_count,fidelity*100.0),fidelity::Estimate::Unknown{reason}=>format!("Estimate unknown: {reason:?}")}}</p>
                    {pair.orientations.iter().map(|orientation|view!{<p>{format!("{} → {} · correct count {:?} · total count {:?} · missing partners {}",orientation.end_5to3,orientation.correct_partner_5to3,orientation.correct_count,orientation.total_count,orientation.missing_partners.join(", "))}</p>}).collect_view()}
                </article>}).collect_view()}
                {value.warnings.iter().map(|warning|view!{<p>{warning.clone()}</p>}).collect_view()}
                <p>{format!("Pair score page {} of {pages}",current+1)}</p><button class="text-tool" disabled=current==0 on:click=move|_|page.set(current.saturating_sub(1))>"Previous pair scores"</button><button class="text-tool" disabled={current+1>=pages} on:click=move|_|page.set(current+1)>"Next pair scores"</button>
            </section>}
        })}
        <p role="status">{move||status.get()}</p>
    </details>}.into_any()
}

struct ImportedMatrix {
    filename: String,
    dataset: Arc<collagene_core::cloning::ligation::fidelity::Dataset>,
}

#[component]
fn MatrixReview(
    dataset: Arc<collagene_core::cloning::ligation::fidelity::Dataset>,
) -> impl IntoView {
    let data = StoredValue::new(dataset);
    let page = RwSignal::new(0usize);
    let total = data.with_value(|data| data.cells.len());
    let pages = total.div_ceil(100).max(1);
    view! {
        <p>{data.with_value(|data| format!("{}-base overhangs · {} directed count cells", data.overhang_length, data.cells.len()))}</p>
        <dl>
            <dt>"Ligase"</dt><dd>{data.with_value(|data| data.conditions.ligase.clone())}</dd>
            <dt>"Buffer"</dt><dd>{data.with_value(|data| data.conditions.buffer.clone())}</dd>
            <dt>"Temperature protocol"</dt><dd>{data.with_value(|data| data.conditions.temperature_protocol.clone())}</dd>
            <dt>"Incubation"</dt><dd>{data.with_value(|data| data.conditions.incubation.clone())}</dd>
            <dt>"Restriction enzymes"</dt><dd>{data.with_value(|data| {
                if data.conditions.restriction_enzymes.is_empty() {
                    "None declared".to_owned()
                } else {
                    data.conditions.restriction_enzymes.join(", ")
                }
            })}</dd>
            <dt>"Substrate context"</dt><dd>{data.with_value(|data| data.conditions.substrate_context.clone())}</dd>
        </dl>
        <details>
            <summary>"Provenance and count normalization"</summary>
            <dl>
                <dt>"Source"</dt><dd>{data.with_value(|data| data.provenance.source_url.clone())}</dd>
                <dt>"Citation"</dt><dd>{data.with_value(|data| data.provenance.citation.clone())}</dd>
                <dt>"License"</dt><dd>{data.with_value(|data| data.provenance.license.clone())}</dd>
                <dt>"Attribution"</dt><dd>{data.with_value(|data| data.provenance.attribution.clone())}</dd>
                <dt>"Normalization"</dt><dd>{data.with_value(|data| data.provenance.normalization.clone())}</dd>
            </dl>
            <p class="helper">"Provenance is supplied by the file author. Import checks its structure, not ownership or independent experimental validity."</p>

        </details>
        <details>
            <summary>"Directed count table"</summary>
            <p class="helper">"Each row retains the supplied direction and exact integer count. A missing row is unknown; an explicit zero remains zero."</p>
            <div class="table-scroll">
                <table>
                    <thead><tr><th>"End (5′→3′)"</th><th>"Partner (5′→3′)"</th><th>"Count"</th></tr></thead>
                    <tbody>{move || data.with_value(|data| {
                        data.cells.iter().skip(page.get() * 100).take(100).map(|cell| view! {
                            <tr><td>{cell.end_5to3.clone()}</td><td>{cell.partner_5to3.clone()}</td><td>{cell.count.to_string()}</td></tr>
                        }).collect_view()
                    })}</tbody>
                </table>
            </div>
            <p>{move || format!("Count page {} of {pages}", page.get() + 1)}</p>
            <button class="text-tool" disabled=move || page.get() == 0 on:click=move |_| page.update(|page| *page = page.saturating_sub(1))>"Previous counts"</button>
            <button class="text-tool" disabled=move || { page.get() + 1 >= pages } on:click=move |_| page.update(|page| *page = (*page + 1).min(pages - 1))>"Next counts"</button>
        </details>
    }
}

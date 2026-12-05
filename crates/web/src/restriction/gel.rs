//! Revision-bound reference gel predictions and diagnostic digest ranking.
use crate::platform::analysis;
use collagene_core::{
    cloning::restriction::setups::Recipe,
    material::lineage::EventBinding,
    output::gel::{
        self, Calibration, CalibrationPoint, DiagnosticOptions, DiagnosticReport, GelReport,
        LaneInput, Preparation, ladders,
    },
    protocol::{
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::analysis::Primer,
};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;

/// One saved, typed digest setup queued by its workspace host.
#[derive(Clone)]
pub struct DigestLaneSeed {
    pub name: String,
    pub recipe: Recipe,
    pub epoch: u64,
}
#[derive(Clone, PartialEq, Eq)]
enum LaneSource {
    Open(usize),
    Historical { binding: EventBinding, epoch: u64 },
}
#[derive(Clone)]
struct LaneChoice {
    key: u32,
    source: LaneSource,
    label: String,
    setup_name: Option<String>,
    preparation: Preparation,
    mass_ng: Option<f64>,
}
#[derive(Clone, serde::Serialize)]
struct PinnedDigestLane {
    /// Zero-based lane position in the returned gel report.
    lane_index: usize,
    label: String,
    setup_name: Option<String>,
    mass_ng: Option<f64>,
    recipe: Recipe,
}
#[derive(Clone, serde::Serialize)]
struct GelEvidence {
    schema_version: u16,
    report: GelReport,
    /// Captured from the successful request, never from mutable current forms.
    pinned_digest_lanes: Vec<PinnedDigestLane>,
}
fn resolve_lane(
    lane: &LaneChoice,
    epoch: u64,
    get_query: Callback<usize, Option<Molecule>>,
    resolve_event: Callback<EventBinding, Result<Molecule, String>>,
) -> Result<Molecule, String> {
    match &lane.source {
        LaneSource::Open(index) => get_query
            .run(*index)
            .ok_or_else(|| "A lane source is no longer open".into()),
        LaneSource::Historical {
            binding,
            epoch: saved_epoch,
        } => {
            if *saved_epoch != epoch {
                return Err("A historical digest lane belongs to a previous workspace. Remove it and add its saved setup again.".into());
            }
            let molecule = resolve_event.run(binding.clone())?;
            if molecule.revision() != binding.revision {
                return Err("The retained digest source does not match its exact revision.".into());
            }
            Ok(molecule)
        }
    }
}
fn bounded_lane_label(mut label: String) -> String {
    if label.len() > 256 {
        let mut boundary = 256;
        while !label.is_char_boundary(boundary) {
            boundary -= 1;
        }
        label.truncate(boundary);
    }
    label
}
fn preparation_label(preparation: &Preparation) -> String {
    match preparation {
        Preparation::Uncut => "Uncut reference".into(),
        Preparation::Digest { enzymes } => {
            format!("Complete restriction digest · {}", enzymes.join(" + "))
        }
        Preparation::Pcr { forward, reverse } => format!(
            "Possible exact-PCR products · {} / {}",
            forward.name, reverse.name
        ),
        Preparation::CatalogDigest { recipe } => format!(
            "Restriction digest · {}",
            recipe
                .selection
                .enzymes
                .iter()
                .map(|choice| choice.enzyme.name.as_str())
                .collect::<Vec<_>>()
                .join(" + "),
        ),
    }
}
fn num<T: std::str::FromStr>(text: &str, label: &str) -> Result<T, String> {
    text.trim()
        .parse()
        .map_err(|_| format!("{label} must be a valid number"))
}
fn names(text: &str) -> Vec<String> {
    text.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .collect()
}
fn calibration(preset: &str, text: &str, resolution: &str) -> Result<Calibration, String> {
    if preset != "custom" {
        let ladder = ladders::find(preset).ok_or("Choose a DNA ladder")?;
        let calibration = ladder.calibration(num(resolution, "Migration resolution")?);
        calibration.validate().map_err(|error| error.to_string())?;
        return Ok(calibration);
    }
    if text.len() > 8192 {
        return Err("Ladder exceeds its text limit".into());
    }
    let mut points = vec![];
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let words = line
            .split(|c: char| c == ',' || c.is_ascii_whitespace())
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>();
        if words.len() != 2 {
            return Err("Each ladder line needs size in bp, then normalized migration".into());
        }
        points.push(CalibrationPoint {
            size_bp: num(words[0], "Ladder size")?,
            migration: num(words[1], "Ladder migration")?,
        });
    }
    let result = Calibration {
        label: "User-supplied illustrative/calibration points; no run conditions inferred".into(),
        points,
        resolution: num(resolution, "Migration resolution")?,
    };
    result.validate().map_err(|e| e.to_string())?;
    Ok(result)
}

#[component]
pub fn GelPanel(
    molecule: Memo<Molecule>,
    query_options: Memo<Vec<(usize, String)>>,
    get_query: Callback<usize, Option<Molecule>>,
    resolve_event: Callback<EventBinding, Result<Molecule, String>>,
    seeds: RwSignal<Vec<DigestLaneSeed>>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    let source = RwSignal::new(0usize);
    let prep = RwSignal::new("digest".to_string());
    let enzymes = RwSignal::new("EcoRI".to_string());
    let mass = RwSignal::new(String::new());
    let f = RwSignal::new(String::new());
    let r = RwSignal::new(String::new());
    let ft = RwSignal::new(String::new());
    let rt = RwSignal::new(String::new());
    let preset = RwSignal::new("thermo-sm0311".to_string());
    let ladder = RwSignal::new("100, 0.9\n1000, 0.5\n10000, 0.1".to_string());
    let resolution = RwSignal::new("0.02".to_string());
    let lanes = RwSignal::new(Vec::<LaneChoice>::new());
    let next_key = RwSignal::new(0u32);
    let diagnostic_indices = RwSignal::new(Vec::<usize>::new());
    let diagnostic_enzymes =
        RwSignal::new("EcoRI,BamHI,HindIII,EcoRV,SmaI,NotI,XbaI,BsaI,PstI".to_string());
    let double = RwSignal::new(true);
    let report = RwSignal::new(None::<GelEvidence>);
    let diagnostics = RwSignal::new(None::<DiagnosticReport>);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let alive = Arc::new(AtomicBool::new(true));
    {
        let alive = alive.clone();
        on_cleanup(move || alive.store(false, Ordering::Relaxed));
    }
    let previous_epoch = StoredValue::new(epoch.get_untracked());
    Effect::new(move |_| {
        let current = epoch.get();
        if previous_epoch.get_value() == current {
            return;
        }
        previous_epoch.set_value(current);
        // Open-document indices and historical event lanes belong to the old
        // workspace alike. Keep calibration/preferences, never retarget sources.
        batch(|| {
            generation.update(|g| *g = g.wrapping_add(1));
            lanes.set(Vec::new());
            diagnostic_indices.set(Vec::new());
            report.set(None);
            diagnostics.set(None);
            source.set(0);
            f.set(String::new());
            r.set(String::new());
            ft.set(String::new());
            rt.set(String::new());
            mass.set(String::new());
            seeds.update(|queued| queued.retain(|seed| seed.epoch == current));
            busy.set(false);
        });
        status.set("Workspace changed; gel sources and predictions were cleared. Add lanes from this workspace.".into());
    });
    let snapshot = move || {
        let workspace_epoch = epoch.get();
        let active = molecule.get().revision();
        let choices = lanes.get();
        let candidates = diagnostic_indices.get();
        let revisions = choices
            .iter()
            .map(|l| {
                (
                    l.key,
                    l.source.clone(),
                    resolve_lane(l, workspace_epoch, get_query, resolve_event)
                        .map(|m| m.revision()),
                )
            })
            .collect::<Vec<_>>();
        let candidate_revisions = candidates
            .iter()
            .map(|i| (*i, get_query.run(*i).map(|m| m.revision())))
            .collect::<Vec<_>>();
        // Include editable calibration/options directly so a just-completed
        // asynchronous request cannot win before the invalidation effect runs.
        (
            workspace_epoch,
            active,
            revisions,
            candidate_revisions,
            preset.get(),
            ladder.get(),
            resolution.get(),
            diagnostic_enzymes.get(),
            double.get(),
        )
    };
    let binding = Memo::new(move |_| snapshot());
    Effect::new(move |_| {
        let queued_count = seeds.with(|queued| queued.len());
        if queued_count == 0 {
            return;
        }
        if queued_count > 32
            || lanes
                .with_untracked(|current| current.len())
                .saturating_add(queued_count)
                > 32
        {
            seeds.set(Vec::new());
            status.set("Queued digest setups exceed the 32-lane limit. Existing lanes were preserved; remove lanes and add the setups again.".into());
            return;
        }
        let queued = seeds.get_untracked();
        let current_epoch = epoch.get_untracked();
        let mut additions = Vec::with_capacity(queued.len());
        let mut key = next_key.get_untracked();
        for seed in queued {
            let checked = (|| -> Result<LaneChoice, String> {
                if seed.epoch != current_epoch {
                    return Err(
                        "The queued digest setups belong to a previous workspace; add them again."
                            .into(),
                    );
                }
                if seed.name.trim().is_empty()
                    || seed.name.len() > 256
                    || seed.name.chars().any(char::is_control)
                {
                    return Err("The saved digest setup name is invalid.".into());
                }
                seed.recipe.validate().map_err(|e| e.to_string())?;
                let source = seed.recipe.source.clone();
                let original = resolve_event.run(source.clone())?;
                if original.revision() != source.revision {
                    return Err(
                        "The retained digest source revision differs from the saved setup.".into(),
                    );
                }
                Ok(LaneChoice {
                    key,
                    source: LaneSource::Historical {
                        binding: source,
                        epoch: current_epoch,
                    },
                    label: bounded_lane_label(format!(
                        "{} · {}",
                        seed.name,
                        original.name.chars().take(64).collect::<String>()
                    )),
                    setup_name: Some(seed.name.clone()),
                    preparation: Preparation::CatalogDigest {
                        recipe: seed.recipe,
                    },
                    mass_ng: None,
                })
            })();
            match checked {
                Ok(lane) => {
                    additions.push(lane);
                    key = key.wrapping_add(1);
                }
                Err(error) => {
                    seeds.set(Vec::new());
                    status.set(format!("No queued lanes were added: {error}"));
                    return;
                }
            }
        }
        batch(|| {
            seeds.set(Vec::new());
            lanes.update(|current| current.extend(additions));
            next_key.set(key);
        });
        status.set(String::new());
    });
    let run = {
        let alive = alive.clone();
        move |job: AnalysisJob, expected: Vec<String>| {
            let revision = molecule.get_untracked().revision();
            let bound = untrack(snapshot);
            let submitted_choices = lanes.get_untracked();
            let (pinned_digest_lanes, expected_calibration, expected_labels, expect_pinned) =
                match &job {
                    AnalysisJob::PredictGel {
                        lanes, calibration, ..
                    }
                    | AnalysisJob::PredictPinnedGel {
                        lanes, calibration, ..
                    } => {
                        let pinned = lanes
                            .iter()
                            .enumerate()
                            .filter_map(|(lane_index, lane)| match &lane.preparation {
                                Preparation::CatalogDigest { recipe } => Some(PinnedDigestLane {
                                    lane_index,
                                    label: lane.label.clone(),
                                    setup_name: submitted_choices
                                        .get(lane_index)
                                        .and_then(|choice| choice.setup_name.clone()),
                                    mass_ng: lane.mass_ng,
                                    recipe: recipe.clone(),
                                }),
                                _ => None,
                            })
                            .collect::<Vec<_>>();
                        let is_pinned = matches!(&job, AnalysisJob::PredictPinnedGel { .. });
                        (
                            pinned,
                            Some(calibration.clone()),
                            lanes
                                .iter()
                                .map(|lane| lane.label.clone())
                                .collect::<Vec<_>>(),
                            is_pinned,
                        )
                    }
                    _ => (Vec::new(), None, Vec::new(), false),
                };
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            busy.set(true);
            status.set("Predicting gel…".into());
            let alive = alive.clone();
            spawn_local(async move {
                let result = analysis::analyze(Request {
                    id: token,
                    revision: revision.clone(),
                    job,
                })
                .await;
                if !alive.load(Ordering::Relaxed)
                    || token != generation.get_untracked()
                    || untrack(snapshot) != bound
                {
                    return;
                }
                busy.set(false);
                match result {
                    Ok(Response {
                        id,
                        revision: returned,
                        result,
                    }) if id == token && returned == revision => match match result {
                        AnalysisResult::PinnedGel(result) if expect_pinned => {
                            AnalysisResult::Gel(result)
                        }
                        AnalysisResult::Gel(_) if expect_pinned => {
                            AnalysisResult::Error("Expected a pinned gel worker response".into())
                        }
                        AnalysisResult::PinnedGel(_) => {
                            AnalysisResult::Error("Unexpected pinned gel worker response".into())
                        }
                        result => result,
                    } {
                        AnalysisResult::Gel(result)
                            if result
                                .lanes
                                .iter()
                                .map(|l| l.source_revision.clone())
                                .collect::<Vec<_>>()
                                == expected
                                && expected_calibration.as_ref() == Some(&result.calibration)
                                && result
                                    .lanes
                                    .iter()
                                    .map(|lane| lane.label.clone())
                                    .collect::<Vec<_>>()
                                    == expected_labels =>
                        {
                            report.set(Some(GelEvidence {
                                schema_version: 2,
                                report: result,
                                pinned_digest_lanes,
                            }));
                            status.set(String::new());
                        }
                        AnalysisResult::DiagnosticDigest(result)
                            if result.source_revisions == expected =>
                        {
                            diagnostics.set(Some(result));
                            status.set(String::new());
                        }
                        AnalysisResult::Error(error) => status.set(error),
                        _ => {
                            status.set("Analysis source bindings did not match the request".into())
                        }
                    },
                    Err(error) => status.set(error),
                    _ => status.set("Unexpected gel worker response".into()),
                }
            });
        }
    };
    let add = move |_| {
        let Some(m) = get_query.run(source.get_untracked()) else {
            status.set("Choose an open source document".into());
            return;
        };
        if lanes.with_untracked(|l| l.len() >= 32) {
            status.set("At most 32 gel lanes".into());
            return;
        }
        let mass_ng = if mass.get_untracked().trim().is_empty() {
            None
        } else {
            match num::<f64>(&mass.get_untracked(), "Loaded mass") {
                Ok(v) if v.is_finite() && v > 0. && v <= 1e9 => Some(v),
                _ => {
                    status.set(
                        "Loaded mass must be positive and finite, or blank for unknown".into(),
                    );
                    return;
                }
            }
        };
        let preparation = match prep.get_untracked().as_str() {
            "uncut" => Preparation::Uncut,
            "pcr" => match Primer::new("F", &f.get_untracked(), &ft.get_untracked()).and_then(|f| {
                Primer::new("R", &r.get_untracked(), &rt.get_untracked()).map(|r| (f, r))
            }) {
                Ok((forward, reverse)) => Preparation::Pcr { forward, reverse },
                Err(error) => {
                    status.set(error.to_string());
                    return;
                }
            },
            _ => Preparation::Digest {
                enzymes: names(&enzymes.get_untracked()),
            },
        };
        let key = next_key.get_untracked();
        next_key.set(key.wrapping_add(1));
        let label = m.name.chars().take(48).collect::<String>();
        lanes.update(|lanes| {
            lanes.push(LaneChoice {
                key,
                source: LaneSource::Open(source.get_untracked()),
                label,
                setup_name: None,
                preparation,
                mass_ng,
            })
        });
    };
    let predict = {
        let run = run.clone();
        Callback::new(move |(): ()| {
            let calibration = match calibration(
                &preset.get_untracked(),
                &ladder.get_untracked(),
                &resolution.get_untracked(),
            ) {
                Ok(c) => c,
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            let inputs = lanes
                .get_untracked()
                .into_iter()
                .map(|l| {
                    resolve_lane(&l, epoch.get_untracked(), get_query, resolve_event).map(|m| {
                        LaneInput {
                            label: l.label,
                            molecule: m,
                            preparation: l.preparation,
                            mass_ng: l.mass_ng,
                        }
                    })
                })
                .collect::<Result<Vec<_>, _>>();
            match inputs {
                Ok(lanes) => {
                    let revisions = lanes.iter().map(|l| l.molecule.revision()).collect();
                    let pinned = lanes
                        .iter()
                        .any(|lane| matches!(&lane.preparation, Preparation::CatalogDigest { .. }));
                    let job = if pinned {
                        AnalysisJob::PredictPinnedGel {
                            molecule: molecule.get_untracked(),
                            lanes,
                            calibration,
                        }
                    } else {
                        AnalysisJob::PredictGel {
                            molecule: molecule.get_untracked(),
                            lanes,
                            calibration,
                        }
                    };
                    run(job, revisions);
                }
                Err(error) => status.set(error),
            }
        })
    };
    Effect::new(move |_| {
        let _ = (
            binding.get(),
            lanes.get(),
            preset.get(),
            ladder.get(),
            resolution.get(),
            diagnostic_enzymes.get(),
            double.get(),
        );
        generation.update(|g| *g = g.wrapping_add(1));
        report.set(None);
        diagnostics.set(None);
        status.set(String::new());
        busy.set(false);
        if !lanes.with_untracked(Vec::is_empty) {
            predict.run(());
        }
    });
    let diagnose = move |_| {
        let calibration = match calibration(
            &preset.get_untracked(),
            &ladder.get_untracked(),
            &resolution.get_untracked(),
        ) {
            Ok(c) => c,
            Err(e) => {
                status.set(e);
                return;
            }
        };
        let candidates = diagnostic_indices
            .get_untracked()
            .into_iter()
            .map(|i| {
                get_query
                    .run(i)
                    .ok_or_else(|| "A diagnostic source is no longer open".to_string())
            })
            .collect::<Result<Vec<_>, _>>();
        match candidates {
            Ok(candidates) => {
                let revisions = candidates.iter().map(Molecule::revision).collect();
                run(
                    AnalysisJob::DiagnosticDigests {
                        molecule: molecule.get_untracked(),
                        candidates,
                        options: DiagnosticOptions {
                            enzymes: names(&diagnostic_enzymes.get_untracked()),
                            include_double_digests: double.get_untracked(),
                            calibration,
                            ..Default::default()
                        },
                    },
                    revisions,
                );
            }
            Err(error) => status.set(error),
        }
    };
    view! {
        <style>".gel-panel textarea{font:11px/1.6 monospace}.gel-panel .gel-lane{padding:8px 0;border-bottom:1px solid #e1e7e0;font-size:12px;overflow-wrap:anywhere}.gel-panel .gel-check{display:flex;align-items:center;gap:8px}.gel-panel .gel-check input{width:auto}.gel-panel .gel-source-picker{max-height:180px;overflow:auto}.gel-panel .gel-svg{border:1px solid #dce5de}.gel-panel .gel-svg svg{display:block;width:100%;height:auto}.gel-panel .gel-table-wrap{overflow:auto}.gel-panel table{border-collapse:collapse;font-size:11px;white-space:nowrap}.gel-panel th,.gel-panel td{padding:5px;border:1px solid #e1e7e0;text-align:left}.gel-panel th{background:#f1f5f2}.gel-panel .gel-candidate{padding:10px 0;border-bottom:1px solid #e1e7e0;font-size:12px;line-height:1.6}.gel-panel ul{padding-left:18px}.gel-status{font-size:12px;line-height:1.6;overflow-wrap:anywhere}"</style>
        <div class="inspector-content gel-panel"><h2>"Predicted gel"</h2>
            <label>"DNA ladder"<select aria-label="DNA ladder" prop:value=move||preset.get() on:change=move|event|preset.set(event_target_value(&event))>{ladders::LADDERS.iter().map(|ladder|view!{<option value=ladder.id>{ladder.name}</option>}).collect_view()}<option value="custom">"Custom calibration"</option></select></label>
            {move||ladders::find(&preset.get()).map(|ladder|view!{<a class="text-tool" href=ladder.source target="_blank" rel="noopener noreferrer">{format!("{} ↗",ladder.catalog_number)}</a>})}
            <p class="helper">"Relative migration; bold ladder bands are reference bands."</p>
            <Show when=move||preset.get()=="custom"><label>"Size bp, migration (0–1)"<textarea aria-label="Gel ladder calibration" rows="4" prop:value=move||ladder.get() on:input=move|event|ladder.set(event_target_value(&event))/></label></Show>
            <details><summary>"Band resolution"</summary><label>"Migration separation (0–1)"<input aria-label="Gel migration resolution" type="number" min="0.001" max="0.2" step="0.001" prop:value=move||resolution.get() on:input=move|event|resolution.set(event_target_value(&event))/></label></details>
            {move||report.get().map(|evidence|{let result=evidence.report;let svg=gel::render_svg(&result);let for_svg=result.clone();let for_png=result.clone();let captured_generation=generation.get_untracked();let captured_epoch=epoch.get_untracked();view!{<section class="gel-result"><h3>"Predicted lanes"</h3>{match svg{Ok(svg)=>Some(view!{<div class="gel-svg" inner_html=svg/>}),Err(_)=>None}}
                {result.lanes.into_iter().map(|lane|view!{<GelLaneReport lane/>}).collect_view()}
                <details><summary>"Download gel"</summary>
                <crate::restriction::gel_export::GelPngExport report=for_png is_current=Callback::new(move|()|generation.get_untracked()==captured_generation&&epoch.get_untracked()==captured_epoch&&report.with_untracked(Option::is_some)) on_notice=Callback::new(move|notice:String|{if status.try_get_untracked().is_some(){status.set(notice);}})/>
                <button class="button secondary full" on:click=move|_|match gel::render_svg(&for_svg){Ok(svg)=>crate::io::download::download_with_completion("predicted-gel.svg","image/svg+xml",svg.as_bytes(),move|result|{if status.try_get_untracked().is_none(){return;}if let Err(e)=result {status.set(e)}}),Err(e)=>status.set(e.to_string())}>"Download gel SVG"</button>
                </details>
                <details><summary>"Prediction assumptions"</summary><ul>{result.assumptions.into_iter().map(|a|view!{<li>{a}</li>}).collect_view()}</ul></details></section>}})}
            <h3>"Add a source lane"</h3><label>"Source document"<select aria-label="Gel source document" prop:value=move||source.get().to_string() on:change=move|e|source.set(event_target_value(&e).parse().unwrap_or(0))>{move||query_options.get().into_iter().map(|(i,name)|view!{<option value=i.to_string()>{name}</option>}).collect_view()}</select></label>
            <label>"Preparation"<select aria-label="Gel preparation" prop:value=move||prep.get() on:change=move|e|prep.set(event_target_value(&e))><option value="digest">"Complete restriction digest"</option><option value="uncut">"Uncut reference"</option><option value="pcr">"Possible exact-PCR products"</option></select></label>
            <Show when=move||prep.get()=="digest"><label>"Enzymes (comma separated)"<input aria-label="Gel digest enzymes" prop:value=move||enzymes.get() on:input=move|e|enzymes.set(event_target_value(&e))/></label></Show>
            <Show when=move||prep.get()=="pcr">{[("Forward annealing","Gel forward primer",f),("Forward tail","Gel forward tail",ft),("Reverse annealing","Gel reverse primer",r),("Reverse tail","Gel reverse tail",rt)].into_iter().map(|(name,aria,value)|view!{<label>{name}<input aria-label=aria prop:value=move||value.get() on:input=move|e|value.set(event_target_value(&e))/></label>}).collect_view()}</Show>
            <label>"DNA mass (ng, optional)"<input aria-label="Gel loaded mass" type="number" prop:value=move||mass.get() on:input=move|e|mass.set(event_target_value(&e))/></label><button class="button secondary full" on:click=add>"Add gel lane"</button>
            <div class="gel-lanes"><For each=move||lanes.get() key=|l|l.key children=move|lane|{let key=lane.key;view!{<div class="gel-lane"><strong>{lane.label}</strong><p>{format!("{}{}",preparation_label(&lane.preparation),lane.mass_ng.map(|mass|format!(" · {mass} ng")).unwrap_or_default())}</p><button class="text-tool" on:click=move|_|lanes.update(|l|l.retain(|l|l.key!=key))>"Remove lane"</button></div>}}/></div>
            <button class="button primary full" disabled=move||busy.get()||lanes.with(|l|l.is_empty()) on:click=move|_|predict.run(())>"Predict gel lanes"</button><p class="gel-status" role="status">{move||status.get()}</p>
            <h3>"Find diagnostic digests"</h3><p class="helper">"Choose 2–16 documents to distinguish."</p>
            <div class="gel-source-picker">{move||query_options.get().into_iter().map(|(i,name)|view!{<label class="gel-check"><input type="checkbox" aria-label=format!("Diagnostic candidate {i}") prop:checked=move||diagnostic_indices.with(|v|v.contains(&i)) on:change=move|e|{let checked=event_target::<web_sys::HtmlInputElement>(&e).checked();diagnostic_indices.update(|v|{if checked&&!v.contains(&i){v.push(i);v.sort();}else if !checked{v.retain(|n|*n!=i);}});}/>{name}</label>}).collect_view()}</div>
            <label>"Candidate enzymes"<input aria-label="Diagnostic digest enzymes" prop:value=move||diagnostic_enzymes.get() on:input=move|e|diagnostic_enzymes.set(event_target_value(&e))/></label><label class="gel-check"><input aria-label="Diagnostic double digests" type="checkbox" prop:checked=move||double.get() on:change=move|e|double.set(event_target::<web_sys::HtmlInputElement>(&e).checked())/>"Include double digests"</label>
            <button class="button primary full" disabled=move||busy.get()||diagnostic_indices.with(|v|v.len()<2||v.len()>16) on:click=diagnose>"Rank diagnostic digests"</button>
            {move||diagnostics.get().map(|result|{let source_indices=diagnostic_indices.get_untracked();let source_labels=result.source_revisions.iter().enumerate().map(|(i,_)|format!("{}: {}",i+1,source_indices.get(i).and_then(|i|get_query.run(*i)).map(|m|m.name).unwrap_or_else(||"missing source".into()))).collect::<Vec<_>>();view!{<section class="gel-diagnostics"><h3>{format!("{} retained digest candidates",result.candidates.len())}</h3><ol class="gel-diagnostic-bindings">{source_labels.into_iter().map(|label|view!{<li>{label}</li>}).collect_view()}</ol><p>{format!("{} enzyme sets evaluated · exhaustive requested search: {}",result.evaluated_digests,result.exhaustive_search)}</p><ul>{result.warnings.into_iter().map(|w|view!{<li>{w}</li>}).collect_view()}</ul>{result.candidates.into_iter().map(|candidate|{let names=candidate.enzymes.clone();let indices=source_indices.clone();view!{<article class="gel-candidate"><strong>{candidate.enzymes.join(" + ")}</strong><p>{format!("Distinguished {} pairs · indistinguishable {} · unknown {}",candidate.distinguished_pairs.len(),candidate.indistinguishable_pairs.len(),candidate.unknown_pairs.len())}</p><p>{format!("Distinguished pairs: {}", candidate.distinguished_pairs.iter().map(|(a,b)|format!("{} / {}",a+1,b+1)).collect::<Vec<_>>().join(", "))}</p><button class="button secondary" on:click=move|_|{let mut choices=vec![];for index in &indices{if let Some(m)=get_query.run(*index){let key=next_key.get_untracked();next_key.set(key.wrapping_add(1));choices.push(LaneChoice{key,source:LaneSource::Open(*index),label:m.name.chars().take(48).collect(),setup_name:None,preparation:Preparation::Digest{enzymes:names.clone()},mass_ng:None});}}lanes.set(choices);}>"Use digest as gel lanes"</button></article>}}).collect_view()}</section>}})}
        </div>
    }
}

#[component]
fn GelLaneReport(lane: gel::LaneReport) -> impl IntoView {
    const PAGE_SIZE: usize = 200;
    let page = RwSignal::new(0usize);
    let count = lane.fragments.len();
    let title = format!(
        "{} · {} bands · {} unplaced",
        lane.label,
        lane.bands.len(),
        lane.unpositioned_fragments.len()
    );
    let preparation = lane.preparation.clone();
    let error = lane.error.clone();
    let warnings = lane.warnings.clone();
    let lane = StoredValue::new(lane);
    view! {
        <details class="gel-lane-report" open>
            <summary>{title}</summary><p>{preparation}</p>
            {error.map(|error|view!{<p role="alert">{error}</p>})}
            {(!warnings.is_empty()).then(||view!{<details><summary>"Notes"</summary><ul>{warnings.into_iter().map(|warning|view!{<li>{warning}</li>}).collect_view()}</ul></details>})}
            <div class="gel-table-wrap"><table>
                <caption>{format!("{count} fragments")}</caption>
                <thead><tr><th>"Fragment"</th><th>"Size (bp)"</th><th>"Position"</th><th>"Mass (ng)"</th></tr></thead>
                <tbody>{move||lane.with_value(|lane|lane.fragments.iter().enumerate().skip(page.get()*PAGE_SIZE).take(PAGE_SIZE).map(|(index,fragment)|{
                    let migration=fragment.migration.map(|_|"In gel".to_string()).unwrap_or_else(||match fragment.state {
                        gel::MobilityState::LinearDuplex=>"Outside ladder range".into(),
                        gel::MobilityState::CircularConformationUnknown=>"Circular migration unknown".into(),
                    });
                    view!{<tr><td>{index+1}</td><td title=format!("{} nt / {} nt",fragment.top_nt,fragment.bottom_nt)>{if fragment.size_bp.fract()==0.0{format!("{:.0}",fragment.size_bp)}else{format!("{:.1}",fragment.size_bp)}}</td><td>{migration}</td><td>{fragment.amount_ng.map(|mass|format!("{mass:.3}")).unwrap_or_else(||"unknown".into())}</td></tr>}
                }).collect_view())}</tbody>
            </table></div>
            <Show when={move || count > PAGE_SIZE}>
                <div class="method-row-actions">
                    <button class="text-tool" disabled=move||page.get()==0 on:click=move|_|page.update(|page|*page=page.saturating_sub(1))>"Previous fragments"</button>
                    <span>{move||format!("{}–{} of {count}",page.get()*PAGE_SIZE+1,((page.get()+1)*PAGE_SIZE).min(count))}</span>
                    <button class="text-tool" disabled=move|| { (page.get()+1)*PAGE_SIZE>=count } on:click=move|_|page.update(|page|*page+=1)>"Next fragments"</button>
                </div>
            </Show>
        </details>
    }
}

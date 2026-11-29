use super::model::{Draft, PositionDraft, Stamp};
use crate::platform::worker::CachedWorker;
use collagene_core::{
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::codon_library as native,
};
use collagene_model::{Alphabet, Molecule, annotations::insdc};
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
pub(crate) fn CodonLibraryPanel(
    molecule: Memo<Molecule>,
    source_identity: Memo<String>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    // The child is mounted only when the existing expandable section is opened.
    // Borrowed admission precedes the one retained source copy.
    let captured = molecule.with_untracked(|source| -> Result<Arc<Molecule>, String> {
        if source.sequence.alphabet() != Alphabet::Dna {
            return Err("Choose a DNA reference for source-bound codon mixtures.".into());
        }
        collagene_model::bounds::model_preflight(&[source]).map_err(|error| error.to_string())?;
        collagene_core::encoding::bounded_json::preflight(source, 32 << 20)
            .map_err(|error| error.to_string())?;
        Ok(Arc::new(source.clone()))
    });
    let source = match captured {
        Ok(source) => source,
        Err(error) => return view! {<p role="alert">{error}</p>}.into_any(),
    };
    let initial_identity = StoredValue::new(source_identity.get_untracked());
    let initial_epoch = epoch.get_untracked();
    let source = StoredValue::new(source);
    let draft = RwSignal::new(source.with_value(|source| Draft::new(source.sequence.len())));
    let next_id = RwSignal::new(1usize);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let evidence = RwSignal::new(None::<Arc<Evidence>>);
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<CachedWorker>>);
    let position_page = RwSignal::new(0usize);
    let oligo_page = RwSignal::new(0usize);
    let format = RwSignal::new("csv".to_string());
    let feature = RwSignal::new(String::new());
    let captured_revision = StoredValue::new(source.with_value(|source| source.revision()));
    let current_revision = Memo::new(move |_| molecule.with(Molecule::revision));
    let stale = Memo::new(move |_| {
        epoch.get() != initial_epoch
            || source_identity.get() != initial_identity.get_value()
            || current_revision.get() != captured_revision.get_value()
    });
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
    });
    Effect::new(move |_| {
        draft.with(|_| ());
        stale.get();
        generation.update(|value| *value = value.wrapping_add(1));
        evidence.set(None);
        position_page.set(0);
        oligo_page.set(0);
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        busy.set(false);
    });
    let stamp = Callback::new(move |()| -> Result<Stamp, String> {
        if stale.get_untracked() {
            return Err(
                "The source changed. Close and reopen this section to bind the new sequence."
                    .into(),
            );
        }
        Ok(Stamp {
            identity: source_identity.get_untracked(),
            revision: source.with_value(|source| source.revision()),
            epoch: epoch.get_untracked(),
            draft: draft.get_untracked(),
        })
    });
    let guard = Callback::new(move |held: Arc<Evidence>| held.stamp.validate(&stamp.run(())?));
    let inspect_alive = alive.clone();
    let assess = move |_| {
        if busy.get_untracked() {
            return;
        }
        let capture = (|| -> Result<_, String> {
            let held_stamp = stamp.run(())?;
            let request = source.with_value(|source| held_stamp.draft.request(source))?;
            let context = source
                .with_value(|source| native::revision(source, &request))
                .map_err(|error| error.to_string())?;
            let w = Rc::new(CachedWorker::new()?);
            Ok((held_stamp, request, context, w))
        })();
        let (held_stamp, request, context, w) = match capture {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let job = Request {
            id: 1,
            revision: context.clone(),
            job: AnalysisJob::AssessCodonLibrary {
                molecule: source.with_value(|source| source.as_ref().clone()),
                request,
            },
        };
        worker.set_value(Some(w.clone()));
        busy.set(true);
        evidence.set(None);
        let nonce = generation.get_untracked();
        let live = inspect_alive.clone();
        status.set("Counting finite codon sets and bounded alternatives…".into());
        spawn_local(async move {
            let response = w.ask(job).await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            busy.set(false);
            let result = (|| -> Result<Arc<Evidence>, String> {
                let report = match response?.result {
                    AnalysisResult::CodonLibrary(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected codon-library response.".into()),
                };
                report
                    .validate_binding(&context)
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
                    status.set("Finite coverage is ready. Mixture frequencies and PCR annealing are unassessed.".into());
                    evidence.set(Some(held));
                }
                Err(error) => status.set(error),
            }
        });
    };
    let use_alternative = Callback::new(move |(position, alternative): (usize, usize)| {
        let result = (|| -> Result<(), String> {
            let held = evidence
                .get_untracked()
                .ok_or("Assess the current design first.")?;
            guard.run(held.clone())?;
            let row = held
                .report
                .positions
                .get(position)
                .ok_or("Position is unavailable.")?;
            let alternative = row
                .alternatives
                .get(alternative)
                .ok_or("Alternative is unavailable.")?;
            let id = held
                .stamp
                .draft
                .positions
                .get(position)
                .ok_or("Position binding changed.")?
                .id;
            draft
                .try_update(|draft| draft.choose_alternative(id, &alternative.pattern))
                .ok_or("The library editor closed.")??;
            Ok(())
        })();
        status.set(match result {Ok(())=>"Alternative copied to this position's explicit pool. Assess again to refresh counts and oligos.".into(),Err(error)=>error});
    });
    let download_json = Callback::new(move |()| {
        let prepared = (|| -> Result<_, String> {
            let held = evidence
                .get_untracked()
                .ok_or("Assess current settings first.")?;
            guard.run(held.clone())?;
            collagene_core::encoding::bounded_json::preflight(
                &held.report,
                native::MAX_REPORT_BYTES,
            )
            .map_err(|error| error.to_string())?;
            let bytes = serde_json::to_vec(&held.report).map_err(|error| error.to_string())?;
            let artifact = crate::io::download::ExportArtifact::prepare(
                "codon-library.json",
                "application/json",
                &bytes,
            )?;
            Ok((held, artifact))
        })();
        match prepared {
            Err(error) => status.set(error),
            Ok((held, artifact)) => {
                let check = move || {
                    if status.try_get_untracked().is_none() {
                        return Err("Codon-library section closed.".into());
                    }
                    guard.run(held.clone())
                };
                let completion = check.clone();
                artifact.complete_guarded(check, move |result| {
                    if completion().is_ok() {
                        status.set(match result {
                            Ok(()) => "Codon-library report saved.".into(),
                            Err(error) => error,
                        });
                    }
                });
            }
        }
    });
    let export_alive = alive.clone();
    let export = move |_| {
        if busy.get_untracked() {
            return;
        }
        let capture = (|| -> Result<_, String> {
            let held = evidence
                .get_untracked()
                .ok_or("Assess current settings first.")?;
            guard.run(held.clone())?;
            if !matches!(&held.report.output, native::OligoOutput::Available { .. }) {
                return Err("The oligo template roster exceeds the declared output cap.".into());
            }
            let chosen = match format.get_untracked().as_str() {
                "csv" => native::ExportFormat::Csv,
                "tsv" => native::ExportFormat::Tsv,
                _ => return Err("Choose CSV or TSV.".into()),
            };
            let revision = source
                .with_value(|source| native::export_revision(source, &held.report.request, chosen))
                .map_err(|error| error.to_string())?;
            let job = Request {
                id: 2,
                revision: revision.clone(),
                job: AnalysisJob::ExportCodonLibrary {
                    molecule: source.with_value(|source| source.as_ref().clone()),
                    request: held.report.request.clone(),
                    format: chosen,
                },
            };
            let w = Rc::new(CachedWorker::new()?);
            Ok((held, revision, chosen, job, w))
        })();
        let (held, revision, chosen, job, w) = match capture {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        worker.set_value(Some(w.clone()));
        busy.set(true);
        let nonce = generation.get_untracked();
        let live = export_alive.clone();
        spawn_local(async move {
            let response = w.ask(job).await;
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            busy.set(false);
            let prepared = (|| -> Result<_, String> {
                guard.run(held.clone())?;
                let output = match response?.result {
                    AnalysisResult::CodonLibraryExport(output) => output,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected codon-library export response.".into()),
                };
                output
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if output.report_revision != held.report.report_revision || output.format != chosen
                {
                    return Err("Export belongs to another retained design.".into());
                }
                crate::io::download::ExportArtifact::prepare(
                    &output.filename,
                    &output.mime,
                    output.text.as_bytes(),
                )
            })();
            match prepared {
                Err(error) => status.set(error),
                Ok(artifact) => {
                    let check = move || {
                        if status.try_get_untracked().is_none() {
                            return Err("Codon-library section closed.".into());
                        }
                        if format.get_untracked()
                            != match chosen {
                                native::ExportFormat::Csv => "csv",
                                native::ExportFormat::Tsv => "tsv",
                            }
                        {
                            return Err("Export format changed.".into());
                        }
                        guard.run(held.clone())
                    };
                    let completion = check.clone();
                    artifact.complete_guarded(check, move |result| {
                        if completion().is_ok() {
                            status.set(match result {
                                Ok(()) => "Sequence-design oligos saved without a declared annealing domain.".into(),
                                Err(error) => error,
                            });
                        }
                    });
                }
            }
        });
    };
    let use_feature = move |_| {
        if stale.get_untracked() {
            return;
        }
        let result = source.with_value(|source| -> Result<String, String> {
            let index = feature
                .get_untracked()
                .parse::<usize>()
                .map_err(|_| "Choose a coding feature.")?;
            let selected = source
                .features
                .get(index)
                .ok_or("Feature is unavailable.")?;
            if selected.kind != "CDS" {
                return Err("Choose a CDS coordinate declaration.".into());
            }
            insdc::location_text(&selected.location).map_err(|error| error.to_string())
        });
        match result {
            Ok(location) => {
                draft.update(|draft| draft.coding = location);
                status.set("Feature coordinates copied. Declare frame, genetic code and oligo window explicitly.".into());
            }
            Err(error) => status.set(error),
        }
    };
    view! {
        <section class="codon-library">
            <p>{source.with_value(|source|format!("Source: {} · {} bases",source.name,source.sequence.len()))}</p>
            <p class="helper">"Declare the coding path, targets and oligo window. This designs sequence mixtures; it does not establish PCR annealing, expression or library recovery."</p>
            <Show when=move || stale.get()><p role="alert">"The source changed. Close and reopen this section to bind the new sequence."</p></Show>
            <fieldset disabled=move || busy.get() || stale.get()>
                <label>"Coding path (INSDC coordinates)"
                    <input maxlength="16384" placeholder="e.g. 101..400 or complement(join(801..900,1..90))"
                        prop:value=move || draft.with(|draft|draft.coding.clone())
                        on:input=move |event|draft.update(|draft|draft.coding=event_target_value(&event))/>
                </label>
                <details><summary>"Use annotation coordinates"</summary>
                    <select prop:value=move || feature.get() on:change=move |event|feature.set(event_target_value(&event))>
                        <option value="">"Choose a CDS…"</option>
                        {source.with_value(|source|source.features.iter().enumerate().filter(|(_,feature)|feature.kind=="CDS").take(100).map(|(index,feature)|view! {<option value=index.to_string()>{format!("{} · {}",index+1,feature.label().chars().take(120).collect::<String>())}</option>}).collect_view())}
                    </select>
                    <p class="helper">"Up to100 annotated CDS entries are listed. Any exact joined/reverse path may also be entered above; labels are not biological validation."</p>
                    <button class="button secondary" on:click=use_feature>"Copy selected coordinates"</button>
                </details>
                <label>"Initial coding-path bases skipped (0,1 or2)"
                    <input maxlength="1" prop:value=move || draft.with(|draft|draft.frame.clone()) on:input=move |event|draft.update(|draft|draft.frame=event_target_value(&event))/>
                </label>
                <label>"Genetic code (ordinary codons, no start recoding)"
                    <select prop:value=move || draft.with(|draft|draft.code.to_string()) on:change=move |event| {
                        if let Ok(code) = event_target_value(&event).parse::<u8>() {
                            draft.update(|draft| draft.code = code);
                        }
                    }>
                        {collagene_core::sequence::translation::genetic_codes().into_iter().map(|code|{
                            let unavailable=!code.context_dependent_stop_codons.is_empty();
                            view! {<option value=code.id.to_string() disabled=unavailable>{format!("{} · {}{}",code.id,code.name,if unavailable {" · context-dependent; unavailable"}else{""})}</option>}
                        }).collect_view()}
                    </select>
                </label>
                <h4>"Codon positions"</h4>
                <For each=move || draft.with(|draft|draft.positions.iter().map(|row|row.id).collect::<Vec<_>>()) key=|id|*id children=move |id|{
                    view! {
                        <details open>
                            <summary>{format!("Position entry {}",id+1)}</summary>
                            {position_controls(draft,id)}
                            <button class="text-tool" disabled=move || draft.with(|draft|draft.positions.len()<=1) on:click=move |_|draft.update(|draft|draft.positions.retain(|row|row.id!=id))>"Remove position"</button>
                        </details>
                    }
                }/>
                <button class="button secondary" disabled=move || draft.with(|draft|draft.positions.len()>=20) on:click=move |_|{
                    let id = next_id.get_untracked();
                    next_id.update(|value| *value += 1);
                    draft.update(|draft| {
                        let ordinal = draft.positions.len() + 1;
                        draft.positions.push(PositionDraft::new(id, ordinal));
                    });
                }>"Add position"</button>
                <details open><summary>"Actual oligo window"</summary>
                    <p class="helper">"One-based inclusive bases on the declared coding path, including any skipped frame bases. Every selected codon's3 calls must fit; fixed background must be concrete. Maximum512 bases."</p>
                    <label>"First coding-path base"<input maxlength="20" prop:value=move || draft.with(|draft|draft.window_first.clone()) on:input=move |event|draft.update(|draft|draft.window_first=event_target_value(&event))/></label>
                    <label>"Last coding-path base"<input maxlength="20" prop:value=move || draft.with(|draft|draft.window_last.clone()) on:input=move |event|draft.update(|draft|draft.window_last=event_target_value(&event))/></label>
                    <label><input type="checkbox" prop:checked=move || draft.with(|draft|draft.reverse) on:change=move |event|draft.update(|draft|draft.reverse=event_target_checked(&event))/>"Export reverse-complement oligos"</label>
                </details>
                <details><summary>"Resource limits"</summary>
                    <label>"Codon-membership / ranking work (maximum20 million)"<input maxlength="20" prop:value=move || draft.with(|draft|draft.work.clone()) on:input=move |event|draft.update(|draft|draft.work=event_target_value(&event))/></label>
                    <label>"Maximum template oligos (maximum512)"<input maxlength="20" prop:value=move || draft.with(|draft|draft.oligos.clone()) on:input=move |event|draft.update(|draft|draft.oligos=event_target_value(&event))/></label>
                </details>
                <button class="button primary" on:click=assess>"Assess finite library"</button>
            </fieldset>
            <p role="status">{move || status.get()}</p>
            {move || evidence.get().map(|held| held.render(
                position_page,oligo_page,busy,use_alternative,download_json,
            ))}
            <label>"Oligo table format"<select prop:value=move || format.get() on:change=move |event|format.set(event_target_value(&event))><option value="csv">"Spreadsheet-safe CSV"</option><option value="tsv">"Spreadsheet-safe TSV"</option></select></label>
            <button class="button secondary" disabled=move || busy.get() || evidence.with(Option::is_none) || stale.get() on:click=export>"Export mixture oligos"</button>
        </section>
    }.into_any()
}
fn position_controls(draft: RwSignal<Draft>, id: usize) -> impl IntoView {
    let value = move |field: u8| {
        draft.with(|draft| {
            draft
                .positions
                .iter()
                .find(|row| row.id == id)
                .map(|row| match field {
                    0 => row.ordinal.clone(),
                    1 => row.targets.clone(),
                    2 => row.scheme.clone(),
                    _ => row.patterns.clone(),
                })
                .unwrap_or_default()
        })
    };
    let set = Callback::new(move |(field, text): (u8, String)| {
        draft.update(|draft| {
            if let Some(row) = draft.positions.iter_mut().find(|row| row.id == id) {
                match field {
                    0 => row.ordinal = text,
                    1 => row.targets = text,
                    2 => row.scheme = text,
                    _ => row.patterns = text,
                }
            }
        })
    });
    view! {
        <label>"Codon number after skipped frame bases (starts at1)"<input maxlength="20" prop:value=move || value(0) on:input=move |event|set.run((0,event_target_value(&event)))/></label>
        <label>"Requested residues (one-letter; explicit* means stop)"<input maxlength="21" prop:value=move || value(1) on:input=move |event|set.run((1,event_target_value(&event)))/></label>
        <label>"Scheme"<select prop:value=move || value(2) on:change=move |event|set.run((2,event_target_value(&event)))><option value="nnk">"NNK"</option><option value="nns">"NNS"</option><option value="22c">"22c: NDT / VHG / TGG"</option><option value="custom">"Explicit pools"</option></select></label>
        <label>"Explicit IUPAC codon pools (1..4, separated by spaces)"<input maxlength="128" disabled=move || value(2)!="custom" prop:value=move || value(3) on:input=move |event|set.run((3,event_target_value(&event)))/></label>
    }
}

impl Evidence {
    fn render(
        &self,
        position_page: RwSignal<usize>,
        oligo_page: RwSignal<usize>,
        busy: RwSignal<bool>,
        use_alternative: Callback<(usize, usize)>,
        download_json: Callback<()>,
    ) -> AnyView {
        let totals = &self.report.totals;
        let totals_line = format!(
            "{} distinct oligo-window DNA variants · {} positionwise residue signatures · {} variants with selected-site stops",
            totals.distinct_dna,
            totals.selected_residue_signatures,
            totals.selected_stop_containing_dna
        );
        let targets_line = format!(
            "{} / {} requested residue signatures covered · {} DNA variants encode only requested residues at selected sites · {} variants with selected-site off-target residues",
            totals.covered_target_signatures,
            totals.requested_residue_signatures,
            totals.selected_target_dna,
            totals.selected_off_target_dna
        );
        let rows = self.report.positions.iter().enumerate()
            .skip(position_page.get() * 5)
            .take(5)
            .map(|(index, row)| {
                let heading = format!(
                    "Codon {} · original {} / {} · {} unique codons · {} stop codons",
                    row.intent.codon_index + 1, row.original_codon, row.original_residue,
                    row.coverage.codons.len(), row.coverage.stop_codons,
                );
                let missing = if row.coverage.missing_targets.is_empty() {
                    "none"
                } else {
                    &row.coverage.missing_targets
                };
                let extra = if row.coverage.extra_residues.is_empty() {
                    "none"
                } else {
                    &row.coverage.extra_residues
                };
                let coverage = format!(
                    "Requested {} · covered {} · missing {} · extra {} · {} duplicate pool memberships",
                    row.intent.target_residues, row.coverage.covered_targets,
                    missing, extra, row.coverage.duplicate_pool_memberships,
                );
                let calls = row.source_calls.iter().map(|call| {
                    format!("{}{}", call.position + 1, if call.reverse { "←" } else { "→" })
                }).collect::<Vec<_>>().join(", ");
                let alternatives = row.alternatives.iter().enumerate()
                    .map(|(alternative, candidate)| {
                        let label = format!(
                            "{} · {} codons · missing {} · extra {}",
                            candidate.pattern, candidate.coverage.codons.len(),
                            candidate.coverage.missing_targets.len(), candidate.coverage.extra_residues.len(),
                        );
                        view! {
                            <li>
                                <button class="text-tool"
                                    disabled=move || busy.get()
                                    on:click=move |_| use_alternative.run((index, alternative))>
                                    {label}
                                </button>
                            </li>
                        }
                    }).collect_view();
                view! {
                    <div class="codon-position-result">
                        <h4>{heading}</h4>
                        <p>{coverage}</p>
                        <small>{format!("Actual source bases: {calls}")}</small>
                        <details>
                            <summary>{format!(
                                "Single-codon alternatives · {} /3375 examined · complete {}",
                                row.alternatives_examined, row.alternatives_complete,
                            )}</summary>
                            <p class="helper">"Ordered by missing targets, extra residues, codon count and pattern text. These are single-codon alternatives, not a whole-library optimum. Choosing one changes intent and requires reassessment."</p>
                            <ul>{alternatives}</ul>
                        </details>
                    </div>
                }
            }).collect_view();

        let count = self.report.positions.len();
        let (oligos, oligo_count, refusal) = match &self.report.output {
            native::OligoOutput::Available { oligos } => {
                let rows = oligos
                    .iter()
                    .skip(oligo_page.get() * 10)
                    .take(10)
                    .map(|oligo| {
                        view! {
                            <p>
                                <strong>{oligo.name.clone()}</strong>
                                <code>{oligo.ordered_sequence.clone()}</code>
                            </p>
                        }
                    })
                    .collect_view()
                    .into_any();
                (rows, oligos.len(), String::new())
            }
            native::OligoOutput::Refused { required, limit } => (
                ().into_any(),
                0,
                format!(
                    "Counts are retained, but {required} template oligos exceed the declared output cap{limit}. No partial oligo order is exported."
                ),
            ),
        };
        let source_details = format!(
            "{} · code {} / {} · context {} · {} membership/ranking work",
            self.stamp.identity,
            self.report.code.descriptor.id,
            self.report.code.revision,
            self.report.context_revision,
            self.report.work_used
        );
        let duplicate_details = format!(
            "{} requested pool-template occurrences · {} distinct oligo templates · {} identical template occurrences merged. {} requested concrete expansion memberships include {} duplicates; these are counts, not mixture frequencies.",
            totals.requested_template_occurrences,
            totals.distinct_oligo_templates,
            totals.duplicate_template_occurrences,
            totals.requested_expansion_memberships,
            totals.duplicate_requested_expansion_memberships
        );
        let citations=self.report.sources.iter().map(|citation|view! {<p><a href=citation.url.clone() target="_blank" rel="noopener noreferrer">{citation.id.clone()}</a>{format!(" · {}",citation.locator)}</p>}).collect_view();
        view! {
                    <h4>"Finite coverage"</h4><p>{totals_line}</p><p>{targets_line}</p>{rows}
                    <button disabled=move || position_page.get()==0 on:click=move |_|position_page.update(|page|*page=page.saturating_sub(1))>"Previous positions"</button>
                    <button disabled=move || (position_page.get()+1)*5>=count on:click=move |_|position_page.update(|page|*page+=1)>"Next positions"</button>
                    <details><summary>{format!("Mixture oligos · {oligo_count} retained templates")}</summary><p>{refusal}</p>{oligos}
                        <button disabled=move || oligo_page.get()==0 on:click=move |_|oligo_page.update(|page|*page=page.saturating_sub(1))>"Previous oligos"</button>
                        <button disabled=move || (oligo_page.get()+1)*10>=oligo_count on:click=move |_|oligo_page.update(|page|*page+=1)>"Next oligos"</button>
                    </details>
                    <details><summary>"Scope and source evidence"</summary><p>{source_details}</p><p>{duplicate_details}</p><p>{native::STATEMENT}</p>{citations}</details>
                    <button class="button secondary" disabled=move || busy.get() on:click=move |_|download_json.run(())>"Download complete JSON"</button>
                }.into_any()
    }
}

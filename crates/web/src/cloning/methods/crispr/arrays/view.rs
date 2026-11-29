use super::super::{DocumentInfo, JobSlot};
use super::model::{Draft, Stamp, borrowed};
use crate::{
    io::download::ExportArtifact,
    reads::contigs::{ReadBinding, ReadNavigation},
    sources::array_references::{ReferenceCapture, SourceBinding},
};
use collagene_core::{
    material::lineage::EventBinding,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::{
        crispr::{
            ReferenceInput, arrays as native,
            design_export::{DesignKind, ExportFormat},
        },
        template::GuideBinding,
    },
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;
#[derive(Clone)]
struct Evidence {
    stamp: Stamp,
    sources: Vec<SourceBinding>,
    request: native::Request,
    report: native::Report,
}
fn chosen_format(value: &str) -> Result<ExportFormat, String> {
    match value {
        "json" => Ok(ExportFormat::Json),
        "rna" => Ok(ExportFormat::RnaFasta),
        "dna" => Ok(ExportFormat::DnaFasta),
        "csv" => Ok(ExportFormat::Csv),
        "tsv" => Ok(ExportFormat::Tsv),
        "html" => Ok(ExportFormat::Html),
        "pdf" => Ok(ExportFormat::Pdf),
        _ => Err("Choose an export format.".into()),
    }
}
#[component]
pub(crate) fn ArraysPanel(
    capture_guide: Callback<(), Result<(DocumentInfo, GuideBinding), String>>,
    capture_sources: Callback<
        ReferenceCapture,
        Result<(Vec<ReferenceInput>, native::Request), String>,
    >,
    validate_sources: Callback<Vec<SourceBinding>, Result<(), String>>,
    epoch: RwSignal<u64>,
    on_navigate: Callback<ReadNavigation>,
) -> impl IntoView {
    let draft = RwSignal::new(Draft::default());
    let profiles = StoredValue::new(native::profiles().map_err(|error| error.to_string()));
    let status = RwSignal::new(String::new());
    let report = RwSignal::new(None::<Arc<Evidence>>);
    let format = RwSignal::new("json".to_string());
    let page = RwSignal::new(0usize);
    let job = JobSlot::new();
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup_alive = alive.clone();
    on_cleanup(move || {
        cleanup_alive.store(false, Ordering::SeqCst);
        job.stop();
    });
    Effect::new(move |_| {
        let _ = (draft.get(), epoch.get());
        job.stop();
        report.set(None);
        page.set(0);
    });
    let stamp = Callback::new(move |()| Stamp {
        epoch: epoch.get_untracked(),
        draft: draft.get_untracked(),
    });
    let guard = Callback::new(move |held: Stamp| -> Result<(), String> {
        held.validate(&stamp.run(()))?;
        validate_sources.run(held.draft.bindings()?)
    });
    let add = move |_| {
        let result = capture_guide.run(()).and_then(|(source, guide)| {
            let binding = EventBinding {
                document_id: source.binding.document_id,
                event_id: source.binding.event_id,
                revision: source.binding.revision,
            };
            let mut current = draft.get_untracked();
            current.push(binding, source.name, guide)?;
            draft.set(current);
            Ok(())
        });
        status.set(result.map(|()| "Added an explicit guide occurrence. Its source event stays pinned when changing the active reference.".into()).unwrap_or_else(|error| error));
    };
    let assess_alive = alive.clone();
    let assess = move |_| {
        if job.busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let held = stamp.run(());
            let capture = held.draft.capture(&profiles.get_value()?)?;
            let bindings = capture.sources.clone();
            let (sources, request) = capture_sources.run(capture)?;
            let revision = native::revision(&borrowed(&sources), &request)
                .map_err(|error| error.to_string())?;
            let stored_request = request.clone();
            let (worker, token) = job.start()?;
            Ok::<_, String>((
                held,
                bindings,
                stored_request,
                revision.clone(),
                Request {
                    id: token,
                    revision,
                    job: AnalysisJob::AssessCrisprArray { sources, request },
                },
                worker,
                token,
            ))
        })();
        let (held, bindings, request, revision, message, worker, token) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let alive = assess_alive.clone();
        spawn_local(async move {
            let result = worker.ask(message).await;
            if !alive.load(Ordering::SeqCst) || !job.current(token) {
                return;
            }
            job.busy.set(false);
            let accepted = (|| {
                let result = super::super::response(result, token, &revision)?;
                let AnalysisResult::CrisprArray(value) = result else {
                    return Err("Unexpected array response.".into());
                };
                value
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if value.request != request {
                    return Err("Array request changed.".into());
                }
                guard.run(held.clone())?;
                Ok::<_, String>(value)
            })();
            match accepted {
                Ok(value) => {
                    let complete = value.output.is_some();
                    report.set(Some(Arc::new(Evidence {
                        stamp: held,
                        sources: bindings,
                        request,
                        report: value,
                    })));
                    status.set(if complete { "Array reference sequence assembled. Processing and activity remain unassessed." } else { "Review unresolved occurrences. No partial array was assembled." }.into());
                }
                Err(error) => status.set(error),
            }
        });
    };
    let export_alive = alive.clone();
    let export = move |_| {
        if job.busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let held = report
                .get_untracked()
                .ok_or("Assess the ordered array first.")?;
            guard.run(held.stamp.clone())?;
            let selected = chosen_format(&format.get_untracked())?;
            let capture = ReferenceCapture {
                sources: held.sources.clone(),
                request: held.request.clone(),
            };
            let (sources, request) = capture_sources.run(capture)?;
            let revision = native::export_revision(&borrowed(&sources), &request, selected)
                .map_err(|error| error.to_string())?;
            let (worker, token) = job.start()?;
            Ok::<_, String>((
                held,
                selected,
                revision.clone(),
                Request {
                    id: token,
                    revision,
                    job: AnalysisJob::ExportCrisprArray {
                        sources,
                        request,
                        format: selected,
                    },
                },
                worker,
                token,
            ))
        })();
        let (held, selected, revision, message, worker, token) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let alive = export_alive.clone();
        spawn_local(async move {
            let result = worker.ask(message).await;
            if !alive.load(Ordering::SeqCst) || !job.current(token) {
                return;
            }
            job.busy.set(false);
            let accepted = (|| {
                let result = super::super::response(result, token, &revision)?;
                let AnalysisResult::CrisprArrayExport(value) = result else {
                    return Err("Unexpected array export.".into());
                };
                value
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if value.kind != DesignKind::CrisprArray
                    || value.format != selected
                    || value.report_revision != held.report.report_revision
                {
                    return Err("Export differs from the current array evidence.".into());
                }
                guard.run(held.stamp.clone())?;
                if chosen_format(&format.get_untracked())? != selected {
                    return Err("Export format changed.".into());
                }
                ExportArtifact::prepare(&value.filename, &value.mime, &value.bytes)
            })();
            match accepted {
                Ok(artifact) => {
                    let held_stamp = held.stamp.clone();
                    let completion_stamp = held_stamp.clone();
                    artifact.complete_guarded(
                        move || {
                            if status.try_get().is_none()
                                || chosen_format(&format.get_untracked())? != selected
                            {
                                return Err("Array export is no longer current.".into());
                            }
                            guard.run(held_stamp.clone())
                        },
                        move |result| {
                            if status.try_get().is_some()
                                && guard.run(completion_stamp.clone()).is_ok()
                            {
                                status.set(
                                    result
                                        .map(|()| "Array export saved.".into())
                                        .unwrap_or_else(|error| error),
                                );
                            }
                        },
                    );
                }
                Err(error) => status.set(error),
            }
        });
    };
    let navigate = Callback::new(move |(occurrence, position): (usize, usize)| {
        if let Some(held) = report.get_untracked() {
            if guard.run(held.stamp.clone()).is_err() {
                return;
            }
            if let Some(row) = held.stamp.draft.occurrences.get(occurrence) {
                if held.report.sources.iter().any(|source| {
                    source.id
                        == crate::sources::array_references::source_id(&row.source)
                            .unwrap_or_default()
                        && position < source.length
                }) {
                    on_navigate.run(ReadNavigation {
                        binding: ReadBinding {
                            document_id: row.source.document_id.clone(),
                            event_id: row.source.event_id.clone(),
                            revision: row.source.revision.clone(),
                        },
                        call_index: position,
                        epoch: held.stamp.epoch,
                    });
                }
            }
        }
    });
    view! {
        <details class="crispr-array"><summary>"Ordered CRISPR array"</summary>
            <p class="helper">"Add the selected guide as an explicit occurrence, then set the order. Switching references keeps captured events. Only the installed AsCpf1 repeat/spacer architecture is admitted; other guides remain visible as unsupported."</p>
            <button class="button secondary" on:click=add>"Add selected guide"</button>
            <ol>{move || draft.get().occurrences.into_iter().enumerate().map(|(index, row)| {
                view! {
                    <li><strong>{format!("{} · {}", index + 1, row.source_label)}</strong>" · "<code>{row.guide.candidate.guide_sequence}</code>
                        <button class="button text" disabled={index == 0} on:click=move |_| {
                            let mut current = draft.get_untracked();
                            match current.move_to(index, index.saturating_sub(1)) {
                                Ok(()) => draft.set(current),
                                Err(error) => status.set(error),
                            }
                        }>"Move up"</button>
                        <button class="button text" disabled=move || { index + 1 >= draft.get().occurrences.len() } on:click=move |_| {
                            let mut current = draft.get_untracked();
                            match current.move_to(index, index + 1) {
                                Ok(()) => draft.set(current),
                                Err(error) => status.set(error),
                            }
                        }>"Move down"</button>
                        <button class="button text" on:click=move |_| draft.update(|current| {
                            if index < current.occurrences.len() {
                                current.occurrences.remove(index);
                            }
                        })>"Remove"</button>
                        <details><summary>"Source event"</summary><p>{format!("{} · event {} · {}", row.source.document_id, row.source.event_id, row.id)}</p></details>
                    </li>
                }
            }).collect_view()}</ol>
            {profiles.get_value().err().map(|error| view! { <p role="alert">{error}</p> })}
            <label>"Declared array architecture"<select prop:value=move || draft.get().profile_id on:change=move |event| draft.update(|draft| draft.profile_id = event_target_value(&event))>
                <option value="">"Choose a source-backed profile"</option>
                {profiles.get_value().unwrap_or_default().into_iter().map(|profile| view! { <option value=profile.pin.id.clone()>{profile.pin.id.clone()}</option> }).collect_view()}
            </select></label>
            <label>"Work limit"<input maxlength="20" prop:value=move || draft.get().max_work on:input=move |event| draft.update(|draft| draft.max_work = event_target_value(&event))/></label>
            <button class="button secondary" disabled=move || job.busy.get() || draft.get().occurrences.is_empty() on:click=assess>"Assess ordered array"</button>
            <button class="button secondary" disabled=move || !job.busy.get() on:click=move |_| {
                job.stop();
                status.set("Array computation cancelled.".into());
            }>"Cancel"</button>
            <p role="status">{move || status.get()}</p>
            {move || report.get().map(|evidence| view! { <ArrayEvidence evidence page navigate/> })}
            <label>"Export"<select prop:value=move || format.get() on:change=move |event| format.set(event_target_value(&event))>
                <option value="json">"Full JSON evidence"</option>
                <option value="rna">"RNA FASTA"</option>
                <option value="dna">"DNA encoding FASTA"</option>
                <option value="csv">"DNA sequence-design CSV"</option>
                <option value="tsv">"DNA sequence-design TSV"</option>
                <option value="html">"Printable HTML"</option>
                <option value="pdf">"PDF"</option>
            </select></label>
            <button class="button secondary" disabled=move || job.busy.get() || report.get().is_none() on:click=export>"Export array design"</button>
            <p class="helper">"Without a complete sequence, only JSON, HTML and PDF diagnostics can be exported. No promoter, terminator, vector or physical material is inferred."</p>
        </details>
    }
}
#[component]
fn ArrayEvidence(
    evidence: Arc<Evidence>,
    page: RwSignal<usize>,
    navigate: Callback<(usize, usize)>,
) -> impl IntoView {
    let report = &evidence.report;
    let rows = StoredValue::new(report.rows.clone());
    let total = report.rows.len();
    let output = StoredValue::new(report.output.clone());
    view! {
        <p>{report.statement.clone()}</p>
        <p>{format!("{} ordered occurrences · {} source events · native work {}", report.rows.len(), report.sources.len(), report.work_used)}</p>
        {move || rows.with_value(|rows| rows.iter().skip(page.get() * 20).take(20).map(|row| {
            let state = match row.state {
                native::State::Ready => "Ready reference spacer",
                native::State::Unsupported => "Unsupported geometry",
                native::State::Unresolved => "Unresolved calls or filters",
            };
            view! { <p>{format!("{} · {} · {state}. {}", row.index + 1, row.occurrence_id, row.message.as_deref().unwrap_or("Processing activity unassessed."))}</p> }
        }).collect_view())}
        <button class="button text" disabled=move || page.get() == 0 on:click=move |_| page.update(|page| *page = page.saturating_sub(1))>"Previous occurrences"</button>
        <button class="button text" disabled=move || { (page.get() + 1) * 20 >= total } on:click=move |_| page.update(|page| *page += 1)>"Next occurrences"</button>
        <details><summary>"RNA components and source calls"</summary>
            {move || output.with_value(|value| match value {
                None => view! { <p>"No complete array sequence. All original occurrences remain in the review above."</p> }.into_any(),
                Some(output) => output.components.iter().filter(|component| component.occurrence_index / 20 == page.get()).map(|component| {
                    let profile_literal = component.source_calls.is_empty();
                    view! {
                        <p>{format!("Occurrence {} · {:?} · RNA {}–{}", component.occurrence_index + 1, component.kind, component.start + 1, component.end)}" · "<code>{output.rna[component.start..component.end].to_string()}</code></p>
                        <details><summary>"Source positions"</summary>
                            {component.source_calls.iter().map(|call| view! {
                                <button class="button text" on:click={
                                    let occurrence = component.occurrence_index;
                                    let position = call.position;
                                    move |_| navigate.run((occurrence, position))
                                }>{format!("Base {}{}", call.position + 1, if call.reverse { " reverse" } else { "" })}</button>
                            }).collect_view()}
                            <Show when=move || profile_literal><p>"Profile-literal repeat; no source DNA position."</p></Show>
                        </details>
                    }
                }).collect_view().into_any(),
            })}
            <p>{format!("Profile {} · {} · repeat {} · terminal repeat {:?}", report.profile.pin.id, report.profile.pin.revision, report.profile.repeat_rna, report.profile.terminal_repeat)}</p>
            {report.profile.citations.iter().map(|citation| view! { <p><a href=citation.url.clone() target="_blank" rel="noopener noreferrer">{citation.locator.clone()}</a>" · "{citation.scope.clone()}</p> }).collect_view()}
        </details>
    }
}

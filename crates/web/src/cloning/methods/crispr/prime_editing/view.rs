use super::super::{DocumentInfo, JobSlot};
use super::model::{Form, Stamp};
use crate::{
    io::download::ExportArtifact,
    reads::contigs::{ReadBinding, ReadNavigation},
};
use collagene_core::{
    material::lineage::EventBinding,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::{
        crispr::{
            GuideCandidate, GuideOptions,
            design_export::{DesignKind, ExportFormat},
            prime_editing as native,
        },
        literal_edit::Edit,
        template::GuideBinding,
    },
};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;
#[derive(Clone)]
struct Evidence {
    stamp: Stamp,
    report: native::Report,
}
fn format(value: &str) -> Result<ExportFormat, String> {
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
fn event(info: &DocumentInfo) -> EventBinding {
    EventBinding {
        document_id: info.binding.document_id.clone(),
        event_id: info.binding.event_id.clone(),
        revision: info.binding.revision.clone(),
    }
}
#[component]
pub(crate) fn PrimeEditingPanel(
    source: Memo<DocumentInfo>,
    target: Memo<Option<DocumentInfo>>,
    options: Memo<Result<GuideOptions, String>>,
    guide: Memo<Option<GuideCandidate>>,
    edit: Memo<Result<Edit, String>>,
    get_document: Callback<String, Option<Molecule>>,
    epoch: RwSignal<u64>,
    on_navigate: Callback<ReadNavigation>,
) -> impl IntoView {
    let form = RwSignal::new(Form::default());
    let profiles = StoredValue::new(native::profiles().map_err(|error| error.to_string()));
    let report = RwSignal::new(None::<Arc<Evidence>>);
    let status = RwSignal::new(String::new());
    let selected_format = RwSignal::new("rna".to_string());
    let page = RwSignal::new(0usize);
    let job = JobSlot::new();
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup_alive = alive.clone();
    on_cleanup(move || {
        cleanup_alive.store(false, Ordering::SeqCst);
        job.stop();
    });
    Effect::new(move |_| {
        let _ = (
            source.get(),
            target.get(),
            options.get(),
            guide.get(),
            edit.get(),
            epoch.get(),
            form.get(),
        );
        job.stop();
        report.set(None);
        page.set(0);
    });
    let capture = Callback::new(move |()| -> Result<Stamp, String> {
        let source = source.get_untracked();
        let target = target
            .get_untracked()
            .ok_or("Choose an independent target below.")?;
        let candidate = guide
            .get_untracked()
            .filter(|candidate| candidate.passes_filters)
            .ok_or("Select an eligible guide first.")?;
        Ok(Stamp {
            source: event(&source),
            target: event(&target),
            epoch: epoch.get_untracked(),
            guide: GuideBinding {
                options: options.get_untracked()?,
                candidate,
            },
            edit: edit.get_untracked()?,
            form: form.get_untracked(),
        })
    });
    let guard = Callback::new(move |stamp: Stamp| -> Result<(), String> {
        stamp.validate(&capture.run(())?)
    });
    let resolve = Callback::new(
        move |stamp: Stamp| -> Result<(Molecule, Molecule, native::Request), String> {
            guard.run(stamp.clone())?;
            let source = get_document
                .run(stamp.source.document_id.clone())
                .ok_or("Source is no longer open.")?;
            let target = get_document
                .run(stamp.target.document_id.clone())
                .ok_or("Target is no longer open.")?;
            if source.revision() != stamp.source.revision
                || target.revision() != stamp.target.revision
            {
                return Err("A captured source changed.".into());
            }
            let request = stamp.request(&profiles.get_value()?)?;
            request
                .preflight(&source, &target)
                .map_err(|error| error.to_string())?;
            Ok((source, target, request))
        },
    );
    let assess_alive = alive.clone();
    let assess = move |_| {
        if job.busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let stamp = capture.run(())?;
            let (source, target, request) = resolve.run(stamp.clone())?;
            let revision =
                native::revision(&source, &target, &request).map_err(|error| error.to_string())?;
            let (worker, token) = job.start()?;
            Ok::<_, String>((
                stamp,
                revision.clone(),
                Request {
                    id: token,
                    revision,
                    job: AnalysisJob::AssessPrimeEdit {
                        source,
                        target,
                        request,
                    },
                },
                worker,
                token,
            ))
        })();
        let (stamp, revision, request, worker, token) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let alive = assess_alive.clone();
        spawn_local(async move {
            let result = worker.ask(request).await;
            if !alive.load(Ordering::SeqCst) || !job.current(token) {
                return;
            }
            job.busy.set(false);
            let accepted = (|| {
                let result = super::super::response(result, token, &revision)?;
                let AnalysisResult::PrimeEdit(value) = result else {
                    return Err("Unexpected prime-guide response.".into());
                };
                value
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                guard.run(stamp.clone())?;
                Ok::<_, String>(value)
            })();
            match accepted {
                Ok(value) => {
                    report.set(Some(Arc::new(Evidence {
                        stamp,
                        report: value,
                    })));
                    status.set(
                        "Literal prime-guide sequence assessed. Review each check below.".into(),
                    );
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
                .ok_or("Assess a prime guide first.")?;
            guard.run(held.stamp.clone())?;
            let (source, target, request) = resolve.run(held.stamp.clone())?;
            let chosen = format(&selected_format.get_untracked())?;
            let revision = native::export_revision(&source, &target, &request, chosen)
                .map_err(|error| error.to_string())?;
            let (worker, token) = job.start()?;
            Ok::<_, String>((
                held,
                chosen,
                revision.clone(),
                Request {
                    id: token,
                    revision,
                    job: AnalysisJob::ExportPrimeEdit {
                        source,
                        target,
                        request,
                        format: chosen,
                    },
                },
                worker,
                token,
            ))
        })();
        let (held, chosen, revision, request, worker, token) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let alive = export_alive.clone();
        spawn_local(async move {
            let result = worker.ask(request).await;
            if !alive.load(Ordering::SeqCst) || !job.current(token) {
                return;
            }
            job.busy.set(false);
            let accepted = (|| {
                let result = super::super::response(result, token, &revision)?;
                let AnalysisResult::PrimeEditExport(value) = result else {
                    return Err("Unexpected prime-guide export.".into());
                };
                value
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if value.kind != DesignKind::PrimeGuide
                    || value.report_revision != held.report.report_revision
                    || value.format != chosen
                {
                    return Err("Export no longer matches this prime guide.".into());
                }
                guard.run(held.stamp.clone())?;
                if format(&selected_format.get_untracked())? != chosen {
                    return Err("The export format changed.".into());
                }
                ExportArtifact::prepare(&value.filename, &value.mime, &value.bytes)
            })();
            match accepted {
                Ok(artifact) => {
                    let stamp = held.stamp.clone();
                    let completion_stamp = stamp.clone();
                    artifact.complete_guarded(
                        move || {
                            if status.try_get().is_none()
                                || format(&selected_format.get_untracked())? != chosen
                            {
                                return Err("Prime-guide export is no longer current.".into());
                            }
                            guard.run(stamp.clone())
                        },
                        move |result| {
                            if status.try_get().is_some()
                                && guard.run(completion_stamp.clone()).is_ok()
                            {
                                status.set(
                                    result
                                        .map(|()| "Prime-guide export saved.".into())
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
    let navigate = Callback::new(move |position: usize| {
        if let Some(held) = report.get_untracked() {
            if guard.run(held.stamp.clone()).is_ok() && position < held.report.source.length {
                on_navigate.run(ReadNavigation {
                    binding: ReadBinding {
                        document_id: held.stamp.source.document_id.clone(),
                        event_id: held.stamp.source.event_id.clone(),
                        revision: held.stamp.source.revision.clone(),
                    },
                    call_index: position,
                    epoch: held.stamp.epoch,
                });
            }
        }
    });
    view! {
        <details class="crispr-prime-guide"><summary>"Prime-guide sequence design"</summary>
            <p class="helper">"Uses the selected guide, independent target and literal edit below. Choose explicit lengths; this checks reference sequence geometry, not cellular editing or efficiency."</p>
            {profiles.get_value().err().map(|error| view! { <p role="alert">{error}</p> })}
            <label>"Reference profile"<select prop:value=move || form.get().profile_id on:change=move |event| form.update(|form| form.profile_id = event_target_value(&event))>
                <option value="">"Choose a source-backed profile"</option>
                {profiles.get_value().unwrap_or_default().into_iter().map(|profile| view! { <option value=profile.pin.id.clone()>{profile.pin.id.clone()}</option> }).collect_view()}
            </select></label>
            <div class="crispr-options">
                <label>"PBS bases"<input maxlength="20" prop:value=move || form.get().pbs on:input=move |event| form.update(|form| form.pbs = event_target_value(&event))/></label>
                <label>"RTT bases"<input maxlength="20" prop:value=move || form.get().rtt on:input=move |event| form.update(|form| form.rtt = event_target_value(&event))/></label>
                <label>"Post-edit homology bases"<input maxlength="20" prop:value=move || form.get().homology on:input=move |event| form.update(|form| form.homology = event_target_value(&event))/></label>
                <label>"Work limit"<input maxlength="20" prop:value=move || form.get().max_work on:input=move |event| form.update(|form| form.max_work = event_target_value(&event))/></label>
            </div>
            <button class="button secondary" disabled=move || job.busy.get() || guide.get().is_none() || target.get().is_none() on:click=assess>"Assess prime guide"</button>
            <button class="button secondary" disabled=move || !job.busy.get() on:click=move |_| {
                job.stop();
                status.set("Prime-guide computation cancelled.".into());
            }>"Cancel"</button>
            <p role="status">{move || status.get()}</p>
            {move || report.get().map(|held| view! { <PrimeEvidence evidence=held page navigate/> })}
            <label>"Export"<select prop:value=move || selected_format.get() on:change=move |event| selected_format.set(event_target_value(&event))>
                <option value="rna">"RNA FASTA"</option>
                <option value="dna">"DNA encoding FASTA"</option>
                <option value="csv">"DNA sequence-design CSV"</option>
                <option value="tsv">"DNA sequence-design TSV"</option>
                <option value="json">"Full JSON evidence"</option>
                <option value="html">"Printable HTML"</option>
                <option value="pdf">"PDF"</option>
            </select></label>
            <button class="button secondary" disabled=move || job.busy.get() || report.get().is_none() on:click=export>"Export prime guide"</button>
        </details>
    }
}
#[component]
fn PrimeEvidence(
    evidence: Arc<Evidence>,
    page: RwSignal<usize>,
    navigate: Callback<usize>,
) -> impl IntoView {
    let report = &evidence.report;
    let rows = report
        .components
        .iter()
        .flat_map(|component| {
            component
                .origins
                .iter()
                .enumerate()
                .map(move |(index, origin)| {
                    (
                        component.start + index,
                        format!("{:?}", component.kind),
                        origin.clone(),
                    )
                })
        })
        .collect::<Vec<_>>();
    let rows = StoredValue::new(rows);
    let length = report.rna.len();
    let checks = &report.checks;
    view! {
        <p>{format!("Declared nick: {:?}, stored boundary {}, primer 3′ source base {}.", report.nick.strand, report.nick.stored_boundary, report.nick.primer_three_prime_position + 1)}<button class="button text" on:click={
                let position = report.nick.primer_three_prime_position;
                move |_| navigate.run(position)
            }>"Show source base"</button></p>
        <p>"RNA order: spacer → scaffold → RTT → PBS (5′→3′)."</p>
        <dl>{report.components.iter().map(|component| view! { <dt>{format!("{:?} · RNA {}–{}", component.kind, component.start + 1, component.end)}</dt><dd><code>{report.rna[component.start..component.end].to_string()}</code></dd> }).collect_view()}</dl>
        <ul><li>{format!("PBS complement: {}", checks.pbs_complement_matches)}</li>
            <li>{format!("RTT reverse transcription: {}", checks.rtt_reverse_transcription_matches)}</li>
            <li>{format!("Entire literal edit covered: {}", checks.entire_edit_covered)}</li>
            <li>{format!("Post-edit homology: {}", checks.post_edit_homology_matches)}</li>
            <li>{format!("Independent target matches: {}", checks.intended_target_matches)}</li></ul>
        <p class="helper">{report.statement.clone()}</p>
        <details><summary>"Source positions and evidence"</summary>
            <p>{format!("Source event {} · target event {} · profile {}", evidence.stamp.source.event_id, evidence.stamp.target.event_id, report.profile.pin.revision)}</p>
            {move || rows.with_value(|rows| rows.iter().skip(page.get() * 20).take(20).map(|(index, kind, origin)| {
                let label = format!("RNA {} · {kind} · ", index + 1);
                match origin {
                    native::Origin::SourceCall { position, reverse } => view! { <p>{format!("{label}source base {}{}", position + 1, if *reverse { " (reverse complement)" } else { "" })}<button class="button text" on:click={
                        let position = *position;
                        move |_| navigate.run(position)
                    }>"Show"</button></p> }.into_any(),
                    native::Origin::Replacement { offset, reverse } => view! { <p>{format!("{label}literal replacement offset {offset}, reverse {reverse}")}</p> }.into_any(),
                    native::Origin::ProfileScaffold { offset } => view! { <p>{format!("{label}profile scaffold offset {offset}")}</p> }.into_any(),
                }
            }).collect_view())}
            <button class="button text" disabled=move || page.get() == 0 on:click=move |_| page.update(|value| *value = value.saturating_sub(1))>"Previous positions"</button>
            <button class="button text" disabled=move || { (page.get() + 1) * 20 >= length } on:click=move |_| page.update(|value| *value += 1)>"Next positions"</button>
            {report.profile.citations.iter().map(|citation| view! { <p><a href=citation.url.clone() target="_blank" rel="noopener noreferrer">{citation.locator.clone()}</a>" · "{citation.scope.clone()}</p> }).collect_view()}
        </details>
    }
}

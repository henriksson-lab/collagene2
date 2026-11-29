//! Read-only codon inspector over a freshly reconstructed retained translation.
use crate::platform::worker::CachedWorker;
use collagene_core::{
    documents::workspace::Workspace,
    protein::antibody_export::Scope,
    protocol::{
        request::Request as WorkerRequest,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::translation_reference::linked as native,
};
use leptos::prelude::*;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

#[component]
pub(crate) fn LinkedTranslation(
    candidate: RwSignal<usize>,
    scope: RwSignal<Scope>,
    disabled: Signal<bool>,
    prepare: Callback<(usize, Scope), Result<(Workspace, native::Request), String>>,
    epoch: RwSignal<u64>,
    on_source: Option<
        Callback<
            (
                collagene_core::material::lineage::EventBinding,
                Option<Vec<(usize, usize)>>,
            ),
            Result<(), String>,
        >,
    >,
) -> impl IntoView {
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let report = RwSignal::new(None::<Arc<native::Report>>);
    let page = RwSignal::new(0usize);
    let worker = StoredValue::new_local(None::<Rc<CachedWorker>>);
    let alive = Arc::new(AtomicBool::new(true));
    Effect::new(move |_| {
        let _ = (epoch.get(), candidate.get(), scope.get(), disabled.get());
        generation.update(|token| *token = token.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        busy.set(false);
        report.set(None);
        page.set(0);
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
    let run = Callback::new(move |format: Option<native::Format>| {
        if busy.get_untracked() || disabled.get_untracked() {
            return;
        }
        let selected = (candidate.get_untracked(), scope.get_untracked());
        let prepared = (|| {
            let (workspace, request) = prepare.run(selected)?;
            let revision = match &format {
                Some(format) => native::export_revision(&workspace, &request, format.clone()),
                None => native::revision(&workspace, &request),
            }
            .map_err(|error| error.to_string())?;
            Ok::<_, String>((workspace, request, revision))
        })();
        let (workspace, request, revision) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let fresh_worker = match CachedWorker::new() {
            Ok(value) => Rc::new(value),
            Err(error) => {
                status.set(error);
                return;
            }
        };
        worker.set_value(Some(fresh_worker.clone()));
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        let captured_epoch = epoch.get_untracked();
        busy.set(true);
        status.set("Reconstructing the retained translation and exact source codons…".into());
        let job = match format {
            Some(format) => AnalysisJob::ExportLinkedTranslation {
                workspace,
                request: request.clone(),
                format,
            },
            None => AnalysisJob::InspectLinkedTranslation {
                workspace,
                request: request.clone(),
            },
        };
        let alive = alive.clone();
        wasm_bindgen_futures::spawn_local(async move {
            let response = fresh_worker
                .ask(WorkerRequest {
                    id: token,
                    revision: revision.clone(),
                    job,
                })
                .await;
            fresh_worker.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            busy.set(false);
            worker.set_value(None);
            let result = (|| {
                if epoch.get_untracked() != captured_epoch
                    || disabled.get_untracked()
                    || (candidate.get_untracked(), scope.get_untracked()) != selected
                {
                    return Err("Source or selected interval changed; inspect again.".to_string());
                }
                let (_, current_request) = prepare.run(selected)?;
                if current_request != request {
                    return Err("The current antibody region changed; inspect again.".into());
                }
                let response = response?;
                if response.revision != revision {
                    return Err("Unexpected linked translation context.".into());
                }
                match response.result {
                    AnalysisResult::LinkedTranslation(value) => {
                        value
                            .validate_binding(&revision)
                            .map_err(|error| error.to_string())?;
                        report.set(Some(Arc::new(value)));
                        page.set(0);
                        status.set("Exact retained-source codons shown. Biological interpretation remains conditional.".into());
                    }
                    AnalysisResult::LinkedTranslationExport(value) => {
                        value
                            .validate_binding(&revision)
                            .map_err(|error| error.to_string())?;
                        crate::io::download::download_with_completion(
                            &value.filename,
                            &value.mime,
                            &value.bytes,
                            move |result| {
                                if status.try_get_untracked().is_some() {
                                    status.set(match result {
                                        Ok(()) => "Linked nucleotide export prepared.".into(),
                                        Err(error) => error,
                                    });
                                }
                            },
                        );
                    }
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected linked translation response.".into()),
                }
                Ok(())
            })();
            if let Err(error) = result {
                status.set(error);
            }
        });
    });
    let navigate = move |_| {
        let result = (|| {
            let value = report
                .get_untracked()
                .ok_or("Inspect the selected codons first.")?;
            let (_, current) = prepare.run((candidate.get_untracked(), scope.get_untracked()))?;
            if current.protein != value.protein
                || !current
                    .intervals
                    .iter()
                    .eq(value.intervals.iter().map(|interval| &interval.interval))
            {
                return Err("The current source or interval changed; inspect again.".to_string());
            }
            let spans = value.source_spans().map_err(|error| error.to_string())?;
            on_source
                .ok_or("Source navigation is unavailable.")?
                .run((value.source.clone(), Some(spans)))
        })();
        if let Err(error) = result {
            status.set(error);
        }
    };
    view! {
        <details>
            <summary>"Linked nucleotide codons"</summary>
            <p class="helper">"Requires the exact retained native translation source and policy. Protein-only imports, changed proteins and unavailable ancestry cannot acquire nucleotide coordinates. CDS terminal stops and frame/trailing bases are reported separately."</p>
            <button class="button secondary full" disabled=move || disabled.get() || busy.get() on:click=move |_|run.run(None)>"Inspect selected region codons"</button>
            <button class="text-tool" disabled=move || disabled.get() || busy.get() on:click=move |_|run.run(Some(native::Format::CodonsTsv))>"Download codons (TSV)"</button>
            <button class="text-tool" disabled=move || disabled.get() || busy.get() on:click=move |_|run.run(Some(native::Format::NucleotideFasta))>"Download coding calls (FASTA)"</button>
            <button class="text-tool" disabled=move ||disabled.get() || busy.get() || report.with(Option::is_none) || on_source.is_none() on:click=navigate>"View mapped source calls"</button>
            <p class="helper" role="status">{move ||status.get()}</p>
            {move || report.get().map(|report| {
                let start = page.get().saturating_mul(30);
                let rows = report.intervals.iter().flat_map(|interval|interval.codons.iter()).skip(start).take(30).map(|row| {
                    let coordinates = row.calls.iter().map(|call|format!("{}{}", call.source_index + 1, if call.reverse { "−" } else { "+" })).collect::<Vec<_>>().join(", ");
                    view! { <tr><td>{row.protein_index + 1}</td><td>{row.amino_acid.to_string()}</td><td>{row.codon.clone()}</td><td>{coordinates}</td></tr> }
                }).collect_view();
                let count = report.intervals.iter().map(|interval|interval.codons.len()).sum::<usize>();
                view! {
                    <p class="helper">{format!("Source event {} · frame skip {} · trailing bases {} · CDS terminal stop omitted {}. Coordinates below are one-based actual source calls; − denotes reverse complementation.", report.source.event_id, report.options.frame, report.trailing_bases, report.terminal_stop_omitted)}</p>
                    <table><thead><tr><th>"Residue"</th><th>"AA"</th><th>"Codon"</th><th>"Source calls"</th></tr></thead><tbody>{rows}</tbody></table>
                    <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|p|*p=p.saturating_sub(1))>"Previous codons"</button>
                    <button class="text-tool" disabled=move ||(page.get()+1)*30>=count on:click=move |_|page.update(|p|*p+=1)>"Next codons"</button>
                }
            })}
        </details>
    }
}

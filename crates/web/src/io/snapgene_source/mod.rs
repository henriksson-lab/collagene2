//! Read-only imported-source records; explicit copies are ordinary DNA references.
mod view;
use super::download::ExportArtifact;
use crate::platform::analysis::NativeAnalysisSession;
use collagene_core::{
    formats::{
        oligos::Delimiter,
        sequence::ImportReport,
        snapgene::inspection::{self, Inspection, ReferenceTopology},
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
use wasm_bindgen_futures::spawn_local;

#[component]
pub fn SnapGeneSourceInspector(
    snapshot: Callback<(), Result<Molecule, String>>,
    guard: Callback<(), Result<(), String>>,
    on_import: Callback<ImportReport, Result<(), String>>,
) -> impl IntoView {
    let report = RwSignal::new(None::<Arc<Inspection>>);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let alive = Arc::new(AtomicBool::new(true));
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(w) = worker.get_value() {
            w.close();
        }
    });
    let inspect = {
        let alive = alive.clone();
        move |_| {
            if busy.get_untracked() {
                return;
            }
            report.set(None);
            let prepared = (|| {
                guard.run(())?;
                let source = snapshot.run(())?;
                let revision = inspection::revision(&source).map_err(|e| e.to_string())?;
                let current = Rc::new(NativeAnalysisSession::new()?);
                worker.set_value(Some(current.clone()));
                Ok::<_, String>((source, revision, current))
            })();
            let (source, revision, current) = match prepared {
                Ok(value) => value,
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            busy.set(true);
            status.set("Reading original source…".into());
            let alive = alive.clone();
            spawn_local(async move {
                let result = current
                    .ask(Request {
                        id: 1,
                        revision: revision.clone(),
                        job: AnalysisJob::InspectSnapGeneSource { molecule: source },
                    })
                    .await;
                if !alive.load(Ordering::Relaxed) {
                    return;
                }
                busy.set(false);
                let result = (|| {
                    guard.run(())?;
                    let now = snapshot.run(())?;
                    if inspection::revision(&now).map_err(|e| e.to_string())? != revision {
                        return Err("The source document changed. Read it again.".into());
                    }
                    let response = result?;
                    let AnalysisResult::SnapGeneSourceEvidence(value) = response.result else {
                        return Err("Unexpected source inspection response.".into());
                    };
                    value
                        .validate_binding(&revision)
                        .map_err(|e| e.to_string())?;
                    Ok::<_, String>(value)
                })();
                match result {
                    Ok(value) => {
                        report.set(Some(Arc::new(value)));
                        status.set(String::new());
                    }
                    Err(e) => status.set(e),
                }
            });
        }
    };
    let checked = Callback::new(move |()| {
        guard.run(())?;
        let value = report
            .get_untracked()
            .ok_or("Read the original source first.")?;
        value
            .validate_request(&snapshot.run(())?)
            .map_err(|e| e.to_string())?;
        Ok::<_, String>(value)
    });
    let save = {
        let alive = alive.clone();
        Callback::new(move |(name, text): (String, String)| {
            let expected = match checked.run(()) {
                Ok(value) => value.context_revision.clone(),
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            let artifact =
                match ExportArtifact::prepare(&name, "text/plain;charset=utf-8", text.as_bytes()) {
                    Ok(a) => a,
                    Err(e) => {
                        status.set(e);
                        return;
                    }
                };
            let alive = alive.clone();
            spawn_local(async move {
                let saved = artifact
                    .save(|| {
                        if !alive.load(Ordering::Relaxed) {
                            return Err("Source details closed.".into());
                        }
                        let current = checked.run(())?;
                        if current.context_revision != expected {
                            return Err("Source changed before saving.".into());
                        }
                        Ok(())
                    })
                    .await;
                if alive.load(Ordering::Relaxed) {
                    if let Err(e) = saved {
                        status.set(e);
                    }
                }
            });
        })
    };
    let primers = Callback::new(move |tab: bool| {
        let result = (|| {
            let value = checked.run(())?;
            let exported = value
                .primer_table(if tab {
                    Delimiter::Tab
                } else {
                    Delimiter::Comma
                })
                .map_err(|e| e.to_string())?;
            Ok::<_, String>(exported.text)
        })();
        match result {
            Ok(text) => save.run((
                if tab {
                    "source-oligos.tsv"
                } else {
                    "source-oligos.csv"
                }
                .into(),
                text,
            )),
            Err(e) => status.set(e),
        }
    });
    let fasta = Callback::new(move |index: usize| {
        let result = checked
            .run(())
            .and_then(|value| value.snapshot_fasta(index).map_err(|e| e.to_string()));
        match result {
            Ok(text) => save.run(("source-snapshot.fasta".into(), text)),
            Err(e) => status.set(e),
        }
    });
    let copy_alive = alive.clone();
    let copy = Callback::new(move |(index, topology): (usize, ReferenceTopology)| {
        let result = checked.run(()).and_then(|value| {
            value
                .snapshot_reference(index, topology)
                .map_err(|e| e.to_string())
        });
        let result = match result {
            Ok(imported) => on_import.run(imported),
            Err(e) => Err(e),
        };
        // Host import may synchronously navigate/dispose this source panel.
        if let Err(e) = result {
            if copy_alive.load(Ordering::Relaxed) {
                status.set(e);
            }
        }
    });
    view! {<section>
        <h3>"Original SnapGene source"</h3>
        <p>"Imported oligos and recorded history are source information. They do not verify PCR, experimental success or physical material."</p>
        <button disabled=move||busy.get() on:click=inspect>"Read original source"</button>
        <p role="status">{move||status.get()}</p>
        {move||report.get().map(|value|view!{<view::SourceRecords report=value primers=primers fasta=fasta copy=copy/>})}
    </section>}
}

use super::{
    details::RouteDetails,
    model::{self, Capture},
};
use crate::{io::download::ExportArtifact, platform::worker::CachedWorker};
use collagene_core::{
    documents::workspace::Workspace,
    material::{route, run::MaterialSelection},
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
    capture: Arc<Capture>,
    report: Arc<route::Report>,
}
#[component]
pub(crate) fn AssemblyRoutePanel(
    root: Memo<Option<MaterialSelection>>,
    epoch: RwSignal<u64>,
    snapshot: Callback<(), Result<Workspace, String>>,
    locked: Memo<bool>,
) -> impl IntoView {
    let pending = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let evidence = RwSignal::new(None::<Arc<Evidence>>);
    let status = RwSignal::new(String::new());
    let active = StoredValue::new_local(None::<Rc<CachedWorker>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cancel = Callback::new(move |()| {
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(worker) = active.get_value() {
            worker.close();
        }
        active.set_value(None);
        pending.set(false);
        evidence.set(None);
    });
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        cancel.run(());
    });
    Effect::new(move |_| {
        let _ = root.get();
        let _ = epoch.get();
        cancel.run(());
        status.set(String::new());
    });
    let current = Callback::new(move |saved: Arc<Capture>| {
        if locked.get_untracked() {
            return Err("Wait for the workspace operation to finish.".into());
        }
        saved.selected(root.get_untracked().as_ref(), epoch.get_untracked())
    });
    let project_alive = alive.clone();
    let project = Callback::new(move |()| {
        if pending.get_untracked() || locked.get_untracked() {
            return;
        }
        let prepared = (|| {
            let root = root
                .get_untracked()
                .ok_or("Choose a specific saved material product first.")?;
            let frame = snapshot.run(())?;
            let capture = Arc::new(Capture::new(&frame, root, epoch.get_untracked())?);
            let worker = Rc::new(CachedWorker::new()?);
            Ok::<_, String>((frame, capture, worker))
        })();
        let (frame, capture, worker) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        cancel.run(());
        let token = generation.get_untracked();
        pending.set(true);
        active.set_value(Some(worker.clone()));
        status.set("Reading the selected recipe’s retained dependencies…".into());
        let alive = project_alive.clone();
        spawn_local(async move {
            let response = worker
                .ask(Request {
                    id: token,
                    revision: capture.context.clone(),
                    job: AnalysisJob::ProjectAssemblyRoute {
                        workspace: frame,
                        request: capture.request.clone(),
                    },
                })
                .await;
            worker.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                return;
            }
            pending.set(false);
            active.set_value(None);
            let checked = (|| {
                current.run(capture.clone())?;
                let frame = snapshot.run(())?;
                capture.current(&frame, root.get_untracked().as_ref(), epoch.get_untracked())?;
                let response = response?;
                if response.id != token || response.revision != capture.context {
                    return Err("Route response belongs to an earlier request.".into());
                }
                let report = match response.result {
                    AnalysisResult::AssemblyRoute(report) => report,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected route response.".into()),
                };
                capture.validate_report(&report)?;
                Ok::<_, String>(Arc::new(Evidence {
                    capture,
                    report: Arc::new(report),
                }))
            })();
            match checked {
                Ok(saved) => {
                    let message = if saved.report.complete {
                        "Saved route shown. Reverify to check current material."
                    } else {
                        "Partial route: see the unshown direct dependencies and display limits."
                    };
                    status.set(message.into());
                    evidence.set(Some(saved));
                }
                Err(error) => status.set(error),
            }
        });
    });
    let export_alive = alive.clone();
    let export = Callback::new(move |()| {
        let prepared = (|| {
            let saved = evidence
                .get_untracked()
                .ok_or("Show the selected route before exporting it.")?;
            current.run(saved.capture.clone())?;
            let frame = snapshot.run(())?;
            saved
                .capture
                .current(&frame, root.get_untracked().as_ref(), epoch.get_untracked())?;
            let bytes = model::export_json(&saved.report)?;
            let artifact = ExportArtifact::prepare(
                "assembly-route-documentary.json",
                "application/json",
                &bytes,
            )?;
            Ok::<_, String>((saved, artifact))
        })();
        let (saved, artifact) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let token = generation.get_untracked();
        let alive = export_alive.clone();
        spawn_local(async move {
            let guard = || {
                if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                    return Err("Route export was cancelled.".into());
                }
                current.run(saved.capture.clone())?;
                saved.capture.current(
                    &snapshot.run(())?,
                    root.get_untracked().as_ref(),
                    epoch.get_untracked(),
                )
            };
            let result = artifact.save(guard).await;
            if alive.load(Ordering::Relaxed) && generation.get_untracked() == token {
                status.set(match result {
                    Ok(()) => {
                        "Documentary route exported with its frontier and exact source pins.".into()
                    }
                    Err(error) => error,
                });
            }
        });
    });
    view! {
        <details class="assembly-route-panel">
            <summary>"Assembly route"</summary>
            <p class="helper">"Steps and source uses for this saved product. Recorded results are historical; reverify before using the material."</p>
            <button class="text-tool" disabled=move ||pending.get()||locked.get()||root.get().is_none()
                on:click=move |_|project.run(())>"Show route"</button>
            <button class="text-tool" disabled=move ||!pending.get()
                on:click=move |_|cancel.run(())>"Cancel"</button>
            <p role="status">{move ||status.get()}</p>
            {move ||evidence.get().map(|saved|view!{<RouteDetails report=saved.report.clone()/>})}
            <button class="text-tool" disabled=move ||pending.get()||locked.get()||evidence.get().is_none()
                on:click=move |_|export.run(())>"Export route JSON"</button>
        </details>
    }
}

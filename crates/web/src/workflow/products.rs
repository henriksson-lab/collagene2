//! Workflow product publication is one guarded workspace transaction.
use crate::{
    workflow::view::Controller,
    workspace::session::{RestoredWorkspace, WorkspaceSession},
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

pub(crate) fn callback(
    session: WorkspaceSession,
    workflows: Controller,
    library_snapshot: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
    apply_restored: Callback<RestoredWorkspace>,
    message: RwSignal<String>,
) -> Callback<(collagene_core::planning::workflow::Workflow, bool)> {
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || cleanup.store(false, Ordering::Relaxed));
    let WorkspaceSession {
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    Callback::new(
        move |(workflow, allow_incomplete): (
            collagene_core::planning::workflow::Workflow,
            bool,
        )| {
            let alive = alive.clone();
            let connection = untrack(crate::library::library_client::analysis_connection);
            let prepared = (|| {
                if workspace_restoring.get_untracked() {
                    return Err("Workspace is busy".to_string());
                }
                let id = workflows.active_id().ok_or("Open a workflow first")?;
                let fingerprint = workflow.fingerprint()?;
                let frame = library_snapshot.run(())?;
                let frame_fingerprint =
                    collagene_core::material::lineage::workspace_receipt_fingerprint(&frame)
                        .map_err(|e| e.to_string())?;
                let epoch = workspace_epoch.get_untracked();
                let request = collagene_core::material::workflow_outputs::Request {
                    workspace: frame,
                    options: collagene_core::material::outputs::Options {
                        name: workflow.name.clone(),
                        allow_incomplete,
                        ..Default::default()
                    },
                    workflow,
                };
                let revision = request.revision().map_err(|e| e.to_string())?;
                workspace_restoring.set(true);
                Ok::<_, String>((id, fingerprint, frame_fingerprint, epoch, request, revision))
            })();
            let (id, fingerprint, frame_fingerprint, epoch, request, revision) = match prepared {
                Ok(value) => value,
                Err(error) => {
                    message.set(error);
                    return;
                }
            };
            wasm_bindgen_futures::spawn_local(async move {
                let result = async {
                    let response = crate::platform::analysis::analyze_cancellable(
                        collagene_core::protocol::request::Request {
                            id: 0,
                            revision,
                            job: collagene_core::protocol::schema::AnalysisJob::WorkflowProducts {
                                request: request.clone(),
                            },
                        },
                        alive.clone(),
                    )
                    .await?;
                    if !alive.load(Ordering::Relaxed) {
                        return Err("Workspace closed".into());
                    }
                    if untrack(crate::library::library_client::analysis_connection) != connection {
                        return Err("Connection changed while creating product".into());
                    }
                    let commit = match response.result {
                        collagene_core::protocol::schema::AnalysisResult::WorkflowProducts(
                            value,
                        ) => value,
                        collagene_core::protocol::schema::AnalysisResult::Error(error) => {
                            return Err(error);
                        }
                        _ => return Err("Could not create workflow product".into()),
                    };
                    commit.validate_for(&request).map_err(|e| e.to_string())?;
                    if workspace_epoch.get_untracked() != epoch
                        || collagene_core::material::lineage::workspace_receipt_fingerprint(
                            &library_snapshot.run(())?,
                        )
                        .map_err(|e| e.to_string())?
                            != frame_fingerprint
                        || !workflows.entries.with_untracked(|es| {
                            es.iter().any(|e| {
                                e.id == id
                                    && e.data.fingerprint().ok().as_deref()
                                        == Some(fingerprint.as_str())
                            })
                        })
                    {
                        return Err("Workspace changed while creating the product".into());
                    }
                    let created = commit.output.receipt.construct.clone();
                    let resolved_fingerprint = commit.resolved.workflow.fingerprint()?;
                    let assessment = commit.resolved.assessment.clone();
                    let choices = commit.resolved.choices.clone();
                    let mut next = commit.output.workspace;
                    let product = next.active_document.clone();
                    let mut workflow_state = workflows.snapshot();
                    if let Some(document) = workflow_state.documents.iter_mut().find(|d| d.id == id)
                    {
                        document.workflow = commit.resolved.workflow;
                    }
                    if !workflow_state.open_tabs.contains(&product) {
                        workflow_state.open_tabs.push(product.clone());
                    }
                    workflow_state.active_tab = Some(Controller::document_id(id));
                    workflow_state.store(&mut next.attachments)?;
                    let restored = RestoredWorkspace::from_frame(&next)?;
                    apply_restored.run(restored);
                    workflows.record_created(id, resolved_fingerprint.clone(), created)?;
                    workflows.entries.update(|entries| {
                        if let Some(entry) = entries.iter_mut().find(|entry| {
                            entry.id == id
                                && entry.data.fingerprint().ok().as_ref()
                                    == Some(&resolved_fingerprint)
                        }) {
                            entry.assessment = Some(assessment);
                            entry.choices = choices;
                        }
                    });
                    Ok::<_, String>(())
                }
                .await;
                if alive.load(Ordering::Relaxed) {
                    workspace_restoring.set(false);
                    if let Err(error) = result {
                        message.set(error);
                    }
                }
            });
        },
    )
}

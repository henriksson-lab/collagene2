use collagene_core::documents::transfer;

use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

use wasm_bindgen_futures::spawn_local;

use crate::workspace::session::RestoredWorkspace;
use crate::workspace::session::WorkspaceSession;

use crate::viewer::sequence::selection::ViewerSelection;
use crate::workspace::shell_state::ShellState;

#[derive(Clone, Copy)]
pub(crate) struct LibraryController {
    pub(crate) session: WorkspaceSession,
    pub(crate) viewer: ViewerSelection,
    pub(crate) shell: ShellState,
}
impl LibraryController {
    pub(crate) fn library_capture(
        &self,
        workflows: crate::workflow::view::Controller,
        library_snapshot: Callback<
            (),
            Result<collagene_core::documents::workspace::Workspace, String>,
        >,
    ) -> Callback<
        crate::library::library_documents::CaptureRequest,
        crate::library::library_view::LocalResult<
            crate::library::library_documents::CaptureOutcome,
        >,
    > {
        let alive = Arc::new(AtomicBool::new(true));
        let cleanup = alive.clone();
        on_cleanup(move || cleanup.store(false, Ordering::Relaxed));
        let WorkspaceSession {
            workspace_restoring,
            workspace_epoch,
            ..
        } = self.session;
        Callback::new(
            move |request: crate::library::library_documents::CaptureRequest| -> crate::library::library_view::LocalResult<
                crate::library::library_documents::CaptureOutcome,
            > {
                let alive = alive.clone();
                let connection = untrack(crate::library::library_client::analysis_connection);
                let prepared = (|| {
                    if workspace_restoring.get_untracked() {
                        return Err(
                            "Wait for the current workspace operation to finish.".to_string()
                        );
                    }
                    let workflow = workflows.active_id().and_then(|id| {
                        workflows.entries.with_untracked(|es| {
                            es.iter().find(|e| e.id == id).map(|e| (id, e.data.clone()))
                        })
                    });
                    Ok((
                        library_snapshot.run(())?,
                        workspace_epoch.get_untracked(),
                        workflow,
                    ))
                })();
                Box::pin(async move {
                    let (frame, epoch, workflow) = prepared?;
                    let captured = if let Some((id, original)) = workflow {
                        let fingerprint = original.fingerprint()?;
                        let local = crate::library::library_documents::current_workflow(
                            &original, id, epoch,
                        )?;
                        if request.approved.is_some()
                            || !request.choices.is_empty()
                            || request
                                .expected
                                .as_ref()
                                .is_some_and(|expected| expected != &local)
                        {
                            return Err("Workflow changed; prepare a fresh save.".into());
                        }
                        let (captured, prepared) =
                            crate::library::library_documents::capture_workflow_record(
                                frame, original, id, epoch,
                            )
                            .await?;
                        if !alive.load(Ordering::Relaxed) {
                            return Err("Workspace closed".into());
                        }
                        if untrack(crate::library::library_client::analysis_connection)
                            != connection
                        {
                            return Err("Connection changed while saving workflow".into());
                        }
                        if workspace_epoch.get_untracked() != epoch
                            || workspace_restoring.get_untracked()
                        {
                            return Err("Workspace changed while saving workflow".into());
                        }
                        crate::workflow::view::Handle {
                            controller: workflows,
                            id,
                        }
                        .install_captured(&fingerprint, prepared)?;
                        crate::library::library_documents::CaptureOutcome::Ready(captured)
                    } else if crate::platform::desktop_rpc::is_desktop() {
                        crate::library::library_documents::capture_private_local(
                            frame, epoch, request,
                        )
                        .await?
                    } else {
                        crate::library::library_documents::capture(frame, epoch, request).await?
                    };
                    if !alive.load(Ordering::Relaxed) {
                        return Err("Workspace closed".into());
                    }
                    if untrack(crate::library::library_client::analysis_connection) != connection {
                        return Err("Connection changed while saving document".into());
                    }
                    if workspace_epoch.try_get_untracked() != Some(epoch)
                        || workspace_restoring.try_get_untracked().unwrap_or(true)
                    {
                        return Err(
                        "Workspace changed while preparing the shared plasmid; nothing was sent."
                            .into(),
                    );
                    }
                    Ok(captured)
                })
            },
        )
    }

    pub(crate) fn catalog_pending_changed(
        &self,
        native_catalog_epoch: RwSignal<u64>,
        native_catalog_pending: RwSignal<bool>,
        native_catalog_refresh: RwSignal<u64>,
        native_destination: RwSignal<Option<collagene_library_protocol::FolderId>>,
        native_library_context: RwSignal<Option<collagene_library_protocol::LabContext>>,
    ) -> Callback<bool, ()> {
        let session = self.session;
        Callback::new(move |pending: bool| {
            let token = native_catalog_epoch.get_untracked().wrapping_add(1);
            native_catalog_epoch.set(token);
            if pending {
                native_catalog_pending.set(true);
                crate::library::library_client::browser().disconnect();
                native_library_context.set(None);
                native_destination.set(None);
            } else if native_library_context.get_untracked().is_some() {
                native_catalog_pending.set(false);
                native_catalog_refresh
                    .update(|generation| *generation = generation.wrapping_add(1));
            } else {
                // Rebind the actual native catalog after an unknown/failed adoption,
                // never revive a cached browser context just from a UI status flag.
                native_catalog_pending.set(true);
                spawn_local(async move {
                    let bootstrap = crate::platform::desktop_rpc::call(
                        collagene_desktop_protocol::Command::Bootstrap,
                    )
                    .await;
                    if native_catalog_epoch.try_get_untracked() != Some(token) {
                        return;
                    }
                    if let Ok(collagene_desktop_protocol::Success::Bootstrap(value)) = bootstrap {
                        if matches!(
                            value.catalog,
                            collagene_desktop_protocol::CatalogStatus::Ready { .. }
                        ) {
                            if let Some(context) = value.library_context {
                                native_library_context.set(Some(context));
                                native_catalog_pending.set(false);
                                native_catalog_refresh
                                    .update(|generation| *generation = generation.wrapping_add(1));
                            }
                        }
                    }
                });
            }
        })
    }
    pub(crate) fn library_record_binding(
        &self,
        library_bindings: RwSignal<crate::library::library_bindings::Bindings>,
        workflows: crate::workflow::view::Controller,
    ) -> Callback<(u64, crate::library::library_bindings::Binding), Result<(), String>> {
        let session = self.session;
        let WorkspaceSession {
            documents,
            workspace_restoring,
            workspace_epoch,
            ..
        } = self.session;
        Callback::new(
            move |(epoch, binding): (u64, crate::library::library_bindings::Binding)| {
                if workspace_epoch.get_untracked() != epoch || workspace_restoring.get_untracked() {
                    return Err("The server saved its revision, but the local workspace changed; no local link was overwritten.".to_string());
                }
                let retained_workflow = binding
                    .local_document
                    .strip_prefix("cloning-workflow:")
                    .and_then(|id| id.parse::<u64>().ok())
                    .is_some_and(|id| {
                        workflows
                            .entries
                            .with_untracked(|entries| entries.iter().any(|e| e.id == id))
                    })
                    && binding.local_head_event.is_none();
                let retained = retained_workflow
                    || documents.with_untracked(|docs| {
                        docs.iter()
                            .find(|document| document.id == binding.local_document)
                            .is_some_and(|document| {
                                document.summaries().iter().any(|event| {
                                    event.revision == binding.local_revision.as_str()
                                        && binding.local_head_event.as_deref()
                                            == Some(event.event_id.as_str())
                                })
                            })
                    });
                if !retained {
                    return Err("The remote revision is saved, but its captured local history is no longer present; reopen it from the lab library.".into());
                }
                library_bindings
                    .try_update(|records| records.record(binding))
                    .ok_or_else(|| {
                        "Editor closed before recording its saved revision.".to_owned()
                    })?
            },
        )
    }
    pub(crate) fn library_open(
        &self,
        apply_restored: Callback<RestoredWorkspace>,
        assembly_visible: RwSignal<bool>,

        library_snapshot: Callback<
            (),
            Result<collagene_core::documents::workspace::Workspace, String>,
        >,
        workflows: crate::workflow::view::Controller,
        persistence: crate::library::persistence::controller::RecordPersistence,
        on_binding: Callback<(u64, crate::library::library_bindings::Binding), Result<(), String>>,
    ) -> Callback<
        crate::library::library_view::Opened,
        crate::library::library_view::LocalResult<
            crate::library::persistence::record::LocalDocument,
        >,
    > {
        let alive = Arc::new(AtomicBool::new(true));
        let cleanup = alive.clone();
        on_cleanup(move || cleanup.store(false, Ordering::Relaxed));
        let WorkspaceSession {
            workspace_restoring,
            workspace_epoch,
            ..
        } = self.session;
        Callback::new(
            move |opened: crate::library::library_view::Opened| -> crate::library::library_view::LocalResult<
                crate::library::persistence::record::LocalDocument,
            > {
                let alive = alive.clone();
                let connection = untrack(crate::library::library_client::analysis_connection);
                let prepared = (|| {
                    if workspace_restoring.get_untracked() || !opened.guard.is_current() {
                        return Err("Wait for the current workspace operation to finish, then open the library revision again.".to_string());
                    }
                    let source_workspace = library_snapshot.run(())?;
                    let fingerprint =
                        collagene_core::material::lineage::workspace_receipt_fingerprint(
                            &source_workspace,
                        )
                        .map_err(|error| error.to_string())?;
                    let before_ids =
                        source_workspace
                            .documents
                            .iter()
                            .map(|document| document.id.clone())
                            .chain(workflows.entries.get_untracked().iter().map(|entry| {
                                crate::workflow::view::Controller::document_id(entry.id)
                            }))
                            .collect::<std::collections::BTreeSet<_>>();
                    let epoch = workspace_epoch.get_untracked();
                    workspace_restoring.set(true);
                    Ok((source_workspace, fingerprint, epoch, before_ids))
                })();
                Box::pin(async move {
                    let (source_workspace, fingerprint, epoch, before_ids) = prepared?;
                    let result: Result<crate::library::persistence::record::LocalDocument,String>=async {
                let guard=||->Result<(),String>{
                    if !alive.load(Ordering::Relaxed) {return Err("Workspace closed".into());}
                    if untrack(crate::library::library_client::analysis_connection)!=connection {return Err("Connection changed while opening document".into());}
                    if !opened.guard.is_current() || workspace_epoch.get_untracked()!=epoch
                        || collagene_core::material::lineage::workspace_receipt_fingerprint(&library_snapshot.run(())?).map_err(|error|error.to_string())?!=fingerprint
                    {return Err("Local workspace or library session changed; the import was not committed.".into());}
                    Ok(())
                };
                guard()?;
                let (mut next,mut info) = if opened.payload.kind == collagene_library_protocol::PayloadKind::CloningWorkflow {
                    let workflow=crate::library::library_documents::decode_workflow(&opened).await?;
                    guard()?;
                    crate::library::library_documents::checkout_workflow(&source_workspace,workflow,&opened,epoch.wrapping_add(1))?
                } else {
                    let decoded=crate::library::library_documents::decode(&opened).await?;
                    guard()?;
                    let next=crate::library::library_documents::merge(&source_workspace,&decoded,&opened).await?;
                    let state=RestoredWorkspace::from_frame(&next)?;
                    let document=state.documents.get(state.active).ok_or("Imported document is unavailable")?;
                    let info=crate::library::persistence::record::LocalDocument{
                        id:document.id.clone(),name:document.molecule.name.clone(),
                        revision:collagene_library_protocol::Digest::new(document.head_revision()).map_err(|error|error.to_string())?,
                        head_event:Some(document.head_event().into()),workspace_epoch:epoch.wrapping_add(1),
                    };
                    (next,info)
                };
                guard()?;
                crate::library::library_documents::record_binding(&mut next.attachments,crate::library::library_bindings::Binding{
                    remote:opened.remote.clone(),local_document:info.id.clone(),local_revision:info.revision.clone(),
                    local_head_event:info.head_event.clone(),remote_document:opened.document.id.clone(),remote_revision:opened.revision.id.clone(),
                })?;
                let state=RestoredWorkspace::from_frame(&next)?;
                guard()?;
                if !alive.load(Ordering::Relaxed) {return Err("Workspace closed before opening".into());}
                if untrack(crate::library::library_client::analysis_connection)!=connection {return Err("Connection changed before opening document".into());}
                // Install the complete, validated checkout in one synchronous update.
                let visible=assembly_visible.get_untracked();
                batch(||{apply_restored.run(state);assembly_visible.set(visible);});
                info.workspace_epoch=workspace_epoch.get_untracked();
                Ok(info)
            }.await;
                    if alive.load(Ordering::Relaxed) {
                        workspace_restoring.set(false);
                    }
                    let local = result?;
                    if !alive.load(Ordering::Relaxed) {
                        return Err("Workspace closed after opening document".into());
                    }
                    on_binding.run((
                        local.workspace_epoch,
                        crate::library::library_bindings::Binding {
                            remote: opened.remote,
                            local_document: local.id.clone(),
                            local_revision: local.revision.clone(),
                            local_head_event: local.head_event.clone(),
                            remote_document: opened.document.id,
                            remote_revision: opened.revision.id,
                        },
                    ))?;
                    persistence.accepted_checkout(workflows, &before_ids);
                    persistence.accepted_record(&local, opened.payload.archive_hash);
                    Ok(local)
                })
            },
        )
    }
    pub(crate) fn keep_library(
        &self,
        candidate: RwSignal<Option<transfer::Candidate>>,
        libraries: RwSignal<Vec<crate::viewer::sequence::feature_tools::LibraryRevision>>,
        stored_candidates: RwSignal<Vec<transfer::Candidate>>,
    ) -> Callback<collagene_core::sequence::annotations::library::FeatureLibrary, Result<(), String>>
    {
        let session = self.session;
        let WorkspaceSession {
            documents,
            active,
            workspace_restoring,
            workspace_name,
            attachments,
            ..
        } = self.session;
        Callback::new(
            move |library: collagene_core::sequence::annotations::library::FeatureLibrary| {
                if workspace_restoring.get_untracked() {
                    return Err("Wait for workspace restoration to finish.".into());
                }
                library.validate().map_err(|error| error.to_string())?;
                let revision = library.revision();
                if libraries.with_untracked(|items| {
                    items.iter().any(|existing| existing.revision == revision)
                }) {
                    return Ok(());
                }
                if libraries.with_untracked(Vec::len) >= 128 {
                    return Err("This web workspace retains at most 128 immutable library revisions. Export libraries before opening a smaller workspace.".into());
                }
                let bytes = collagene_core::sequence::annotations::library::save_library(&library)
                    .map_err(|error| error.to_string())?;
                let hash = blake3::hash(&bytes).to_hex().to_string();
                let mut assets = attachments.get_untracked();
                assets.insert(
                    hash,
                    collagene_core::documents::workspace::WorkspaceAttachment {
                        kind: "feature-library-v1".into(),
                        name: format!("Feature library {}", &revision[..12]),
                        media_type: "application/json".into(),
                        bytes,
                    },
                );
                let frame = documents.with_untracked(|docs| {
                    WorkspaceSession::snapshot(
                        docs,
                        active.get_untracked(),
                        candidate.get_untracked().as_ref(),
                        &stored_candidates.get_untracked(),
                        &assets,
                        &workspace_name.get_untracked(),
                    )
                })?;
                frame
                    .validate_receipt()
                    .map_err(|error| error.to_string())?;
                batch(|| {
                    attachments.set(assets);
                    libraries.update(|items| {
                        items.push(crate::viewer::sequence::feature_tools::LibraryRevision {
                            revision,
                            library: std::sync::Arc::new(library),
                        })
                    });
                });
                Ok(())
            },
        )
    }
}

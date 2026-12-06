//! Workspace adoption of prepared outputs and inspection of retained cloning runs.
use crate::{
    assembly::controller::AssemblyState,
    protocol::controller::{PlanState, RunHistoryState},
    reads::{
        contigs::{ArchiveRequest, ReadNavigation},
        controller::ReadArchiveState,
    },
    restriction::controller::DigestWorkspaceState,
    workspace::{session::WorkspaceSession, shell_state::ShellState},
};
use collagene_core::documents::workspace::Workspace;
use leptos::prelude::*;

#[component]
pub(crate) fn ProductDialogs(
    session: WorkspaceSession,
    shell: ShellState,
    digest_state: DigestWorkspaceState,
    read_archive: ReadArchiveState,
    assembly: AssemblyState,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    validate_workspace_frame: Callback<Workspace, Result<(), String>>,
    restore_workspace_frame: Callback<Workspace>,
    contig_restore: Callback<Workspace>,
    record_assembly: Callback<ArchiveRequest, Result<(), String>>,
    navigate_read_call: Callback<ReadNavigation>,
) -> impl IntoView {
    let WorkspaceSession {
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    let ShellState { modal, message, .. } = shell;
    let DigestWorkspaceState {
        pending_material,
        pending_digest,
        ..
    } = digest_state;
    let ReadArchiveState {
        pending_assembly,
        inspected_assembly,
        ..
    } = read_archive;
    let pending_donor = assembly.pending_donor;
    view! {
        <Show when=move || {
            modal.get() == "material_product"
        }>
            {move || {
                pending_material
                    .get_untracked()
                    .map(|request| {
                        view! {
                            <crate::restriction::digest_product::MaterialOpenPanel
                                request
                                snapshot=contig_snapshot
                                validate=validate_workspace_frame
                                on_restore=restore_workspace_frame
                                busy=workspace_restoring
                                epoch=workspace_epoch
                                message=message
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || {
            modal.get() == "digest_product"
        }>
            {move || {
                pending_digest
                    .get_untracked()
                    .map(|request| {
                        view! {
                            <crate::restriction::digest_product::DigestOpenPanel
                                request=request
                                snapshot=contig_snapshot
                                validate=validate_workspace_frame
                                on_restore=contig_restore
                                busy=workspace_restoring
                                epoch=workspace_epoch
                                message=message
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || {
            modal.get() == "crispr_product"
        }>
            {move || {
                pending_donor
                    .get_untracked()
                    .map(|request| {
                        view! {
                            <crate::cloning::methods::crispr::DonorOpenPanel
                                request=request
                                snapshot=contig_snapshot
                                validate=validate_workspace_frame
                                on_restore=contig_restore
                                busy=workspace_restoring
                                epoch=workspace_epoch
                                message=message
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || {
            modal.get() == "contig_archive"
        }>
            {move || {
                pending_assembly
                    .get_untracked()
                    .map(|request| {
                        view! {
                            <crate::reads::contigs::ContigArchivePanel
                                request=request
                                snapshot=contig_snapshot
                                validate=validate_workspace_frame
                                on_restore=contig_restore
                                busy=workspace_restoring
                                epoch=workspace_epoch
                                message=message
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || modal.get() == "saved_contig">
            <crate::reads::contigs::SavedAssemblyPanel
                attachment_hash=inspected_assembly.get_untracked()
                snapshot=contig_snapshot
                epoch=workspace_epoch
                on_record=record_assembly
                on_navigate=navigate_read_call
            />
        </Show>
    }
}

#[component]
pub(crate) fn RecordedRunDialogs(
    session: WorkspaceSession,
    shell: ShellState,
    plan: PlanState,
    history: RunHistoryState,
    selected_run: RwSignal<String>,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    library_snapshot: Callback<(), Result<Workspace, String>>,
    validate_workspace_frame: Callback<Workspace, Result<(), String>>,
    restore_workspace_frame: Callback<Workspace>,
    open_run_event: Callback<super::run_event_model::Request, Result<(), String>>,
    continue_saved_product: Callback<super::run_event_model::Request, Result<(), String>>,
    fork_run_event: Callback<super::run_event_model::Request, Result<(), String>>,
    back_to_run: Callback<String>,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        active,
        workspace_restoring,
        workspace_epoch,
        workspace_name,
        attachments,
        ..
    } = session;
    let ShellState {
        panel,
        message,
        modal,
        modal_error,
    } = shell;
    let PlanState {
        candidate,
        stored_candidates,
        candidate_events,
        plan_report,
        last_plan,
        last_plan_target,
        last_plan_events,
        plan_generation,
    } = plan;
    let pending_run_event = history.pending_run_event;
    view! {
        <Show when=move || {
            modal.get() == "record_run"
        }>
            {move || {
                last_plan
                    .get_untracked()
                    .map(|(plan, _)| {
                        view! {
                            <crate::history::run_capture::RunCapturePanel
                                preferred_target=last_plan_target
                                    .get_untracked()
                                    .filter(|(revision, epoch, _)| {
                                        *epoch == workspace_epoch.get_untracked()
                                            && *revision
                                                == collagene_core::planning::plan::DesignPlan::revision(
                                                    &plan,
                                                )
                                    })
                                    .map(|(_, _, target)| target)
                                plan=plan
                                preferred_bindings=last_plan_events
                                    .get_untracked()
                                    .filter(|(revision, _)| {
                                        last_plan
                                            .get_untracked()
                                            .is_some_and(|(p, _)| {
                                                collagene_core::planning::plan::DesignPlan::revision(&p)
                                                    == *revision
                                            })
                                    })
                                    .map(|(_, bindings)| bindings)
                                    .unwrap_or_default()
                                snapshot=Callback::new(move |()| {
                                    documents
                                        .with_untracked(|docs| {
                                            stored_candidates
                                                .with_untracked(|plans| {
                                                    attachments
                                                        .with_untracked(|assets| {
                                                            candidate
                                                                .with_untracked(|current| WorkspaceSession::snapshot(
                                                                    docs,
                                                                    active.get_untracked(),
                                                                    current.as_ref(),
                                                                    plans,
                                                                    assets,
                                                                    &workspace_name.get_untracked(),
                                                                ))
                                                        })
                                                })
                                        })
                                })
                                validate=validate_workspace_frame
                                on_restore=restore_workspace_frame
                                busy=workspace_restoring
                                epoch=workspace_epoch
                                message=message
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || modal.get() == "run_details">
            <crate::history::run_capture::RunDetailsPanel
                validate=validate_workspace_frame
                on_restore=restore_workspace_frame
                workspace_busy=workspace_restoring
                message
                snapshot=Callback::new(move |()| {
                    documents
                        .with_untracked(|docs| {
                            stored_candidates
                                .with_untracked(|plans| {
                                    attachments
                                        .with_untracked(|assets| {
                                            candidate
                                                .with_untracked(|current| WorkspaceSession::snapshot(
                                                    docs,
                                                    active.get_untracked(),
                                                    current.as_ref(),
                                                    plans,
                                                    assets,
                                                    &workspace_name.get_untracked(),
                                                ))
                                        })
                                })
                        })
                })
                run_id=selected_run.get_untracked()
                epoch=workspace_epoch
                on_open_event=open_run_event
                on_continue=continue_saved_product
                on_edit_plan=Callback::new(move |
                    prepared: std::sync::Arc<collagene_core::material::review::PreparedReview>,
                | -> Result<(), String> {
                    if workspace_restoring.get_untracked() {
                        return Err("Wait for workspace restoration.".into());
                    }
                    let frame = library_snapshot.run(())?;
                    prepared.validate_for_workspace(&frame).map_err(|e| e.to_string())?;
                    let preferred = (
                        prepared.candidate.plan_revision.clone(),
                        workspace_epoch.get_untracked(),
                        prepared.target_event.clone(),
                        prepared.inputs.clone(),
                    );
                    batch(|| {
                        candidate.set(Some(prepared.candidate.clone()));
                        candidate_events.set(Some(preferred));
                        plan_report.set(None);
                        last_plan.set(None);
                        last_plan_target.set(None);
                        last_plan_events.set(None);
                        plan_generation.update(|g| *g = g.wrapping_add(1));
                        panel.set("plan");
                        modal_error.set(String::new());
                        modal.set("plan_edit");
                    });
                    message
                        .set(
                            "Editing the retained plan against its exact independent target and source events. Viewer heads are unchanged; verify edits afresh."
                                .into(),
                        );
                    Ok(())
                })
            />
        </Show>
        <Show when=move || {
            modal.get() == "run_event"
        }>
            {move || {
                pending_run_event
                    .get()
                    .map(|snapshot| {
                        view! {
                            <crate::history::run_event_view::RunEventPanel
                                snapshot
                                epoch=workspace_epoch
                                get_workspace=contig_snapshot
                                locked=Memo::new(move |_| workspace_restoring.get())
                                on_fork=fork_run_event
                                on_back=back_to_run
                                on_continue=continue_saved_product
                            />
                        }
                    })
            }}
        </Show>
    }
}

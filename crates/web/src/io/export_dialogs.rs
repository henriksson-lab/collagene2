//! Export views and their exact current-document/display bindings.
use crate::{
    library::persistence::controller::RecordPersistence,
    restriction::restriction_view::Restrictions,
    viewer::{map::renderer::MapRenderer, sequence::selection::ViewerSelection},
    workspace::{
        session::{WorkspaceSession, current_event_binding},
        shell_state::ShellState,
    },
};
use collagene_core::documents::workspace::Workspace;
use leptos::prelude::*;
use std::collections::BTreeSet;

#[component]
pub(crate) fn SequenceExportDialogs(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
) -> impl IntoView {
    let molecule = viewer.molecule;
    let ShellState { modal, message, .. } = shell;
    view! {
        <Show when=move || {
            matches!(modal.get(), "protein_genpept" | "protein_uniprot")
        }>
            {move || {
                let profile = if modal.get() == "protein_genpept" {
                    collagene_core::formats::protein::Profile::GenPept
                } else {
                    collagene_core::formats::protein::Profile::UniProt
                };
                let guard = session.export_context_guard();
                view! {
                    <crate::biology::protein_export::ProteinExportDialog
                        source=molecule.get_untracked()
                        profile
                        guard
                        on_saved=Callback::new(move |notice: String| {
                            if message.try_get_untracked().is_some() {
                                message.set(notice);
                            }
                        })
                    />
                }
            }}
        </Show>
        <Show when=move || {
            matches!(modal.get(), "compat_snapgene" | "compat_xdna" | "compat_gcg")
        }>
            {move || {
                let expected_modal = modal.get();
                let mode = match expected_modal {
                    "compat_snapgene" => crate::io::sequence_export_model::Mode::SnapGene,
                    "compat_xdna" => crate::io::sequence_export_model::Mode::Xdna,
                    _ => crate::io::sequence_export_model::Mode::Gcg,
                };
                let context = session.export_context_guard();
                let guard = Callback::new(move |()| {
                    context.run(())?;
                    if modal.try_get_untracked().as_ref() != Some(&expected_modal) {
                        return Err("The export view closed or changed format.".into());
                    }
                    Ok(())
                });
                view! {
                    <crate::io::sequence_compat_export::SequenceCompatExport
                        source=molecule.get_untracked()
                        mode
                        guard
                        on_saved=Callback::new(move |notice: String| {
                            if message.try_get_untracked().is_some() {
                                message.set(notice);
                            }
                        })
                    />
                }
            }}
        </Show>
    }
}

#[component]
pub(crate) fn MapExportHost(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    ready: RwSignal<bool>,
    renderer: StoredValue<Option<MapRenderer>, LocalStorage>,
    annotation_hidden: Memo<BTreeSet<usize>>,
    restriction_identity: Memo<String>,
    restrictions: Restrictions,
    highlighted_spans: Memo<Vec<(usize, usize)>>,
    editor_view: RwSignal<&'static str>,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        active,
        workspace_epoch,
        ..
    } = session;
    let ViewerSelection {
        selection,
        selected_feature,
        ..
    } = viewer;
    let ShellState { modal, message, .. } = shell;
    view! {
        <Show when=move || {
            modal.get() == "map_export"
        }>
            {move || {
                let context = session.export_context_guard();
                let snapshot = Callback::new(move |
                    (),
                | -> Result<crate::io::map_export_model::Snapshot, String> {
                    context.run(())?;
                    if modal.try_get_untracked() != Some("map_export") || !ready.get_untracked() {
                        return Err(
                            "The map export view closed or its workspace is unavailable.".into(),
                        );
                    }
                    let map = renderer
                        .get_value()
                        .ok_or("Wait for the source map to finish opening.")?
                        .export_view()?;
                    let (source, event) = documents
                        .with_untracked(|docs| {
                            docs
                                .get(active.get_untracked())
                                .map(|doc| (doc.molecule.clone(), current_event_binding(doc)))
                        })
                        .ok_or("The selected map document is unavailable.")?;
                    let hidden = annotation_hidden.get_untracked().into_iter().collect::<Vec<_>>();
                    if map.source_revision != event.revision
                        || map.interaction_context != restriction_identity.get_untracked()
                        || map.hidden_features != hidden
                        || map.selected_feature != selected_feature.get_untracked()
                        || map.highlighted_spans != highlighted_spans.get_untracked()
                    {
                        return Err(
                            "Map source or display settings are still updating; prepare the export again."
                                .into(),
                        );
                    }
                    let restriction_layer = if restrictions.visible.get_untracked() {
                        if restrictions.busy.get_untracked() {
                            return Err(
                                "Wait for the displayed restriction scan before exporting it."
                                    .into(),
                            );
                        }
                        let scan = restrictions
                            .scan
                            .get_untracked()
                            .ok_or(
                                "No exact restriction scan is ready; scan or hide restriction sites before exporting.",
                            )?;
                        if scan.revision != event.revision
                            || scan.context != restriction_identity.get_untracked()
                        {
                            return Err(
                                "Restriction scan belongs to a different source event.".into(),
                            );
                        }
                        let sites = restrictions
                            .displayed
                            .get_untracked()
                            .ok_or("Displayed restriction sites are still updating.")?;
                        if sites.as_ref() != map.restriction_sites.as_ref() {
                            return Err(
                                "Restriction map filters are still updating; prepare the export again."
                                    .into(),
                            );
                        }
                        Some(crate::io::map_export_model::RestrictionLayer {
                            source_revision: event.revision.clone(),
                            display_context: {
                                let settings = serde_json::to_vec(
                                        &(
                                            scan.context.as_str(),
                                            restrictions.names.get_untracked(),
                                            restrictions.count_filter.get_untracked(),
                                            restrictions.region_filter.get_untracked(),
                                            format!("{:?}", restrictions.basis.get_untracked()),
                                        ),
                                    )
                                    .map_err(|error| error.to_string())?;
                                blake3::hash(&settings).to_hex().to_string()
                            },
                            sites: sites.as_ref().clone(),
                            selected_site: map.selected_site,
                        })
                    } else {
                        if !map.restriction_sites.is_empty() {
                            return Err(
                                "Restriction visibility is still updating; prepare the export again."
                                    .into(),
                            );
                        }
                        None
                    };
                    let view = crate::io::map_export_model::ViewSettings {
                        selection: selection
                            .get_untracked()
                            .map(|(start, end)| crate::io::map_export_model::Selection {
                                start,
                                end,
                                wrap: start > end,
                            }),
                        rotation_radians: map.rotation_radians,
                        zoom: map.zoom,
                        selected_feature: map.selected_feature,
                        highlighted_spans: map.highlighted_spans,
                        hidden_features: map.hidden_features,
                        display_context: serde_json::to_string(
                                &(
                                    map.interaction_context,
                                    editor_view.get_untracked(),
                                    map.overlay_context,
                                ),
                            )
                            .map_err(|error| error.to_string())?,
                    };
                    Ok(crate::io::map_export_model::Snapshot {
                        source,
                        event,
                        epoch: workspace_epoch.get_untracked(),
                        view,
                        restrictions: restriction_layer,
                    })
                });
                view! {
                    <crate::io::map_export::MapExportDialog
                        snapshot
                        render=crate::io::map_export::native_renderer()
                        on_saved=Callback::new(move |notice: String| {
                            if message.try_get_untracked().is_some() {
                                message.set(notice);
                            }
                        })
                    />
                }
            }}
        </Show>
    }
}

#[component]
pub(crate) fn ImageEvidenceHost(
    session: WorkspaceSession,
    shell: ShellState,
    persistence: RecordPersistence,
    library_snapshot: Callback<(), Result<Workspace, String>>,
    validate_workspace_frame: Callback<Workspace, Result<(), String>>,
) -> impl IntoView {
    let WorkspaceSession {
        workspace_epoch,
        attachments,
        ..
    } = session;
    let ShellState { modal, message, .. } = shell;
    view! {
        <Show when=move || {
            modal.get() == "image_evidence"
        }>
            {move || {
                let guard = session.export_context_guard();
                let snapshot = Callback::new(move |
                    (),
                | -> Result<crate::io::image_evidence_model::Snapshot, String> {
                    guard.run(())?;
                    if modal.try_get_untracked() != Some("image_evidence")
                        || !persistence.ready.get_untracked()
                    {
                        return Err("The image view closed or its workspace is unavailable.".into());
                    }
                    crate::io::image_evidence_model::Snapshot::new(
                        library_snapshot.run(())?,
                        workspace_epoch.get_untracked(),
                    )
                });
                let on_attach = Callback::new(move |
                    request: crate::io::image_evidence_model::Install,
                | -> crate::io::image_evidence::AttachResult {
                    let proposed = (|| {
                        request.ensure_live()?;
                        let current = snapshot.run(())?;
                        request.context.matches(&current.context)?;
                        let summary = request.prepared.summary().map_err(|e| e.to_string())?;
                        if summary.record.association != current.context.association {
                            return Err(
                                "The prepared image belongs to another selected document.".into(),
                            );
                        }
                        let attached = request
                            .prepared
                            .apply_to(&current.workspace)
                            .map_err(|e| e.to_string())?;
                        if attached.source_workspace_fingerprint
                            != request.context.workspace_fingerprint
                        {
                            return Err("The workspace changed before image attachment.".into());
                        }
                        Ok::<_, String>(attached.workspace)
                    })();
                    Box::pin(async move {
                        request.ensure_live()?;
                        let frame = proposed?;
                        validate_workspace_frame.run(frame)?;
                        request.ensure_live()?;
                        let current = snapshot.run(())?;
                        request.context.matches(&current.context)?;
                        let attached = request
                            .prepared
                            .apply_to(&current.workspace)
                            .map_err(|e| e.to_string())?;
                        if attached.source_workspace_fingerprint
                            != request.context.workspace_fingerprint
                        {
                            return Err(
                                "The workspace changed before image attachment admission.".into(),
                            );
                        }
                        let document_id = attached.workspace.active_document.clone();
                        attachments.set(attached.workspace.attachments);
                        persistence.edited_record(&document_id);
                        modal.set("");
                        Ok(attached.summary)
                    })
                });
                let on_saved: std::sync::Arc<dyn Fn(String) + Send + Sync> = std::sync::Arc::new(move |
                    notice: String|
                {
                    if message.try_get_untracked().is_some() {
                        message.set(notice);
                    }
                });
                // Rebuild only from the unchanged current document context.
                // Record persistence observes the new attachment context.
                view! {
                    <crate::io::image_evidence::ImageEvidenceDialog snapshot on_attach on_saved />
                }
            }}
        </Show>
    }
}

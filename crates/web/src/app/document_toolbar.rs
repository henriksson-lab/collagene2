//! Active-document commands and viewer controls share one compact toolbar.
use crate::{
    reads::controller::ReadReviewState,
    restriction::restriction_view::Restrictions,
    viewer::sequence::selection::ViewerSelection,
    workflow::view::{Capture, Controller},
    workspace::{
        session::{WorkspaceSession, current_event_binding},
        shell_state::ShellState,
        workspace_layout::Layout,
    },
};
use collagene_model::Alphabet;
use leptos::prelude::*;

#[component]
pub(super) fn DocumentToolbar(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    workflows: Controller,
    capture_workflow_component: Callback<(), Result<Capture, String>>,
    reads: ReadReviewState,
    pending_sbol: RwSignal<Option<std::sync::Arc<Vec<u8>>>>,
    edit_text: RwSignal<String>,
    layout: Layout,
    editor_view: RwSignal<&'static str>,
    chat_open: RwSignal<bool>,
    restrictions: Restrictions,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        active,
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    let ViewerSelection {
        molecule,
        selection,
        selected_feature,
        search_regions,
        has_open_document,
    } = viewer;
    let ShellState {
        panel,
        message,
        modal,
        modal_error,
    } = shell;
    let read_reference = reads.read_reference;
    let primer_context = Memo::new(move |_| {
        documents.with(|documents| current_event_binding(&documents[active.get()]))
    });
    let inspected_feature = Memo::new(move |_| {
        molecule.with(|molecule| {
            selected_feature
                .get()
                .and_then(|index| molecule.features.get(index).cloned())
        })
    });
    view! {
        <div class="editor-view-bar">

            <super::document_file_menu::DocumentFileMenu
                session
                shell
                molecule
                has_open_document
                pending_sbol
            />
            <div class="tool-group">
                <button
                    class="icon-button"
                    title="Undo"
                    disabled=move || { documents.with(|docs| !docs[active.get()].can_undo()) }
                    on:click=move |_| {
                        documents
                            .update(|docs| {
                                let d = &mut docs[active.get_untracked()];
                                if let Err(error) = d.undo() {
                                    message.set(error.to_string());
                                }
                            })
                    }
                >
                    "↶"
                </button>
                <button
                    class="icon-button"
                    title="Redo"
                    disabled=move || { documents.with(|docs| !docs[active.get()].can_redo()) }
                    on:click=move |_| {
                        documents
                            .update(|docs| {
                                let d = &mut docs[active.get_untracked()];
                                if let Err(error) = d.redo() {
                                    message.set(error.to_string());
                                }
                            })
                    }
                >
                    "↷"
                </button>
                <span class="tool-separator"></span>
                <button
                    class="text-tool"
                    disabled=move || {
                        selection.get().is_none()
                            || inspected_feature.get().is_some_and(|f| f.location.spans().len() > 1)
                    }
                    on:click=move |_| {
                        edit_text
                            .set(
                                selection
                                    .get_untracked()
                                    .and_then(|(a, b)| {
                                        molecule
                                            .get_untracked()
                                            .sequence
                                            .as_str()
                                            .get(a..b)
                                            .map(str::to_owned)
                                    })
                                    .unwrap_or_default(),
                            );
                        modal_error.set(String::new());
                        modal.set("edit");
                    }
                >
                    "Edit selection"
                </button>
            </div>
            <div class="viewer-command-menus">
                <crate::workflow::view::SendToWorkflow
                    controller=workflows
                    capture=capture_workflow_component
                />
                <details class="toolbar-action-menu" data-transient-menu="">
                    <summary>"Analyze ▾"</summary>
                    <div class="toolbar-action-menu-content">
                        <button
                            class="button secondary"
                            disabled=move || {
                                workspace_restoring.get()
                                    || molecule.with(|doc| doc.sequence.alphabet() != Alphabet::Dna)
                            }
                            on:click=move |_| {
                                read_reference.set(Some(primer_context.get_untracked()));
                                panel.set("reads");
                            }
                        >
                            "Check sequencing reads"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein)
                            }
                            on:click=move |_| panel.set("translation")
                        >
                            "Translate / find ORFs…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)
                            }
                            on:click=move |_| panel.set("protein")
                        >
                            "Protein analysis and design…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)
                            }
                            on:click=move |_| panel.set("antibody")
                        >
                            "Antibody analysis…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Rna)
                            }
                            on:click=move |_| panel.set("rna")
                        >
                            "RNA chemistry…"
                        </button>
                        <button class="text-tool" on:click=move |_| panel.set("compare")>
                            "Compare sequences…"
                        </button>
                        <button class="text-tool" on:click=move |_| panel.set("enzymes")>
                            "Virtual digest…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                            }
                            on:click=move |_| panel.set("construct_qc")
                        >
                            "Construct QC…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                            }
                            on:click=move |_| panel.set("screening")
                        >
                            "Screening strategy"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                            }
                            on:click=move |_| panel.set("assembly_standards")
                        >
                            "Assembly standards…"
                        </button>
                        <button
                            class="text-tool"
                            disabled=move || {
                                molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                            }
                            on:click=move |_| panel.set("oligo_collection")
                        >
                            "Oligo collection…"
                        </button>
                    </div>
                </details>
            </div>

            <crate::viewer::sequence::search_view::SearchTools
                molecule=molecule
                identity=Memo::new(move |_| {
                    documents.with(|docs| docs[active.get()].id.clone())
                })
                epoch=workspace_epoch
                selection=selection
                selected_feature=selected_feature
                regions=search_regions
                message=message
            />
            <div class="view-switcher" role="group" aria-label="Editor view">
                <button
                    aria-label="Show sequence"
                    disabled=move || { !layout.ready.get() || editor_view.get() == "sequence" }
                    aria-pressed=move || { (editor_view.get() != "map").to_string() }
                    class:active=move || editor_view.get() != "map"
                    on:click=move |_| {
                        editor_view
                            .update(|view| {
                                *view = if *view == "split" { "map" } else { "split" };
                            })
                    }
                >
                    "Sequence"
                </button>
                <button
                    aria-label="Show map"
                    disabled=move || { !layout.ready.get() || editor_view.get() == "map" }
                    aria-pressed=move || { (editor_view.get() != "sequence").to_string() }
                    class:active=move || editor_view.get() != "sequence"
                    on:click=move |_| {
                        editor_view
                            .update(|view| {
                                *view = if *view == "split" { "sequence" } else { "split" };
                            })
                    }
                >
                    "Map"
                </button>
                <button
                    aria-label="Show AI chat"
                    aria-pressed=move || chat_open.get().to_string()
                    class:active=move || chat_open.get()
                    on:click=move |_| chat_open.update(|open| *open = !*open)
                >
                    "AI"
                </button>
            </div>
            <div class="editor-document-name">
                <h1 title=move || {
                    molecule.with(|m| m.name.clone())
                }>{move || molecule.get().name}</h1>
                <Show when=move || { molecule.get().metadata.contains_key("source:provider") }>
                    <p class="source-provenance">
                        {move || {
                            let m = molecule.get();
                            let mut parts = vec![
                                format!(
                                    "Source: {}",
                                    m
                                        .metadata
                                        .get("source:provider")
                                        .map(String::as_str)
                                        .unwrap_or("unknown"),
                                ),
                                m
                                    .metadata
                                    .get("source:accession_version")
                                    .or_else(|| m.metadata.get("source:identifier"))
                                    .cloned()
                                    .unwrap_or_else(|| "record".into()),
                            ];
                            if let Some(id) = m.metadata.get("source:sequence_id") {
                                parts.push(format!("sequence {id}"));
                            }
                            if let Some(category) = m.metadata.get("source:addgene_completeness") {
                                parts.push(format!("{category} record (provider label)"));
                            }
                            parts
                                .push(
                                    format!(
                                        "retrieved {}",
                                        m
                                            .metadata
                                            .get("source:retrieved_at")
                                            .map(String::as_str)
                                            .unwrap_or("unknown"),
                                    ),
                                );
                            parts.join(" · ")
                        }}
                    </p>
                </Show>
            </div>
            <div class="restriction-quick-controls">
                <label>
                    <input
                        type="checkbox"
                        aria-label="Show restriction enzymes in editor"
                        prop:checked=move || restrictions.visible.get()
                        disabled=move || {
                            molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                        }
                        on:change=move |e| { restrictions.visible.set(event_target_checked(&e)) }
                    />
                    <span>"RE sites"</span>
                </label>
                <button class="text-tool" on:click=move |_| panel.set("restriction")>
                    "Choose enzymes"
                </button>
                <span class="restriction-quick-count">
                    {move || {
                        restrictions
                            .displayed
                            .with(|v| {
                                v.as_ref()
                                    .map(|sites| format!("{} shown", sites.len()))
                                    .unwrap_or_else(|| {
                                        if restrictions.busy.get() {
                                            "Scanning…".into()
                                        } else {
                                            String::new()
                                        }
                                    })
                            })
                    }}
                </span>
            </div>
        </div>
    }
}

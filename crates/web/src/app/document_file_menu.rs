//! The active document's File menu and its current export actions.
use crate::workspace::{session::WorkspaceSession, shell_state::ShellState};
use collagene_core::formats::{
    sequence::{
        TextFormat,
        file_service::{ExportProfile, OriginalKind},
    },
    snapgene,
};
use collagene_model::{Alphabet, Molecule};
use leptos::prelude::*;
use std::sync::Arc;

#[component]
pub(super) fn DocumentFileMenu(
    session: WorkspaceSession,
    shell: ShellState,
    molecule: Memo<Molecule>,
    has_open_document: Memo<bool>,
    pending_sbol: RwSignal<Option<Arc<Vec<u8>>>>,
) -> impl IntoView {
    let workspace_restoring = session.workspace_restoring;
    let attachments = session.attachments;
    let message = shell.message;
    let modal = shell.modal;
    let modal_error = shell.modal_error;
    let download = move |molecule: Molecule, profile: ExportProfile| {
        let sources = if matches!(
            profile,
            ExportProfile::NativeDocument
                | ExportProfile::Original(
                    OriginalKind::Collagene | OriginalKind::Benchling | OriginalKind::Geneious
                )
        ) {
            match session.original_sources_for(&molecule) {
                Ok(sources) => sources,
                Err(error) => {
                    message.set(error);
                    return;
                }
            }
        } else {
            Default::default()
        };
        crate::io::native_files::download(
            molecule,
            profile,
            sources,
            session.export_context_guard(),
            message,
        );
    };
    let save_file = move |_| download(molecule.get_untracked(), ExportProfile::NativeDocument);
    let export_genbank = move |_| {
        let source = molecule.get_untracked();
        if source.sequence.alphabet() == Alphabet::Protein {
            modal_error.set(String::new());
            modal.set("protein_genpept");
            return;
        }
        download(source, ExportProfile::Text(TextFormat::GenBank));
    };
    let export_uniprot = move |_| {
        modal_error.set(String::new());
        modal.set("protein_uniprot");
    };
    let export_map = move |_| {
        modal_error.set(String::new());
        modal.set("map_export");
    };
    let open_images = move |_| {
        modal_error.set(String::new());
        modal.set("image_evidence");
    };
    let export_snapgene = move |_| {
        modal_error.set(String::new());
        modal.set("compat_snapgene");
    };
    let export_xdna = move |_| {
        modal_error.set(String::new());
        modal.set("compat_xdna");
    };
    let export_gcg = move |_| {
        modal_error.set(String::new());
        modal.set("compat_gcg");
    };
    let export_sbol = move |_| {
        let retained = molecule.with_untracked(|m| {
            m.metadata.get("sbol:source_hash").and_then(|hash| {
                attachments.with_untracked(|assets| {
                    assets
                        .get(hash)
                        .filter(|a| {
                            a.kind == crate::io::sbol_exchange::ATTACHMENT_KIND
                                && a.media_type == crate::io::sbol_exchange::MEDIA_TYPE
                                && blake3::hash(&a.bytes).to_hex().as_str() == hash
                        })
                        .map(|a| std::sync::Arc::new(a.bytes.clone()))
                })
            })
        });
        pending_sbol.set(retained);
        modal_error.set(String::new());
        modal.set("sbol");
    };
    let document_settings = move |_| {
        modal_error.set(String::new());
        modal.set("document");
    };
    let export_fasta = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Text(TextFormat::Fasta),
        )
    };
    let export_embl = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Text(TextFormat::Embl),
        )
    };
    let original_protein = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::Protein),
        )
    };
    let original_genbank = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::GenBank),
        )
    };
    let original_snapgene = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::SnapGene),
        )
    };
    let original_geneious = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::Geneious),
        )
    };
    let original_benchling = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::Benchling),
        )
    };
    let original_trace = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::Trace),
        )
    };
    let original_legacy = move |_| {
        download(
            molecule.get_untracked(),
            ExportProfile::Original(OriginalKind::Collagene),
        )
    };
    let genbank_label = move || {
        if molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein) {
            "Export GenPept"
        } else {
            "Export GenBank"
        }
    };
    view! {
        <div class="document-actions">
            <details class="document-file-menu" data-transient-menu="">
                <summary class="button secondary">"File ▾"</summary>
                <div class="document-file-menu-content">
                    <button class="button secondary" disabled=move||workspace_restoring.get()||!has_open_document.get() on:click=document_settings>"Document settings…"</button>
                    <hr/>
                    <button class="button secondary" disabled=move||workspace_restoring.get() on:click=move|_|{modal_error.set(String::new());modal.set("migration");}>"Import files or folder…"</button>
                    <button class="button secondary" disabled=move||workspace_restoring.get() on:click=move|_|{modal_error.set(String::new());modal.set("workspace");}>"Workspace files…"</button>
                    <button class="button secondary" on:click=save_file>"Save .cg2"</button>
                    <button class="button secondary" on:click=export_genbank>{genbank_label}</button>
                    <hr/>
                    <div class="document-extra-file-actions">
                        <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein)>
                            <button class="button secondary" on:click=export_uniprot>"Export UniProt"</button>
                        </Show>
                        <button class="button secondary"
                            disabled=move || workspace_restoring.get() || !has_open_document.get()
                            on:click=export_map>"Export map"</button>
                        <button class="button secondary"
                            disabled=move || workspace_restoring.get() || !has_open_document.get()
                            on:click=open_images>"Images…"</button>
                        <button class="button secondary" on:click=export_snapgene>"Export SnapGene"</button>
                        <button class="button secondary" on:click=export_xdna>"Export XDNA"</button>
                        <button class="button secondary" on:click=export_gcg>"Export GCG"</button>
                        <button class="button secondary" on:click=export_sbol>"Export SBOL"</button>
                        <button class="button secondary" on:click=export_fasta>"FASTA"</button>
                        <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)>
                            <button class="button secondary" on:click=export_embl>"EMBL"</button>
                        </Show>
                        <Show when=move || molecule.with(|m| m.metadata.contains_key("protein:original:chunks"))>
                            <button class="button secondary" on:click=original_protein>"Original protein input"</button>
                        </Show>
                        <Show when=move || molecule.with(|m| m.original_genbank.is_some())>
                            <button class="button secondary"
                                title="Download the exact original GenBank input, before edits"
                                on:click=original_genbank>"Original GenBank input"</button>
                        </Show>
                        <Show when=move || molecule.get().metadata.contains_key(snapgene::ORIGINAL_BASE64_KEY)>
                            <button class="button secondary" on:click=original_snapgene>"Original .dna"</button>
                        </Show>
                        <Show when=move || molecule.with(|m| collagene_core::formats::original::source::has_format(m, collagene_core::formats::original::source::Format::Geneious))>
                            <button class="button secondary"
                                title="Download the exact original Geneious input, before edits"
                                disabled=move || workspace_restoring.get() || !has_open_document.get()
                                on:click=original_geneious>"Original .geneious"</button>
                        </Show>
                        <Show when=move || molecule.with(|m| collagene_core::formats::original::source::has_format(m, collagene_core::formats::original::source::Format::Benchling))>
                            <button class="button secondary"
                                disabled=move || workspace_restoring.get() || !has_open_document.get()
                                on:click=original_benchling>"Original Benchling response"</button>
                        </Show>
                        <Show when=move || molecule.get().metadata.contains_key("trace_original_base64")>
                            <button class="button secondary" on:click=original_trace>"Original trace"</button>
                        </Show>
                        <Show when=move || molecule.with(|doc| {
                            collagene_core::formats::original::source::binding(doc).ok().flatten().is_some_and(|binding| matches!(binding.format, collagene_core::formats::original::source::Format::CollageneXml | collagene_core::formats::original::source::Format::Xdna))
                        })>
                            <button class="button secondary" on:click=original_legacy>"Original legacy file"</button>
                        </Show>
                    </div>
                </div>
            </details>
        </div>
    }
}

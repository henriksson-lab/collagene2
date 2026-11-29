//! The active document's File menu and its current export actions.
use crate::workspace::{session::WorkspaceSession, shell_state::ShellState};
use collagene_core::{
    formats::{benchling, geneious, sequence as formats, snapgene},
    protocol,
    review::reads::traces,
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
    let save_file = move |_: web_sys::MouseEvent| {
        let mol = molecule.get_untracked();
        match protocol::save_document(&mol) {
            Ok(bytes) => crate::io::download::download_with_completion(
                &format!("{}.cg2", mol.name),
                "application/octet-stream",
                &bytes,
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(e) = result {
                        message.set(e)
                    }
                },
            ),
            Err(e) => message.set(e.to_string()),
        }
    };
    let export_genbank = move |_| {
        let mol = molecule.get_untracked();
        if mol.sequence.alphabet() == Alphabet::Protein {
            modal_error.set(String::new());
            modal.set("protein_genpept");
            return;
        }
        match formats::export_with_report(&mol, formats::TextFormat::GenBank) {
            Ok(report) => crate::io::download::download_with_completion(
                &format!("{}.gb", mol.name),
                "text/plain",
                report.text.as_bytes(),
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(e) = result {
                        message.set(e)
                    } else {
                        message.set(report.warnings.join(" "));
                    }
                },
            ),
            Err(e) => message.set(e.to_string()),
        }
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
        let mol = molecule.get_untracked();
        match formats::export_with_report(&mol, formats::TextFormat::Fasta) {
            Ok(report) => crate::io::download::download_with_completion(
                &format!("{}.fasta", mol.name),
                "text/plain",
                report.text.as_bytes(),
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(error) = result {
                        message.set(error);
                    } else {
                        message.set(report.warnings.join(" "));
                    }
                },
            ),
            Err(e) => message.set(e.to_string()),
        }
    };
    let export_embl = move |_| match formats::export_with_report(
        &molecule.get_untracked(),
        formats::TextFormat::Embl,
    ) {
        Ok(report) => crate::io::download::download_with_completion(
            "sequence.embl",
            "text/plain",
            report.text.as_bytes(),
            move |result| {
                if message.try_get_untracked().is_none() {
                    return;
                }
                if let Err(e) = result {
                    message.set(e);
                } else {
                    message.set(report.warnings.join(" "));
                }
            },
        ),
        Err(e) => message.set(e.to_string()),
    };
    let original_protein = move |_| {
        let source = molecule.get_untracked();
        let guard = session.export_context_guard();
        match collagene_core::formats::protein::original_bytes(&source) {
            Ok(bytes) => crate::io::download::download_with_completion_guarded(
                "original-protein-input.txt",
                "text/plain",
                &bytes,
                move || guard.run(()),
                move |result| {
                    if message.try_get_untracked().is_some() {
                        match result{Ok(())=>message.set("Original protein source saved; it does not represent subsequent edits.".into()),Err(e)=>message.set(e)}
                    }
                },
            ),
            Err(e) => message.set(e.to_string()),
        }
    };
    let original_genbank = move |_| {
        molecule.with_untracked(|m| {
            if let Some(raw) = &m.original_genbank {
                crate::io::download::download_with_completion(
                    "original-input.gb",
                    "text/plain",
                    raw.as_bytes(),
                    move |result| {
                        if message.try_get_untracked().is_none() {
                            return;
                        }
                        if let Err(e) = result {
                            message.set(e);
                        }
                    },
                )
            }
        })
    };
    let original_snapgene =
        move |_| match snapgene::original_snapgene_bytes(&molecule.get_untracked()) {
            Ok(bytes) => crate::io::download::download_with_completion(
                "original.dna",
                "application/octet-stream",
                &bytes,
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(e) = result {
                        message.set(e);
                    }
                },
            ),
            Err(e) => message.set(e.to_string()),
        };
    let original_geneious = move |_| {
        let guard = session.export_context_guard();
        let original = molecule.with_untracked(geneious::original_geneious_bytes);
        match original {
            Ok(bytes) => crate::io::download::download_with_completion_guarded(
                "original.geneious",
                "application/octet-stream",
                &bytes,
                move || guard.run(()),
                move |result| {
                    if message.try_get_untracked().is_some() {
                        match result {
                            Ok(()) => message.set(
                                "Original Geneious input saved, before subsequent edits.".into(),
                            ),
                            Err(error) => message.set(error),
                        }
                    }
                },
            ),
            Err(error) => message.set(error.to_string()),
        }
    };
    let original_benchling = move |_| {
        let guard = session.export_context_guard();
        match molecule.with_untracked(benchling::original_bytes) {
            Ok(bytes) => crate::io::download::download_with_completion_guarded(
                "original-benchling.json",
                "application/json",
                &bytes,
                move || guard.run(()),
                move |result| {
                    if message.try_get_untracked().is_some() {
                        match result {
                            Ok(()) => message.set("Original Benchling response saved.".into()),
                            Err(error) => message.set(error),
                        }
                    }
                },
            ),
            Err(error) => message.set(error.to_string()),
        }
    };
    let original_trace = move |_| match traces::original_trace_bytes(&molecule.get_untracked()) {
        Ok(bytes) => {
            let extension = if bytes.starts_with(b"ABIF") {
                "ab1"
            } else {
                "scf"
            };
            crate::io::download::download_with_completion(
                &format!("original.{extension}"),
                "application/octet-stream",
                &bytes,
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(e) = result {
                        message.set(e);
                    }
                },
            )
        }
        Err(e) => message.set(e.to_string()),
    };
    let original_legacy = move |_| match collagene_core::formats::original::original_legacy_bytes(
        &molecule.get_untracked(),
    ) {
        Ok(bytes) => {
            let extension = if collagene_core::formats::original::is_collagene_xml(&bytes) {
                "xml"
            } else {
                "xdna"
            };
            crate::io::download::download_with_completion(
                &format!("original-legacy.{extension}"),
                "application/octet-stream",
                &bytes,
                move |result| {
                    if message.try_get_untracked().is_none() {
                        return;
                    }
                    if let Err(error) = result {
                        message.set(error);
                    }
                },
            )
        }
        Err(error) => message.set(error.to_string()),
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
                    <button class="button secondary" disabled=move||workspace_restoring.get() on:click=move|_|{modal_error.set(String::new());modal.set("migration");}>"Import files or folder…"</button>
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
                        <button class="button secondary" on:click=document_settings>"Document settings"</button>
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
                        <Show when=move || molecule.with(|m| m.metadata.contains_key(geneious::ORIGINAL_BASE64_KEY))>
                            <button class="button secondary"
                                title="Download the exact original Geneious input, before edits"
                                disabled=move || workspace_restoring.get() || !has_open_document.get()
                                on:click=original_geneious>"Original .geneious"</button>
                        </Show>
                        <Show when=move || molecule.with(|m| m.metadata.contains_key(benchling::ORIGINAL_BASE64_KEY))>
                            <button class="button secondary"
                                disabled=move || workspace_restoring.get() || !has_open_document.get()
                                on:click=original_benchling>"Original Benchling response"</button>
                        </Show>
                        <Show when=move || molecule.get().metadata.contains_key("trace_original_base64")>
                            <button class="button secondary" on:click=original_trace>"Original trace"</button>
                        </Show>
                        <Show when=move || molecule.with(|doc| {
                            doc.metadata.contains_key(collagene_core::formats::original::ORIGINAL_BASE64_KEY)
                        })>
                            <button class="button secondary" on:click=original_legacy>"Original legacy file"</button>
                        </Show>
                    </div>
                </div>
            </details>
        </div>
    }
}

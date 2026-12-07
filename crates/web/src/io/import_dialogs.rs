//! File admission and source-review dialogs owned by the import domain.
use super::controller::ImportState;
use crate::{
    viewer::sequence::selection::ViewerSelection,
    workspace::{
        session::{MAX_WORKSPACE_BYTES, WorkspaceSession, document_bytes, open_histories},
        shell_state::ShellState,
    },
};
use collagene_core::{
    documents::{transfer, workspace::Workspace},
    formats::{oligos as oligo_formats, sequence as formats},
};
use collagene_model::{Alphabet, Molecule};
use leptos::prelude::*;
use std::sync::Arc;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::spawn_local;

/// Shared navigation preserves the selected source event across a deferred tab mount.
fn source_navigation(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
) -> Callback<(usize, Vec<(usize, usize)>)> {
    let WorkspaceSession {
        documents,
        active,
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    let ViewerSelection {
        selection,
        selected_feature,
        search_regions,
        has_open_document,
        ..
    } = viewer;
    let modal = shell.modal;
    Callback::new(move |(index, parts): (usize, Vec<(usize, usize)>)| {
        if workspace_restoring.get_untracked() {
            return;
        }
        let Some((id, event, revision)) = documents.with_untracked(|docs| {
            docs.get(index).map(|doc| {
                (
                    doc.id.clone(),
                    doc.head_event().to_string(),
                    doc.molecule.revision(),
                )
            })
        }) else {
            return;
        };
        let epoch = workspace_epoch.get_untracked();
        let apply = move |deferred: bool| {
            if workspace_epoch.try_get_untracked() != Some(epoch)
                || workspace_restoring.try_get_untracked().unwrap_or(true)
            {
                return;
            }
            if !documents.with_untracked(|docs| {
                docs.get(active.get_untracked())
                    .is_some_and(|doc| doc.id == id && doc.head_event() == event)
            }) {
                return;
            }
            if deferred
                && (selection.get_untracked().is_some()
                    || selected_feature.get_untracked().is_some()
                    || search_regions.get_untracked().is_some())
            {
                return;
            }
            batch(|| {
                selected_feature.set(None);
                selection.set(if parts.len() == 1 {
                    parts.first().copied()
                } else {
                    None
                });
                search_regions.set(Some((revision, parts)));
            });
        };
        modal.set("");
        if active.get_untracked() == index && has_open_document.get_untracked() {
            apply(false);
        } else {
            active.set(index);
            let frame = wasm_bindgen::closure::Closure::once_into_js(move || apply(true));
            if let Some(window) = web_sys::window() {
                let _ = window.request_animation_frame(frame.unchecked_ref());
            }
        }
    })
}

#[component]
pub(crate) fn ImportDialogs(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    state: ImportState,
    fastq_encoding: RwSignal<Option<oligo_formats::QualityEncoding>>,
    import_text: RwSignal<String>,
    pending_compat_import: RwSignal<
        Option<(Arc<Vec<u8>>, String, formats::file_service::ImportReview)>,
    >,
    native_destination: RwSignal<Option<collagene_library_protocol::FolderId>>,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    validate_workspace_frame: Callback<Workspace, Result<(), String>>,
    apply_imported_workspace: Callback<Workspace, Result<(), String>>,
    keep_variant_source: Callback<(), Result<(), String>>,
    keep_read_source: Callback<(), Result<(), String>>,
    open_variant_preview: Callback<(Molecule, String), Result<(), String>>,
    import_oligos: Callback<(oligo_formats::OligoTable, formats::ImportReport), Result<(), String>>,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    let ShellState {
        panel,
        message,
        modal,
        modal_error,
    } = shell;
    let ImportState {
        pending_fastq,
        pending_variants,
        pending_read_alignment,
        pending_oligo,
        existing_oligo,
        ..
    } = state;
    let reference_documents = Memo::new(move |_| {
        documents.with(|docs| {
            docs.iter()
                .enumerate()
                .filter(|(_, doc)| doc.molecule.sequence.alphabet() == Alphabet::Dna)
                .map(|(index, doc)| {
                    (
                        index,
                        doc.molecule.name.clone(),
                        format!("{}:{}:{}", workspace_epoch.get(), doc.id, doc.head_event()),
                    )
                })
                .collect::<Vec<_>>()
        })
    });
    let get_document = Callback::new(move |index: usize| {
        documents.with_untracked(|docs| {
            docs.get(index).and_then(|doc| {
                collagene_model::bounds::model_preflight(&[&doc.molecule])
                    .ok()
                    .map(|_| doc.molecule.clone())
            })
        })
    });
    let navigate_source = source_navigation(session, viewer, shell);
    view! {
        <Show when=move || modal.get() == "variants">
            <p class="helper">
                "Declared file alleles and genotype columns are source evidence. Choose an actual DNA reference and a one-based alternative explicitly before checking or creating a design."
            </p>
            <button
                class="button secondary"
                disabled=move || workspace_restoring.get()
                on:click=move |_| {
                    if let Err(error) = keep_variant_source.run(()) {
                        modal_error.set(error)
                    }
                }
            >
                "Keep original source in workspace"
            </button>
            {move || {
                pending_variants
                    .get()
                    .map(|(source, format, name)| {
                        view! {
                            <crate::genomes::variants_view::VariantPanel
                                source=source
                                format=format
                                name=name
                                documents=reference_documents
                                get_document=get_document
                                on_navigate=navigate_source
                                on_preview=open_variant_preview
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || modal.get() == "read_alignments">
            <p class="helper">
                "Keep the original source in this workspace to reopen it later. Mapping claims remain unverified until checked against an explicitly selected DNA document."
            </p>
            <button
                class="button secondary"
                disabled=move || workspace_restoring.get()
                on:click=move |_| {
                    if let Err(error) = keep_read_source.run(()) {
                        modal_error.set(error)
                    }
                }
            >
                "Keep original source in workspace"
            </button>
            {move || {
                pending_read_alignment
                    .get()
                    .map(|(source, format, name)| {
                        view! {
                            <crate::reads::read_alignments_view::ReadAlignmentPanel
                                source=source
                                format=format
                                name=name
                                documents=reference_documents
                                get_document=get_document
                                on_navigate=navigate_source
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || modal.get() == "fastq">
            <p>
                "Select the quality encoding supplied by the sequencing source. Phred+33 and Phred+64 overlap; it cannot be inferred from printable characters."
            </p>
            <label>
                "Supplied FASTQ encoding"
                <select
                    aria-label="Supplied FASTQ encoding"
                    prop:value=move || match fastq_encoding.get() {
                        None => "",
                        Some(oligo_formats::QualityEncoding::Phred33) => "33",
                        Some(oligo_formats::QualityEncoding::Phred64) => "64",
                    }
                    on:change=move |e| {
                        fastq_encoding
                            .set(
                                match event_target_value(&e).as_str() {
                                    "33" => Some(oligo_formats::QualityEncoding::Phred33),
                                    "64" => Some(oligo_formats::QualityEncoding::Phred64),
                                    _ => None,
                                },
                            )
                    }
                >
                    <option value="">"Choose supplied encoding"</option>
                    <option value="33">"Phred+33"</option>
                    <option value="64">"Phred+64"</option>
                </select>
            </label>
            <button
                class="button primary"
                disabled=move || fastq_encoding.get().is_none()
                on:click=move |_| {
                    let (Some(bytes), Some(encoding)) = (
                        pending_fastq.get_untracked(),
                        fastq_encoding.get_untracked(),
                    ) else {
                        return;
                    };
                    let task = match session.imports.start() {
                        Ok(task) => task,
                        Err(error) => { modal_error.set(error); return; }
                    };
                    spawn_local(async move {
                        if !task.current() { return; }
                        let result = crate::io::native_files::import_fastq(
                                (*bytes).clone(),
                                encoding,
                                task.cancellation(),
                            )
                            .await;
                        if !task.current()
                            || modal.try_get_untracked().as_deref() != Some("fastq")
                            || !pending_fastq
                                .with_untracked(|current| {
                                    current
                                        .as_ref()
                                        .is_some_and(|current| std::sync::Arc::ptr_eq(
                                            current,
                                            &bytes,
                                        ))
                                })
                        {
                            return;
                        }
                        match result {
                            Ok(report) => {
                                let notice = report.warnings.join(" ");
                                match session.add_import(report) {
                                    Ok(()) => {
                                        message.set(notice);
                                        pending_fastq.set(None);
                                        modal.set("");
                                        panel.set("reads");
                                    }
                                    Err(error) => modal_error.set(error),
                                }
                            }
                            Err(error) => modal_error.set(error),
                        }
                    });
                }
            >
                "Import FASTQ with selected encoding"
            </button>
        </Show>
        <Show when=move || modal.get() == "import">
            <p>
                "Paste GenBank, GenPept, UniProt, EMBL, FASTA, or plain DNA. No project setup needed."
            </p>
            <button
                class="button secondary"
                disabled=move || workspace_restoring.get()
                on:click=move |_| {
                    let text = import_text.get_untracked();
                    if !text.trim_start_matches('\u{feff}').trim_start().starts_with('>') {
                        modal_error
                            .set(
                                "Paste FASTA records beginning with > before choosing their alphabet."
                                    .into(),
                            );
                        return;
                    }
                    pending_compat_import
                        .set(
                            Some((
                                std::sync::Arc::new(text.into_bytes()),
                                "Pasted FASTA".into(),
                                collagene_core::formats::sequence::file_service::ImportReview::Fasta(
                                    None,
                                ),
                            )),
                        );
                    modal_error.set(String::new());
                    modal.set("compat_import");
                }
            >
                "Choose FASTA alphabet"
            </button>
            <textarea
                aria-label="Sequence input"
                rows="12"
                prop:value=move || import_text.get()
                on:input=move |e| import_text.set(event_target_value(&e))
                placeholder=">my_sequence\nACGT…"
            ></textarea>
            <button
                class="button primary"
                on:click=move |_| {
                    let text = import_text.get_untracked();
                    if text.starts_with("##fileformat=VCF") {
                        if text.len() > 16 * 1024 * 1024 {
                            modal_error
                                .set("Variant source exceeds the 16 MiB browser profile.".into());
                            return;
                        }
                        pending_variants
                            .set(
                                Some((
                                    std::sync::Arc::new(text.into_bytes()),
                                    collagene_core::review::variants::session::FileFormat::Vcf,
                                    "pasted.vcf".into(),
                                )),
                            );
                        modal_error.set(String::new());
                        modal.set("variants");
                        return;
                    }
                    if [
                        b"@HD\t".as_slice(),
                        b"@SQ\t".as_slice(),
                        b"@RG\t".as_slice(),
                        b"@PG\t".as_slice(),
                        b"@CO\t".as_slice(),
                    ]
                        .iter()
                        .any(|prefix| text.as_bytes().starts_with(prefix))
                    {
                        if text.len() > collagene_core::review::reads::session::MAX_SOURCE_BYTES {
                            modal_error
                                .set(
                                    "This browser read-alignment profile accepts sources up to 16 MiB."
                                        .into(),
                                );
                            return;
                        }
                        pending_read_alignment
                            .set(
                                Some((
                                    std::sync::Arc::new(text.into_bytes()),
                                    collagene_core::review::reads::session::FileFormat::Sam,
                                    "pasted.sam".into(),
                                )),
                            );
                        modal_error.set(String::new());
                        modal.set("read_alignments");
                        return;
                    }
                    if text.as_bytes().first() == Some(&b'@') {
                        pending_fastq.set(Some(std::sync::Arc::new(text.into_bytes())));
                        fastq_encoding.set(None);
                        modal.set("fastq");
                        return;
                    }
                    let task = match session.imports.start() {
                        Ok(task) => task,
                        Err(error) => { modal_error.set(error); return; }
                    };
                    let expected = text.clone();
                    spawn_local(async move {
                        if !task.current() { return; }
                        let result = crate::io::native_files::import_text(text, task.cancellation()).await;
                        if !task.current()
                            || modal.try_get_untracked().as_deref() != Some("import")
                            || import_text.try_get_untracked().as_ref() != Some(&expected)
                        {
                            return;
                        }
                        match result {
                            Ok(report) => {
                                let notice = report.warnings.join(" ");
                                if let Err(error) = session.add_import(report) {
                                    modal_error.set(error);
                                    return;
                                }
                                message.set(notice);
                                modal.set("");
                                import_text.set(String::new());
                            }
                            Err(error) => modal_error.set(error),
                        }
                    });
                }
            >
                "Open sequence"
            </button>
        </Show>
        <Show when=move || modal.get() == "url">
            <crate::io::source_import::SourceImport on_import={
                let epoch = workspace_epoch.get_untracked();
                Callback::new(move |report: formats::ImportReport| {
                    if epoch != workspace_epoch.get_untracked() {
                        return Err(
                            "The workspace changed during retrieval. Import the source again in this workspace."
                                .into(),
                        );
                    }
                    let notice = report.warnings.join(" ");
                    session.add_import(report)?;
                    message.set(notice);
                    modal.set("");
                    Ok(())
                })
            } />
        </Show>
        <Show when=move || modal.get() == "migration">
            <crate::io::migration::MigrationImport
                destination=Signal::derive(move || native_destination.get())
                snapshot=contig_snapshot
                validate=validate_workspace_frame
                on_restore=apply_imported_workspace
                epoch=workspace_epoch
                locked=Signal::derive(move || workspace_restoring.get())
            />
        </Show>
        <Show when=move || {
            modal.get() == "compat_import"
        }>
            {move || {
                pending_compat_import
                    .get()
                    .map(|(source, name, profile)| {
                        let selected = source.clone();
                        let context = session.export_context_guard();
                        let guard = Callback::new(move |()| {
                            context.run(())?;
                            if modal.get_untracked() != "compat_import" {
                                return Err("The import review closed.".into());
                            }
                            if !pending_compat_import
                                .with_untracked(|p| {
                                    p
                                        .as_ref()
                                        .is_some_and(|(current, _, _)| std::sync::Arc::ptr_eq(
                                            current,
                                            &selected,
                                        ))
                                })
                            {
                                return Err(
                                    "The selected import source changed; reopen its review.".into(),
                                );
                            }
                            Ok(())
                        });
                        view! {
                            <crate::io::sequence_compat_import::SequenceCompatImport
                            imports=session.imports
                                source
                                name
                                profile
                                guard
                                on_import=Callback::new(move |report: formats::ImportReport| {
                                    let notice = report.warnings.join(" ");
                                    session.add_import(report)?;
                                    message.set(notice);
                                    modal.set("");
                                    pending_compat_import.set(None);
                                    Ok(())
                                })
                            />
                        }
                    })
            }}
        </Show>
        <Show when=move || modal.get() == "oligos">
            <crate::io::oligo_import::OligoImport
                on_import=import_oligos
                existing=existing_oligo.get_untracked()
                initial_text=pending_oligo.get_untracked()
            />
        </Show>
    }
}

#[component]
pub(crate) fn SbolImportDialog(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    state: ImportState,
    assembly_draft: RwSignal<crate::assembly::draft::model::Draft>,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    candidate: RwSignal<Option<transfer::Candidate>>,
    stored_candidates: RwSignal<Vec<transfer::Candidate>>,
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
    let molecule = viewer.molecule;
    let ShellState { modal, message, .. } = shell;
    let pending_sbol = state.pending_sbol;
    view! {
        <Show when=move || {
            modal.get() == "sbol"
        }>
            {move || {
                let source = pending_sbol.get();
                let expected_source = source.clone();
                let context_guard = session.export_context_guard();
                let guard = Callback::new(move |()| {
                    context_guard.run(())?;
                    let current = pending_sbol
                        .try_get_untracked()
                        .ok_or("The SBOL source view closed.")?;
                    let same = match (&expected_source, &current) {
                        (None, None) => true,
                        (Some(a), Some(b)) => std::sync::Arc::ptr_eq(a, b),
                        _ => false,
                    };
                    if !same {
                        return Err("The selected SBOL source changed; reopen its review.".into());
                    }
                    Ok(())
                });
                let document_id = documents
                    .with_untracked(|docs| {
                        docs
                            .get(active.get_untracked())
                            .map(|d| d.id.clone())
                            .unwrap_or_else(|| "no-active-document".into())
                    });
                view! {
                    <crate::io::sbol_exchange::SbolExchangeDialog
                        bytes=source
                        current=std::sync::Arc::new(molecule.get_untracked())
                        document_id
                        epoch=workspace_epoch
                        draft=assembly_draft
                        snapshot=contig_snapshot
                        workspace_busy=workspace_restoring
                        guard
                        on_close=Callback::new(move |()| {
                            pending_sbol.set(None);
                            modal.set("");
                        })
                        on_import=Callback::new(move |
                            (
                                product,
                                attachment,
                            ): (
                                Molecule,
                                Option<collagene_core::documents::workspace::WorkspaceAttachment>,
                            ),
                        | -> Result<(), String> {
                            guard.run(())?;
                            let mut docs = documents.get_untracked();
                            if docs.len() >= 1000
                                || docs.iter().map(|d| document_bytes(&d.molecule)).sum::<usize>()
                                    + document_bytes(&product) > MAX_WORKSPACE_BYTES
                            {
                                return Err(
                                    "This SBOL projection exceeds the workspace document/memory limit."
                                        .into(),
                                );
                            }
                            let index = docs.len();
                            let additions = open_histories(vec![product], &docs)?;
                            docs.extend(additions);
                            let mut assets = attachments.get_untracked();
                            if let Some(asset) = attachment {
                                let hash = blake3::hash(&asset.bytes).to_hex().to_string();
                                if let Some(existing) = assets.get(&hash) {
                                    if existing.kind != asset.kind
                                        || existing.media_type != asset.media_type
                                        || existing.bytes != asset.bytes
                                    {
                                        return Err(
                                            "The SBOL source collides with an existing attachment; no workspace data changed."
                                                .into(),
                                        );
                                    }
                                } else {
                                    assets.insert(hash, asset);
                                }
                            }
                            let frame = WorkspaceSession::snapshot(
                                &docs,
                                index,
                                candidate.get_untracked().as_ref(),
                                &stored_candidates.get_untracked(),
                                &assets,
                                &workspace_name.get_untracked(),
                            )?;
                            frame.validate_receipt().map_err(|e| e.to_string())?;
                            batch(|| {
                                documents.set(docs);
                                active.set(index);
                                attachments.set(assets);
                                pending_sbol.set(None);
                            });
                            message
                                .set(
                                    "Reviewed SBOL component imported with its original graph when available; source annotations remain documentary."
                                        .into(),
                                );
                            modal.set("");
                            Ok(())
                        })
                    />
                }
            }}
        </Show>
    }
}

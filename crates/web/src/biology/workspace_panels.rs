//! Current-document scientific inspection; document edits remain on existing controllers.
use crate::{
    biology::{biology_selection::DirectedSelection, controller::BiologyController},
    protocol::controller::PlanState,
    viewer::{alignment::controller::ComparisonController, sequence::selection::ViewerSelection},
    workspace::{
        session::{
            MAX_WORKSPACE_BYTES, WorkspaceSession, document_bytes, recombination_source_info,
        },
        shell_state::ShellState,
    },
};
use collagene_core::{
    documents::{
        history::transition::{AnalysisOrigin, AnalysisProducer},
        reference_edit::Operation as ReferenceEdit,
        workspace::Workspace,
    },
    material::lineage::EventBinding,
};
use collagene_model::{Alphabet, Feature, Location, Molecule, Topology};
use leptos::prelude::*;
use wasm_bindgen::JsCast;

#[component]
pub(crate) fn WorkspaceAnalysisPanels(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    plan: PlanState,
    biology_directed: RwSignal<Option<DirectedSelection>>,
    publish_antibody: Callback<
        Option<std::sync::Arc<crate::biology::antibody::antibody_overlay::Overlay>>,
        Result<(), String>,
    >,
    biology_selection_location: Callback<(), Result<Location, String>>,
    select_biology_location: Callback<(String, Location), Result<(), String>>,
    open_translation_origin: Callback<
        (EventBinding, Option<Vec<(usize, usize)>>),
        Result<(), String>,
    >,
    navigate_comparison: Callback<
        crate::viewer::alignment::compare::Navigation,
        Result<(), String>,
    >,
    navigate_read_call: Callback<crate::reads::contigs::ReadNavigation>,
    record_assembly: Callback<crate::reads::contigs::ArchiveRequest, Result<(), String>>,
    record_donor: Callback<crate::cloning::methods::crispr::DonorRequest, Result<(), String>>,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    restore_workspace_frame: Callback<Workspace>,
    resolve_retained_source: Callback<EventBinding, Result<Molecule, String>>,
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
    let ViewerSelection {
        molecule,
        selection,
        selected_feature,
        search_regions,
        has_open_document,
    } = viewer;
    let ShellState { panel, .. } = shell;
    let PlanState {
        candidate,
        stored_candidates,
        ..
    } = plan;
    let molecule_revision = Memo::new(move |_| molecule.with(Molecule::revision));
    let genome_links = Memo::new(move |_| {
        attachments.with(|assets| {
            assets
                .values()
                .filter(|asset| {
                    asset.kind == collagene_core::tracks::genome::WORKSPACE_ATTACHMENT_KIND
                })
                .filter_map(|asset| collagene_core::tracks::genome::load_link(&asset.bytes).ok())
                .collect::<Vec<_>>()
        })
    });
    let biology = BiologyController {
        session,
        viewer,
        shell,
    };
    let open_translated_protein = biology.open_translated_protein(candidate, stored_candidates);
    let retain_translation_cds = biology.retain_translation_cds();
    let prepare_antibody = biology.prepare_antibody();
    let select_antibody_residue = biology.select_antibody_residue(biology_directed);
    let prepare_protein_liabilities = biology.prepare_protein_liabilities();
    let select_protein_liability = biology.select_protein_liability(biology_directed);
    let annotate_protein_liability = biology.annotate_protein_liability(candidate);
    let saved_rna = biology.saved_rna(candidate, stored_candidates);
    let resolve_rna = biology.resolve_rna();
    let save_rna = biology.save_rna(contig_snapshot);
    let load_rna = biology.load_rna(contig_snapshot);
    let delete_rna = biology.delete_rna(contig_snapshot);
    let comparison = ComparisonController {
        session,
        viewer,
        shell,
    };
    let saved_comparisons = comparison.saved_comparisons(candidate, stored_candidates);
    let save_comparison = comparison.save_comparison(contig_snapshot);
    let reopen_comparison = comparison.reopen_comparison(contig_snapshot);
    let prepare_similarity = comparison.prepare_similarity();
    let guard_similarity = comparison.guard_similarity();
    let design_check_source =
        Memo::new(move |_| documents.with(|docs| recombination_source_info(&docs[active.get()])));
    let select_design_check = Callback::new(move |spans: Vec<(usize, usize)>| {
        if workspace_restoring.get_untracked() {
            return;
        }
        let length = molecule.with_untracked(|m| m.sequence.len());
        if spans.is_empty()
            || spans
                .iter()
                .any(|(start, end)| start >= end || *end > length)
        {
            return;
        }
        batch(|| {
            selected_feature.set(None);
            biology_directed.set(None);
            selection.set(if spans.len() == 1 {
                spans.first().copied()
            } else {
                None
            });
            search_regions.set(Some((molecule_revision.get_untracked(), spans)));
        });
    });
    view! {
        <Show when=move || panel.get() == "screening">
            <crate::cloning::screening::ScreeningPanel
                source=design_check_source
                epoch=workspace_epoch
                workspace_busy=workspace_restoring
                get_workspace=contig_snapshot
                on_select=select_design_check
            />
        </Show>
        <Show when=move || panel.get() == "construct_qc">
            <crate::biology::construct_qc_view::ConstructQcPanel
                source=design_check_source
                get_molecule=Callback::new(move |()| molecule.get_untracked())
                epoch=workspace_epoch
                on_select=select_design_check
                workspace_busy=workspace_restoring
                get_workspace=contig_snapshot
            />
        </Show>
        <Show when=move || panel.get() == "assembly_standards">
            <crate::assembly::standards_view::AssemblyStandardsPanel
                source=design_check_source
                get_molecule=Callback::new(move |()| molecule.get_untracked())
                epoch=workspace_epoch
                on_select=select_design_check
            />
        </Show>
        <Show when=move || panel.get() == "oligo_collection">
            <crate::primers::collection_binding_view::OligoCollectionPanel
                get_workspace=contig_snapshot
                source=design_check_source
                get_molecule=Callback::new(move |()| molecule.get_untracked())
                epoch=workspace_epoch
                on_select=select_design_check
            />
        </Show>
        <Show when=move || panel.get() == "methylation">
            <crate::biology::methylation::MethylationPanel
                source=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            let d = &docs[active.get()];
                            crate::biology::methylation::SourceInfo {
                                binding: crate::reads::contigs::ReadBinding {
                                    document_id: d.id.clone(),
                                    event_id: d.head_event().to_string(),
                                    revision: d.molecule.revision(),
                                },
                                name: d.molecule.name.clone(),
                                length: d.molecule.sequence.len(),
                                alphabet: d.molecule.sequence.alphabet(),
                            }
                        })
                })
                get_molecule=Callback::new(move |()| molecule.get_untracked())
                epoch=workspace_epoch
                on_navigate=navigate_read_call
                on_digest=Callback::new(move |()| panel.set("enzymes"))
            />
        </Show>
        <Show when=move || panel.get() == "genomes">
            <crate::genomes::genomes::GenomePanel
                links=genome_links
                epoch=workspace_epoch
                on_link=Callback::new(move |
                    link: collagene_core::tracks::genome::ReferenceLink,
                | -> Result<(), String> {
                    if workspace_restoring.get_untracked() {
                        return Err("Wait for workspace restoration.".into());
                    }
                    let (hash, attachment) = collagene_core::tracks::genome::make_attachment(&link)
                        .map_err(|e| e.to_string())?;
                    let mut assets = attachments.get_untracked();
                    assets
                        .retain(|_, a| {
                            a.kind != collagene_core::tracks::genome::WORKSPACE_ATTACHMENT_KIND
                                || collagene_core::tracks::genome::load_link(&a.bytes)
                                    .is_ok_and(|old| old.role != link.role)
                        });
                    assets.insert(hash, attachment);
                    let frame = documents
                        .with_untracked(|docs| WorkspaceSession::snapshot(
                            docs,
                            active.get_untracked(),
                            candidate.get_untracked().as_ref(),
                            &stored_candidates.get_untracked(),
                            &assets,
                            &workspace_name.get_untracked(),
                        ))?;
                    frame.validate_receipt().map_err(|e| e.to_string())?;
                    attachments.set(assets);
                    Ok(())
                })
                on_unlink=Callback::new(move |role: String| -> Result<(), String> {
                    if workspace_restoring.get_untracked() {
                        return Err("Wait for workspace restoration.".into());
                    }
                    attachments
                        .update(|assets| {
                            assets
                                .retain(|_, a| {
                                    a.kind
                                        != collagene_core::tracks::genome::WORKSPACE_ATTACHMENT_KIND
                                        || collagene_core::tracks::genome::load_link(&a.bytes)
                                            .is_ok_and(|l| l.role != role)
                                })
                        });
                    Ok(())
                })
            />
        </Show>
        <Show when=move || panel.get() == "crispr">
            <crate::cloning::methods::crispr::CrisprPanel
                source=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            let d = &docs[active.get()];
                            crate::cloning::methods::crispr::DocumentInfo {
                                binding: crate::reads::contigs::ReadBinding {
                                    document_id: d.id.clone(),
                                    event_id: d.head_event().to_string(),
                                    revision: d.molecule.revision(),
                                },
                                name: d.molecule.name.clone(),
                                length: d.molecule.sequence.len(),
                                alphabet: d.molecule.sequence.alphabet(),
                                topology: d.molecule.topology,
                            }
                        })
                })
                documents=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            docs
                                .iter()
                                .map(|d| crate::cloning::methods::crispr::DocumentInfo {
                                    binding: crate::reads::contigs::ReadBinding {
                                        document_id: d.id.clone(),
                                        event_id: d.head_event().to_string(),
                                        revision: d.molecule.revision(),
                                    },
                                    name: d.molecule.name.clone(),
                                    length: d.molecule.sequence.len(),
                                    alphabet: d.molecule.sequence.alphabet(),
                                    topology: d.molecule.topology,
                                })
                                .collect()
                        })
                })
                get_document=Callback::new(move |id: String| {
                    documents
                        .with_untracked(|docs| {
                            docs.iter().find(|d| d.id == id).map(|d| d.molecule.clone())
                        })
                })
                capture_array_sources=Callback::new(move |capture| {
                    documents
                        .with_untracked(|docs| crate::sources::array_references::capture(
                            docs,
                            capture,
                        ))
                })
                validate_array_sources=Callback::new(move |
                    sources: Vec<crate::sources::array_references::SourceBinding>|
                {
                    documents
                        .with_untracked(|docs| crate::sources::array_references::validate_sources(
                            docs,
                            &sources,
                        ))
                })
                epoch=workspace_epoch
                on_navigate=navigate_read_call
                on_record=record_donor
            />
        </Show>
        <Show when=move || panel.get() == "contigs">
            <crate::reads::contigs::ContigPanel
                read_options=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            docs
                                .iter()
                                .map(|d| crate::reads::contigs::ReadInfo {
                                    document_id: d.id.clone(),
                                    event_id: d.head_event().to_string(),
                                    revision: d.molecule.revision(),
                                    name: d.molecule.name.clone(),
                                    length: d.molecule.sequence.len(),
                                    eligible: d.molecule.sequence.alphabet() == Alphabet::Dna
                                        && d.molecule.topology == Topology::Linear,
                                    quality_label: if d
                                        .molecule
                                        .metadata
                                        .contains_key("trace_original_base64")
                                    {
                                        "Sanger trace · native caller evidence".into()
                                    } else if d
                                        .molecule
                                        .metadata
                                        .contains_key(
                                            collagene_core::formats::oligos::FASTQ_ORIGINAL_KEY,
                                        )
                                    {
                                        format!(
                                            "FASTQ · {}",
                                            d
                                                .molecule
                                                .metadata
                                                .get("fastq:encoding")
                                                .map(String::as_str)
                                                .unwrap_or("declared encoding"),
                                        )
                                    } else {
                                        "No quality evidence".into()
                                    },
                                })
                                .collect()
                        })
                })
                get_read=Callback::new(move |id: String| {
                    documents
                        .with_untracked(|docs| {
                            docs.iter().find(|d| d.id == id).map(|d| d.molecule.clone())
                        })
                })
                epoch=workspace_epoch
                on_record=record_assembly
                on_navigate=navigate_read_call
            />
        </Show>
        <Show when=move || panel.get() == "codons">
            <crate::biology::codon_design::CodonDesignPanel
                molecule=molecule
                source_identity=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            format!("{}:{}", docs[active.get()].id, docs[active.get()].head_event())
                        })
                })
                epoch=workspace_epoch
                on_open=Callback::new(move |product: Molecule| {
                    if workspace_restoring.get_untracked() {
                        return Err("Wait for the workspace update to finish.".into());
                    }
                    let mut docs = documents.get_untracked();
                    let first = docs.len();
                    if first >= 1000
                        || docs.iter().map(|d| document_bytes(&d.molecule)).sum::<usize>()
                            + document_bytes(&product) > MAX_WORKSPACE_BYTES
                    {
                        return Err(
                            "This derived document exceeds the workspace document or memory limit."
                                .into(),
                        );
                    }
                    let source = docs
                        .get(active.get_untracked())
                        .ok_or("No active source document")?;
                    let prefix = format!("document-{}", &product.revision()[..16]);
                    let mut suffix = 1;
                    let id = loop {
                        let id = format!("{prefix}-{suffix}");
                        if docs.iter().all(|d| d.id != id) {
                            break id;
                        }
                        suffix += 1;
                    };
                    let derived = {
                        let analysis_origin = AnalysisOrigin::preview(
                            AnalysisProducer::CodonDesign,
                            product.revision(),
                        );
                        source
                            .derive_event(
                                source.head_event(),
                                id,
                                product,
                                "Opened codon candidate after independent translation and constraint checks",
                                analysis_origin,
                            )
                    }
                        .map_err(|e| e.to_string())?;
                    docs.push(derived);
                    let frame = WorkspaceSession::snapshot(
                        &docs,
                        first,
                        candidate.get_untracked().as_ref(),
                        &stored_candidates.get_untracked(),
                        &attachments.get_untracked(),
                        &workspace_name.get_untracked(),
                    )?;
                    frame.validate_receipt().map_err(|e| e.to_string())?;
                    batch(|| {
                        documents.set(docs);
                        active.set(first);
                    });
                    Ok(())
                })
            />
        </Show>
        <Show when=move || panel.get() == "translation">
            <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein)>
                <p class="helper">"Open a DNA or RNA sequence to translate it."</p>
            </Show>
            <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)>
                <crate::biology::biology::BiologyPanel
                    source=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    epoch=workspace_epoch
                    selection_location=biology_selection_location
                    on_select_location=select_biology_location
                    on_open_protein=open_translated_protein
                    on_retain_cds=retain_translation_cds
                    molecule=molecule
                    selected_feature=selected_feature
                    selection=selection
                    on_annotate=Callback::new(move |(base, feature): (String, Feature)| {
                        let current = molecule.get_untracked();
                        if current.revision() != base {
                            return Err(
                                "The document changed; rerun ORF analysis before annotating it."
                                    .into(),
                            );
                        }
                        session
                            .commit_document(
                                &base,
                                vec![
                                    ReferenceEdit::SetFeature {
                                        index: None,
                                        feature,
                                    },
                                ],
                            )
                    })
                />
            </Show>
        </Show>
        <Show when=move || panel.get() == "protein">
            <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)>
                <p class="helper">"Open a protein sequence to analyze or design it."</p>
            </Show>
            <crate::biology::biology_source_view::TranslationSourceLink
                molecule
                on_open=open_translation_origin
            />
            <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein)>
                <crate::biology::protein_properties::ProteinPanel molecule=molecule />
                <crate::biology::protein_design::ProteinDesignSection
                    get_workspace=contig_snapshot
                    on_restore=restore_workspace_frame
                    active=Memo::new(move |_| {
                        documents
                            .with(|docs| {
                                let d = &docs[active.get()];
                                collagene_core::material::lineage::EventBinding {
                                    document_id: d.id.clone(),
                                    event_id: d.head_event().to_string(),
                                    revision: d.molecule.revision(),
                                }
                            })
                    })
                    selection=Memo::new(move |_| selection.get())
                    workspace_identity=Memo::new(move |_| {
                        documents
                            .with(|docs| {
                                stored_candidates
                                    .with(|plans| {
                                        attachments
                                            .with(|assets| {
                                                candidate
                                                    .with(|current| {
                                                        crate::biology::protein_design::WorkspaceIdentity::capture(
                                                            docs,
                                                            active.get(),
                                                            current.as_ref(),
                                                            plans,
                                                            assets,
                                                            &workspace_name.get(),
                                                        )
                                                    })
                                            })
                                    })
                            })
                    })
                    epoch=workspace_epoch
                    locked=workspace_restoring
                />
                <crate::biology::protein_liability_view::ProteinLiabilityPanel
                    source=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    epoch=workspace_epoch
                    workspace_busy=workspace_restoring
                    prepare=prepare_protein_liabilities
                    on_select=select_protein_liability
                    on_annotate=annotate_protein_liability
                    selection=Memo::new(move |_| selection.get())
                />
            </Show>
        </Show>
        <Show when=move || panel.get() == "antibody">
            <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Protein)>
                <p class="helper">"Open a protein sequence to analyze antibody regions."</p>
            </Show>
            <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Protein)>
                <crate::biology::antibody::antibody_view::AntibodyPanel
                    source=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    epoch=workspace_epoch
                    workspace_busy=workspace_restoring
                    prepare=prepare_antibody
                    get_workspace=contig_snapshot
                    on_linked_source=open_translation_origin
                    on_select=select_antibody_residue
                    on_overlay=publish_antibody
                />
            </Show>
        </Show>
        <Show when=move || panel.get() == "ivt">
            <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)>
                <p class="helper">"Open a DNA template for in vitro transcription."</p>
            </Show>
            <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Dna)>
                <crate::biology::ivt::IvtPanel
                    molecule
                    get_workspace=contig_snapshot
                    source=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    epoch=workspace_epoch
                    workspace_busy=workspace_restoring
                    on_select=select_biology_location
                />
            </Show>
        </Show>
        <Show when=move || panel.get() == "rna">
            <Show when=move || molecule.with(|m| m.sequence.alphabet() != Alphabet::Rna)>
                <p class="helper">"Open an RNA sequence to review its chemistry."</p>
            </Show>
            <Show when=move || molecule.with(|m| m.sequence.alphabet() == Alphabet::Rna)>
                <crate::biology::rna_view::RnaPanel
                    active_source=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    epoch=workspace_epoch
                    workspace_busy=workspace_restoring
                    resolve=resolve_rna
                    saved=saved_rna
                    on_save=save_rna
                    on_load=load_rna
                    on_delete=delete_rna
                />
            </Show>
        </Show>
        <Show when=move || panel.get() == "dotplot">
            <crate::viewer::alignment::dotplot::DotPlotPanel
                molecule=molecule
                active_index=Memo::new(move |_| active.get())
                source_identity=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            format!("{}:{}", docs[active.get()].id, docs[active.get()].head_event())
                        })
                })
                query_options=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            docs
                                .iter()
                                .enumerate()
                                .map(|(i, d)| (i, d.molecule.name.clone()))
                                .collect()
                        })
                })
                query_info=Callback::new(move |i: usize| {
                    documents
                        .with(|docs| {
                            docs
                                .get(i)
                                .map(|d| crate::viewer::alignment::dotplot::QueryInfo {
                                    identity: format!("{}:{}", d.id, d.head_event()),
                                    revision: d.molecule.revision(),
                                    name: d.molecule.name.clone(),
                                    length: d.molecule.sequence.len(),
                                    alphabet: d.molecule.sequence.alphabet(),
                                })
                        })
                })
                get_query=Callback::new(move |i: usize| {
                    documents.with(|docs| docs.get(i).map(|d| d.molecule.clone()))
                })
                epoch=workspace_epoch
                on_navigate=Callback::new(move |
                    (query, index, spans): (bool, usize, Vec<(usize, usize)>)|
                {
                    if workspace_restoring.get_untracked() {
                        return;
                    }
                    let index = if query { index } else { active.get_untracked() };
                    let Some((document_id, event_id, revision)) = documents
                        .with_untracked(|docs| {
                            docs
                                .get(index)
                                .map(|d| (
                                    d.id.clone(),
                                    d.head_event().to_string(),
                                    d.molecule.revision(),
                                ))
                        }) else {
                        return;
                    };
                    let expected_epoch = workspace_epoch.get_untracked();
                    let apply = move |deferred: bool| {
                        if workspace_epoch.try_get_untracked() != Some(expected_epoch)
                            || workspace_restoring.try_get_untracked().unwrap_or(true)
                        {
                            return;
                        }
                        let Some(current_index) = active.try_get_untracked() else {
                            return;
                        };
                        if documents
                            .with_untracked(|docs| {
                                docs
                                    .iter()
                                    .position(|d| d.id == document_id && d.head_event() == event_id)
                            }) != Some(current_index)
                        {
                            return;
                        }
                        if deferred
                            && (selected_feature.get_untracked().is_some()
                                || selection.get_untracked().is_some()
                                || search_regions.get_untracked().is_some())
                        {
                            return;
                        }
                        batch(|| {
                            selected_feature.set(None);
                            selection
                                .set(if spans.len() == 1 { spans.first().copied() } else { None });
                            search_regions.set(Some((revision, spans)));
                        });
                    };
                    if active.get_untracked() == index && has_open_document.get_untracked() {
                        apply(false);
                    } else {
                        active.set(index);
                        let frame = wasm_bindgen::closure::Closure::once_into_js(move || apply(
                            true,
                        ));
                        if let Some(window) = web_sys::window() {
                            let _ = window.request_animation_frame(frame.unchecked_ref());
                        }
                    }
                    if query {
                        panel.set("features");
                    }
                })
            />
        </Show>
        <Show when=move || panel.get() == "compare">
            <crate::viewer::alignment::compare::ComparePanel
                molecule=molecule
                get_workspace=contig_snapshot
                workspace_busy=Memo::new(move |_| workspace_restoring.get())
                query_options=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            docs
                                .iter()
                                .enumerate()
                                .map(|(i, d)| (i, d.molecule.name.clone()))
                                .collect()
                        })
                })
                get_query=Callback::new(move |i: usize| {
                    documents.with(|docs| docs.get(i).map(|d| d.molecule.clone()))
                })
                active_source=Memo::new(move |_| {
                    documents.with(|docs| recombination_source_info(&docs[active.get()]))
                })
                source_info=Callback::new(move |index: usize| {
                    documents.with(|docs| docs.get(index).map(recombination_source_info))
                })
                resolve=resolve_retained_source
                epoch=workspace_epoch
                prepare_similarity=prepare_similarity
                guard_similarity=guard_similarity
                saved=saved_comparisons
                on_save=save_comparison
                on_reopen=reopen_comparison
                on_navigate=navigate_comparison
            />
        </Show>
    }
}

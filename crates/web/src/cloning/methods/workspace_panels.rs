//! Workspace-bound preparation, mutation and recombination inspector panels.
use crate::{
    assembly::controller::AssemblyController,
    primers::{
        pcr::controller::PrimerDesignState, primer_pair_model::SelectionSeed,
        primer_picker::ResolveRequest,
    },
    protocol::controller::PlanState,
    sources::identity::SourceInfo,
    viewer::sequence::selection::ViewerSelection,
    workspace::{
        session::{WorkspaceSession, current_event_binding, recombination_source_info},
        shell_state::ShellState,
    },
};
use collagene_core::{
    cloning::pcr::reuse,
    documents::{transfer, workspace::Workspace},
    material::lineage::EventBinding,
    planning::plan::Source,
    verification,
};
use collagene_model::Molecule;
use leptos::prelude::*;

#[component]
pub(crate) fn WorkspaceMethodPanels(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    plan: PlanState,
    method_config: RwSignal<crate::cloning::preparation::cloning_methods_model::MethodsState>,
    primer_design: PrimerDesignState,
    primer_sources: Memo<Vec<SourceInfo>>,
    list_saved_primers: Callback<EventBinding, Result<reuse::List, String>>,
    resolve_saved_primer: Callback<ResolveRequest, Result<reuse::Resolved, String>>,
    pair_selection: Callback<(), Result<SelectionSeed, String>>,
    primer_anchor_available: Callback<EventBinding, bool>,
    resolve_retained_source: Callback<EventBinding, Result<Molecule, String>>,
    publish_pcr_overlay: Callback<crate::primers::pcr::pcr_overlay::Publication>,
    navigate_pcr_overlay: Callback<(EventBinding, u64, Vec<(usize, usize)>), Result<(), String>>,
    mutation_selection: Callback<
        (),
        Result<crate::cloning::methods::mutagenesis::MutationSelection, String>,
    >,
    on_mismatch_outputs: Callback<
        crate::cloning::methods::mutagenesis::OutputOpen,
        Result<(), String>,
    >,
    library_snapshot: Callback<(), Result<Workspace, String>>,
    contig_snapshot: Callback<(), Result<Workspace, String>>,
    validate_workspace_frame: Callback<Workspace, Result<(), String>>,
    restore_workspace_frame: Callback<Workspace>,
    open_material_derivation: Callback<
        crate::restriction::digest_product::MaterialOpenRequest,
        Result<(), String>,
    >,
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
        ..
    } = viewer;
    let ShellState { panel, message, .. } = shell;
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
    let PrimerDesignState {
        pair_draft,
        mutation_seed,
        ..
    } = primer_design;
    let inspected_feature = Memo::new(move |_| {
        molecule.with(|molecule| {
            selected_feature
                .get()
                .and_then(|index| molecule.features.get(index).cloned())
        })
    });
    let primer_context = Memo::new(move |_| {
        documents.with(|documents| current_event_binding(&documents[active.get()]))
    });
    let controller = AssemblyController {
        session,
        viewer,
        shell,
    };
    let open_mutation_intent =
        controller.open_mutation_intent(contig_snapshot, last_plan, last_plan_target, plan_report);
    let open_domestication = controller.open_domestication(
        candidate,
        candidate_events,
        contig_snapshot,
        last_plan,
        last_plan_events,
        last_plan_target,
        plan_generation,
        plan_report,
        stored_candidates,
    );
    let open_mismatch_outputs = on_mismatch_outputs;
    view! {
        <Show when=move || panel.get() == "methods">
            <crate::cloning::preparation::cloning_methods::CloningMethodsPanel
                molecule=molecule
                get_workspace=Some(contig_snapshot)
                selected_region=Callback::new(move |(): ()| {
                    if inspected_feature
                        .get_untracked()
                        .is_some_and(|f| f.location.spans().len() > 1)
                    {
                        return None;
                    }
                    selection
                        .get_untracked()
                        .filter(|(a, b)| a < b)
                        .map(|(a, b)| (active.get_untracked(), a, b))
                })
                target_info=Memo::new(move |_| crate::cloning::preparation::review::TargetContext::Document(
                    documents.with(|docs| recombination_source_info(&docs[active.get()])),
                ))
                source_info=Callback::new(move |i: usize| {
                    documents.with(|docs| docs.get(i).map(recombination_source_info))
                })
                primer_sources=primer_sources
                list_primers=list_saved_primers
                resolve_primer=resolve_saved_primer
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
                config=method_config
                epoch=workspace_epoch
                on_candidate=Callback::new(move |value: transfer::Candidate| {
                    if workspace_restoring.get_untracked() {
                        return;
                    }
                    let state = method_config.get_untracked();
                    let captured = documents
                        .with_untracked(|docs| -> Result<_, String> {
                            let indices = state.source_indices()?;
                            let target = docs
                                .get(active.get_untracked())
                                .map(current_event_binding)
                                .ok_or("No independent target is active")?;
                            if target.revision != value.plan.target_revision
                                || indices.len() != value.plan.inputs.len()
                            {
                                return Err(
                                    "Cloning source/target choices changed; reconstruct the method evidence again."
                                        .into(),
                                );
                            }
                            let bindings = value
                                .plan
                                .inputs
                                .iter()
                                .zip(indices)
                                .map(|(input, index)| {
                                    let doc = docs
                                        .get(index)
                                        .ok_or("A selected source document is unavailable")?;
                                    let event = current_event_binding(doc);
                                    if event.revision != input.revision {
                                        return Err(
                                            "A source event changed; reconstruct the method evidence again."
                                                .to_string(),
                                        );
                                    }
                                    Ok(collagene_core::material::lineage::InputEventBinding {
                                        input_id: input.id.clone(),
                                        event,
                                    })
                                })
                                .collect::<Result<Vec<_>, String>>()?;
                            Ok((target, bindings))
                        });
                    let (target, bindings) = match captured {
                        Ok(value) => value,
                        Err(error) => {
                            message.set(error);
                            return;
                        }
                    };
                    let preferred = (
                        value.plan_revision.clone(),
                        workspace_epoch.get_untracked(),
                        target,
                        bindings,
                    );
                    candidate_events.set(None);
                    candidate.set(Some(value));
                    candidate_events.set(Some(preferred));
                    plan_report.set(None);
                    last_plan.set(None);
                    last_plan_target.set(None);
                    last_plan_events.set(None);
                    plan_generation.update(|g| *g = g.wrapping_add(1));
                    panel.set("plan");
                    message
                        .set(
                            "Method candidate opened with exact source-event bindings for independent target verification. No experimental success or mixture uniqueness is established."
                                .into(),
                        );
                })
                on_products=Callback::new(move |products: Vec<Molecule>| {
                    session.add_documents(products)
                })
            />
        </Show>
        <Show when=move || panel.get() == "ends">
            <crate::cloning::preparation::end_repair::EndRepairPanel
                epoch=workspace_epoch
                get_workspace=library_snapshot
                on_material=open_material_derivation
                source_info=Callback::new(move |i: usize| {
                    documents.with(|docs| docs.get(i).map(recombination_source_info))
                })
                molecule=molecule
                query_options=Memo::new(move |_| {
                    documents
                        .with(|docs| {
                            docs
                                .iter()
                                .enumerate()
                                .map(|(i, doc)| (i, doc.molecule.name.clone()))
                                .collect()
                        })
                })
                get_query=Callback::new(move |index: usize| {
                    documents.with(|docs| docs.get(index).map(|doc| doc.molecule.clone()))
                })
                on_candidate=Callback::new(move |value: transfer::Candidate| {
                    if workspace_restoring.get_untracked() {
                        return;
                    }
                    candidate_events.set(None);
                    candidate.set(Some(value));
                    plan_report.set(None);
                    last_plan.set(None);
                    last_plan_target.set(None);
                    plan_generation.update(|generation| *generation = generation.wrapping_add(1));
                    panel.set("plan");
                    message
                        .set(
                            "Physical candidate opened for review. Verify it against the independently selected active target; alternatives and chemistry remain explicit."
                                .into(),
                        );
                })
                on_products=Callback::new(move |products: Vec<Molecule>| {
                    session.add_documents(products)
                })
            />
        </Show>
        <Show when=move || panel.get() == "domestication">
            <crate::cloning::methods::domestication_view::DomesticationView
                source=Memo::new(move |_| {
                    documents.with(|docs| recombination_source_info(&docs[active.get()]))
                })
                molecule
                selected_feature
                epoch=workspace_epoch
                get_workspace=contig_snapshot
                on_open=open_domestication
                on_navigate=Callback::new(move |(start, end): (usize, usize)| -> Result<(), String> {
                    let n = molecule.with_untracked(|m| m.sequence.len());
                    if workspace_restoring.get_untracked() || start >= n || end <= start
                        || end - start > n
                    {
                        return Err("The selected source range is no longer available.".into());
                    }
                    let spans = if end > n {
                        vec![(start, n), (0, end - n)]
                    } else {
                        vec![(start, end)]
                    };
                    batch(|| {
                        selected_feature.set(None);
                        selection.set(if spans.len() == 1 { spans.first().copied() } else { None });
                        search_regions
                            .set(Some((molecule.with_untracked(Molecule::revision), spans)));
                    });
                    Ok(())
                })
            />
        </Show>
        <Show when=move || panel.get() == "mutagenesis">
            <crate::cloning::methods::mutagenesis::MutagenesisPanel
                get_workspace=library_snapshot
                on_material=open_material_derivation
                resolve_source=resolve_retained_source
                on_overlay=Some(publish_pcr_overlay)
                on_navigate=Some(navigate_pcr_overlay)
                molecule=molecule
                mutation_selection
                mutation_seed
                on_intent=open_mutation_intent
                pair_draft
                pair_selection
                anchor_available=primer_anchor_available
                primer_sources
                list_primers=list_saved_primers
                resolve_primer=resolve_saved_primer
                epoch=workspace_epoch
                source_info=Callback::new(move |i: usize| {
                    documents.with(|docs| docs.get(i).map(recombination_source_info))
                })
                target_binding=primer_context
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
                on_candidate=Callback::new(move |
                    opened: crate::cloning::methods::mutagenesis::CandidateOpen|
                {
                    let result = (|| -> Result<_, String> {
                        if workspace_restoring.get_untracked()
                            || opened.epoch != workspace_epoch.get_untracked()
                        {
                            return Err(
                                "The mutation workspace changed; review the current design again."
                                    .into(),
                            );
                        }
                        let frame = documents
                            .with_untracked(|docs| WorkspaceSession::snapshot(
                                docs,
                                active.get_untracked(),
                                candidate.get_untracked().as_ref(),
                                &stored_candidates.get_untracked(),
                                &attachments.get_untracked(),
                                &workspace_name.get_untracked(),
                            ))?;
                        crate::assembly::review::assembly_review::stage_existing(
                            &frame,
                            &opened.candidate,
                            &opened.target,
                            &opened.sources,
                        )?;
                        Ok(())
                    })();
                    if let Err(error) = result {
                        message.set(error);
                        return;
                    }
                    let preferred = (
                        opened.candidate.plan_revision.clone(),
                        opened.epoch,
                        opened.target,
                        opened.sources,
                    );
                    batch(|| {
                        candidate_events.set(None);
                        candidate.set(Some(opened.candidate));
                        candidate_events.set(Some(preferred));
                        plan_report.set(None);
                        last_plan.set(None);
                        last_plan_target.set(None);
                        last_plan_events.set(None);
                        plan_generation.update(|g| *g = g.wrapping_add(1));
                        panel.set("plan");
                    });
                    message
                        .set(
                            "Inverse-PCR candidate opened with its original source and intended-target events. Verify, inspect the reconstructed product, then choose outputs."
                                .into(),
                        );
                })
                on_outputs=open_mismatch_outputs
            />
        </Show>

        <Show when=move || panel.get() == "topo">
            <crate::cloning::methods::topo_view::TopoPanel
                target=Memo::new(move |_| {
                    documents.with(|docs| recombination_source_info(&docs[active.get()]))
                })
                sources=Memo::new(move |_| {
                    documents.with(|docs| docs.iter().map(recombination_source_info).collect())
                })
                get_workspace=library_snapshot
                epoch=workspace_epoch
                locked=Memo::new(move |_| workspace_restoring.get())
                validate=validate_workspace_frame
                on_restore=restore_workspace_frame
                workspace_busy=workspace_restoring
                message
                on_candidate=Callback::new(move |
                    (
                        value,
                        bindings,
                    ): (
                        transfer::Candidate,
                        Vec<collagene_core::material::lineage::InputEventBinding>,
                    )|
                {
                    if workspace_restoring.get_untracked() {
                        return;
                    }
                    let target = documents
                        .with_untracked(|docs| {
                            docs.get(active.get_untracked()).map(current_event_binding)
                        });
                    let Some(target) = target else {
                        return;
                    };
                    if value.plan.target_revision != target.revision
                        || bindings.len() != value.plan.inputs.len()
                        || !documents
                            .with_untracked(|docs| {
                                bindings
                                    .iter()
                                    .all(|binding| {
                                        value
                                            .plan
                                            .inputs
                                            .iter()
                                            .any(|input| {
                                                input.id == binding.input_id
                                                    && input.revision == binding.event.revision
                                            })
                                            && docs
                                                .iter()
                                                .any(|doc| current_event_binding(doc) == binding.event)
                                    })
                            })
                    {
                        message
                            .set(
                                "TOPO source/target event bindings changed. Inspect again.".into(),
                            );
                        return;
                    }
                    let preferred = (
                        value.plan_revision.clone(),
                        workspace_epoch.get_untracked(),
                        target,
                        bindings,
                    );
                    candidate_events.set(None);
                    candidate.set(Some(value));
                    candidate_events.set(Some(preferred));
                    plan_report.set(None);
                    last_plan.set(None);
                    last_plan_target.set(None);
                    last_plan_events.set(None);
                    plan_generation.update(|g| *g = g.wrapping_add(1));
                    panel.set("plan");
                    message
                        .set(
                            "TOPO candidate opened for source-bound review and independent verification. Full physical evidence remains distinct from reference DNA."
                                .into(),
                        );
                })
            />
        </Show>
        <Show when=move || panel.get() == "recombination">
            <details>
                <summary>"Multi-parent reference exchange"</summary>
                <crate::cloning::methods::multisite::MultiSitePanel
                    get_workspace=contig_snapshot
                    target=Memo::new(move |_| {
                        documents.with(|docs| recombination_source_info(&docs[active.get()]))
                    })
                    sources=Memo::new(move |_| {
                        documents.with(|docs| docs.iter().map(recombination_source_info).collect())
                    })
                    capture=Callback::new(move |
                        capture: crate::cloning::methods::multisite::CaptureRequest|
                    {
                        if workspace_restoring.get_untracked() {
                            return Err("Wait for the workspace operation to finish.".into());
                        }
                        documents
                            .with_untracked(|docs| {
                                let resolve = |
                                    binding: &collagene_core::material::lineage::EventBinding|
                                {
                                    docs
                                        .iter()
                                        .find(|d| {
                                            d.id == binding.document_id
                                                && current_event_binding(d) == *binding
                                        })
                                        .ok_or_else(|| {
                                            "The selected document event changed. Inspect again."
                                                .to_string()
                                        })
                                };
                                if !(2..=5).contains(&capture.sources.len()) {
                                    return Err("Choose two to five original parents.".into());
                                }
                                let parents = capture
                                    .sources
                                    .iter()
                                    .map(resolve)
                                    .collect::<Result<Vec<_>, _>>()?;
                                let target = resolve(&capture.target)?;
                                if docs
                                    .get(active.get_untracked())
                                    .map(current_event_binding)
                                    .as_ref() != Some(&capture.target)
                                {
                                    return Err("The active independent target changed.".into());
                                }
                                let molecules = parents
                                    .iter()
                                    .map(|d| &d.molecule)
                                    .collect::<Vec<_>>();
                                collagene_core::cloning::recombination::multisite::source_preflight(
                                        &molecules,
                                        &capture.request,
                                    )
                                    .map_err(|e| e.to_string())?;
                                if target.molecule.sequence.len() > 2_000_000 {
                                    return Err(
                                        "Independent target exceeds 2,000,000 bases.".into(),
                                    );
                                }
                                collagene_model::bounds::model_preflight(&[&target.molecule])
                                    .map_err(|e| e.to_string())?;
                                target.molecule.validate().map_err(|e| e.to_string())?;
                                let inputs = parents
                                    .iter()
                                    .enumerate()
                                    .map(|(i, d)| collagene_core::cloning::recombination::reference::Input {
                                        role: format!("parent_{}", i + 1),
                                        molecule: d.molecule.clone(),
                                    })
                                    .collect();
                                Ok(crate::cloning::methods::multisite::Captured {
                                    inputs,
                                    target: target.molecule.clone(),
                                })
                            })
                    })
                    epoch=workspace_epoch
                    locked=Memo::new(move |_| workspace_restoring.get())
                    on_candidate=Callback::new(move |
                        (
                            value,
                            bindings,
                        ): (
                            transfer::Candidate,
                            Vec<collagene_core::material::lineage::InputEventBinding>,
                        )|
                    {
                        if workspace_restoring.get_untracked() {
                            return;
                        }
                        let Some(target) = documents
                            .with_untracked(|docs| {
                                docs.get(active.get_untracked()).map(current_event_binding)
                            }) else {
                            return;
                        };
                        if value.plan.target_revision != target.revision
                            || bindings.len() != value.plan.inputs.len()
                            || !documents
                                .with_untracked(|docs| {
                                    bindings
                                        .iter()
                                        .all(|binding| {
                                            value
                                                .plan
                                                .inputs
                                                .iter()
                                                .any(|input| {
                                                    input.id == binding.input_id
                                                        && input.revision == binding.event.revision
                                                })
                                                && docs
                                                    .iter()
                                                    .any(|doc| current_event_binding(doc) == binding.event)
                                        })
                                })
                        {
                            message
                                .set(
                                    "Multi-parent source or target event bindings changed. Inspect again."
                                        .into(),
                                );
                            return;
                        }
                        let preferred = (
                            value.plan_revision.clone(),
                            workspace_epoch.get_untracked(),
                            target,
                            bindings,
                        );
                        candidate_events.set(None);
                        candidate.set(Some(value));
                        candidate_events.set(Some(preferred));
                        plan_report.set(None);
                        last_plan.set(None);
                        last_plan_target.set(None);
                        last_plan_events.set(None);
                        plan_generation.update(|g| *g = g.wrapping_add(1));
                        panel.set("plan");
                        message
                            .set(
                                "BP/LR candidate opened. Verify the exact source assumptions and independent target; reference-only and completed physical execution remain distinct."
                                    .into(),
                            );
                    })
                />
            </details>
        </Show>
        <Show when=move || panel.get() == "recombination">
            <crate::cloning::methods::recombination::RecombinationPanel
                get_workspace=contig_snapshot
                target=Memo::new(move |_| {
                    documents.with(|docs| recombination_source_info(&docs[active.get()]))
                })
                sources=Memo::new(move |_| {
                    documents.with(|docs| docs.iter().map(recombination_source_info).collect())
                })
                capture=Callback::new(move |
                    capture: crate::cloning::methods::recombination::CaptureRequest|
                {
                    if workspace_restoring.get_untracked() {
                        return Err("Wait for the workspace operation to finish.".into());
                    }
                    documents
                        .with_untracked(|docs| {
                            let resolve = |
                                binding: &collagene_core::material::lineage::EventBinding|
                            {
                                docs
                                    .iter()
                                    .find(|d| {
                                        d.id == binding.document_id
                                            && current_event_binding(d) == *binding
                                    })
                                    .ok_or_else(|| {
                                        "The selected document event changed. Inspect again."
                                            .to_string()
                                    })
                            };
                            let a = resolve(&capture.sources[0])?;
                            let b = resolve(&capture.sources[1])?;
                            let target = resolve(&capture.target)?;
                            if docs.get(active.get_untracked()).map(current_event_binding).as_ref()
                                != Some(&capture.target)
                            {
                                return Err("The active independent target changed.".into());
                            }
                            collagene_core::cloning::recombination::source_target_preflight(
                                    [&a.molecule, &b.molecule],
                                    &capture.request,
                                    &target.molecule,
                                )
                                .map_err(|e| e.to_string())?;
                            let inputs = verification::sources::recombination_inputs(
                                    &[
                                        Source::Input("source_1".into()),
                                        Source::Input("source_2".into()),
                                    ],
                                    [&a.molecule, &b.molecule],
                                    &capture.request,
                                )
                                .map_err(|e| e.to_string())?;
                            Ok(crate::cloning::methods::recombination::Captured {
                                inputs,
                                target: target.molecule.clone(),
                            })
                        })
                })
                epoch=workspace_epoch
                locked=Memo::new(move |_| workspace_restoring.get())
                on_candidate=Callback::new(move |
                    (
                        value,
                        bindings,
                    ): (
                        transfer::Candidate,
                        Vec<collagene_core::material::lineage::InputEventBinding>,
                    )|
                {
                    if workspace_restoring.get_untracked() {
                        return;
                    }
                    let target = documents
                        .with_untracked(|docs| {
                            docs.get(active.get_untracked()).map(current_event_binding)
                        });
                    let Some(target) = target else {
                        return;
                    };
                    if value.plan.target_revision != target.revision || bindings.len() != 2
                        || !documents
                            .with_untracked(|docs| {
                                bindings
                                    .iter()
                                    .all(|b| {
                                        docs.iter().any(|d| current_event_binding(d) == b.event)
                                    })
                            })
                    {
                        message
                            .set(
                                "Reference-exchange event bindings changed. Inspect again.".into(),
                            );
                        return;
                    }
                    let preferred = (
                        value.plan_revision.clone(),
                        workspace_epoch.get_untracked(),
                        target,
                        bindings,
                    );
                    candidate_events.set(None);
                    candidate.set(Some(value));
                    candidate_events.set(Some(preferred));
                    plan_report.set(None);
                    last_plan.set(None);
                    last_plan_target.set(None);
                    last_plan_events.set(None);
                    plan_generation.update(|g| *g = g.wrapping_add(1));
                    panel.set("plan");
                    message
                        .set(
                            "Reference-only candidate opened for review. Verify against the independent target before recording source-event ancestry."
                                .into(),
                        );
                })
            />
        </Show>

    }
}

use super::{super::*, fixtures::*};
use crate::{
    chemistry::{Strand, methylation::MethylationState, tracked_duplex::GenerationAssumptions},
    documents::workspace::Workspace,
    material::{capsule, outputs, run::Selection as RunSelection},
    planning::plan::{Operation, Source},
};
use collagene_model::{Molecule, Topology};

fn shift_prefix(request: &mut Request) {
    for reaction in &mut request.reactions {
        reaction.assembly_step += 1;
    }
    for producer in &mut request.mutable_preparations {
        *producer += 1;
    }
}
#[test]
fn stored_bottom_template_axis_uses_actual_native_generation_without_reference_aliases() {
    let (old_workspace, mut request, _) = fixture();
    let antisense = Molecule::dna(
        "literal genomic opposite strand",
        collagene_model::Sequence::dna(A)
            .unwrap()
            .reverse_complement()
            .unwrap()
            .as_str(),
        Topology::Linear,
    )
    .unwrap();
    let mut documents = (0..7)
        .map(|index| {
            crate::planning::combinatorial::resolve_event(
                &old_workspace,
                &event(&old_workspace, index),
            )
            .unwrap()
            .clone()
        })
        .collect::<Vec<_>>();
    documents[0] = antisense.clone();
    let workspace =
        Workspace::from_documents("explicit stored Bottom preparation", documents, 0).unwrap();
    request.plan.inputs[0].molecule = antisense.clone();
    request.plan.inputs[0].revision = antisense.revision();
    for (index, binding) in request.inputs.iter_mut().enumerate() {
        binding.event = event(&workspace, index);
    }
    request.target = event(&workspace, 6);
    request.plan = request
        .plan
        .clone()
        .inserted(
            0,
            Operation::DeclareSourceModifications {
                template: Source::Input("a".into()),
                assumptions: GenerationAssumptions {
                    host: None,
                    dam: MethylationState::Unmodified,
                    dcm: MethylationState::Unmodified,
                    cpg: MethylationState::Unmodified,
                },
            },
        )
        .unwrap();
    shift_prefix(&mut request);
    let Operation::Pcr {
        template,
        template_strand,
        ..
    } = &mut request.plan.steps[1]
    else {
        panic!("actual first PCR shifted by one native generation step");
    };
    *template = Source::Step(0);
    *template_strand = Strand::Bottom;
    request.reactions[1].weight = PositiveWeight::new(10, 1).unwrap();
    let report = inspect(&workspace, &request).unwrap();
    let selected = materialize(&workspace, &request, &report.candidates[0].selection).unwrap();
    assert!(matches!(
        &selected.plan.steps[1],
        Operation::Pcr {
            template: Source::Step(0),
            template_strand: Strand::Bottom,
            ..
        }
    ));
    assert_eq!(
        selected.candidate.selection.placements[0].shifts,
        vec![1, 0]
    );
    assert_eq!(
        selected
            .verification
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}{A}{C}")
    );
    selected.validate_request(&workspace, &request).unwrap();
}
#[test]
fn genuine_saved_run_stock_is_fixed_while_downstream_live_preparations_are_jointly_optimized() {
    let (workspace, mut request, _) = fixture();
    let committed = outputs::finalize(
        &workspace,
        &request.plan,
        request.target.clone(),
        request.inputs.clone(),
        &outputs::Options {
            name: "independent captured hierarchical construct".into(),
            show_prepared: true,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    // Exact saved native PCR product, not a public report molecule masquerading
    // as physical stock. The original run remains immutable in the new plan.
    let product = &committed.receipt.run.products[0];
    let selection = RunSelection {
        run_id: committed.receipt.run.run_id.clone(),
        step_index: 0,
        event: crate::material::lineage::EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        },
    };
    let origin = capsule::capsule(&committed.workspace, &selection).unwrap();
    let saved =
        crate::planning::combinatorial::resolve_event(&committed.workspace, &selection.event)
            .unwrap()
            .clone();
    request.plan.inputs[0].molecule = saved.clone();
    request.plan.inputs[0].revision = saved.revision();
    request.inputs[0].event = selection.event.clone();
    request.plan = request
        .plan
        .clone()
        .inserted(
            0,
            Operation::ReconstructRunProduct {
                template: Source::Input("a".into()),
                origin: origin.clone(),
            },
        )
        .unwrap();
    shift_prefix(&mut request);
    let Operation::Pcr { template, .. } = &mut request.plan.steps[1] else {
        panic!("first live PCR follows explicit saved reconstruction");
    };
    *template = Source::Step(0);
    request.reactions[1].weight = PositiveWeight::new(10, 1).unwrap();
    let frozen_origin = crate::encoding::bounded_json::hash(&origin).unwrap();
    let report = inspect(&committed.workspace, &request).unwrap();
    let selected = materialize(
        &committed.workspace,
        &request,
        &report.candidates[0].selection,
    )
    .unwrap();
    assert_eq!(
        selected.candidate.selection.placements[0].shifts,
        vec![1, 0]
    );
    let Operation::ReconstructRunProduct {
        origin: retained, ..
    } = &selected.plan.steps[0]
    else {
        panic!("saved stock reconstruction must remain explicit");
    };
    assert_eq!(
        crate::encoding::bounded_json::hash(retained).unwrap(),
        frozen_origin
    );
    assert_eq!(retained.selection, selection);
    assert_eq!(
        selected
            .verification
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}{A}{C}")
    );
    selected
        .validate_request(&committed.workspace, &request)
        .unwrap();
    let mut stale = request;
    stale.inputs[0].event = event(&committed.workspace, 0);
    assert!(
        revision(&committed.workspace, &stale).is_err(),
        "original equal-role reference is not the actual saved stock event"
    );
}

#[test]
fn mutable_reverse_selected_rows_use_real_bottom_cut_offsets_and_preserve_their_native_path() {
    let (workspace, request, expected) = reverse_fixture();
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(report.counters.states, 3);
    assert!(report.domain_complete && report.eligibility_complete);
    assert_eq!(report.counters.verified, 3);
    for candidate in &report.candidates {
        assert!(
            candidate.reactions[0]
                .scope
                .selected_path
                .iter()
                .all(|part| part.reverse)
        );
        let materialized = materialize(&workspace, &request, &candidate.selection).unwrap();
        assert_eq!(
            materialized
                .verification
                .final_product()
                .unwrap()
                .sequence
                .as_str(),
            expected
        );
        assert!(
            materialized.candidate.reactions[0]
                .scope
                .selected_path
                .iter()
                .all(|part| part.reverse)
        );
    }
    let zero = report
        .candidates
        .iter()
        .find(|candidate| candidate.selection.placements[0].shifts == vec![0, 0])
        .unwrap();
    let materialized = materialize(&workspace, &request, &zero.selection).unwrap();
    assert_eq!(
        materialized.plan.revision(),
        request.plan.revision(),
        "unchanged geometry preserves the exact original oligos, not a synthetic equivalent source interval"
    );
}

#[test]
fn physical_source_path_is_preserved_when_fresh_native_candidate_enumeration_reorders() {
    let (workspace, request) = reordered_fixture();
    let step = request.reactions[0].assembly_step;
    let Operation::SelectedGoldenGate {
        candidate_index: original_index,
        ..
    } = request.plan.steps[step]
    else {
        panic!("explicit physical source path");
    };
    let report = inspect(&workspace, &request).unwrap();
    assert!(
        report.domain_complete && report.eligibility_complete,
        "{report:#?}"
    );
    let shifted = report
        .candidates
        .iter()
        .find(|candidate| candidate.selection.placements[0].shifts == vec![1, 0])
        .expect("the actual unchanged source path remains eligible");
    let material = materialize(&workspace, &request, &shifted.selection).unwrap();
    let Operation::SelectedGoldenGate {
        candidate_index: fresh_index,
        ..
    } = material.plan.steps[step]
    else {
        panic!("same canonical selected physical operation");
    };
    assert_ne!(
        fresh_index, original_index,
        "the genuine disconnected competitor changes native enumeration order"
    );
    assert_eq!(
        shifted.reactions[0].scope.selected_path,
        vec![
            crate::cloning::golden_gate::pool_scope::PathPart {
                source_index: 1,
                fragment_index: 1,
                reverse: false
            },
            crate::cloning::golden_gate::pool_scope::PathPart {
                source_index: 2,
                fragment_index: 1,
                reverse: false
            },
        ]
    );
    assert_eq!(
        material
            .verification
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}")
    );
    material.validate_request(&workspace, &request).unwrap();
}

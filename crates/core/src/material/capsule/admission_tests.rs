//! Direct Rust owners must be admitted before recursive hashing/serialization.
use super::*;
use crate::{
    chemistry::EndTreatment,
    material::derivation as d,
    planning::plan::{PlanInput, Source},
};
use collagene_model::{Feature, Location, Topology};

fn deeply_wrapped_feature() -> Feature {
    let mut location = Location::range(0, 4);
    for _ in 0..512 {
        location = Location::Complement(Box::new(location));
    }
    Feature {
        kind: "misc_feature".into(),
        location,
        qualifiers: vec![],
        needs_review: false,
    }
}
#[test]
fn borrowed_root_plan_rejects_deep_model_before_recursive_serialization_or_hashing() {
    let mut molecule = Molecule::dna("Direct Rust model", "ACGT", Topology::Linear).unwrap();
    let revision = molecule.revision();
    molecule.features.push(deeply_wrapped_feature());
    let plan = DesignPlan {
        standard: None,
        name: "Borrowed root model admission".into(),
        target_revision: revision.clone(),
        inputs: vec![PlanInput {
            id: "original".into(),
            revision,
            molecule,
        }],
        steps: vec![],
    };
    let result = plan_resource_preflight(&plan);
    // Do not let destruction of the deliberately hostile tree become a second,
    // unrelated recursive operation after the borrowed guard has returned.
    std::mem::forget(plan);
    assert!(matches!(
        result,
        Err(Error::TooLarge) | Err(Error::Unsupported(_))
    ));
}
#[test]
fn actual_typed_capsule_snapshot_is_guarded_before_opaque_recipe_decode_and_json_work() {
    let molecule = Molecule::dna("Actual terminal source", "ACGT", Topology::Linear).unwrap();
    let workspace =
        Workspace::from_documents("Actual current material capsule", vec![molecule], 0).unwrap();
    let document = &workspace.documents[0];
    let source = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    let prepared = d::prepare_install(
        &workspace,
        &d::Request {
            sources: vec![d::BoundSource {
                role: d::SourceRole::Template,
                event: source,
                origin: d::SourceOrigin::OriginalReference,
            }],
            derivation: d::Derivation::TerminalProcessing {
                action: d::TerminalAction::TreatEnds {
                    treatment: EndTreatment::Phosphorylate,
                },
            },
            name: "Actual phosphorylated reference material".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let mut origin = d::capsule(&prepared.workspace, &prepared.receipt.product).unwrap();
    assert_eq!(origin.source_snapshots.len(), 1);
    origin.source_snapshots[0]
        .molecule
        .features
        .push(deeply_wrapped_feature());
    let operation = Operation::ReconstructMaterial {
        template: Source::Input("saved".into()),
        origin,
    };
    let result = operation_resource_preflight(&operation);
    std::mem::forget(operation);
    assert!(matches!(
        result,
        Err(Error::TooLarge) | Err(Error::Unsupported(_))
    ));
}

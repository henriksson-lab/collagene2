//! Literal current-execution prepared axes: format advice grants no chemistry authority.
use super::{self as standards, declaration::*};
use crate::{
    chemistry::Strand,
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
    verification::{engine, evidence::VerificationReport},
};
use collagene_assembly_standards::{
    assessment::Outcome,
    profile::{RFC10_ID, RFC1000_L0_ID},
};
use collagene_model::{Molecule, Sequence, Topology};

const PREFIX: &str = "GAATTCGCGGCCGCTTCTAGAG";
const BODY: &str = "AGTCGCAT";
const SUFFIX: &str = "TACTAGTAGCGGCCGCTGCAG";
fn fixture() -> (DesignPlan, Molecule) {
    let source = Molecule::dna("Independent original PCR body", BODY, Topology::Linear).unwrap();
    let target = Molecule::dna(
        "Independently specified formatted PCR target",
        &format!("{PREFIX}{BODY}{SUFFIX}"),
        Topology::Linear,
    )
    .unwrap();
    let reverse_tail = Sequence::dna(SUFFIX).unwrap().reverse_complement().unwrap();
    let plan = DesignPlan {
        name: "Actual primer additions in prepared standard part".into(),
        target_revision: target.revision(),
        standard: None,
        inputs: vec![PlanInput {
            id: "original-body".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("original-body".into()),
            forward: Primer::new("Actual forward", "AGTC", PREFIX).unwrap(),
            reverse: Primer::new("Actual reverse", "ATGC", reverse_tail.as_str()).unwrap(),
            template_strand: Strand::Top,

            parental_template_treatment: None,
        }],
    };
    (plan, target)
}
fn declaration(
    plan: &DesignPlan,
    profile_id: &str,
    axis: PartAxis,
    start: usize,
    length: usize,
    reverse: bool,
    body_start: usize,
    body_end: usize,
) -> Declaration {
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == profile_id)
        .unwrap();
    Declaration {
        reviews: vec![ReviewDeclaration {
            id: "format".into(),
            profile: ProfileRef {
                profile_id: profile.profile_id,
                profile_identity: profile.profile_identity,
            },
            phase_id: "declared-parts".into(),
            views: vec![ViewDeclaration {
                id: "view-0".into(),
                role: ViewRole::Part("explicit-native-part".into()),
                roots: vec![InputAnchor {
                    input_id: plan.inputs[0].id.clone(),
                    source_revision: plan.inputs[0].revision.clone(),
                }],
                axis,
                prepared_source: if axis == PartAxis::OriginalReference {
                    None
                } else {
                    Some(Source::Step(0))
                },
            }],
            items: vec![DeclaredItem {
                id: "item-0".into(),
                view_id: "view-0".into(),
                interval: PartInterval::Range { start, length },
                reverse,
                slot: if profile_id == RFC10_ID {
                    "noncoding"
                } else {
                    "promoter"
                }
                .into(),
                body_start,
                body_end,
            }],
            contexts: vec![],
            prior_bindings: vec![],
        }],
        limits: Default::default(),
    }
}
fn assessed(report: &VerificationReport) -> &standards::AssessmentPayload {
    match &report.standard_review.as_ref().unwrap().reviews[0].state {
        DeclaredReviewState::Assessed(report) => report,
        other => panic!("expected actual prepared native sequence format: {other:?}"),
    }
}
fn is_unavailable(report: &VerificationReport) {
    assert!(matches!(
        &report.standard_review.as_ref().unwrap().reviews[0].state,
        DeclaredReviewState::Unavailable { .. }
    ));
}

#[test]
fn literal_pcr_added_prefix_and_suffix_are_checked_in_actual_prepared_top_axis() {
    let (mut plan, target) = fixture();
    let engine::Evaluation {
        report: baseline,
        tracked: baseline_states,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    assert_eq!(
        baseline.product(0).unwrap().sequence.as_str(),
        format!("{PREFIX}{BODY}{SUFFIX}")
    );
    plan.standard = Some(declaration(
        &plan,
        RFC10_ID,
        PartAxis::PreparedTop,
        0,
        target.sequence.len(),
        false,
        PREFIX.len(),
        PREFIX.len() + BODY.len(),
    ));
    plan.standard.as_mut().unwrap().reviews[0].items[0].interval = PartInterval::Full;
    let engine::Evaluation {
        report: reviewed,
        tracked: reviewed_states,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    assert_eq!(
        reviewed
            .standard_review
            .as_ref()
            .unwrap()
            .map_interval(0, 0, PREFIX.len(), PREFIX.len() + BODY.len())
            .unwrap(),
        vec![MappedInterval {
            review_index: 0,
            item_index: Some(0),
            view_id: "view-0".into(),
            axis: PartAxis::PreparedTop,
            start: PREFIX.len(),
            end: PREFIX.len() + BODY.len(),
            reverse: false
        }]
    );
    assert_eq!(reviewed.status, baseline.status);
    assert_eq!(
        reviewed_states[0]
            .as_ref()
            .unwrap()
            .state_revision()
            .unwrap(),
        baseline_states[0]
            .as_ref()
            .unwrap()
            .state_revision()
            .unwrap()
    );
    assert_eq!(reviewed.findings, baseline.findings);
    assert_eq!(
        reviewed.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    assert_eq!(
        reviewed.product(0).unwrap().topology,
        baseline.product(0).unwrap().topology
    );
    assert_eq!(assessed(&reviewed).assessment.outcome, Outcome::Conforms);
    reviewed.validate_for_plan(&plan).unwrap();
    let mut original = declaration(
        &plan,
        RFC10_ID,
        PartAxis::OriginalReference,
        0,
        BODY.len(),
        false,
        0,
        BODY.len(),
    );
    original.reviews[0].views[0].prepared_source = None;
    plan.standard = Some(original);
    let original = engine::verify(&plan, &target);
    assert_eq!(assessed(&original).assessment.outcome, Outcome::Violations);
    assert_eq!(original.status, baseline.status);
}

#[test]
fn prepared_bottom_is_stored_five_to_three_and_explicit_reverse_restores_top_format() {
    let (mut plan, target) = fixture();
    plan.standard = Some(declaration(
        &plan,
        RFC10_ID,
        PartAxis::PreparedBottom,
        0,
        target.sequence.len(),
        true,
        PREFIX.len(),
        PREFIX.len() + BODY.len(),
    ));
    let report = engine::verify(&plan, &target);
    assert_eq!(assessed(&report).assessment.outcome, Outcome::Conforms);
    let bottom_start = target.sequence.len() - PREFIX.len() - BODY.len();
    let bottom_end = target.sequence.len() - PREFIX.len();
    let review = report.standard_review.as_ref().unwrap();
    let CoordinateBinding::PreparedStrand {
        strand,
        source_length,
        product_revision,
        geometry,
        ..
    } = &review.reviews[0].coordinates[0]
    else {
        panic!("missing native stored-strand binding")
    };
    assert_eq!(*strand, Strand::Bottom);
    assert_eq!(*source_length, target.sequence.len());
    assert_eq!(product_revision, &report.product(0).unwrap().revision());
    assert_eq!(geometry.top_length, target.sequence.len());
    assert_eq!(geometry.bottom_length, target.sequence.len());
    assert_eq!(geometry.bottom_start, 0);
    assert_eq!(
        review
            .map_interval(0, 0, PREFIX.len(), PREFIX.len() + BODY.len())
            .unwrap(),
        vec![MappedInterval {
            review_index: 0,
            item_index: Some(0),
            view_id: "view-0".into(),
            axis: PartAxis::PreparedBottom,
            start: bottom_start,
            end: bottom_end,
            reverse: true
        }]
    );

    assert_eq!(
        &target.sequence.reverse_complement().unwrap().as_str()[bottom_start..bottom_end],
        "ATGCGACT"
    );
    let mut forward_bottom = plan.standard.clone().unwrap();
    forward_bottom.reviews[0].items[0].reverse = false;
    forward_bottom.reviews[0].items[0].body_start = bottom_start;
    forward_bottom.reviews[0].items[0].body_end = bottom_end;
    plan.standard = Some(forward_bottom);
    let forward_bottom = engine::verify(&plan, &target);
    assert_eq!(
        assessed(&forward_bottom).assessment.outcome,
        Outcome::Violations
    );
}

#[test]
fn explicitly_declared_body_can_include_literal_prepared_primer_dna_without_claiming_inheritance() {
    let (mut plan, target) = fixture();
    // GAAT is actual primer-added DNA, absent from the original AGTCGCAT body.
    plan.standard = Some(declaration(
        &plan,
        RFC1000_L0_ID,
        PartAxis::PreparedTop,
        0,
        4,
        false,
        0,
        4,
    ));
    let report = engine::verify(&plan, &target);
    assert_eq!(assessed(&report).assessment.outcome, Outcome::Conforms);
    assert_eq!(&report.product(0).unwrap().sequence.as_str()[0..4], "GAAT");
    assert!(!BODY.contains("GAAT"));
}

#[test]
fn unrelated_equal_dna_input_cannot_supply_a_prepared_step_root_binding() {
    let (mut plan, target) = fixture();
    let mut other = plan.inputs[0].molecule.clone();
    other.name = "A distinct equal-DNA input occurrence".into();
    plan.inputs.push(PlanInput {
        id: "other-input".into(),
        revision: other.revision(),
        molecule: other,
    });
    if let Operation::Pcr { template, .. } = &mut plan.steps[0] {
        *template = Source::Input("other-input".into());
    }
    plan.standard = Some(declaration(
        &plan,
        RFC10_ID,
        PartAxis::PreparedTop,
        0,
        target.sequence.len(),
        false,
        PREFIX.len(),
        PREFIX.len() + BODY.len(),
    ));
    let baseline = {
        let mut plain = plan.clone();
        plain.standard = None;
        engine::verify(&plain, &target)
    };
    let report = engine::verify(&plan, &target);
    assert_eq!(
        report.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    assert_eq!(report.status, baseline.status);
    is_unavailable(&report);
}

#[test]
fn failed_or_missing_native_slots_and_stale_original_pins_are_unavailable_advice() {
    let (mut plan, target) = fixture();
    plan.standard = Some(declaration(
        &plan,
        RFC10_ID,
        PartAxis::PreparedTop,
        0,
        target.sequence.len(),
        false,
        PREFIX.len(),
        PREFIX.len() + BODY.len(),
    ));
    let mut missing = plan.clone();
    missing.standard.as_mut().unwrap().reviews[0].views[0].prepared_source = Some(Source::Step(77));
    let missing = engine::verify(&missing, &target);
    assert!(missing.product(0).is_some());
    is_unavailable(&missing);
    let mut stale = plan.clone();
    stale.standard.as_mut().unwrap().reviews[0].views[0].roots[0].source_revision = "0".repeat(64);
    let stale = engine::verify(&stale, &target);
    assert!(stale.product(0).is_some());
    is_unavailable(&stale);
    if let Operation::Pcr { forward, .. } = &mut plan.steps[0] {
        *forward = Primer::new("No actual binding", "CCCC", PREFIX).unwrap();
    }
    let failed = engine::verify(&plan, &target);
    assert!(failed.product(0).is_none());
    is_unavailable(&failed);
}

#[test]
fn actual_selected_circular_digest_material_retains_staggered_axis_facts_without_chemical_pass() {
    use crate::{
        cloning::restriction::catalog,
        documents::workspace::Workspace,
        material::{derivation as d, lineage::EventBinding},
    };
    let circle = Molecule::dna(
        "Exact independent circular EcoRI stock",
        "TTGAATTCACACAC",
        Topology::Circular,
    )
    .unwrap();
    let workspace =
        Workspace::from_documents("Actual retained digest source", vec![circle], 0).unwrap();
    let document = &workspace.documents[0];
    let original_event = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    let catalogue = catalog::builtin_catalog().unwrap();
    let enzyme = catalogue
        .edition()
        .enzymes
        .iter()
        .find(|enzyme| enzyme.name == "EcoRI")
        .unwrap()
        .id
        .clone();
    let installed = d::prepare_install(
        &workspace,
        &d::Request {
            sources: vec![d::BoundSource {
                role: d::SourceRole::Template,
                event: original_event,
                origin: d::SourceOrigin::OriginalReference,
            }],
            derivation: d::Derivation::CatalogDigest {
                conditions: None,
                selection: catalog::select(&catalogue, &[enzyme]).unwrap(),
                options: Default::default(),
                fragment_index: 0,
            },
            name: "Actual circular digest selected product".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let material = &installed.workspace.revisions[&installed.receipt.product.revision];
    assert_eq!(material.sequence.as_str(), "AATTCACACACTTG");
    let origin = d::capsule(&installed.workspace, &installed.receipt.product).unwrap();
    let target = Molecule::dna(
        "Independent selected digest target",
        "AATTCACACACTTG",
        Topology::Linear,
    )
    .unwrap();
    let mut plan = DesignPlan {
        standard: None,
        name: "Fresh replay of actual selected native digest".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "exact-saved-product".into(),
            revision: material.revision(),
            molecule: material.clone(),
        }],
        steps: vec![Operation::ReconstructMaterial {
            template: Source::Input("exact-saved-product".into()),
            origin,
        }],
    };
    let baseline = engine::verify(&plan, &target);
    plan.standard = Some(declaration(
        &plan,
        RFC1000_L0_ID,
        PartAxis::PreparedTop,
        0,
        target.sequence.len(),
        false,
        0,
        target.sequence.len(),
    ));
    let report = engine::verify(&plan, &target);
    assert_eq!(report.status, baseline.status);
    assert_eq!(
        report.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    assert_eq!(assessed(&report).assessment.outcome, Outcome::Conforms);
    let CoordinateBinding::PreparedStrand {
        geometry, strand, ..
    } = &report.standard_review.as_ref().unwrap().reviews[0].coordinates[0]
    else {
        panic!("no actual native digest axis")
    };
    assert_eq!(*strand, Strand::Top);
    assert_eq!(geometry.top_length, 14);
    assert_eq!(geometry.bottom_length, 14);
    assert_eq!(geometry.bottom_start, 4);
    assert_eq!(geometry.nick_count, 0);
    assert_eq!(
        report
            .standard_review
            .as_ref()
            .unwrap()
            .map_interval(0, 0, 0, 4)
            .unwrap(),
        vec![MappedInterval {
            review_index: 0,
            item_index: Some(0),
            view_id: "view-0".into(),
            axis: PartAxis::PreparedTop,
            start: 0,
            end: 4,
            reverse: false
        }]
    );
    let mut tampered = report.standard_review.as_ref().unwrap().clone();
    if let CoordinateBinding::PreparedStrand { state_revision, .. } =
        &mut tampered.reviews[0].coordinates[0]
    {
        *state_revision = "0".repeat(64);
    }
    assert!(
        tampered
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .is_err()
    );
    let mut wrong_event = plan.clone();
    if let Operation::ReconstructMaterial { origin, .. } = &mut wrong_event.steps[0] {
        origin.product.event_id = "0".repeat(64);
    }
    let wrong_event = engine::verify(&wrong_event, &target);
    assert!(wrong_event.product(0).is_none());
    assert!(!matches!(
        wrong_event
            .standard_review
            .as_ref()
            .map(|review| &review.reviews[0].state),
        Some(DeclaredReviewState::Assessed(_))
    ));
    // A retained stock marker without the actual replay step is not native state.
    plan.steps.clear();
    is_unavailable(&engine::verify(&plan, &target));
}

#[test]
fn repeated_prepared_items_share_actual_axis_admission_without_changing_products() {
    let (mut plan, target) = fixture();
    let baseline = engine::verify(&plan, &target);
    let mut declared = declaration(
        &plan,
        RFC10_ID,
        PartAxis::PreparedTop,
        0,
        target.sequence.len(),
        false,
        PREFIX.len(),
        PREFIX.len() + BODY.len(),
    );
    let part = declared.reviews[0].items[0].clone();
    for index in 1..3 {
        let mut additional = part.clone();
        additional.id = format!("actual-same-prepared-occurrence-{index}");
        declared.reviews[0].items.push(additional);
    }
    // One actual axis is retained, while every selected item still consumes
    // its own bounded sequence-work allowance.
    declared.limits.max_bases = 3 * target.sequence.len();
    plan.standard = Some(declared);
    let report = engine::verify(&plan, &target);
    assert_eq!(report.status, baseline.status);
    assert_eq!(
        report.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    assert_eq!(assessed(&report).assessment.input.axes.len(), 1);
    assert_eq!(assessed(&report).assessment.input.items.len(), 3);

    plan.standard.as_mut().unwrap().limits.max_bases = target.sequence.len();
    let limited = engine::verify(&plan, &target);
    assert_eq!(limited.status, baseline.status);
    assert_eq!(
        limited.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    is_unavailable(&limited);
}

#[test]
fn native_nicked_prepared_sequence_retains_geometry_without_turning_format_advice_into_a_ligation_gate()
 {
    use crate::{
        chemistry::{FivePrime, Terminus, ThreePrime},
        planning::plan::OrientedSource,
    };
    let left = Molecule::dna(
        "Actual phosphorylated left source",
        "AACCG",
        Topology::Linear,
    )
    .unwrap();
    let right = Molecule::dna(
        "Actual dephosphorylated right source",
        "TTGAC",
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna(
        "Independent nicked ligation top reference",
        "AACCGTTGAC",
        Topology::Linear,
    )
    .unwrap();
    let mut plan = DesignPlan {
        standard: None,
        name: "Format over actual nicked stored strand".into(),
        target_revision: target.revision(),
        inputs: vec![
            PlanInput {
                id: "left".into(),
                revision: left.revision(),
                molecule: left,
            },
            PlanInput {
                id: "right".into(),
                revision: right.revision(),
                molecule: right,
            },
        ],
        steps: vec![
            Operation::DeclareSourceTermini {
                generation: None,
                template: Source::Input("left".into()),
                left: Terminus {
                    five_prime: FivePrime::Phosphate,
                    three_prime: ThreePrime::Hydroxyl,
                },
                right: Terminus {
                    five_prime: FivePrime::Phosphate,
                    three_prime: ThreePrime::Hydroxyl,
                },
            },
            Operation::DeclareSourceTermini {
                generation: None,
                template: Source::Input("right".into()),
                left: Terminus {
                    five_prime: FivePrime::Hydroxyl,
                    three_prime: ThreePrime::Hydroxyl,
                },
                right: Terminus {
                    five_prime: FivePrime::Hydroxyl,
                    three_prime: ThreePrime::Hydroxyl,
                },
            },
            Operation::Ligate {
                fragments: vec![
                    OrientedSource {
                        source: Source::Step(0),
                        reverse: false,
                    },
                    OrientedSource {
                        source: Source::Step(1),
                        reverse: false,
                    },
                ],
                circular: false,
                allow_nicked: true,
                options: Default::default(),
            },
        ],
    };
    let baseline = engine::verify(&plan, &target);
    assert_eq!(
        baseline
            .product(2)
            .expect(&format!("actual native ligation: {:?}", baseline.findings))
            .sequence
            .as_str(),
        "AACCGTTGAC"
    );
    let mut declared = declaration(
        &plan,
        RFC1000_L0_ID,
        PartAxis::PreparedTop,
        0,
        10,
        false,
        0,
        10,
    );
    declared.reviews[0].views[0].prepared_source = Some(Source::Step(2));
    declared.reviews[0].views[0].roots = plan
        .inputs
        .iter()
        .map(|input| InputAnchor {
            input_id: input.id.clone(),
            source_revision: input.revision.clone(),
        })
        .collect();
    plan.standard = Some(declared);
    let report = engine::verify(&plan, &target);
    assert_eq!(report.status, baseline.status);
    assert_eq!(
        report.product(2).unwrap().sequence,
        baseline.product(2).unwrap().sequence
    );
    assert_eq!(assessed(&report).assessment.outcome, Outcome::Conforms);
    let CoordinateBinding::PreparedStrand { geometry, .. } =
        &report.standard_review.as_ref().unwrap().reviews[0].coordinates[0]
    else {
        panic!("missing actual nicked prepared axis")
    };
    assert_eq!(geometry.nick_count, 1);
    assert_eq!(geometry.bottom_start, 0);
    assert_eq!(geometry.top_length, 10);
    assert_eq!(geometry.bottom_length, 10);
}

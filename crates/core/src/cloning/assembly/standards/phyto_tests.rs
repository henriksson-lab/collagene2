//! Independent literal syntax and native-axis witnesses, not a toolkit certificate.
use super::{self as standards, declaration::*};
use crate::{
    chemistry::Strand,
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
    verification::engine,
};
use collagene_assembly_standards::{
    assessment::{Certainty, FindingKind, Outcome, Severity},
    grammar::GrammarIssue,
    input::{Item, Span},
    profile::PHYTOBRICK_2015_ID,
    rules::RuleIssue,
};
use collagene_model::{Molecule, Topology};

fn request(slots: &[&str], dna: &str) -> standards::Request {
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|p| p.profile_id == PHYTOBRICK_2015_ID)
        .unwrap();
    standards::Request {
        profile_id: profile.profile_id,
        profile_identity: profile.profile_identity,
        phase_id: "declared-parts".into(),
        axes: slots
            .iter()
            .enumerate()
            .map(|(index, _)| standards::SourceAxis {
                id: format!("axis-{index}"),
                molecule: Molecule::dna("Literal declared body", dna, Topology::Linear).unwrap(),
            })
            .collect(),
        items: slots
            .iter()
            .enumerate()
            .map(|(index, slot)| Item {
                id: format!("independent-part-{index}"),
                slot: (*slot).into(),
                axis_id: format!("axis-{index}"),
                interval: Span {
                    start: 0,
                    length: dna.len(),
                },
                reverse: false,
                body_start: 0,
                body_end: dna.len(),
            })
            .collect(),
        contexts: Vec::new(),
        limits: Default::default(),
    }
}

#[test]
fn pictured_three_composites_and_exact_alternative_boundary_have_literal_successors() {
    let pictured = request(
        &["span-ggag-aatg", "span-aatg-gctt", "span-gctt-cgct"],
        "ACGTTAC",
    );
    let full = standards::assess(&pictured).unwrap();
    assert_eq!(full.evaluation.assessment.outcome, Outcome::Conforms);
    assert!(full.evaluation.successors.may_finish);
    assert!(full.evaluation.successors.allowed_slots.is_empty());
    let prefix = standards::assess(&request(&["span-ggag-aatg"], "ACGTTAC")).unwrap();
    let mut next = prefix.evaluation.successors.allowed_slots.clone();
    next.sort();
    assert_eq!(
        next,
        vec![
            "span-aatg-agcc",
            "span-aatg-aggt",
            "span-aatg-cgct",
            "span-aatg-gctt",
            "span-aatg-ggta",
            "span-aatg-ttcg"
        ]
    );
    assert!(!prefix.evaluation.successors.may_finish);
    for (left, right) in [
        ("span-aatg-agcc", "span-agcc-gctt"),
        ("span-aatg-aggt", "span-aggt-gctt"),
    ] {
        let chain = request(
            &["span-ggag-aatg", left, right, "span-gctt-cgct"],
            "ACGTTAC",
        );
        assert_eq!(
            standards::assess(&chain)
                .unwrap()
                .evaluation
                .assessment
                .outcome,
            Outcome::Conforms
        );
    }
    let wrong = standards::assess(&request(
        &[
            "span-ggag-aatg",
            "span-aatg-agcc",
            "span-aggt-gctt",
            "span-gctt-cgct",
        ],
        "ACGTTAC",
    ))
    .unwrap();
    assert!(wrong.evaluation.assessment.findings.iter().any(|finding| {
        matches!(
            &finding.kind,
            FindingKind::Grammar(GrammarIssue::InvalidTransition { from, to, .. })
                if from == "span-aatg-agcc" && to == "span-aggt-gctt"
        )
    }));
    assert!(
        !full.profile.definition.phases[0]
            .grammar
            .slots
            .iter()
            .any(|s| s.id == "span-agcc-aggt")
    );
    let utr = full.profile.definition.phases[0]
        .grammar
        .slots
        .iter()
        .find(|s| s.id == "span-tact-ccat")
        .unwrap();
    assert_eq!(
        (
            &*utr.interface.as_ref().unwrap().left_overhang,
            &*utr.interface.as_ref().unwrap().right_overhang
        ),
        ("TACT", "CCAT")
    );
    assert!(utr.name.contains("B1") && utr.name.contains("A4"));
    assert_eq!(
        full.profile.definition.phases[0]
            .grammar
            .slots
            .iter()
            .filter(|s| s.interface.as_ref().unwrap().left_overhang == "TACT"
                && s.interface.as_ref().unwrap().right_overhang == "CCAT")
            .count(),
        1
    );
}

#[test]
fn baseline_bsai_sites_and_additional_compatibility_sites_have_distinct_authority() {
    for (dna, rule, severity, reverse) in [
        ("AACGGTCTCTT", "bsai", Severity::Violation, false),
        ("AACGAGACCTT", "bsai", Severity::Violation, true),
        ("AACGAAGACTT", "bpii", Severity::Advisory, false),
        ("AACGTCTTCTT", "bpii", Severity::Advisory, true),
        ("AACCGTCTCTT", "bsmbi", Severity::Advisory, false),
        ("AACGAGACGTT", "bsmbi", Severity::Advisory, true),
    ] {
        let report = standards::assess(&request(&["span-ggag-cgct"], dna)).unwrap();
        assert!(report.evaluation.assessment.complete);
        assert!(
            report.evaluation.assessment.findings.iter().any(|finding| {
                finding.severity == severity
                    && matches!(
                        &finding.kind,
                        FindingKind::Rule {
                            rule_id,
                            issue: RuleIssue::Site {
                                start: 3,
                                end: 9,
                                reverse: orientation,
                                certainty: Certainty::Certain,
                                ..
                            }
                        } if rule_id == rule && *orientation == reverse
                    )
            }),
            "{dna}: {:?}",
            report.evaluation.assessment.findings
        );
        assert_eq!(
            report.evaluation.assessment.outcome,
            if rule == "bsai" {
                Outcome::Violations
            } else {
                Outcome::Conforms
            }
        );
    }
    let possible = standards::assess(&request(&["span-ggag-cgct"], "AACGGTNTCTT")).unwrap();
    assert_eq!(
        possible.evaluation.assessment.outcome,
        Outcome::Indeterminate
    );
    assert!(
        possible
            .evaluation
            .assessment
            .findings
            .iter()
            .any(|finding| {
                matches!(
                    &finding.kind,
                    FindingKind::Rule {
                        rule_id,
                        issue: RuleIssue::Site { certainty: Certainty::Possible, .. }
                    } if rule_id == "bsai"
                )
            })
    );
    let mut limited = request(&["span-ggag-cgct"], "ACGTTAC");
    limited.limits.max_comparisons = 1;
    let limited_report = standards::assess(&limited).unwrap();
    assert!(!limited_report.evaluation.assessment.complete);
    assert_eq!(
        limited_report.evaluation.assessment.outcome,
        Outcome::Indeterminate
    );
    let mut changed = limited.clone();
    changed.profile_identity = "0".repeat(64);
    assert!(standards::assess(&changed).is_err());
    changed = limited.clone();
    changed.axes[0]
        .molecule
        .name
        .push_str(" changed source identity");
    assert!(limited_report.validate_for(&changed).is_err());
    let mut tampered = limited_report;
    tampered.profile.catalog_pin.content_hash = "0".repeat(64);
    assert!(
        tampered
            .validate_binding(&tampered.evaluation.context_revision)
            .is_err()
    );
}

#[test]
fn original_reverse_and_origin_crossing_intervals_retain_actual_source_coordinates() {
    for (dna, topology, start, reverse, expected) in [
        ("TTACGTTACGG", Topology::Linear, 2, false, vec![(2, 9)]),
        ("CCGTAACGTAA", Topology::Linear, 2, true, vec![(2, 9)]),
        (
            "TACAAAACGT",
            Topology::Circular,
            6,
            false,
            vec![(6, 10), (0, 3)],
        ),
    ] {
        let mut req = request(&["span-ggag-cgct"], "ACGTTAC");
        req.axes[0].molecule = Molecule::dna("Actual original axis", dna, topology).unwrap();
        req.items[0].interval.start = start;
        req.items[0].reverse = reverse;
        let report = standards::assess(&req).unwrap();
        assert_eq!(report.evaluation.assessment.outcome, Outcome::Conforms);
        assert_eq!(report.map_interval(0, 0, 7).unwrap(), expected);
        assert_eq!(report.evaluation.assessment.input.items[0].reverse, reverse);
        assert_eq!(
            report.evaluation.sources[0].revision,
            req.axes[0].molecule.revision()
        );
    }
}

#[test]
fn actual_pcr_literal_additions_and_stored_bottom_axis_leave_cloning_unchanged() {
    let source = Molecule::dna("Five inherited PCR calls", "GCTAC", Topology::Linear).unwrap();
    let target = Molecule::dna("Seven actual prepared calls", "ACGCTAC", Topology::Linear).unwrap();
    let mut plan = DesignPlan {
        name: "Independent PhytoBrick native PCR axis".into(),
        target_revision: target.revision(),
        standard: None,
        inputs: vec![PlanInput {
            id: "body".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("body".into()),
            forward: Primer::new("Literal AC addition", "GCT", "AC").unwrap(),
            reverse: Primer::new("Reverse binding", "GT", "").unwrap(),
            template_strand: Strand::Top,

            parental_template_treatment: None,
        }],
    };
    let engine::Evaluation {
        report: baseline,
        tracked: original_states,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    assert_eq!(baseline.product(0).unwrap().sequence.as_str(), "ACGCTAC");
    let profile = request(&["span-ggag-cgct"], "ACGCTAC");
    for (axis, reverse, strand) in [
        (PartAxis::PreparedTop, false, Strand::Top),
        (PartAxis::PreparedBottom, true, Strand::Bottom),
    ] {
        plan.standard = Some(Declaration {
            reviews: vec![ReviewDeclaration {
                id: "literal-prepared-advice".into(),
                profile: ProfileRef {
                    profile_id: profile.profile_id.clone(),
                    profile_identity: profile.profile_identity.clone(),
                },
                phase_id: "declared-parts".into(),
                views: vec![ViewDeclaration {
                    id: "prepared-body".into(),
                    role: ViewRole::Part("explicit whole syntax body".into()),
                    roots: vec![InputAnchor {
                        input_id: "body".into(),
                        source_revision: plan.inputs[0].revision.clone(),
                    }],
                    axis,
                    prepared_source: Some(Source::Step(0)),
                }],
                items: vec![DeclaredItem {
                    id: "whole-body".into(),
                    slot: "span-ggag-cgct".into(),
                    view_id: "prepared-body".into(),
                    interval: PartInterval::Full,
                    reverse,
                    body_start: 0,
                    body_end: 7,
                }],
                contexts: Vec::new(),
                prior_bindings: Vec::new(),
            }],
            limits: Default::default(),
        });
        let engine::Evaluation {
            report: reviewed,
            tracked: states,
            ..
        } = engine::verify_with_tracked(&plan, &target);
        assert_eq!(reviewed.status, baseline.status);
        assert_eq!(reviewed.findings, baseline.findings);
        assert_eq!(
            reviewed.product(0).unwrap().sequence,
            baseline.product(0).unwrap().sequence
        );
        assert_eq!(
            states[0].as_ref().unwrap().state_revision().unwrap(),
            original_states[0]
                .as_ref()
                .unwrap()
                .state_revision()
                .unwrap()
        );
        let advice = reviewed.standard_review.as_ref().unwrap();
        let DeclaredReviewState::Assessed(report) = &advice.reviews[0].state else {
            panic!("actual prepared axis unavailable")
        };
        assert_eq!(report.assessment.outcome, Outcome::Conforms);
        assert!(matches!(
            &advice.reviews[0].coordinates[0],
            CoordinateBinding::PreparedStrand {
                strand: actual_strand,
                source_length: 7,
                ..
            } if *actual_strand == strand
        ));
        assert_eq!(
            advice.map_interval(0, 0, 0, 7).unwrap(),
            vec![MappedInterval {
                review_index: 0,
                item_index: Some(0),
                view_id: "prepared-body".into(),
                axis,
                start: 0,
                end: 7,
                reverse
            }]
        );
        reviewed.validate_for_plan(&plan).unwrap();
    }
}

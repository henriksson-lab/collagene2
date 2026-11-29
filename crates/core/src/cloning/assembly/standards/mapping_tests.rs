//! Independent literal source coordinates for body-relative and circular findings.
use super::*;
use collagene_assembly_standards::{
    grammar::Order,
    profile::{RFC1000_L0_ID, Requirement, Source as EvidenceSource},
    rules::{ContextClass, Coverage, Motif, Occurrences, Rule},
};

fn profile(predicate: Predicate, circular: bool) -> Profile {
    let catalog = builtin_catalog().unwrap();
    let mut definition = Profile::builtin(RFC1000_L0_ID, &catalog)
        .unwrap()
        .definition()
        .clone();
    definition.id = "literal-coordinate-fixture".into();
    definition.name = "Independent coordinate fixture".into();
    definition.scope = "Synthetic source-coordinate facts, not biological conformity".into();
    definition.sources = vec![EvidenceSource {
        id: "literal".into(),
        author: "Collagene fixture".into(),
        url: "https://github.com/henriksson-lab/collagene2/".into(),
        revision: "literal-1".into(),
        reviewed_on: "2026-11-29".into(),
        locator: "Independent literal coordinate fixture".into(),
        source_license: "MIT".into(),
        upstream_sha256: None,
        snapshot_note: "Synthetic literals and source positions; no external biological claim"
            .into(),
    }];
    definition.enzymes.clear();
    definition.motifs = if circular {
        vec![Motif {
            id: "noti".into(),
            recognition: "GCGGCCGC".into(),
            enzyme_id: None,
            source_ids: vec!["literal".into()],
        }]
    } else {
        vec![]
    };
    definition.phases.truncate(1);
    let phase = &mut definition.phases[0];
    phase.id = "fixture".into();
    phase.grammar.slots.truncate(1);
    let slot = &mut phase.grammar.slots[0];
    slot.id = "part".into();
    slot.minimum = 1;
    slot.maximum = Some(1);
    slot.interface = None;
    slot.left_addition.clear();
    slot.right_addition.clear();
    slot.body_rules.clear();
    slot.source_ids = vec!["literal".into()];
    phase.grammar.minimum_parts = 1;
    phase.grammar.maximum_parts = Some(1);
    phase.grammar.transitions.clear();
    phase.grammar.order = Order::Linear {
        starts: vec!["part".into()],
        ends: vec!["part".into()],
    };
    phase.contexts = if circular {
        vec![ContextClass {
            id: "circle".into(),
            topology: Topology::Circular,
            coverage: Coverage::FullAxis,
            source_ids: vec!["literal".into()],
        }]
    } else {
        vec![]
    };
    phase.rules = vec![Rule {
        id: "literal-rule".into(),
        requirement: Requirement::Required,
        predicate,
        source_ids: vec!["literal".into()],
    }];
    phase.prior_requirements.clear();
    phase.unresolved_facts.clear();
    phase.source_ids = vec!["literal".into()];
    Profile::new(definition, CatalogPin::current(&catalog), &catalog).unwrap()
}
fn report(profile: &Profile, sequence: &str, item: Item, contexts: Vec<Context>) -> Report {
    let molecule = Molecule::dna("Literal source", sequence, Topology::Circular).unwrap();
    let source = SourceBinding {
        id: "source".into(),
        revision: molecule.revision(),
        source_length: sequence.len(),
        topology: molecule.topology,
    };
    Report {
        profile: summary(profile),
        evaluation: assess_resolved(
            profile,
            Input {
                phase_id: "fixture".into(),
                axes: vec![Axis {
                    id: "source".into(),
                    sequence: molecule.sequence,
                    topology: molecule.topology,
                }],
                items: vec![item],
                contexts,
            },
            vec![source],
            &Limits::default(),
            "a".repeat(64),
        )
        .unwrap(),
    }
}
#[test]
fn literal_digest_mismatch_maps_only_the_reversed_body_across_original_origin() {
    let profile = profile(
        Predicate::ExactSequence {
            subject: Subject::SlotBody {
                slot_id: "part".into(),
            },
            length: 4,
            blake3: blake3::hash(b"CCCC").to_hex().to_string(),
        },
        false,
    );
    // Selected TTTTAAAA is self reverse-complementary. Body [2,6) is TTAA:
    // original source [14,16) then [0,2), never the whole eight-call part.
    let report = report(
        &profile,
        "AAAACCCCGGGGTTTT",
        Item {
            id: "piece".into(),
            slot: "part".into(),
            axis_id: "source".into(),
            interval: Span {
                start: 12,
                length: 8,
            },
            reverse: true,
            body_start: 2,
            body_end: 6,
        },
        vec![],
    );
    let index = report
        .evaluation
        .assessment
        .findings
        .iter()
        .position(|finding| {
            matches!(
                finding.kind,
                FindingKind::Rule {
                    issue: RuleIssue::SequenceDigest { .. },
                    ..
                }
            )
        })
        .unwrap();
    let mapped = report.map_finding(index).unwrap();
    assert_eq!(
        mapped
            .iter()
            .map(|span| (span.start, span.end, span.reverse))
            .collect::<Vec<_>>(),
        vec![(14, 16, true), (0, 2, true)]
    );
    assert!(mapped.iter().all(|span| span.axis_id == "source"));
}
#[test]
fn rotated_reversed_full_circle_site_maps_to_exact_original_split_spans() {
    let profile = profile(
        Predicate::Sites {
            subject: Subject::Context {
                context_id: "circle".into(),
            },
            motif_id: "noti".into(),
            occurrences: Occurrences::Absent,
        },
        true,
    );
    // One palindromic NotI site begins at original 6 and ends at 14, wrapping
    // into [0,2). Context starts at original3 and is reversed: local [1,9).
    let report = report(
        &profile,
        "GCAAATGCGGCC",
        Item {
            id: "piece".into(),
            slot: "part".into(),
            axis_id: "source".into(),
            interval: Span {
                start: 0,
                length: 12,
            },
            reverse: false,
            body_start: 0,
            body_end: 12,
        },
        vec![Context {
            class_id: "circle".into(),
            axis_id: "source".into(),
            interval: Span {
                start: 3,
                length: 12,
            },
            reverse: true,
            members: vec!["piece".into()],
        }],
    );
    let sites = report
        .evaluation
        .assessment
        .findings
        .iter()
        .enumerate()
        .filter(|(_, finding)| {
            matches!(
                finding.kind,
                FindingKind::Rule {
                    issue: RuleIssue::Site { .. },
                    ..
                }
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(sites.len(), 1);
    let mapped = report.map_finding(sites[0].0).unwrap();
    assert_eq!(
        mapped
            .iter()
            .map(|span| (span.start, span.end, span.reverse))
            .collect::<Vec<_>>(),
        vec![(6, 12, true), (0, 2, true)]
    );
}

#[test]
fn fixed_sequence_landmarks_map_subject_wrap_and_actual_axis_wrap_separately() {
    use collagene_assembly_standards::rules::{Landmark, Position};
    // On source ACGTACGT, reverse context rooted at3 reads CGTACGTA.
    // Its [1,5) is GTAC from actual [6,8)+[0,2); [6,9) wraps the
    // selected subject but occupies the contiguous actual interval [2,5).
    for (position, expected, actual_spans) in [
        (1, "AAAA", vec![(6, 8, true), (0, 2, true)]),
        (6, "AAA", vec![(2, 5, true)]),
    ] {
        let profile = profile(
            Predicate::SequenceAt {
                subject: Subject::Context {
                    context_id: "circle".into(),
                },
                position: Position {
                    landmark: Landmark::SubjectStart,
                    offset: position,
                },
                sequence: expected.into(),
            },
            true,
        );
        let report = report(
            &profile,
            "ACGTACGT",
            Item {
                id: "piece".into(),
                slot: "part".into(),
                axis_id: "source".into(),
                interval: Span {
                    start: 0,
                    length: 8,
                },
                reverse: false,
                body_start: 0,
                body_end: 8,
            },
            vec![Context {
                class_id: "circle".into(),
                axis_id: "source".into(),
                interval: Span {
                    start: 3,
                    length: 8,
                },
                reverse: true,
                members: vec!["piece".into()],
            }],
        );
        report
            .validate_binding(&report.evaluation.context_revision)
            .unwrap();
        let findings = report
            .evaluation
            .assessment
            .findings
            .iter()
            .enumerate()
            .filter(|(_, finding)| {
                matches!(
                    &finding.kind,
                    FindingKind::Rule {
                        issue: RuleIssue::SequenceAt { .. },
                        ..
                    }
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(findings.len(), 1);
        let mapped = report.map_finding(findings[0].0).unwrap();
        assert_eq!(
            mapped
                .iter()
                .map(|span| (span.start, span.end, span.reverse))
                .collect::<Vec<_>>(),
            actual_spans
        );
        assert!(mapped.iter().all(|span| span.axis_id == "source"));
    }
}

#[test]
fn member_orientation_finding_uses_exact_item_identity_without_an_index_hint() {
    let profile = profile(
        Predicate::MemberOrientation {
            context_id: "circle".into(),
            slot_id: "part".into(),
            reverse: false,
        },
        true,
    );
    let report = report(
        &profile,
        "ACGTACGT",
        Item {
            id: "explicit-reverse-member".into(),
            slot: "part".into(),
            axis_id: "source".into(),
            interval: Span {
                start: 6,
                length: 8,
            },
            reverse: true,
            body_start: 0,
            body_end: 8,
        },
        vec![Context {
            class_id: "circle".into(),
            axis_id: "source".into(),
            interval: Span {
                start: 0,
                length: 8,
            },
            reverse: false,
            members: vec!["explicit-reverse-member".into()],
        }],
    );
    let (index, finding) = report
        .evaluation
        .assessment
        .findings
        .iter()
        .enumerate()
        .find(|(_, finding)| {
            matches!(
                &finding.kind,
                FindingKind::Rule {
                    issue: RuleIssue::MemberOrientation { .. },
                    ..
                }
            )
        })
        .unwrap();
    assert_eq!(finding.part_index, None);
    let mapped = report.map_finding(index).unwrap();
    assert_eq!(
        mapped
            .iter()
            .map(|span| (span.start, span.end, span.reverse))
            .collect::<Vec<_>>(),
        vec![(6, 8, true), (0, 6, true)]
    );
}

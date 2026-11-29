//! Independent six-call geometry and literal oracles for contextual predicates.
use collagene_assembly_standards::{
    assessment::{FindingKind, Limits, Outcome},
    grammar::{Grammar, Order, Slot, Transition},
    input::{Axis, Context, Input, Item, Span},
    profile::{CatalogPin, Phase, Profile, RFC1000_L0_ID, Requirement},
    rules::{
        ContextClass, Coverage, Direction, Landmark, LayoutCoverage, Position, Predicate, Rule,
        RuleIssue, Subject,
    },
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::{Sequence, Topology};

fn position(offset: i32, end: bool) -> Position {
    Position {
        landmark: if end {
            Landmark::SubjectEnd
        } else {
            Landmark::SubjectStart
        },
        offset,
    }
}
fn profile(predicates: Vec<Predicate>) -> Profile {
    let catalog = Catalog::builtin().unwrap();
    let mut definition = Profile::builtin(RFC1000_L0_ID, &catalog)
        .unwrap()
        .definition()
        .clone();
    definition.id = "independent-context-relation".into();
    definition.name = "Independent contextual geometry".into();
    definition.scope = "Explicit synthetic geometry, no toolkit or biological claim".into();
    definition.enzymes.clear();
    definition.motifs.clear();
    let source_ids = vec![definition.sources[0].id.clone()];
    let slots = ["a", "b"]
        .map(|id| Slot {
            id: id.into(),
            name: id.into(),
            minimum: 1,
            maximum: Some(1),
            interface: None,
            left_addition: String::new(),
            right_addition: String::new(),
            body_rules: Vec::new(),
            source_ids: source_ids.clone(),
        })
        .to_vec();
    let mut rules = vec![Rule {
        id: "partition".into(),
        requirement: Requirement::Required,
        predicate: Predicate::Layout {
            context_id: "whole".into(),
            require_disjoint_bodies: true,
            coverage: LayoutCoverage::CompletePartition,
        },
        source_ids: source_ids.clone(),
    }];
    rules.extend(
        predicates
            .into_iter()
            .enumerate()
            .map(|(index, predicate)| Rule {
                id: format!("relation-{index}"),
                requirement: Requirement::Required,
                predicate,
                source_ids: source_ids.clone(),
            }),
    );
    definition.phases = vec![Phase {
        id: "circle".into(),
        name: "Declared six-call geometry".into(),
        scope: "Synthetic literal fixture".into(),
        grammar: Grammar {
            minimum_parts: 2,
            maximum_parts: Some(2),
            slots,
            order: Order::Circular,
            transitions: vec![
                Transition {
                    from: "a".into(),
                    to: "b".into(),
                },
                Transition {
                    from: "b".into(),
                    to: "a".into(),
                },
            ],
        },
        contexts: ["whole", "selected"]
            .map(|id| ContextClass {
                id: id.into(),
                topology: Topology::Circular,
                coverage: if id == "whole" {
                    Coverage::FullAxis
                } else {
                    Coverage::SelectedInterval
                },
                source_ids: source_ids.clone(),
            })
            .to_vec(),
        rules,
        prior_requirements: Vec::new(),
        unresolved_facts: Vec::new(),
        source_ids,
    }];
    Profile::new(definition, CatalogPin::current(&catalog), &catalog).unwrap()
}
fn input(dna: &str) -> Input {
    let n = dna.len();
    Input {
        phase_id: "circle".into(),
        axes: vec![Axis {
            id: "axis".into(),
            sequence: Sequence::dna(dna).unwrap(),
            topology: Topology::Circular,
        }],
        items: [("a", 0, 2), ("b", 2, n - 2)]
            .map(|(id, start, length)| Item {
                id: id.into(),
                slot: id.into(),
                axis_id: "axis".into(),
                interval: Span { start, length },
                reverse: false,
                body_start: 0,
                body_end: length,
            })
            .to_vec(),
        contexts: vec![
            Context {
                class_id: "whole".into(),
                axis_id: "axis".into(),
                interval: Span {
                    start: 0,
                    length: n,
                },
                reverse: false,
                members: vec!["a".into(), "b".into()],
            },
            Context {
                class_id: "selected".into(),
                axis_id: "axis".into(),
                interval: Span {
                    start: n - 1,
                    length: 3,
                },
                reverse: false,
                members: Vec::new(),
            },
        ],
    }
}
fn literal(at: Position, expected: &str) -> Predicate {
    Predicate::SequenceAt {
        subject: Subject::Context {
            context_id: "whole".into(),
        },
        position: at,
        sequence: expected.into(),
    }
}
fn relation(start: Position, end: Position, direction: Direction) -> Predicate {
    Predicate::ContextBounds {
        context_id: "selected".into(),
        relative_to_context_id: "whole".into(),
        start,
        end,
        direction,
    }
}
fn reverse(input: &mut Input) {
    let n = input.axes[0].sequence.len();
    input.axes[0].sequence = input.axes[0].sequence.reverse_complement().unwrap();
    for item in &mut input.items {
        item.interval.start = (n - (item.interval.start + item.interval.length) % n) % n;
        item.reverse = !item.reverse;
    }
    for context in &mut input.contexts {
        context.interval.start = (n - (context.interval.start + context.interval.length) % n) % n;
        context.reverse = !context.reverse;
    }
}

#[test]
fn anchored_literal_allows_extra_occurrences_and_distinguishes_uncertainty_from_contradiction() {
    let p = profile(vec![literal(position(5, false), "GAATTC")]);
    assert_eq!(
        p.assess(&input("AATTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    // Same exact site twice is allowed: this is a local literal, not a count predicate.
    assert_eq!(
        p.assess(&input("AATTCGAATTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    assert_eq!(
        p.assess(&input("AANTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Indeterminate
    );
    assert_eq!(
        p.assess(&input("AACTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Violations
    );
    let mut reversed = input("AATTCG");
    reverse(&mut reversed);
    assert_eq!(reversed.axes[0].sequence.as_str(), "CGAATT");
    assert_eq!(
        p.assess(&reversed, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
}

#[test]
fn literal_ranges_never_reuse_tiny_circle_calls_or_escape_linear_views_and_work_caps() {
    let p = profile(vec![literal(position(3, false), "GAATTC")]);
    let report = p.assess(&input("ATCG"), &Limits::default()).unwrap();
    assert!(report.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::LandmarkOutOfBounds,
            ..
        }
    )));
    let end = profile(vec![literal(position(0, true), "A")]);
    // A full circular context normalizes its terminal boundary to source origin.
    assert_eq!(
        end.assess(&input("AATTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let linear = profile(vec![Predicate::SequenceAt {
        subject: Subject::SlotWhole {
            slot_id: "a".into(),
        },
        position: position(0, true),
        sequence: "A".into(),
    }]);
    // An Item is a linear selected interval even on a circular source axis.
    let outside = linear.assess(&input("AATTCG"), &Limits::default()).unwrap();
    assert!(outside.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::LandmarkOutOfBounds,
            ..
        }
    )));
    let mut limits = Limits::default();
    limits.max_comparisons = 1;
    let capped = end.assess(&input("AATTCG"), &limits).unwrap();
    assert!(!capped.complete);
    assert_ne!(capped.outcome, Outcome::Conforms);
    let negative = profile(vec![Predicate::SequenceAt {
        subject: Subject::SlotWhole {
            slot_id: "a".into(),
        },
        position: position(-1, false),
        sequence: "A".into(),
    }]);
    assert_eq!(
        negative
            .assess(&input("AATTCG"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Violations
    );
    let catalog = Catalog::builtin().unwrap();
    for invalid in [i32::MIN, i32::MAX] {
        let mut d = end.definition().clone();
        if let Predicate::SequenceAt { position, .. } = &mut d.phases[0].rules[1].predicate {
            position.offset = invalid;
        }
        assert!(Profile::new(d, CatalogPin::current(&catalog), &catalog).is_err());
    }
    let mut d = end.definition().clone();
    if let Predicate::SequenceAt { sequence, .. } = &mut d.phases[0].rules[1].predicate {
        *sequence = "A".repeat(65);
    }
    assert!(Profile::new(d, CatalogPin::current(&catalog), &catalog).is_err());
}

#[test]
fn exact_context_extent_handles_wrap_reverse_signed_anchors_and_explicit_full_turn() {
    let p = profile(vec![relation(
        position(-1, true),
        position(2, false),
        Direction::Forward,
    )]);
    let source = input("AATTCG");
    assert_eq!(
        source.contexts[1].interval,
        Span {
            start: 5,
            length: 3
        }
    );
    assert_eq!(
        p.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let mut reflected = source.clone();
    reverse(&mut reflected);
    assert_eq!(
        reflected.contexts[1].interval,
        Span {
            start: 4,
            length: 3
        }
    );
    assert!(reflected.contexts[1].reverse);
    assert_eq!(
        p.assess(&reflected, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let backward = profile(vec![relation(
        position(2, false),
        position(-1, true),
        Direction::Reverse,
    )]);
    let mut backwards = source.clone();
    backwards.contexts[1].reverse = true;
    assert_eq!(
        backward
            .assess(&backwards, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let full = profile(vec![relation(
        position(0, false),
        position(0, true),
        Direction::Forward,
    )]);
    let mut whole = source;
    whole.contexts[1].interval = Span {
        start: 0,
        length: 6,
    };
    assert_eq!(
        full.assess(&whole, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let equal = profile(vec![relation(
        position(0, false),
        position(0, false),
        Direction::Forward,
    )]);
    assert_eq!(
        equal.assess(&whole, &Limits::default()).unwrap().outcome,
        Outcome::Violations
    );
}

#[test]
fn changed_context_endpoint_orientation_length_or_equal_dna_foreign_axis_cannot_inherit_bounds() {
    let p = profile(vec![relation(
        position(5, false),
        position(2, false),
        Direction::Forward,
    )]);
    for variant in 0..4 {
        let mut source = input("AATTCG");
        match variant {
            0 => source.contexts[1].interval.start = 4,
            1 => source.contexts[1].interval.length = 2,
            2 => source.contexts[1].reverse = true,
            _ => {
                let mut other = source.axes[0].clone();
                other.id = "independent-equal-dna".into();
                source.axes.push(other);
                source.contexts[1].axis_id = "independent-equal-dna".into();
            }
        }
        assert_eq!(
            p.assess(&source, &Limits::default()).unwrap().outcome,
            Outcome::Violations
        );
    }
}

#[test]
fn explicit_member_orientation_is_geometry_not_a_blanket_layout_or_transcription_rule() {
    let p = profile(vec![
        Predicate::MemberOrientation {
            context_id: "whole".into(),
            slot_id: "a".into(),
            reverse: false,
        },
        Predicate::MemberOrientation {
            context_id: "whole".into(),
            slot_id: "b".into(),
            reverse: false,
        },
    ]);
    let mut source = input("AATTCG");
    assert_eq!(
        p.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    source.items[0].reverse = true;
    assert_eq!(
        p.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Violations
    );
    source.items[0].reverse = false;
    reverse(&mut source);
    assert_eq!(
        p.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let mut other = source.axes[0].clone();
    other.id = "other".into();
    source.axes.push(other);
    source.items[0].axis_id = "other".into();
    assert_eq!(
        p.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Violations
    );
}

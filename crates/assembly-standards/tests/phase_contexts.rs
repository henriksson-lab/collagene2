//! Independent literal witnesses for declared local syntax, never biological function.
use collagene_assembly_standards::{
    assessment::{BudgetHit, Certainty, FindingKind, Limits, Outcome},
    grammar::{Order, Transition},
    input::{Axis, Context, Input, Item, Span},
    profile::{CatalogPin, Phase, Profile, RFC1000_L0_ID, Requirement},
    rules::{
        ContextClass, ContextIssue, Coverage, Direction, Landmark, LayoutCoverage, Motif,
        MotifOrientation, Occurrences, Position, Predicate, ReservedSite, Rule, RuleIssue, Side,
        Subject,
    },
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::{Sequence, Topology};

fn position(landmark: Landmark, offset: i32) -> Position {
    Position { landmark, offset }
}

fn circular_profile(mut rules: Vec<Predicate>) -> Profile {
    rules.push(Predicate::Layout {
        context_id: "whole".into(),
        require_disjoint_bodies: false,
        coverage: LayoutCoverage::DeclaredMembers,
    });
    let catalog = Catalog::builtin().unwrap();
    let source = Profile::builtin(RFC1000_L0_ID, &catalog).unwrap();
    let mut definition = source.definition().clone();
    definition.id = "independent-declared-circular-layout".into();
    definition.name = "Declared circular layout fixture".into();
    definition.scope = "Literal local sequence-format predicates only".into();
    let source_ids = vec![definition.sources[0].id.clone()];
    let mut grammar = source.phase("declared-parts").unwrap().grammar.clone();
    let mut first = grammar.slots[0].clone();
    first.id = "a".into();
    first.minimum = 1;
    first.maximum = Some(1);
    first.interface = None;
    definition.enzymes.clear();
    first.left_addition.clear();
    first.right_addition.clear();
    first.body_rules.clear();
    let mut second = first.clone();
    second.id = "b".into();
    grammar.slots = vec![first, second];
    grammar.minimum_parts = 2;
    grammar.maximum_parts = Some(2);
    grammar.order = Order::Circular;
    grammar.transitions = vec![
        Transition {
            from: "a".into(),
            to: "b".into(),
        },
        Transition {
            from: "b".into(),
            to: "a".into(),
        },
    ];
    definition.motifs = vec![Motif {
        id: "literal-ecori".into(),
        recognition: "GAATTC".into(),
        enzyme_id: None,
        source_ids: source_ids.clone(),
    }];
    definition.phases = vec![Phase {
        id: "circle".into(),
        name: "Declared circle".into(),
        scope: "A fixture declaration, not a vector certificate".into(),
        grammar,
        contexts: vec![ContextClass {
            id: "whole".into(),
            topology: Topology::Circular,
            coverage: Coverage::FullAxis,
            source_ids: source_ids.clone(),
        }],
        rules: rules
            .into_iter()
            .enumerate()
            .map(|(index, predicate)| Rule {
                id: format!("rule-{index}"),
                requirement: Requirement::Required,
                predicate,
                source_ids: source_ids.clone(),
            })
            .collect(),
        prior_requirements: Vec::new(),
        unresolved_facts: Vec::new(),
        source_ids,
    }];
    Profile::new(definition, CatalogPin::current(&catalog), &catalog).unwrap()
}

fn input(sequence: &str) -> Input {
    let length = sequence.len();
    Input {
        phase_id: "circle".into(),
        axes: vec![Axis {
            id: "actual-circle".into(),
            sequence: Sequence::dna(sequence).unwrap(),
            topology: Topology::Circular,
        }],
        items: [("first", "a", 0, 2), ("second", "b", 3, 2)]
            .into_iter()
            .map(|(id, slot, start, length)| Item {
                id: id.into(),
                slot: slot.into(),
                axis_id: "actual-circle".into(),
                interval: Span { start, length },
                reverse: false,
                body_start: 0,
                body_end: length,
            })
            .collect(),
        contexts: vec![Context {
            class_id: "whole".into(),
            axis_id: "actual-circle".into(),
            interval: Span { start: 0, length },
            reverse: false,
            members: vec!["first".into(), "second".into()],
        }],
    }
}

fn exact(reserved: Vec<ReservedSite>) -> Predicate {
    Predicate::Sites {
        subject: Subject::Context {
            context_id: "whole".into(),
        },
        motif_id: "literal-ecori".into(),
        occurrences: Occurrences::ExactlyAt { reserved },
    }
}
fn site(offset: i32) -> ReservedSite {
    ReservedSite {
        position: position(Landmark::SubjectStart, offset),
        orientation: MotifOrientation::Either,
    }
}

#[test]
fn origin_spanning_palindrome_is_one_actual_site_and_requires_the_full_circle() {
    // Rotating GAATTC one base left gives AATTCG. Its sole EcoRI occurrence
    // starts at call5, crossing the physical origin; there is no second reverse hit.
    let profile = circular_profile(vec![exact(vec![site(5)])]);
    let source = input("AATTCG");
    let report = profile.assess(&source, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Conforms);
    assert!(report.complete);
    report
        .validate_for(&profile, &source, &Limits::default())
        .unwrap();
    let mut missing = source.clone();
    missing.contexts.clear();
    let report = profile.assess(&missing, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(report.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Context {
            issue: ContextIssue::Missing | ContextIssue::CircularGrammarUnbound,
            ..
        }
    )));
    let mut partial = source;
    partial.contexts[0].interval.length -= 1;
    let report = profile.assess(&partial, &Limits::default()).unwrap();
    assert_ne!(report.outcome, Outcome::Conforms);
    assert!(report.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Context {
            issue: ContextIssue::IncompleteCoverage,
            ..
        }
    )));
}

#[test]
fn whole_context_finds_unexpected_wrap_site_but_linear_item_does_not_wrap() {
    let mut source = input("AATTCG");
    source.items[0].interval = Span {
        start: 0,
        length: 6,
    };
    source.items[0].body_end = 6;
    let absent = |subject| Predicate::Sites {
        subject,
        motif_id: "literal-ecori".into(),
        occurrences: Occurrences::Absent,
    };
    let local = circular_profile(vec![absent(Subject::SlotWhole {
        slot_id: "a".into(),
    })]);
    assert_eq!(
        local.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let whole = circular_profile(vec![absent(Subject::Context {
        context_id: "whole".into(),
    })]);
    let report = whole.assess(&source, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Violations);
    assert!(report.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::Site {
                start: 5,
                end: 11,
                wraps: true,
                certainty: Certainty::Certain,
                unexpected: true,
                ..
            },
            ..
        }
    )));
}

#[test]
fn extra_certain_site_violates_and_possible_site_never_establishes_exactness() {
    let profile = circular_profile(vec![exact(vec![site(0)])]);
    let extra = profile
        .assess(&input("GAATTCGAATTC"), &Limits::default())
        .unwrap();
    assert_eq!(extra.outcome, Outcome::Violations);
    assert!(extra.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::Site {
                start: 6,
                unexpected: true,
                ..
            },
            ..
        }
    )));
    let uncertain = profile
        .assess(&input("GAATTCGAATTN"), &Limits::default())
        .unwrap();
    assert_eq!(uncertain.outcome, Outcome::Indeterminate);
    assert!(uncertain.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::Site {
                certainty: Certainty::Possible,
                ..
            },
            ..
        }
    )));
    let counted = circular_profile(vec![Predicate::Sites {
        subject: Subject::Context {
            context_id: "whole".into(),
        },
        motif_id: "literal-ecori".into(),
        occurrences: Occurrences::Count {
            minimum: 1,
            maximum: 1,
        },
    }]);
    assert_eq!(
        counted
            .assess(&input("GAATTCGAATTN"), &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Indeterminate
    );
}

#[test]
fn directed_spacing_and_layout_use_actual_context_members_not_equal_sequence_labels() {
    let from = position(
        Landmark::MemberBoundary {
            slot_id: "a".into(),
            side: Side::Left,
        },
        0,
    );
    let to = position(
        Landmark::MemberBoundary {
            slot_id: "b".into(),
            side: Side::Left,
        },
        0,
    );
    let profile = circular_profile(vec![
        Predicate::Spacing {
            context_id: "whole".into(),
            from: from.clone(),
            to: to.clone(),
            direction: Direction::Forward,
            minimum: 3,
            maximum: 3,
        },
        Predicate::Spacing {
            context_id: "whole".into(),
            from,
            to,
            direction: Direction::Reverse,
            minimum: 7,
            maximum: 7,
        },
        Predicate::Layout {
            context_id: "whole".into(),
            require_disjoint_bodies: true,
            coverage: LayoutCoverage::DeclaredMembers,
        },
    ]);
    let source = input("ACACACACAC");
    assert_eq!(
        profile.assess(&source, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    // The selected one-turn terminal boundary is N, not silently modulo-zero.
    for (from, to, direction) in [
        (
            Landmark::SubjectStart,
            Landmark::SubjectEnd,
            Direction::Forward,
        ),
        (
            Landmark::SubjectEnd,
            Landmark::SubjectStart,
            Direction::Reverse,
        ),
    ] {
        let full_turn = circular_profile(vec![Predicate::Spacing {
            context_id: "whole".into(),
            from: position(from, 0),
            to: position(to, 0),
            direction,
            minimum: 6,
            maximum: 6,
        }]);
        assert_eq!(
            full_turn
                .assess(&input("ACACAC"), &Limits::default())
                .unwrap()
                .outcome,
            Outcome::Conforms,
        );
    }

    let mut overlap = source.clone();
    overlap.items[1].interval.start = 1;
    let report = profile.assess(&overlap, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Violations);
    assert!(report.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::OverlappingBodies { .. },
            ..
        }
    )));
    let mut foreign = source;
    let mut same_dna = foreign.axes[0].clone();
    same_dna.id = "different-owner".into();
    foreign.axes.push(same_dna);
    foreign.items[1].axis_id = "different-owner".into();
    let report = profile.assess(&foreign, &Limits::default()).unwrap();
    assert_ne!(report.outcome, Outcome::Conforms);
    assert!(report.findings.iter().any(|finding| matches!(&finding.kind,
        FindingKind::Context { issue: ContextIssue::MemberAxisMismatch { item_id }, .. }
            if item_id == "second")));
}

#[test]
fn exhausted_actual_scan_cannot_establish_absence_and_replay_binds_phase_and_axis() {
    let profile = circular_profile(vec![Predicate::Sites {
        subject: Subject::Context {
            context_id: "whole".into(),
        },
        motif_id: "literal-ecori".into(),
        occurrences: Occurrences::Absent,
    }]);
    // Structural modules explicitly have no fusion/enzyme fact. Omission is
    // still rejected; null is the required current declaration of that absence.
    assert!(
        profile
            .phase("circle")
            .unwrap()
            .grammar
            .slots
            .iter()
            .all(|slot| slot.interface.is_none())
    );
    assert!(profile.definition().enzymes.is_empty());
    let mut missing = serde_json::to_value(profile.definition()).unwrap();
    missing["phases"][0]["grammar"]["slots"][0]
        .as_object_mut()
        .unwrap()
        .remove("interface");
    assert!(
        serde_json::from_value::<collagene_assembly_standards::profile::Definition>(missing)
            .is_err()
    );
    let source = input("ACACACACAC");
    let limits = Limits {
        max_comparisons: 1,
        ..Limits::default()
    };
    let report = profile.assess(&source, &limits).unwrap();
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(!report.complete);
    assert!(report.budgets_hit.contains(&BudgetHit::Comparisons));
    let complete = profile.assess(&source, &Limits::default()).unwrap();
    let mut changed = source.clone();
    changed.axes[0].topology = Topology::Linear;
    assert!(
        complete
            .validate_for(&profile, &changed, &Limits::default())
            .is_err()
    );
    changed = source;
    changed.phase_id = "missing-phase".into();
    assert!(profile.assess(&changed, &Limits::default()).is_err());
}

#[test]
fn one_site_cannot_fill_two_distinct_reservations_that_resolve_to_the_same_call() {
    let profile = circular_profile(vec![exact(vec![
        site(5),
        ReservedSite {
            position: position(Landmark::SubjectEnd, -1),
            orientation: MotifOrientation::Forward,
        },
    ])]);
    let report = profile
        .assess(&input("AATTCG"), &Limits::default())
        .unwrap();
    assert_ne!(report.outcome, Outcome::Conforms);
    assert!(report.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::MissingReserved { .. },
            ..
        }
    )));
}

#[test]
fn signed_offsets_are_checked_before_linear_indexing_and_unsupported_scalars_refuse() {
    for offset in [-2_000_000, 2_000_000] {
        let profile = circular_profile(vec![Predicate::Sites {
            subject: Subject::SlotWhole {
                slot_id: "a".into(),
            },
            motif_id: "literal-ecori".into(),
            occurrences: Occurrences::ExactlyAt {
                reserved: vec![site(offset)],
            },
        }]);
        let report = profile
            .assess(&input("AATTCG"), &Limits::default())
            .unwrap();
        assert_eq!(report.outcome, Outcome::Violations);
        assert!(report.findings.iter().any(|finding| matches!(
            &finding.kind,
            FindingKind::Rule {
                issue: RuleIssue::LandmarkOutOfBounds,
                ..
            }
        )));
    }
    let valid = circular_profile(vec![exact(vec![site(5)])]);
    let catalog = Catalog::builtin().unwrap();
    for offset in [i32::MIN, i32::MAX] {
        let mut malformed = valid.definition().clone();
        malformed.phases[0].rules[0].predicate = exact(vec![site(offset)]);
        assert!(Profile::new(malformed, CatalogPin::current(&catalog), &catalog).is_err());
    }
    let mut reverse_palindrome = valid.definition().clone();
    reverse_palindrome.phases[0].rules[0].predicate = exact(vec![ReservedSite {
        position: position(Landmark::SubjectStart, 5),
        orientation: MotifOrientation::Reverse,
    }]);
    assert!(Profile::new(reverse_palindrome, CatalogPin::current(&catalog), &catalog).is_err());
}

#[test]
fn complete_partition_requires_actual_body_coverage_and_prior_claims_remain_unassessed() {
    let profile = circular_profile(vec![Predicate::Layout {
        context_id: "whole".into(),
        require_disjoint_bodies: true,
        coverage: LayoutCoverage::CompletePartition,
    }]);
    let source = input("ACACAC");
    let incomplete = profile.assess(&source, &Limits::default()).unwrap();
    assert_eq!(incomplete.outcome, Outcome::Violations);
    assert!(incomplete.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::Partition {
                covered: 4,
                expected: 6
            },
            ..
        }
    )));
    let mut tiled = source;
    tiled.items[0].interval.length = 3;
    tiled.items[0].body_end = 3;
    tiled.items[1].interval.length = 3;
    tiled.items[1].body_end = 3;
    assert_eq!(
        profile.assess(&tiled, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let mut definition = profile.definition().clone();
    let mut producer = definition.phases[0].clone();
    producer.id = "producer".into();
    definition.phases.push(producer);
    definition.phases[0].prior_requirements.push(
        collagene_assembly_standards::rules::PriorRequirement {
            id: "previous-stage".into(),
            consumer_slot: "a".into(),
            producers: vec![
                collagene_assembly_standards::rules::ProducerRef::ThisDefinition {
                    phase_id: "producer".into(),
                    output_context_id: "whole".into(),
                },
            ],
            use_policy: collagene_assembly_standards::rules::PriorUse::ExactSourceOccurrence,
            source_ids: vec![definition.sources[0].id.clone()],
        },
    );
    let catalog = Catalog::builtin().unwrap();
    let prior = Profile::new(definition, CatalogPin::current(&catalog), &catalog).unwrap();
    let report = prior.assess(&tiled, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(report.findings.iter().any(|finding| matches!(&finding.kind,
        FindingKind::Rule { issue: RuleIssue::PriorUnassessed { requirement_id }, .. }
            if requirement_id == "previous-stage")));
}

#[test]
fn reverse_context_and_origin_spanning_member_use_declared_physical_axes() {
    let profile = circular_profile(vec![exact(vec![site(1)])]);
    let mut reversed = input("AATTCG");
    reversed.contexts[0].reverse = true;
    // Reverse-complement AATTCG is CGAATT. The same palindromic motif now
    // starts at1 and crosses the selected context origin, not at original5.
    assert_eq!(
        profile
            .assess(&reversed, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let wrong = circular_profile(vec![exact(vec![site(5)])]);
    assert_eq!(
        wrong.assess(&reversed, &Limits::default()).unwrap().outcome,
        Outcome::Violations
    );

    let tiled_profile = circular_profile(vec![Predicate::Layout {
        context_id: "whole".into(),
        require_disjoint_bodies: true,
        coverage: LayoutCoverage::CompletePartition,
    }]);
    let mut wrapped = input("ACACAC");
    // These genuine selected source intervals tile all six calls. The first
    // interval is calls5,0; its reverse flag changes its own biological reading,
    // not its membership in the encompassing physical circle.
    wrapped.items[0].interval = Span {
        start: 5,
        length: 2,
    };
    wrapped.items[0].reverse = true;
    wrapped.items[1].interval = Span {
        start: 1,
        length: 4,
    };
    wrapped.items[1].body_end = 4;
    assert_eq!(
        tiled_profile
            .assess(&wrapped, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let mut reoriginated = wrapped.clone();
    reoriginated.contexts[0].interval.start = 3;
    assert_eq!(
        tiled_profile
            .assess(&reoriginated, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let mut gap = wrapped;
    gap.items[1].interval.length -= 1;
    gap.items[1].body_end -= 1;
    assert_eq!(
        tiled_profile
            .assess(&gap, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Violations
    );
}

#[test]
fn exact_literal_identity_uses_actual_reverse_wrapped_calls_and_explicit_work_admission() {
    let expected = blake3::hash(b"AATTCG").to_hex().to_string();
    let profile = circular_profile(vec![Predicate::ExactSequence {
        subject: Subject::Context {
            context_id: "whole".into(),
        },
        length: 6,
        blake3: expected.clone(),
    }]);
    let original = input("AATTCG");
    assert_eq!(
        profile
            .assess(&original, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let changed = profile
        .assess(&input("AATTCA"), &Limits::default())
        .unwrap();
    assert_eq!(changed.outcome, Outcome::Violations);
    assert!(changed.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule { issue: RuleIssue::SequenceDigest { expected: pin, ambiguous: false, .. }, .. }
            if pin == &expected
    )));
    let ambiguous = profile
        .assess(&input("AATTNG"), &Limits::default())
        .unwrap();
    assert_eq!(ambiguous.outcome, Outcome::Indeterminate);
    assert!(ambiguous.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::SequenceDigest {
                ambiguous: true,
                ..
            },
            ..
        }
    )));
    let mut reversed = input("CGAATT");
    reversed.contexts[0].reverse = true;
    assert_eq!(
        profile
            .assess(&reversed, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let mut wrapped = input("TCGAAT");
    wrapped.contexts[0].interval.start = 3;
    assert_eq!(
        profile
            .assess(&wrapped, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let length = profile
        .assess(&input("AATTCGA"), &Limits::default())
        .unwrap();
    assert_eq!(length.outcome, Outcome::Violations);
    assert!(length.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule {
            issue: RuleIssue::SequenceLength {
                actual: 7,
                expected: 6
            },
            ..
        }
    )));
    let limits = Limits {
        max_comparisons: 5,
        ..Limits::default()
    };
    let limited = profile.assess(&original, &limits).unwrap();
    assert!(!limited.complete);
    assert_eq!(limited.outcome, Outcome::Indeterminate);
    assert!(limited.budgets_hit.contains(&BudgetHit::Comparisons));
    assert!(
        !limited.findings.iter().any(|finding| matches!(
            &finding.kind,
            FindingKind::Rule {
                issue: RuleIssue::SequenceDigest { .. },
                ..
            }
        )),
        "a refused hash cannot report a compared digest"
    );
}

//! Graph edits retain producer identity; scientific recipe validity is separate.
use collagene_core::{
    chemistry::{EndRepairMethod, EndTreatment},
    planning::{
        editing as edit,
        plan::{DesignPlan, Operation, OrientedSource, PlanInput, Source},
    },
    sequence::analysis::Primer,
};
fn input(id: &str) -> Source {
    Source::Input(id.into())
}
fn step(i: usize) -> Source {
    Source::Step(i)
}
fn inputs() -> Vec<String> {
    vec!["original-a".into(), "original-b".into()]
}
fn plan(steps: &[Operation]) -> DesignPlan {
    let inputs = inputs()
        .into_iter()
        .map(|id| {
            let molecule =
                collagene_model::Molecule::dna(&id, "ACGT", collagene_model::Topology::Linear)
                    .unwrap();
            PlanInput {
                id,
                revision: molecule.revision(),
                molecule,
            }
        })
        .collect::<Vec<_>>();
    DesignPlan {
        standard: None,
        name: "Literal graph edit fixture".into(),
        target_revision: inputs[0].revision.clone(),
        inputs,
        steps: steps.to_vec(),
    }
}
fn graph() -> Vec<Operation> {
    vec![
        Operation::Pcr {
            binding: None,
            template: input("original-a"),
            forward: Primer::new("A forward", "ACGT", "GG").unwrap(),
            reverse: Primer::new("A reverse", "TGCA", "CC").unwrap(),
            template_strand: collagene_core::chemistry::Strand::Top,

            parental_template_treatment: None,
        },
        Operation::Digest {
            template: input("original-b"),
            enzymes: vec!["EcoRI".into()],
            fragment_index: 2,
        },
        Operation::TreatEnds {
            template: step(0),
            treatment: EndTreatment::Phosphorylate,
        },
        Operation::Ligate {
            fragments: vec![
                OrientedSource {
                    source: step(2),
                    reverse: false,
                },
                OrientedSource {
                    source: step(1),
                    reverse: true,
                },
            ],
            circular: true,
            allow_nicked: false,
            options: Default::default(),
        },
        Operation::RepairEnds {
            template: step(3),
            method: EndRepairMethod::Blunt,
        },
    ]
}
fn label(op: &Operation) -> &str {
    match op {
        Operation::Pcr { .. } => "A",
        Operation::Digest { .. } => "B",
        Operation::TreatEnds { .. } => "C",
        Operation::Ligate { .. } => "D",
        Operation::RepairEnds { .. } => "E",
        _ => "extra",
    }
}
fn edges(ops: &[Operation]) -> Vec<String> {
    let mut edges = ops
        .iter()
        .flat_map(|op| {
            collagene_core::planning::plan::Operation::sources(op)
                .into_iter()
                .map(move |source| {
                    format!(
                        "{}<-{}",
                        label(op),
                        match source {
                            Source::Input(id) => format!("input:{id}"),
                            Source::Step(index) => label(&ops[*index]).into(),
                        }
                    )
                })
        })
        .collect::<Vec<_>>();
    edges.sort();
    edges
}
fn bytes(ops: &[Operation]) -> Vec<u8> {
    serde_json::to_vec(ops).unwrap()
}
#[test]
fn moving_independent_branch_preserves_literal_dag_edges_orientation_and_pcr_parameters() {
    let original = graph();
    let frozen = bytes(&original);
    let moved = plan(&original)
        .moved(1, 0)
        .map(|edited| edited.steps)
        .unwrap();
    assert_eq!(
        moved.iter().map(label).collect::<Vec<_>>(),
        vec!["B", "A", "C", "D", "E"]
    );
    let expected = vec![
        "A<-input:original-a",
        "B<-input:original-b",
        "C<-A",
        "D<-B",
        "D<-C",
        "E<-D",
    ];
    assert_eq!(edges(&moved), expected);
    assert_eq!(bytes(&original), frozen);
    let Operation::TreatEnds { template, .. } = &moved[2] else {
        panic!()
    };
    assert!(matches!(template, Source::Step(1)));
    let Operation::Ligate {
        fragments,
        circular,
        allow_nicked,
        ..
    } = &moved[3]
    else {
        panic!()
    };
    assert!(*circular);
    assert!(!allow_nicked);
    assert!(fragments[1].reverse);
    assert!(matches!(fragments[1].source, Source::Step(0)));
    let Operation::Pcr {
        forward, reverse, ..
    } = &moved[1]
    else {
        panic!()
    };
    assert_eq!(forward.name, "A forward");
    assert_eq!(forward.ordered_sequence(), "GGACGT");
    assert_eq!(reverse.ordered_sequence(), "CCTGCA");
    let restored = plan(&moved).moved(0, 1).map(|edited| edited.steps).unwrap();
    assert_eq!(bytes(&restored), frozen);
}
#[test]
fn moving_consumer_before_producer_or_producer_after_consumer_fails_atomically() {
    let original = graph();
    let frozen = bytes(&original);
    assert!(
        plan(&original)
            .moved(3, 0)
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(
        plan(&original)
            .moved(0, 4)
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(
        plan(&original)
            .moved(usize::MAX, 0)
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(
        plan(&original)
            .moved(0, original.len())
            .map(|edited| edited.steps)
            .is_err()
    );
    assert_eq!(bytes(&original), frozen);
    assert_eq!(
        bytes(
            &plan(&original)
                .moved(2, 2)
                .map(|edited| edited.steps)
                .unwrap()
        ),
        frozen
    );
}
#[test]
fn deletion_refuses_live_producer_and_shifts_independent_remaining_edges() {
    let original = graph();
    let frozen = bytes(&original);
    assert!(
        plan(&original)
            .removed(1)
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(
        plan(&original)
            .removed(0)
            .map(|edited| edited.steps)
            .is_err()
    );
    assert_eq!(bytes(&original), frozen);
    // Remove B from a graph where that branch is explicitly no longer consumed.
    let mut independent = graph();
    let Operation::Ligate { fragments, .. } = &mut independent[3] else {
        panic!()
    };
    fragments.pop();
    let removed = plan(&independent)
        .removed(1)
        .map(|edited| edited.steps)
        .unwrap();
    assert_eq!(
        removed.iter().map(label).collect::<Vec<_>>(),
        vec!["A", "C", "D", "E"]
    );
    assert_eq!(
        edges(&removed),
        vec!["A<-input:original-a", "C<-A", "D<-C", "E<-D"]
    );
    let sink_removed = plan(&original)
        .removed(4)
        .map(|edited| edited.steps)
        .unwrap();
    assert_eq!(sink_removed.len(), 4);
    assert_eq!(
        edges(&sink_removed),
        vec![
            "A<-input:original-a",
            "B<-input:original-b",
            "C<-A",
            "D<-B",
            "D<-C"
        ]
    );
    let empty = plan(&original[..1])
        .removed(0)
        .map(|edited| edited.steps)
        .unwrap();
    assert!(empty.is_empty());
    edit::validate_steps(&[], &empty).unwrap();
}
#[test]
fn insertion_uses_pre_insertion_indices_and_does_not_retarget_existing_consumers() {
    let original = graph();
    let frozen = bytes(&original);
    let new = Operation::TreatEnds {
        template: step(1),
        treatment: EndTreatment::Dephosphorylate,
    };
    let inserted = plan(&original)
        .inserted(2, new)
        .map(|edited| edited.steps)
        .unwrap();
    let Operation::TreatEnds {
        template,
        treatment,
    } = &inserted[2]
    else {
        panic!()
    };
    assert!(matches!(template, Source::Step(1)));
    assert_eq!(*treatment, EndTreatment::Dephosphorylate);
    let Operation::Ligate { fragments, .. } = &inserted[4] else {
        panic!()
    };
    assert!(matches!(fragments[0].source, Source::Step(3)));
    assert!(matches!(fragments[1].source, Source::Step(1)));
    let Operation::RepairEnds { template, .. } = &inserted[5] else {
        panic!()
    };
    assert!(matches!(template, Source::Step(4)));
    assert_eq!(bytes(&original), frozen);
    edit::validate_steps(&inputs(), &inserted).unwrap();
    assert!(
        plan(&original)
            .inserted(
                2,
                Operation::TreatEnds {
                    template: step(2),
                    treatment: EndTreatment::Phosphorylate
                }
            )
            .map(|edited| edited.steps)
            .is_err(),
        "the old step2 has not been produced before insertion position2"
    );
    let at_start = plan(&original)
        .inserted(
            0,
            Operation::Digest {
                template: input("original-a"),
                enzymes: vec![],
                fragment_index: 0,
            },
        )
        .map(|edited| edited.steps)
        .unwrap();
    let Operation::TreatEnds { template, .. } = &at_start[3] else {
        panic!()
    };
    assert!(matches!(template, Source::Step(1)));
    let appended = plan(&original)
        .inserted(
            5,
            Operation::TreatEnds {
                template: step(4),
                treatment: EndTreatment::Phosphorylate,
            },
        )
        .map(|edited| edited.steps)
        .unwrap();
    assert_eq!(appended.len(), 6);
    assert_eq!(bytes(&appended[..5]), frozen);
}
#[test]
fn replacement_retains_node_identity_and_separates_graph_edits_from_scientific_claims() {
    let original = graph();
    let frozen = bytes(&original);
    let changed = plan(&original)
        .replaced(
            1,
            Operation::Digest {
                template: input("original-a"),
                enzymes: vec![],
                fragment_index: 999,
            },
        )
        .map(|edited| edited.steps)
        .unwrap();
    // Empty enzyme settings are an unfinished editable declaration. The graph
    // helper must neither simulate it nor claim its chemistry is valid.
    let Operation::Digest {
        enzymes,
        fragment_index,
        ..
    } = &changed[1]
    else {
        panic!()
    };
    assert!(enzymes.is_empty());
    assert_eq!(*fragment_index, 999);
    let Operation::Ligate { fragments, .. } = &changed[3] else {
        panic!()
    };
    assert!(matches!(fragments[1].source, Source::Step(1)));
    assert!(
        plan(&original)
            .replaced(
                1,
                Operation::TreatEnds {
                    template: step(1),
                    treatment: EndTreatment::Phosphorylate
                }
            )
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(
        plan(&original)
            .replaced(
                1,
                Operation::Digest {
                    template: input("missing"),
                    enzymes: vec!["EcoRI".into()],
                    fragment_index: 0
                }
            )
            .map(|edited| edited.steps)
            .is_err()
    );
    assert_eq!(bytes(&original), frozen);
}
#[test]
fn borrowed_ids_unknown_inputs_forward_edges_and_native_graph_caps_are_explicit() {
    edit::validate_steps(&[], &[]).unwrap();
    for ids in [
        vec!["".into()],
        vec![" ".into()],
        vec!["a".into(), "a".into()],
        vec!["x".repeat(129)],
    ] {
        assert!(edit::validate_steps(&ids, &[]).is_err());
    }
    assert!(edit::validate_steps(&["original-a".into()], &graph()).is_err());
    let invalid = vec![Operation::TreatEnds {
        template: step(0),
        treatment: EndTreatment::Phosphorylate,
    }];
    assert!(edit::validate_steps(&inputs(), &invalid).is_err());
    let large = vec![
        Operation::Digest {
            template: input("original-a"),
            enzymes: vec![],
            fragment_index: 0
        };
        1000
    ];
    edit::validate_steps(&inputs(), &large).unwrap();
    assert!(
        plan(&large)
            .inserted(1000, large[0].clone())
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(edit::validate_steps(&inputs(), &vec![large[0].clone(); 1001]).is_err());
    let references = vec![Operation::Overlap {
        fragments: vec![input("original-a"); 1001],
        overlaps: vec![],
        circular: false,
    }];
    assert!(edit::validate_steps(&inputs(), &references).is_err());
}
#[test]
fn shared_mutable_visitor_edits_actual_ordered_sources_without_touching_parameters() {
    let mut operation = Operation::Ligate {
        fragments: vec![
            OrientedSource {
                source: input("original-a"),
                reverse: true,
            },
            OrientedSource {
                source: input("original-b"),
                reverse: false,
            },
        ],
        circular: false,
        allow_nicked: true,
        options: collagene_core::cloning::ligation::outcomes::Options {
            max_products: 7,
            max_path_checks: 9,
            ..Default::default()
        },
    };
    for source in collagene_core::planning::plan::Operation::sources_mut(&mut operation) {
        if let Source::Input(id) = source {
            *source = Source::Step(if id == "original-a" { 2 } else { 4 });
        }
    }
    let Operation::Ligate {
        fragments,
        circular,
        allow_nicked,
        options,
    } = &operation
    else {
        panic!()
    };
    assert!(fragments[0].reverse);
    assert!(!fragments[1].reverse);
    assert!(!circular);
    assert!(*allow_nicked);
    assert_eq!(options.max_products, 7);
    assert_eq!(options.max_path_checks, 9);
    assert!(matches!(
        collagene_core::planning::plan::Operation::sources(&operation).as_slice(),
        [Source::Step(2), Source::Step(4)]
    ));
}

#[test]
fn replacement_can_repair_one_invalid_imported_dependency_without_changing_other_edges() {
    let ids = inputs();
    let mut broken = graph();
    *collagene_core::planning::plan::Operation::sources_mut(&mut broken[0])[0] = Source::Step(4);
    assert!(edit::validate_steps(&ids, &broken).is_err());
    let fixed = plan(&broken)
        .replaced(0, graph()[0].clone())
        .map(|edited| edited.steps)
        .unwrap();
    edit::validate_steps(&ids, &fixed).unwrap();
    assert_eq!(
        serde_json::to_value(&fixed).unwrap(),
        serde_json::to_value(graph()).unwrap()
    );
    assert!(
        plan(&broken)
            .replaced(1, graph()[1].clone())
            .map(|edited| edited.steps)
            .is_err()
    );
    assert!(matches!(
        collagene_core::planning::plan::Operation::sources(&broken[0])[0],
        Source::Step(4)
    ));
}

fn declared_equal_producers() -> DesignPlan {
    use collagene_core::cloning::assembly::standards::{
        self,
        declaration::{
            Declaration, DeclaredItem, InputAnchor, PartAxis, PartInterval, ProfileRef,
            ReviewDeclaration, ViewDeclaration,
        },
    };
    let mut result = plan(&[]);
    let producer = Operation::TreatEnds {
        template: input("original-a"),
        treatment: EndTreatment::Phosphorylate,
    };
    result.steps = vec![
        producer.clone(),
        producer,
        Operation::TreatEnds {
            template: step(0),
            treatment: EndTreatment::Phosphorylate,
        },
        Operation::TreatEnds {
            template: step(1),
            treatment: EndTreatment::Dephosphorylate,
        },
    ];
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == collagene_assembly_standards::profile::RFC1000_L0_ID)
        .unwrap();
    result.standard = Some(Declaration {
        reviews: vec![ReviewDeclaration {
            id: "format".into(),
            profile: ProfileRef {
                profile_id: profile.profile_id,
                profile_identity: profile.profile_identity,
            },
            phase_id: "declared-parts".into(),
            views: [0, 2, 1]
                .into_iter()
                .enumerate()
                .map(|(index, producer)| ViewDeclaration {
                    id: format!("view-{index}"),
                    role: collagene_core::cloning::assembly::standards::declaration::ViewRole::Part(
                        format!("declared-physical-occurrence-{index}"),
                    ),
                    roots: vec![InputAnchor {
                        input_id: "original-a".into(),
                        source_revision: result.inputs[0].revision.clone(),
                    }],
                    axis: PartAxis::PreparedTop,
                    prepared_source: Some(step(producer)),
                })
                .collect(),
            items: (0..3)
                .map(|index| DeclaredItem {
                    id: format!("part-{index}"),
                    slot: "promoter".into(),
                    view_id: format!("view-{index}"),
                    interval: PartInterval::Full,
                    reverse: false,
                    body_start: 0,
                    body_end: 4,
                })
                .collect(),
            contexts: vec![],
            prior_bindings: vec![],
        }],
        limits: Default::default(),
    });
    result
}
#[test]
fn whole_plan_move_and_insert_preserve_exact_prepared_occurrences_among_equal_producers() {
    let original = declared_equal_producers();
    assert_eq!(
        serde_json::to_value(&original.steps[0]).unwrap(),
        serde_json::to_value(&original.steps[1]).unwrap()
    );
    let moved = original.clone().moved(1, 0).unwrap();
    let parts = &moved.standard.as_ref().unwrap().reviews[0].views;
    assert_eq!(parts[0].prepared_source, Some(step(1)));
    assert_eq!(parts[1].prepared_source, Some(step(2)));
    assert_eq!(parts[2].prepared_source, Some(step(0)));
    let Operation::TreatEnds { template, .. } = &moved.steps[2] else {
        panic!()
    };
    assert_eq!(template, &step(1));
    let restored = moved.moved(0, 1).unwrap();
    assert_eq!(
        serde_json::to_value(&restored).unwrap(),
        serde_json::to_value(&original).unwrap()
    );
    let inserted = original
        .clone()
        .inserted(0, original.steps[0].clone())
        .unwrap();
    let parts = &inserted.standard.as_ref().unwrap().reviews[0].views;
    assert_eq!(
        parts[0].prepared_source,
        Some(step(1)),
        "a new identical producer is a distinct occurrence"
    );
    assert_eq!(parts[1].prepared_source, Some(step(3)));
    assert_eq!(parts[2].prepared_source, Some(step(2)));
    assert_eq!(inserted.target_revision, original.target_revision);
    assert_eq!(
        inserted.standard.as_ref().unwrap().reviews[0].items,
        original.standard.as_ref().unwrap().reviews[0].items
    );
    assert_eq!(
        serde_json::to_value(&inserted.inputs).unwrap(),
        serde_json::to_value(&original.inputs).unwrap()
    );
    for (actual, expected) in parts
        .iter()
        .zip(&original.standard.as_ref().unwrap().reviews[0].views)
    {
        assert_eq!(actual.roots, expected.roots);
    }
}
#[test]
fn removal_clears_deleted_prepared_binding_instead_of_retargeting_the_shifted_same_input_slot() {
    let original = declared_equal_producers();
    // Remove the independent consumer first, then its producer. The old step2
    // shifts into numerical slot1; it must not inherit deleted producer1's role.
    let edited = original.clone().removed(3).unwrap().removed(1).unwrap();
    let parts = &edited.standard.as_ref().unwrap().reviews[0].views;
    assert_eq!(parts[0].prepared_source, Some(step(0)));
    assert_eq!(parts[1].prepared_source, Some(step(1)));
    assert_eq!(parts[2].prepared_source, None);
    assert_eq!(
        parts[2].axis,
        original.standard.as_ref().unwrap().reviews[0].views[2].axis
    );
    let items = &edited.standard.as_ref().unwrap().reviews[0].items;
    assert_eq!(items[2].body_start, 0);
    assert_eq!(items[2].body_end, 4);
    assert_eq!(parts[2].roots[0].input_id, "original-a");
    let frozen = serde_json::to_vec(&original).unwrap();
    assert!(
        original.clone().removed(0).is_err(),
        "a live operation consumer still blocks removal"
    );
    assert_eq!(serde_json::to_vec(&original).unwrap(), frozen);
}
#[test]
fn replacing_even_identical_producer_invalidates_its_actual_descendants_but_keeps_independent_roles()
 {
    let original = declared_equal_producers();
    let frozen = serde_json::to_vec(&original).unwrap();
    let replacement = original.steps[0].clone();
    let replaced = original.clone().replaced(0, replacement).unwrap();
    assert_eq!(
        serde_json::to_value(&replaced.steps).unwrap(),
        serde_json::to_value(&original.steps).unwrap()
    );
    let parts = &replaced.standard.as_ref().unwrap().reviews[0].views;
    assert_eq!(parts[0].prepared_source, None);
    assert_eq!(parts[1].prepared_source, None);
    assert_eq!(parts[2].prepared_source, Some(step(1)));
    assert!(
        replaced.standard.as_ref().unwrap().reviews[0]
            .items
            .iter()
            .all(|part| part.body_start == 0 && part.body_end == 4)
    );
    assert_ne!(replaced.revision(), original.revision());
    assert!(original.clone().moved(0, 3).is_err());
    assert!(
        original
            .clone()
            .inserted(
                0,
                Operation::TreatEnds {
                    template: step(0),
                    treatment: EndTreatment::Phosphorylate
                }
            )
            .is_err()
    );
    assert!(
        original
            .clone()
            .replaced(
                0,
                Operation::TreatEnds {
                    template: step(2),
                    treatment: EndTreatment::Phosphorylate
                }
            )
            .is_err()
    );
    assert_eq!(serde_json::to_vec(&original).unwrap(), frozen);
}

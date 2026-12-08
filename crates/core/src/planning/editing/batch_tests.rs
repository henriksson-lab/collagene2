use super::*;
use crate::{
    chemistry::Strand,
    cloning::assembly::standards::{self, declaration::*},
    planning::plan::{OrientedSource, PlanInput},
    sequence::analysis::Primer,
};
use collagene_assembly_standards::profile::PHYTOBRICK_2015_ID;
use collagene_model::{Molecule, Topology};

fn pcr(source: Source) -> Operation {
    Operation::Pcr {
        binding: None,
        template: source,
        forward: Primer::new("declared forward", "AGTC", "").unwrap(),
        reverse: Primer::new("declared reverse", "TCCA", "").unwrap(),
        template_strand: Strand::Top,
        parental_template_treatment: None,
    }
}
fn digest(source: Source) -> Operation {
    Operation::Digest {
        template: source,
        enzymes: vec!["EcoRI".into()],
        fragment_index: 0,
    }
}
fn fixture() -> DesignPlan {
    let a = Molecule::dna("original event A", "AGTCGGTACAGATTCCA", Topology::Linear).unwrap();
    let b = Molecule::dna(
        "equal calls but distinct event B",
        "AGTCGGTACAGATTCCA",
        Topology::Linear,
    )
    .unwrap();
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == PHYTOBRICK_2015_ID)
        .unwrap();
    let roots = vec![
        InputAnchor {
            input_id: "a".into(),
            source_revision: a.revision(),
        },
        InputAnchor {
            input_id: "b".into(),
            source_revision: b.revision(),
        },
    ];
    DesignPlan {
        name: "one native graph, source identity survives batched editing".into(),
        target_revision: a.revision(),
        inputs: vec![
            PlanInput {
                id: "a".into(),
                revision: a.revision(),
                molecule: a,
            },
            PlanInput {
                id: "b".into(),
                revision: b.revision(),
                molecule: b,
            },
        ],
        steps: vec![
            pcr(Source::Input("a".into())),
            pcr(Source::Input("b".into())),
            digest(Source::Step(0)),
            digest(Source::Step(1)),
            Operation::Ligate {
                fragments: vec![
                    OrientedSource {
                        source: Source::Step(2),
                        reverse: false,
                    },
                    OrientedSource {
                        source: Source::Step(3),
                        reverse: false,
                    },
                ],
                circular: false,
                allow_nicked: false,
                options: Default::default(),
            },
            pcr(Source::Step(4)),
        ],
        standard: Some(Declaration {
            reviews: vec![ReviewDeclaration {
                id: "explicit old producer bindings".into(),
                profile: ProfileRef {
                    profile_id: profile.profile_id,
                    profile_identity: profile.profile_identity,
                },
                phase_id: "declared-parts".into(),
                views: (0..6)
                    .map(|step| ViewDeclaration {
                        id: format!("producer-{step}"),
                        role: ViewRole::Part(format!("declared role {step}")),
                        roots: roots.clone(),
                        axis: PartAxis::PreparedTop,
                        prepared_source: Some(Source::Step(step)),
                    })
                    .collect(),
                items: (0..6)
                    .map(|step| DeclaredItem {
                        id: format!("part-{step}"),
                        slot: "span-ggag-cgct".into(),
                        view_id: format!("producer-{step}"),
                        interval: PartInterval::Full,
                        reverse: false,
                        body_start: 0,
                        body_end: 4,
                    })
                    .collect(),
                contexts: Vec::new(),
                prior_bindings: Vec::new(),
            }],
            limits: DeclarationLimits::default(),
        }),
    }
}
fn sources(plan: &DesignPlan) -> Vec<Option<Source>> {
    plan.standard.as_ref().unwrap().reviews[0]
        .views
        .iter()
        .map(|view| view.prepared_source.clone())
        .collect()
}
#[test]
fn batch_replacement_invalidates_old_and_new_dependency_identities_once() {
    let original = fixture();
    let edited = original
        .clone()
        .replaced_many([
            (0, pcr(Source::Input("b".into()))),
            (3, digest(Source::Step(0))),
        ])
        .unwrap();
    assert_eq!(
        sources(&edited),
        vec![None, Some(Source::Step(1)), None, None, None, None]
    );
    assert_eq!(
        edited.standard.as_ref().unwrap().reviews[0].items,
        original.standard.as_ref().unwrap().reviews[0].items
    );
    assert_eq!(
        edited.standard.as_ref().unwrap().reviews[0].views[3].roots,
        original.standard.as_ref().unwrap().reviews[0].views[3].roots,
        "old body/source intent is not retargeted to an equal-DNA new root"
    );
    let single = original
        .clone()
        .replaced(0, pcr(Source::Input("b".into())))
        .unwrap();
    let batch_single = original
        .replaced_many([(0, pcr(Source::Input("b".into())))])
        .unwrap();
    assert_eq!(
        crate::encoding::bounded_json::hash(&single).unwrap(),
        crate::encoding::bounded_json::hash(&batch_single).unwrap()
    );
    assert_eq!(
        sources(&single),
        vec![
            None,
            Some(Source::Step(1)),
            None,
            Some(Source::Step(3)),
            None,
            None
        ]
    );
}
#[test]
fn duplicate_range_and_late_dependency_errors_leave_the_entire_original_plan_unchanged() {
    let original = fixture();
    let before = crate::encoding::bounded_json::hash(&original).unwrap();
    assert!(
        original
            .clone()
            .replaced_many([
                (0, pcr(Source::Input("b".into()))),
                (0, pcr(Source::Input("a".into())))
            ])
            .is_err()
    );
    assert!(
        original
            .clone()
            .replaced_many([
                (0, pcr(Source::Input("b".into()))),
                (99, digest(Source::Step(0)))
            ])
            .is_err()
    );
    assert!(
        original
            .clone()
            .replaced_many([
                (0, pcr(Source::Input("b".into()))),
                (2, digest(Source::Step(5)))
            ])
            .is_err()
    );
    assert_eq!(
        crate::encoding::bounded_json::hash(&original).unwrap(),
        before
    );
    assert_eq!(
        crate::encoding::bounded_json::hash(&original.clone().replaced_many([]).unwrap()).unwrap(),
        before
    );
    // The existing single edit contract can repair its own invalid dependency.
    let mut stale = original;
    stale.steps[2] = digest(Source::Step(5));
    let repaired = stale.replaced(2, digest(Source::Step(0))).unwrap();
    validate_steps(
        &repaired
            .inputs
            .iter()
            .map(|input| input.id.clone())
            .collect::<Vec<_>>(),
        &repaired.steps,
    )
    .unwrap();
}

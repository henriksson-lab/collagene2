//! Actual retained builtin receiver proof: a saved event used twice remains two
//! native physical occurrences. No imported report supplies a private capability.
use super::*;
use crate::{
    documents::workspace::{Workspace, load_workspace, save_workspace},
    material::{
        capsule,
        lineage::{EventBinding, InputEventBinding},
        outputs::{self, Options},
        run::Selection,
    },
    verification::ancestry::OriginBinding,
};
use collagene_assembly_standards::profile::SEVA_DEFAULT_CONTEXTS_ID;
use std::sync::Arc;

// Exact current deposited reference already curated as a builtin fixture. This
// literal is not reconstructed from the proposed product or expected target.
const SEVA111: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../assembly-standards/tests/fixtures/seva-default-contexts/JX560321.2.dna"
));
const RECEIVER: &str = "jx560321-2-fixed-backbone-variable-cargo";

fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}

#[test]
fn retained_builtin_receiver_caps_bind_exact_import_occurrence_after_archive_reopen() {
    assert_eq!(SEVA111.len(), 2094);
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let seva = Profile::builtin(SEVA_DEFAULT_CONTEXTS_ID, &catalog).unwrap();
    let seva_ref = ProfileRef {
        profile_id: SEVA_DEFAULT_CONTEXTS_ID.into(),
        profile_identity: seva.identity().into(),
    };
    let original =
        Molecule::dna("Actual SEVA reference input", SEVA111, Topology::Circular).unwrap();
    let producer_target =
        Molecule::dna("Independent generation target", SEVA111, Topology::Circular).unwrap();
    let rows = [
        ("cargo", 0, 144, 8),
        ("t0", 144, 127, 6),
        ("marker", 271, 1047, 8),
        ("orit", 1318, 256, 10),
        ("replication", 1574, 400, 8),
        ("t1", 1974, 120, 8),
    ];
    let producer_plan = DesignPlan {
        name: "Retained builtin SEVA receiver producer".into(),
        target_revision: producer_target.revision(),
        inputs: vec![PlanInput {
            id: "original".into(),
            revision: original.revision(),
            molecule: original.clone(),
        }],
        steps: vec![Operation::DeclareSourceModifications {
            template: Source::Input("original".into()),
            assumptions: Default::default(),
        }],
        standard: Some(Declaration {
            reviews: vec![ReviewDeclaration {
                id: "installed-receiver".into(),
                profile: seva_ref.clone(),
                phase_id: RECEIVER.into(),
                views: vec![ViewDeclaration {
                    id: "receiver-axis".into(),
                    role: ViewRole::FinalProduct,
                    roots: vec![InputAnchor {
                        input_id: "original".into(),
                        source_revision: original.revision(),
                    }],
                    axis: PartAxis::PreparedTop,
                    prepared_source: Some(Source::Step(0)),
                }],
                items: rows
                    .iter()
                    .map(|&(slot, start, length, leading)| DeclaredItem {
                        id: format!("producer-{slot}"),
                        slot: slot.into(),
                        view_id: "receiver-axis".into(),
                        interval: PartInterval::Range { start, length },
                        reverse: false,
                        body_start: leading,
                        body_end: length,
                    })
                    .collect(),
                contexts: vec![DeclaredContext {
                    class_id: "vector".into(),
                    view_id: "receiver-axis".into(),
                    interval: PartInterval::Full,
                    reverse: false,
                    members: rows
                        .iter()
                        .map(|row| format!("producer-{}", row.0))
                        .collect(),
                }],
                prior_bindings: vec![],
            }],
            limits: DeclarationLimits::default(),
        }),
    };
    let workspace = Workspace::from_documents(
        "Actual retained receiver",
        vec![original, producer_target],
        0,
    )
    .unwrap();
    let committed = outputs::finalize(
        &workspace,
        &producer_plan,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "original".into(),
            event: event(&workspace, 0),
        }],
        &Options {
            name: "Saved receiver stock".into(),
            save_primers: false,
            show_prepared: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let selection = Selection {
        run_id: committed.receipt.run.run_id.clone(),
        step_index: 0,
        event: committed.receipt.construct.clone(),
    };
    let archive = save_workspace(&committed.workspace).unwrap();
    let reopened = load_workspace(&archive).unwrap();
    let saved = reopened.head(&selection.event.document_id).unwrap().clone();
    let origin = capsule::capsule(&reopened, &selection).unwrap();
    assert_eq!(origin.selection, selection);

    // Genuine canonical preparation emits saved reconstruction BEFORE PCR/digest.
    // The declared producer must bind that actual prefix, never its prepared child.
    for next in [
        crate::cloning::assembly::recipe::RunPreparation::ExactPcr {
            forward: Primer::new("Declared forward", "ATCGATCG", "").unwrap(),
            reverse: Primer::new("Declared reverse", "CGATCGAT", "").unwrap(),
            template_strand: Strand::Top,
        },
        crate::cloning::assembly::recipe::RunPreparation::Digest {
            enzymes: vec!["EcoRI".into()],
            fragment_index: 0,
            repair: None,
        },
    ] {
        use crate::cloning::assembly::recipe::{self, CleavagePolicy, FragmentSpec, Preparation};
        let inputs = vec![PlanInput {
            id: "saved".into(),
            revision: saved.revision(),
            molecule: saved.clone(),
        }];
        let fragments = vec![FragmentSpec {
            role: "saved-parent".into(),
            input_id: "saved".into(),
            reverse: false,
            generation: None,
            preparation: Preparation::FromRun {
                origin: origin.clone(),
                preparation: next,
            },
        }];
        let (steps, rows) =
            recipe::preparation_steps(&inputs, &fragments, CleavagePolicy::AssumedComplete)
                .unwrap();
        assert!(
            matches!(&steps[0],Operation::ReconstructRunProduct {template:Source::Input(id),origin:actual}
            if id=="saved"&&actual.selection==selection)
        );
        assert!(matches!(
            &steps[1],
            Operation::Pcr {
                template: Source::Step(0),
                ..
            } | Operation::Digest {
                template: Source::Step(0),
                ..
            }
        ));
        let plan = DesignPlan {
            name: "Actual prepared saved parent".into(),
            target_revision: saved.revision(),
            inputs,
            steps,
            standard: None,
        };
        let retained = ViewDeclaration {
            id: "selected-before-preparation".into(),
            role: ViewRole::RetainedOrigin {
                role: "saved-parent".into(),
                event: selection.event.clone(),
            },
            roots: vec![InputAnchor {
                input_id: "saved".into(),
                source_revision: saved.revision(),
            }],
            axis: PartAxis::PreparedTop,
            prepared_source: None,
        };
        assert_eq!(
            rows[0]
                .standard_binding(&rows[0].prepared_source)
                .retained_source(&plan, &retained),
            Some(Source::Step(0))
        );
        assert_eq!(rows[0].prepared_source, Source::Step(1));
        let mut wrong_event = retained.clone();
        let ViewRole::RetainedOrigin { event, .. } = &mut wrong_event.role else {
            unreachable!()
        };
        event.event_id = format!("event-{}", "0".repeat(64));
        assert!(
            rows[0]
                .standard_binding(&rows[0].prepared_source)
                .retained_source(&plan, &wrong_event)
                .is_none()
        );
        let original = ViewDeclaration {
            role: ViewRole::Part("saved-parent".into()),
            ..retained
        };
        assert!(
            rows[0]
                .standard_binding(&rows[0].prepared_source)
                .retained_source(&plan, &original)
                .is_none()
        );
    }

    // The consumer is a private declared structural phase; its required producer
    // is the actual installed receiver/vector phase, never this custom profile.
    let mut definition = profile_definition();
    definition.id = "independent-retained-receiver-consumer".into();
    let mut consumer_phase = definition.phases.remove(1);
    consumer_phase.prior_requirements[0].producers = vec![ProducerRef::Installed {
        profile_id: seva_ref.profile_id.clone(),
        profile_identity: seva_ref.profile_identity.clone(),
        phase_id: RECEIVER.into(),
        output_context_id: "vector".into(),
    }];
    definition.phases = vec![consumer_phase];
    let consumer_profile =
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog).unwrap();
    let target = Molecule::dna("Independent parent target", SEVA111, Topology::Circular).unwrap();
    let mut parent = DesignPlan {
        name: "Same saved receiver deliberately imported twice".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "saved".into(),
            revision: saved.revision(),
            molecule: saved.clone(),
        }],
        steps: vec![
            Operation::ReconstructRunProduct {
                template: Source::Input("saved".into()),
                origin: origin.clone(),
            },
            Operation::ReconstructRunProduct {
                template: Source::Input("saved".into()),
                origin,
            },
        ],
        standard: Some(Declaration {
            reviews: vec![ReviewDeclaration {
                id: "consume-second-occurrence".into(),
                profile: ProfileRef {
                    profile_id: definition.id.clone(),
                    profile_identity: consumer_profile.identity().into(),
                },
                phase_id: "consumer".into(),
                views: vec![
                    ViewDeclaration {
                        id: "selected-saved-producer".into(),
                        role: ViewRole::RetainedOrigin {
                            role: "second-import".into(),
                            event: selection.event.clone(),
                        },
                        roots: vec![InputAnchor {
                            input_id: "saved".into(),
                            source_revision: saved.revision(),
                        }],
                        axis: PartAxis::PreparedTop,
                        prepared_source: Some(Source::Step(0)),
                    },
                    ViewDeclaration {
                        id: "actual-second".into(),
                        role: ViewRole::Part("second-import".into()),
                        roots: vec![InputAnchor {
                            input_id: "saved".into(),
                            source_revision: saved.revision(),
                        }],
                        axis: PartAxis::PreparedTop,
                        prepared_source: Some(Source::Step(1)),
                    },
                ],
                items: vec![DeclaredItem {
                    id: "second-body".into(),
                    slot: "cargo".into(),
                    view_id: "actual-second".into(),
                    interval: PartInterval::Full,
                    reverse: false,
                    body_start: 0,
                    body_end: 2094,
                }],
                contexts: vec![],
                prior_bindings: vec![PriorBinding {
                    producer_index: 0,
                    requirement_id: "retained-cargo".into(),
                    consumer_item_id: "second-body".into(),
                    producer: ProducerBinding::Retained {
                        view_id: "selected-saved-producer".into(),
                        profile: seva_ref.clone(),
                        phase_id: RECEIVER.into(),
                        output_context_id: "vector".into(),
                    },
                }],
            }],
            limits: DeclarationLimits::default(),
        }),
    };
    let mut missing = parent.standard.clone().unwrap();
    missing.reviews[0].views.remove(0);
    assert!(
        missing.validate().is_err(),
        "retained view references are closed, not searched by source or label"
    );
    let mut renamed = parent.standard.clone().unwrap();
    renamed.reviews[0].views[0].id = "renamed-unbound-view".into();
    assert!(
        renamed.validate().is_err(),
        "renaming a view without its explicit prior reference is invalid"
    );
    let reordered = parent.clone().moved(0, 1).unwrap();
    let review = &reordered.standard.as_ref().unwrap().reviews[0];
    assert_eq!(review.views[0].prepared_source, Some(Source::Step(1)));
    assert!(
        matches!(&review.prior_bindings[0].producer,ProducerBinding::Retained {view_id,..}
        if view_id=="selected-saved-producer")
    );
    let removed = parent.clone().removed(0).unwrap();
    let review = &removed.standard.as_ref().unwrap().reviews[0];
    assert!(review.views[0].prepared_source.is_none());
    assert!(
        matches!(&review.prior_bindings[0].producer,ProducerBinding::Retained {view_id,..}
        if view_id=="selected-saved-producer"),
        "removing a producer must not silently drop its unmet requirement"
    );

    let wrong = engine::verify_with_ancestry(&parent, &target);
    assert_eq!(wrong.report.product(0).unwrap().sequence.as_str(), SEVA111);
    assert_eq!(wrong.report.product(1).unwrap().sequence.as_str(), SEVA111);
    assert_eq!(
        wrong.tracked[0].as_ref().unwrap().state_revision().unwrap(),
        wrong.tracked[1].as_ref().unwrap().state_revision().unwrap()
    );
    let trace = wrong.trace.as_ref().unwrap().as_ref().unwrap();
    let mut imported = trace
        .phase_witnesses()
        .iter()
        .filter(|witness| {
            witness.profile() == &seva_ref
                && witness.phase_id() == RECEIVER
                && witness.context().class_id == "vector"
        })
        .collect::<Vec<_>>();
    imported.sort_by_key(|witness| witness.source().scope[0].step_index);
    assert_eq!(
        imported.len(),
        2,
        "both same-pass native child replays retain their own builtin capability"
    );
    assert_ne!(imported[0].receipt(), imported[1].receipt());
    assert_eq!(imported[0].plan_revision(), imported[1].plan_revision());
    assert_eq!(
        imported[0].coordinate().view_revision(),
        imported[1].coordinate().view_revision()
    );
    assert_eq!(imported[0].source().scope.len(), 1);
    assert_eq!(imported[1].source().scope.len(), 1);
    assert_eq!(imported[0].source().scope[0].step_index, 0);
    assert_eq!(imported[1].source().scope[0].step_index, 1);
    assert!(!Arc::ptr_eq(
        &imported[0].source().scope[0].binding,
        &imported[1].source().scope[0].binding
    ));
    for witness in imported {
        assert!(
            matches!(&*witness.source().scope[0].binding, OriginBinding::Run { selection: actual, .. } if actual == &selection)
        );
    }
    let evidence = assess_captured(
        &parent,
        &definition,
        &wrong,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_ne!(
        evidence.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied,
        "the other physical occurrence cannot qualify through equal DNA/state/event/plan pins"
    );

    parent.standard.as_mut().unwrap().reviews[0].views[0].prepared_source = Some(Source::Step(1));
    let right = engine::verify_with_ancestry(&parent, &target);
    let evidence = assess_captured(
        &parent,
        &definition,
        &right,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        evidence.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied
    );
    assert_eq!(
        evidence.review.as_ref().unwrap().reviews[0].outcome,
        ReviewOutcome::Conforms
    );
    assert_eq!(right.report.status, wrong.report.status);
    for index in 0..2 {
        assert_eq!(
            right.report.product(index).unwrap().sequence,
            wrong.report.product(index).unwrap().sequence
        );
        assert_eq!(
            right.tracked[index]
                .as_ref()
                .unwrap()
                .state_revision()
                .unwrap(),
            wrong.tracked[index]
                .as_ref()
                .unwrap()
                .state_revision()
                .unwrap()
        );
    }
    let mut exact_definition = definition.clone();
    exact_definition.phases[0].prior_requirements[0].use_policy = PriorUse::ExactSourceOccurrence;
    let mut exact_parent = parent.clone();
    repin(&mut exact_parent, &exact_definition);
    let exact_evaluation = engine::verify_with_ancestry(&exact_parent, &target);
    let exact = assess_captured(
        &exact_parent,
        &exact_definition,
        &exact_evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        exact.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied,
        "the genuine saved-event presentation chain preserves exact material occurrence"
    );

    let mut unknown_binding = parent.clone();
    let mut extra = unknown_binding.standard.as_ref().unwrap().reviews[0].prior_bindings[0].clone();
    extra.requirement_id = "additional-caller-prerequisite".into();
    unknown_binding.standard.as_mut().unwrap().reviews[0]
        .prior_bindings
        .push(extra);
    unknown_binding
        .standard
        .as_ref()
        .unwrap()
        .validate()
        .unwrap();
    let evaluation = engine::verify_with_ancestry(&unknown_binding, &target);
    let evidence = assess_captured(
        &unknown_binding,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert!(
        matches!(&evidence.review.as_ref().unwrap().reviews[0].state,
        DeclaredReviewState::Unavailable { reasons }
            if reasons.iter().any(|reason| reason.kind == UnavailableKind::InvalidPriorBinding))
    );
    assert_eq!(
        evidence.review.as_ref().unwrap().reviews[0].outcome,
        ReviewOutcome::Unavailable
    );

    // Two valid structural slots deliberately share the same actual axis. The
    // second binding is attached to the WRONG slot, while the first cargo prior
    // can genuinely pass. Ignoring the second binding would falsely report Conforms.
    let mut other_slot = definition.phases[0].grammar.slots[0].clone();
    other_slot.id = "other".into();
    definition.phases[0].grammar.slots.push(other_slot);
    definition.phases[0].grammar.minimum_parts = 2;
    definition.phases[0].grammar.maximum_parts = Some(2);
    definition.phases[0].grammar.order = Order::Linear {
        starts: vec!["cargo".into()],
        ends: vec!["other".into()],
    };
    definition.phases[0].grammar.transitions = vec![Transition {
        from: "cargo".into(),
        to: "other".into(),
    }];
    let mut misbound = parent;
    let mut item = misbound.standard.as_ref().unwrap().reviews[0].items[0].clone();
    item.id = "other-declared-occurrence".into();
    item.slot = "other".into();
    misbound.standard.as_mut().unwrap().reviews[0]
        .items
        .push(item);
    let mut extra = misbound.standard.as_ref().unwrap().reviews[0].prior_bindings[0].clone();
    extra.consumer_item_id = "other-declared-occurrence".into();
    misbound.standard.as_mut().unwrap().reviews[0]
        .prior_bindings
        .push(extra);
    repin(&mut misbound, &definition);
    misbound.standard.as_ref().unwrap().validate().unwrap();
    let evaluation = engine::verify_with_ancestry(&misbound, &target);
    let evidence = assess_captured(
        &misbound,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert!(
        matches!(&evidence.review.as_ref().unwrap().reviews[0].state,
        DeclaredReviewState::Unavailable { reasons }
            if reasons.iter().any(|reason| reason.kind == UnavailableKind::InvalidPriorBinding))
    );
    assert_eq!(
        evaluation.report.product(1).unwrap().sequence.as_str(),
        SEVA111
    );
}

#[test]
fn explicit_retained_locator_is_not_bypassed_by_same_snapshot_alias_fast_path() {
    let (mut plan, target, mut definition) = fixture();
    // This consumer selects the original whole eight-call product, with no
    // external additions. Repin before retaining its exact producer identity.
    definition.phases[1].grammar.slots[0].left_addition.clear();
    definition.phases[1].grammar.slots[0].right_addition.clear();
    repin(&mut plan, &definition);
    let declared = plan.standard.as_mut().unwrap();
    declared.reviews.swap(0, 1);
    let profile = declared.reviews[0].profile.clone();
    let consumer = &mut declared.reviews[1];
    consumer.views[0].prepared_source = Some(Source::Step(0));
    consumer.items[0].body_start = 0;
    consumer.items[0].body_end = 8;
    consumer.prior_bindings[0].producer = ProducerBinding::Retained {
        view_id: consumer.views[0].id.clone(),
        profile,
        phase_id: "producer".into(),
        output_context_id: "cargo-output".into(),
    };
    let correct = engine::verify_with_ancestry(&plan, &target);
    let evidence = assess_captured(
        &plan,
        &definition,
        &correct,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        evidence.review.as_ref().unwrap().reviews[1].priors[0].verdict,
        PriorVerdict::Satisfied
    );
    let consumer = &mut plan.standard.as_mut().unwrap().reviews[1];
    let mut wrong_view = consumer.views[0].clone();
    wrong_view.id = "other-explicit-native-view".into();
    wrong_view.prepared_source = Some(Source::Step(1));
    let ProducerBinding::Retained { view_id, .. } = &mut consumer.prior_bindings[0].producer else {
        unreachable!()
    };
    *view_id = wrong_view.id.clone();
    consumer.views.push(wrong_view);
    let wrong = engine::verify_with_ancestry(&plan, &target);
    let evidence = assess_captured(
        &plan,
        &definition,
        &wrong,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_ne!(
        evidence.review.as_ref().unwrap().reviews[1].priors[0].verdict,
        PriorVerdict::Satisfied,
        "same actual consumer/producer snapshot does not authorize a different explicitly selected producer locator"
    );
    assert_eq!(
        wrong.report.product(0).unwrap().sequence,
        correct.report.product(0).unwrap().sequence
    );
    assert_eq!(
        wrong.report.product(1).unwrap().sequence,
        correct.report.product(1).unwrap().sequence
    );
}

#[test]
fn original_reference_retained_prior_is_unresolved_without_changing_native_products() {
    let (mut plan, target, definition) = fixture();
    let original = engine::verify_with_ancestry(&plan, &target);
    let valid = assess_captured(
        &plan,
        &definition,
        &original,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        valid.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied
    );
    let declaration = plan.standard.as_mut().unwrap();
    let profile = declaration.reviews[0].profile.clone();
    let consumer = &mut declaration.reviews[0];
    let mut reference = consumer.views[0].clone();
    reference.id = "original-reference-without-native-proof".into();
    reference.axis = PartAxis::OriginalReference;
    reference.prepared_source = None;
    consumer.prior_bindings[0].producer = ProducerBinding::Retained {
        view_id: reference.id.clone(),
        profile,
        phase_id: "producer".into(),
        output_context_id: "cargo-output".into(),
    };
    consumer.views.push(reference);
    declaration.validate().unwrap();
    let current = engine::verify_with_ancestry(&plan, &target);
    assert_eq!(current.report.status, original.report.status);
    for index in 0..plan.steps.len() {
        assert_eq!(
            current.report.product(index).map(|m| &m.sequence),
            original.report.product(index).map(|m| &m.sequence)
        );
    }
    let advice = assess_captured(
        &plan,
        &definition,
        &current,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        advice.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Indeterminate,
        "a valid original-reference format view cannot establish native producer proof"
    );
}

fn full_receiver_declaration(
    profile: ProfileRef,
    input_id: &str,
    source: &Molecule,
) -> Declaration {
    let rows = [
        ("cargo", 0, 144, 8),
        ("t0", 144, 127, 6),
        ("marker", 271, 1047, 8),
        ("orit", 1318, 256, 10),
        ("replication", 1574, 400, 8),
        ("t1", 1974, 120, 8),
    ];
    Declaration {
        reviews: vec![ReviewDeclaration {
            id: "installed-receiver".into(),
            profile,
            phase_id: RECEIVER.into(),
            views: vec![ViewDeclaration {
                id: "vector".into(),
                role: ViewRole::FinalProduct,
                roots: vec![InputAnchor {
                    input_id: input_id.into(),
                    source_revision: source.revision(),
                }],
                axis: PartAxis::PreparedTop,
                prepared_source: Some(Source::Step(0)),
            }],
            items: rows
                .iter()
                .map(|&(slot, start, length, leading)| DeclaredItem {
                    id: slot.into(),
                    slot: slot.into(),
                    view_id: "vector".into(),
                    interval: PartInterval::Range { start, length },
                    reverse: false,
                    body_start: leading,
                    body_end: length,
                })
                .collect(),
            contexts: vec![DeclaredContext {
                class_id: "vector".into(),
                view_id: "vector".into(),
                interval: PartInterval::Full,
                reverse: false,
                members: rows.iter().map(|row| row.0.into()).collect(),
            }],
            prior_bindings: vec![],
        }],
        limits: DeclarationLimits::default(),
    }
}
fn native_circle_recipe(role: &str) -> crate::cloning::topo::Request {
    use crate::cloning::topo::{self as t, physical as p};
    // Source[1320..1325] is literal CCCTT. Rotate the declared prepared axis
    // after that motif so its 3' donor has the admitted Vaccinia context.
    assert_eq!(&SEVA111[1320..1325], "CCCTT");
    let mut projection_options = p::projection::Options::default();
    projection_options.require_all_requested_steps_applied = true;
    projection_options.limits.max_work_cells = 32_000_000;
    projection_options.limits.max_work_bytes = 128 * 1024 * 1024;
    t::Request {
        recipe: t::GenerationRecipe { schema_version: 1, materials: vec![t::MaterialRecipe::Prepared {
            declaration_id: "explicit-circularization".into(),
            assumption: "Explicit activated top and OH/P bottom; only the stated transfer and ligase hypothesis are modeled".into(),
            strands: vec![
                t::PreparedStrand { id: "top".into(), segments: vec![t::SourceInterval {
                    source_role: role.into(), start: 1325, length: 2094, reverse: false,
                }], five_prime: p::FivePrime::Hydroxyl, three_prime: p::ThreePrime::Phosphotyrosyl {
                    enzyme: p::Enzyme::VacciniaTypeIBTyr274, activation_id: "declared-top-activation".into(),
                } },
                t::PreparedStrand { id: "bottom".into(), segments: vec![t::SourceInterval {
                    source_role: role.into(), start: 1325, length: 2094, reverse: true,
                }], five_prime: p::FivePrime::Phosphate, three_prime: p::ThreePrime::Hydroxyl },
            ], pairing: vec![p::PairSpan { strand_a: 0, start_a: 0, strand_b: 1, start_b: 0, length: 2094 }],
        }] },
        steps: vec![
            p::Step::Transfer(p::Transfer { donor: p::Call { strand: 0, index: 2093 },
                acceptor: p::Call { strand: 0, index: 0 }, geometry: p::Geometry::Flush }),
            p::Step::Process(p::processing::Action::SealNick {
                selection: p::nick_sealing::NickSelection { three: p::Call { strand: 1, index: 2093 }, five: p::Call { strand: 1, index: 0 } },
                ligase_assumption: "Declared complete sealing of this exact duplex-templated OH/P nick".into(),
            }),
        ], engine_limits: Default::default(), projection_options,
    }
}
fn native_circle_request(
    inputs: &[crate::cloning::topo::Input],
    preparation: crate::cloning::topo::Request,
) -> crate::cloning::topo::actions::Request {
    use crate::cloning::topo::{self as t, physical as p};
    let inspected = t::simulate(inputs, &preparation).unwrap();
    // Select the actual prepared Top call corresponding to original source
    // coordinate zero. The declared B interval starts at1325 and wraps once;
    // native expansion may renumber strands and order product components.
    // No product letters or independent target participate in this selection.
    let source_maps = inspected
        .preparation
        .maps
        .iter()
        .filter(|map| {
            matches!(&map.origin, t::Origin::ReferenceCorrespondence(interval)
            if interval.start == 1325 && interval.length == 2094 && !interval.reverse)
        })
        .collect::<Vec<_>>();
    assert_eq!(
        source_maps.len(),
        1,
        "one explicitly prepared circular Top axis"
    );
    let map = source_maps[0];
    let seed = p::Call {
        strand: map.strand,
        index: map.strand_start + 769,
    };
    let product = &inspected.physical.product;
    let components = product
        .components
        .iter()
        .enumerate()
        .filter(|(_, component)| {
            component.chains.iter().any(|&chain| {
                product.chains[chain].sources.iter().any(|source| {
                    source.source_strand == seed.strand
                        && source.start <= seed.index
                        && seed.index < source.end
                })
            })
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    assert_eq!(
        components.len(),
        1,
        "the actual prepared call belongs to one native component"
    );
    t::actions::Request {
        options: preparation.projection_options.clone(),
        preparation,
        selection: p::projection::Selection {
            source_batch_revision: inspected.physical.batch_revision,
            component: components[0],
            reference_seed: seed,
        },
    }
}

#[test]
fn unused_reviewed_topo_origin_is_not_an_exact_alias_of_equal_state_unreviewed_output() {
    use crate::{
        cloning::topo::{self as t, graph_history as graph},
        documents::history::DocumentHistory,
        material::run::MaterialOrigin,
        planning::plan::TopoSource,
    };
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let seva = Profile::builtin(SEVA_DEFAULT_CONTEXTS_ID, &catalog).unwrap();
    let reference = ProfileRef {
        profile_id: SEVA_DEFAULT_CONTEXTS_ID.into(),
        profile_identity: seva.identity().into(),
    };
    let raw_a = Molecule::dna("Actual reviewed original A", SEVA111, Topology::Circular).unwrap();
    let target = Molecule::dna(
        "Independent circular receiver target",
        SEVA111,
        Topology::Circular,
    )
    .unwrap();
    let action = native_circle_request(
        &[t::Input {
            role: "raw".into(),
            molecule: raw_a.clone(),
        }],
        native_circle_recipe("raw"),
    );
    let producer = DesignPlan {
        name: "Actual TOPO circle A with builtin receiver context".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "raw".into(),
            revision: raw_a.revision(),
            molecule: raw_a.clone(),
        }],
        steps: vec![Operation::TopoActions {
            sources: vec![TopoSource {
                role: "raw".into(),
                source: Source::Input("raw".into()),
            }],
            request: action,
        }],
        standard: Some(full_receiver_declaration(reference.clone(), "raw", &raw_a)),
    };
    let workspace =
        Workspace::from_documents("Reviewed A source", vec![raw_a, target.clone()], 0).unwrap();
    let committed = outputs::finalize(
        &workspace,
        &producer,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "raw".into(),
            event: event(&workspace, 0),
        }],
        &Options {
            name: "Actual reviewed circle A".into(),
            save_primers: false,
            show_prepared: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let selection = Selection {
        run_id: committed.receipt.run.run_id.clone(),
        step_index: 0,
        event: committed.receipt.construct.clone(),
    };
    let origin_a = capsule::capsule(&committed.workspace, &selection).unwrap();
    let mut workspace = committed.workspace;
    let raw_b = Molecule::dna(
        "Different unreviewed original B",
        SEVA111,
        Topology::Circular,
    )
    .unwrap();
    let b_index = workspace.documents.len();
    DocumentHistory::new("different-unreviewed-original-B", raw_b)
        .unwrap()
        .contribute(&mut workspace)
        .unwrap();
    // The exact binding roster must actually be used by native generation.
    // A supplies a disconnected exact-PCR component; no exchange uses its
    // strands. The independently selected component remains B alone, while
    // fresh source preparation still imports A's genuine private witness.
    // Literal primer sites are source coordinates [0..24) and [76..100).
    let mut b_preparation = native_circle_recipe("B");
    b_preparation
        .recipe
        .materials
        .push(t::MaterialRecipe::ExactPcr {
            material_id: "unselected-A-PCR".into(),
            template_role: "unused-A".into(),
            forward: Primer::new("Unselected A forward", "TTAATTAAAGCGGATAACAATTTC", "").unwrap(),
            reverse: Primer::new("Unselected A reverse", "CTGCAGGTCGACTCTAGAGGATCC", "").unwrap(),
            tail: None,
        });
    let graph_b = graph::prepare_capture(
        &workspace,
        &graph::CaptureRequest {
            name: "Actual B selected; A preparation is disconnected".into(),
            bindings: vec![
                graph::SourceBinding {
                    role: "B".into(),
                    event: event(&workspace, b_index),
                    origin: None,
                },
                graph::SourceBinding {
                    role: "unused-A".into(),
                    event: selection.event.clone(),
                    origin: Some(MaterialOrigin::Run(origin_a)),
                },
            ],
            request: b_preparation,
        },
    )
    .unwrap();
    let origin_b =
        graph::documentary_capsule(&graph_b.workspace, &graph_b.receipt.selection).unwrap();
    let anchor = Molecule::dna(
        "Explicit unused computational root",
        "ACGT",
        Topology::Linear,
    )
    .unwrap();
    let inputs = [t::Input {
        role: "anchor".into(),
        molecule: anchor.clone(),
    }];
    let resumed = t::Request {
        recipe: t::GenerationRecipe {
            schema_version: 1,
            materials: vec![t::MaterialRecipe::SavedGraph {
                material_id: "B with actual retained whole graph".into(),
                origin: origin_b,
            }],
        },
        steps: vec![],
        engine_limits: Default::default(),
        projection_options: native_circle_recipe("B").projection_options,
    };
    let request = native_circle_request(&inputs, resumed);
    let mut definition = profile_definition();
    definition.id = "independent-actual-topo-consumer".into();
    let mut phase = definition.phases.remove(1);
    phase.prior_requirements[0].producers = vec![ProducerRef::Installed {
        profile_id: reference.profile_id.clone(),
        profile_identity: reference.profile_identity.clone(),
        phase_id: RECEIVER.into(),
        output_context_id: "vector".into(),
    }];
    phase.prior_requirements[0].use_policy = PriorUse::ExactSourceOccurrence;
    definition.phases = vec![phase];
    let consumer_profile =
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog).unwrap();
    let parent = DesignPlan {
        name: "B output must not inherit unused A proof".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "anchor".into(),
            revision: anchor.revision(),
            molecule: anchor.clone(),
        }],
        steps: vec![Operation::TopoActions {
            sources: vec![TopoSource {
                role: "anchor".into(),
                source: Source::Input("anchor".into()),
            }],
            request,
        }],
        standard: Some(Declaration {
            reviews: vec![ReviewDeclaration {
                id: "consume-output-B".into(),
                profile: ProfileRef {
                    profile_id: definition.id.clone(),
                    profile_identity: consumer_profile.identity().into(),
                },
                phase_id: "consumer".into(),
                views: vec![ViewDeclaration {
                    id: "B-output".into(),
                    role: ViewRole::FinalProduct,
                    roots: vec![InputAnchor {
                        input_id: "anchor".into(),
                        source_revision: anchor.revision(),
                    }],
                    axis: PartAxis::PreparedTop,
                    prepared_source: Some(Source::Step(0)),
                }],
                items: vec![DeclaredItem {
                    id: "B-body".into(),
                    slot: "cargo".into(),
                    view_id: "B-output".into(),
                    interval: PartInterval::Full,
                    reverse: false,
                    body_start: 0,
                    body_end: 2094,
                }],
                contexts: vec![],
                prior_bindings: vec![PriorBinding {
                    producer_index: 0,
                    requirement_id: "retained-cargo".into(),
                    consumer_item_id: "B-body".into(),
                    producer: ProducerBinding::Retained {
                        view_id: "B-output".into(),
                        profile: reference.clone(),
                        phase_id: RECEIVER.into(),
                        output_context_id: "vector".into(),
                    },
                }],
            }],
            limits: DeclarationLimits::default(),
        }),
    };
    let evaluation = engine::verify_with_ancestry(&parent, &target);
    assert!(
        evaluation.report.product(0).is_some(),
        "native parent reconstruction refused: {:#?}",
        evaluation.report
    );
    assert_eq!(
        evaluation.report.product(0).unwrap().sequence.as_str(),
        SEVA111
    );
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    let reviewed = trace
        .phase_witnesses()
        .iter()
        .find(|witness| witness.profile() == &reference && witness.phase_id() == RECEIVER)
        .unwrap();
    let CoordinateBinding::PreparedStrand { state_revision, .. } = reviewed.coordinate() else {
        panic!("actual A state missing");
    };
    assert_eq!(
        state_revision,
        &evaluation.tracked[0]
            .as_ref()
            .unwrap()
            .state_revision()
            .unwrap()
    );
    assert_eq!(reviewed.source().scope.len(), 1);
    assert_eq!(reviewed.source().scope[0].step_index, 0);
    let OriginBinding::Run {
        selection: selected,
        ..
    } = reviewed.source().scope[0].binding.as_ref()
    else {
        panic!(
            "the unused native witness must have the same one-Run scope admitted by the former shortcut"
        );
    };
    let crate::verification::ancestry::SourceHandle::Plan(Source::Step(actual)) =
        &reviewed.source().source
    else {
        panic!("the unused witness must identify its actual producing native step");
    };
    assert_eq!(selected.step_index, *actual);
    let evidence = assess_captured(
        &parent,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_ne!(
        evidence.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied,
        "same step and identical chemical state do not make unused reviewed A an ancestor of actual B"
    );
}

#[test]
fn genuine_saved_event_wrapper_does_not_turn_full_length_pcr_synthesis_into_identity() {
    use crate::verification::ancestry::{ProjectionKind, SourceHandle};
    let original =
        Molecule::dna("Original exact PCR template", "AGTCGCAT", Topology::Linear).unwrap();
    let target =
        Molecule::dna("Independent exact PCR target", "AGTCGCAT", Topology::Linear).unwrap();
    let producer = DesignPlan {
        name: "Actual full-length synthesis is not stock identity".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "raw".into(),
            revision: original.revision(),
            molecule: original.clone(),
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("raw".into()),
            forward: Primer::new("F", "AGTC", "").unwrap(),
            reverse: Primer::new("R", "ATGC", "").unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        }],
        standard: None,
    };
    let workspace =
        Workspace::from_documents("Actual PCR wrapper", vec![original, target.clone()], 0).unwrap();
    let committed = outputs::finalize(
        &workspace,
        &producer,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "raw".into(),
            event: event(&workspace, 0),
        }],
        &Options {
            name: "Actual synthesized stock".into(),
            save_primers: false,
            show_prepared: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let selection = Selection {
        run_id: committed.receipt.run.run_id.clone(),
        step_index: 0,
        event: committed.receipt.construct.clone(),
    };
    let origin = capsule::capsule(&committed.workspace, &selection).unwrap();
    let saved = committed
        .workspace
        .head(&selection.event.document_id)
        .unwrap()
        .clone();
    let parent = DesignPlan {
        name: "Real event presentation after actual synthesis".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "stock".into(),
            revision: saved.revision(),
            molecule: saved,
        }],
        steps: vec![Operation::ReconstructRunProduct {
            template: Source::Input("stock".into()),
            origin,
        }],
        standard: None,
    };
    let evaluation = engine::verify_with_ancestry(&parent, &target);
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    let consumer = trace.step(0).unwrap().final_snapshot();
    let template = trace
        .sources()
        .find(|(_, identity)| {
            identity.scope.len() == 1
                && matches!(&identity.source, SourceHandle::Plan(Source::Input(id)) if id == "raw")
        })
        .unwrap()
        .0;
    assert!(
        trace
            .sources()
            .any(|(token, identity)| identity.scope.len() == 1
                && matches!(&identity.source, SourceHandle::Plan(Source::Step(0)))
                && trace
                    .snapshot_projections(token)
                    .is_some_and(|receipts| receipts
                        .iter()
                        .any(|receipt| matches!(receipt.kind, ProjectionKind::TemplateSynthesis))))
    );
    let mut budget = DeclarationBudget::new(64_000_000).unwrap();
    assert!(
        !trace
            .unchanged_presentation_alias(consumer, template, &selection.event, |amount| budget
                .charge_projection_work(amount))
            .unwrap()
    );
    assert!(budget.projection_work() > 0);
    let mut exhausted = DeclarationBudget::new(1).unwrap();
    assert!(
        trace
            .unchanged_presentation_alias(consumer, template, &selection.event, |amount| exhausted
                .charge_projection_work(amount))
            .is_err()
    );
}

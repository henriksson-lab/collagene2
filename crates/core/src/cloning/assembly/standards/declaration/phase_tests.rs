//! Literal private-owner phase fixtures. Profiles are injected into the SAME
//! assessment path; neither decoded reviews nor caller assertions mint witnesses.
use super::*;
use crate::{
    planning::plan::{Operation, PlanInput},
    sequence::analysis::Primer,
    verification::engine,
};
use collagene_assembly_standards::{
    grammar::{Order, Transition},
    profile::{CatalogPin, Definition, Phase, RFC1000_L0_ID, Requirement},
    rules::{ContextClass, Coverage, LayoutCoverage, Predicate, PriorRequirement, Rule},
};
use collagene_model::Molecule;

fn profile_definition() -> Definition {
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let installed = Profile::builtin(RFC1000_L0_ID, &catalog).unwrap();
    let mut definition = installed.definition().clone();
    definition.id = "independent-native-two-phase".into();
    definition.name = "Declared native phase fixture".into();
    definition.scope = "Local structural fixture, no biological certificate".into();
    definition.motifs.clear();
    let mut grammar = installed.phase("declared-parts").unwrap().grammar.clone();
    grammar.slots.truncate(1);
    let slot = &mut grammar.slots[0];
    slot.id = "cargo".into();
    slot.minimum = 1;
    slot.maximum = Some(1);
    slot.interface = None;
    slot.left_addition.clear();
    slot.right_addition.clear();
    slot.body_rules.clear();
    grammar.minimum_parts = 1;
    grammar.maximum_parts = Some(1);
    grammar.order = Order::Linear {
        starts: vec!["cargo".into()],
        ends: vec!["cargo".into()],
    };
    grammar.transitions = Vec::<Transition>::new();
    let source_ids = vec![definition.sources[0].id.clone()];
    let producer = Phase {
        id: "producer".into(),
        name: "Actual transferable cargo".into(),
        scope: "Literal native context only".into(),
        grammar: grammar.clone(),
        contexts: vec![ContextClass {
            id: "cargo-output".into(),
            topology: Topology::Linear,
            coverage: Coverage::FullAxis,
            source_ids: source_ids.clone(),
        }],
        rules: vec![Rule {
            id: "partition".into(),
            requirement: Requirement::Required,
            predicate: Predicate::Layout {
                context_id: "cargo-output".into(),
                require_disjoint_bodies: true,
                coverage: LayoutCoverage::CompletePartition,
            },
            source_ids: source_ids.clone(),
        }],
        prior_requirements: vec![],
        unresolved_facts: vec![],
        source_ids: source_ids.clone(),
    };
    let consumer = Phase {
        id: "consumer".into(),
        name: "Actual consuming body".into(),
        scope: "Private prior predicate only".into(),
        grammar,
        contexts: vec![],
        rules: vec![],
        prior_requirements: vec![PriorRequirement {
            id: "retained-cargo".into(),
            consumer_slot: "cargo".into(),
            producers: vec![ProducerRef::ThisDefinition {
                phase_id: "producer".into(),
                output_context_id: "cargo-output".into(),
            }],
            use_policy: PriorUse::CompleteBodyProjection {
                allow_introduced_calls: false,
            },
            source_ids: source_ids.clone(),
        }],
        unresolved_facts: vec![],
        source_ids,
    };
    definition.phases = vec![producer, consumer];
    definition
}
fn fixture() -> (DesignPlan, Molecule, Definition) {
    let mut definition = profile_definition();
    // The outer item explicitly excludes these literal PCR additions from its
    // inherited cargo body. The local format must declare the actual flanks.
    definition.phases[1].grammar.slots[0].left_addition = "AAA".into();
    definition.phases[1].grammar.slots[0].right_addition = "GGG".into();
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let profile =
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog).unwrap();
    let source = Molecule::dna("Literal parent", "AGTCGCAT", Topology::Linear).unwrap();
    let target = Molecule::dna(
        "Independent outer PCR target",
        "AAAAGTCGCATGGG",
        Topology::Linear,
    )
    .unwrap();
    let root = InputAnchor {
        input_id: "parent".into(),
        source_revision: source.revision(),
    };
    let view = |id: &str, step| ViewDeclaration {
        id: id.into(),
        role: ViewRole::Part(id.into()),
        roots: vec![root.clone()],
        axis: PartAxis::PreparedTop,
        prepared_source: Some(Source::Step(step)),
    };
    let item = |id: &str, view_id: &str, body_start, body_end| DeclaredItem {
        id: id.into(),
        slot: "cargo".into(),
        view_id: view_id.into(),
        interval: PartInterval::Full,
        reverse: false,
        body_start,
        body_end,
    };
    let profile_ref = ProfileRef {
        profile_id: definition.id.clone(),
        profile_identity: profile.identity().into(),
    };
    let producer = ReviewDeclaration {
        id: "producer-review".into(),
        profile: profile_ref.clone(),
        phase_id: "producer".into(),
        views: vec![view("inner", 0)],
        items: vec![item("inner-cargo", "inner", 0, 8)],
        contexts: vec![DeclaredContext {
            class_id: "cargo-output".into(),
            view_id: "inner".into(),
            interval: PartInterval::Full,
            reverse: false,
            members: vec!["inner-cargo".into()],
        }],
        prior_bindings: vec![],
    };
    let consumer = ReviewDeclaration {
        id: "consumer-review".into(),
        profile: profile_ref,
        phase_id: "consumer".into(),
        views: vec![view("outer", 1)],
        items: vec![item("outer-cargo", "outer", 3, 11)],
        contexts: vec![],
        prior_bindings: vec![PriorBinding {
            producer_index: 0,
            requirement_id: "retained-cargo".into(),
            consumer_item_id: "outer-cargo".into(),
            producer: ProducerBinding::Review {
                review_id: "producer-review".into(),
            },
        }],
    };
    (
        DesignPlan {
            name: "Literal same-execution phase body projection".into(),
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: root.input_id,
                revision: root.source_revision,
                molecule: source,
            }],
            steps: vec![
                Operation::Pcr {
                    binding: None,
                    template: Source::Input("parent".into()),
                    forward: Primer::new("Inner F", "AGTC", "").unwrap(),
                    reverse: Primer::new("Inner R", "ATGC", "").unwrap(),
                    template_strand: Strand::Top,
                    parental_template_treatment: None,
                },
                Operation::Pcr {
                    binding: None,
                    template: Source::Step(0),
                    forward: Primer::new("Outer F", "AGTC", "AAA").unwrap(),
                    reverse: Primer::new("Outer R", "ATGC", "CCC").unwrap(),
                    template_strand: Strand::Top,
                    parental_template_treatment: None,
                },
            ],
            // Report order is author order; execution is a genuine dependency order.
            standard: Some(Declaration {
                reviews: vec![consumer, producer],
                limits: DeclarationLimits::default(),
            }),
        },
        target,
        definition,
    )
}
fn assess_fixture(
    plan: &DesignPlan,
    definition: &Definition,
    outcomes: &[StepOutcome],
    tracked: &[Option<TrackedDuplex>],
    maximum: usize,
) -> DeclaredAssessment {
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let profiles = |_: &ProfileRef| {
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog)
            .map_err(super::super::lib_error)
    };
    assessment::assess_with(
        plan,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
        &NativeContext::new(outcomes, tracked, maximum, None, &[], None),
        &profiles,
    )
    .unwrap()
}
#[test]
fn actual_native_context_without_receipts_keeps_local_advice_but_never_issues_transferable_witness()
{
    let (plan, target, definition) = fixture();
    let engine::Evaluation {
        report: molecular,
        tracked: tracked,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    assert_eq!(molecular.product(0).unwrap().sequence.as_str(), "AGTCGCAT");
    assert_eq!(
        molecular.product(1).unwrap().sequence.as_str(),
        "AAAAGTCGCATGGG"
    );
    let fresh = assess_fixture(
        &plan,
        &definition,
        &molecular.steps,
        &tracked,
        MAX_DECLARED_REVIEW_BYTES,
    );
    let report = fresh.review.unwrap();
    report
        .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
        .unwrap();
    assert_eq!(report.reviews[0].id, "consumer-review");
    assert_eq!(report.reviews[0].execution_index, 1);
    assert_eq!(report.reviews[0].outcome, ReviewOutcome::Indeterminate);
    assert_eq!(
        report.reviews[0].priors[0].verdict,
        PriorVerdict::Indeterminate
    );
    assert_eq!(report.reviews[1].execution_index, 0);
    assert_eq!(report.reviews[1].outcome, ReviewOutcome::Conforms);
    assert!(fresh.witnesses.is_empty());
    let mut unbound = plan.clone();
    unbound.standard.as_mut().unwrap().reviews[1]
        .contexts
        .clear();
    let fresh = assess_fixture(
        &unbound,
        &definition,
        &molecular.steps,
        &tracked,
        MAX_DECLARED_REVIEW_BYTES,
    );
    assert!(fresh.witnesses.is_empty());
    assert_ne!(
        fresh.review.unwrap().reviews[1].outcome,
        ReviewOutcome::Conforms
    );
}
#[test]
fn alias_views_intern_exact_native_axis_but_equal_dna_under_another_source_does_not() {
    let (mut plan, target, definition) = fixture();
    plan.standard.as_mut().unwrap().reviews.remove(0);
    let declared = &mut plan.standard.as_mut().unwrap().reviews[0];
    let mut alias = declared.views[0].clone();
    alias.id = "same-actual-axis".into();
    alias.role = ViewRole::Part("another-declared-view".into());
    declared.views.push(alias);
    plan.standard.as_mut().unwrap().limits.max_bases = 8;
    let engine::Evaluation {
        report: molecular,
        tracked: tracked,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    let fresh = assess_fixture(
        &plan,
        &definition,
        &molecular.steps,
        &tracked,
        MAX_DECLARED_REVIEW_BYTES,
    );
    let report = fresh.review.unwrap();
    let row = &report.reviews[0];
    let DeclaredReviewState::Assessed(native) = &row.state else {
        panic!("actual shared axis unavailable");
    };
    assert_eq!(native.sources.len(), 1);
    assert_eq!(native.assessment.input.axes.len(), 1);
    assert_eq!(row.coordinates.len(), 2);
    assert_eq!(row.coordinates[0].axis_id(), row.coordinates[1].axis_id());
    assert_ne!(row.coordinates[0].view_id(), row.coordinates[1].view_id());
    let mut other = plan.inputs[0].clone();
    other.id = "equal-dna-other-source".into();
    plan.inputs.push(other);
    let declaration = plan.standard.as_mut().unwrap();
    declaration.reviews[0].views[1].axis = PartAxis::OriginalReference;
    declaration.reviews[0].views[1].prepared_source = None;
    declaration.reviews[0].views[1].roots[0].input_id = "equal-dna-other-source".into();
    let fresh = assess_fixture(
        &plan,
        &definition,
        &molecular.steps,
        &tracked,
        MAX_DECLARED_REVIEW_BYTES,
    );
    assert!(
        matches!(&fresh.review.unwrap().reviews[0].state, DeclaredReviewState::Unavailable { reasons }
        if reasons.iter().any(|reason| reason.kind == UnavailableKind::ResourceLimit))
    );
}
#[test]
fn phase_roster_and_actual_counters_bind_historical_review_without_json_witness_authority() {
    let (plan, target, definition) = fixture();
    let engine::Evaluation {
        report: molecular,
        tracked: tracked,
        ..
    } = engine::verify_with_tracked(&plan, &target);
    let fresh = assess_fixture(
        &plan,
        &definition,
        &molecular.steps,
        &tracked,
        MAX_DECLARED_REVIEW_BYTES,
    );
    let report = fresh.review.unwrap();
    let encoded = postcard::to_allocvec(&report).unwrap();
    let decoded: DeclaredReview = postcard::from_bytes(&encoded).unwrap();
    decoded
        .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
        .unwrap();
    let mut changed = decoded.clone();
    changed.reviews[0].priors[0].verdict = PriorVerdict::Satisfied;
    assert!(
        changed
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .is_err()
    );
    let mut changed = decoded;
    changed.reviews[1].coordinates[0] = changed.reviews[0].coordinates[0].clone();
    assert!(
        changed
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .is_err()
    );
    let minimum = minimum_review_bytes(plan.standard.as_ref().unwrap()).unwrap();
    let compact = assess_fixture(&plan, &definition, &molecular.steps, &tracked, minimum);
    assert!(compact.witnesses.is_empty());
    let compact = compact.review.unwrap();
    assert!(
        compact
            .reviews
            .iter()
            .all(|row| row.outcome == ReviewOutcome::Unavailable)
    );
    assert!(serde_json::to_vec(&compact).unwrap().len() <= minimum);
}

fn assess_captured(
    plan: &DesignPlan,
    definition: &Definition,
    evaluation: &engine::Evaluation,
    budget: &mut DeclarationBudget,
) -> DeclaredAssessment {
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    let resolver = engine::standard_prior::PriorResolver::new(
        trace,
        &evaluation.report.steps,
        &evaluation.tracked,
    );
    let retention = trace.budget();
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let profiles = |_: &ProfileRef| {
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog)
            .map_err(super::super::lib_error)
    };
    assessment::assess_with(
        plan,
        budget,
        &NativeContext::new(
            &evaluation.report.steps,
            &evaluation.tracked,
            MAX_DECLARED_REVIEW_BYTES,
            Some(&resolver),
            trace.phase_witnesses(),
            Some(&retention),
        ),
        &profiles,
    )
    .unwrap()
}
fn repin(plan: &mut DesignPlan, definition: &Definition) {
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let profile =
        Profile::new(definition.clone(), CatalogPin::current(&catalog), &catalog).unwrap();
    for review in &mut plan.standard.as_mut().unwrap().reviews {
        review.profile.profile_identity = profile.identity().into();
    }
}
#[test]
fn same_pass_actual_pcr_body_receipts_satisfy_full_context_but_not_truncation_or_undeclared_additions()
 {
    let (plan, target, definition) = fixture();
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence.as_str(),
        "AAAAGTCGCATGGG"
    );
    let mut budget = DeclarationBudget::new(64_000_000).unwrap();
    let fresh = assess_captured(&plan, &definition, &evaluation, &mut budget);
    let report = fresh.review.unwrap();
    assert_eq!(report.reviews[0].outcome, ReviewOutcome::Conforms);
    assert_eq!(report.reviews[0].priors[0].verdict, PriorVerdict::Satisfied);
    assert!(report.reviews[0].projection_work > 0);
    assert_eq!(fresh.witnesses.len(), 1);
    assert_eq!(
        fresh.witnesses[0].receipt(),
        engine::standard_prior::PriorResolver::new(
            evaluation.trace.as_ref().unwrap().as_ref().unwrap(),
            &evaluation.report.steps,
            &evaluation.tracked
        )
        .bind_source(fresh.witnesses[0].source())
        .unwrap()
    );

    let mut shortened = plan.clone();
    shortened.standard.as_mut().unwrap().reviews[0].items[0].body_end = 10;
    let shortened_evaluation = engine::verify_with_ancestry(&shortened, &target);
    let shortened = assess_captured(
        &shortened,
        &definition,
        &shortened_evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    assert_eq!(
        shortened.reviews[0].priors[0].verdict,
        PriorVerdict::Violated
    );

    let mut extended = plan.clone();
    extended.standard.as_mut().unwrap().reviews[0].items[0].body_start = 0;
    extended.standard.as_mut().unwrap().reviews[0].items[0].body_end = 14;
    let extended_evaluation = engine::verify_with_ancestry(&extended, &target);
    let refused = assess_captured(
        &extended,
        &definition,
        &extended_evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    assert_eq!(refused.reviews[0].priors[0].verdict, PriorVerdict::Violated);
    let mut allowed = definition;
    // This distinct declaration includes the additions in the whole body, so
    // there are now no external additions for the format predicate to require.
    allowed.phases[1].grammar.slots[0].left_addition.clear();
    allowed.phases[1].grammar.slots[0].right_addition.clear();
    allowed.phases[1].prior_requirements[0].use_policy = PriorUse::CompleteBodyProjection {
        allow_introduced_calls: true,
    };
    repin(&mut extended, &allowed);
    let allowed_evaluation = engine::verify_with_ancestry(&extended, &target);
    let admitted = assess_captured(
        &extended,
        &allowed,
        &allowed_evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    assert_eq!(
        admitted.reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied
    );
    assert_eq!(admitted.reviews[0].outcome, ReviewOutcome::Conforms);
    // The advisory predicate never edits the independently specified molecular output.
    assert_eq!(
        allowed_evaluation.report.final_product().unwrap().sequence,
        evaluation.report.final_product().unwrap().sequence
    );
}

#[test]
fn actual_bottom_geometry_and_declared_reverse_context_preserve_native_top_body_correspondence() {
    let (plan, target, definition) = fixture();
    for producer_bottom in [false, true] {
        let mut selected = plan.clone();
        if producer_bottom {
            let producer = &mut selected.standard.as_mut().unwrap().reviews[1];
            producer.views[0].axis = PartAxis::PreparedBottom;
            producer.items[0].reverse = true;
            producer.contexts[0].reverse = true;
        } else {
            let consumer = &mut selected.standard.as_mut().unwrap().reviews[0];
            consumer.views[0].axis = PartAxis::PreparedBottom;
            consumer.items[0].reverse = true;
        }
        let evaluation = engine::verify_with_ancestry(&selected, &target);
        assert_eq!(
            evaluation.tracked[0]
                .as_ref()
                .unwrap()
                .duplex
                .bottom
                .as_str(),
            "ATGCGACT"
        );
        let fresh = assess_captured(
            &selected,
            &definition,
            &evaluation,
            &mut DeclarationBudget::new(64_000_000).unwrap(),
        );
        let review = fresh.review.unwrap();
        assert_eq!(review.reviews[0].priors[0].verdict, PriorVerdict::Satisfied);
        assert_eq!(review.reviews[0].outcome, ReviewOutcome::Conforms);
        assert!(fresh.witnesses[0].reference_top_bound());
        if !producer_bottom {
            let spans = review.map_interval(0, 0, 3, 11).unwrap();
            assert_eq!(spans.len(), 1);
            assert_eq!(
                (spans[0].start, spans[0].end, spans[0].reverse),
                (3, 11, true)
            );
            assert_eq!(spans[0].axis, PartAxis::PreparedBottom);
        }
    }
}

#[test]
fn shared_trace_witness_count_limit_never_resets_or_changes_molecular_products() {
    let (plan, target, definition) = fixture();
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    let retention = trace.budget();
    let mut budget = DeclarationBudget::new(64_000_000).unwrap();
    let mut count = 0;
    for _ in 0..=crate::verification::ancestry::MAX_PHASE_WITNESSES {
        let fresh = assess_captured(&plan, &definition, &evaluation, &mut budget);
        count += fresh.witnesses.len();
        let row = &fresh.review.as_ref().unwrap().reviews[0];
        if fresh.witnesses.is_empty() {
            assert_eq!(row.outcome, ReviewOutcome::Indeterminate);
            assert_eq!(row.priors[0].verdict, PriorVerdict::Indeterminate);
        }
    }
    assert_eq!(count, crate::verification::ancestry::MAX_PHASE_WITNESSES);
    assert!(retention.phase_witness_limited());
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence.as_str(),
        "AAAAGTCGCATGGG"
    );
}

#[test]
fn shared_trace_witness_descriptor_limit_is_distinct_from_count_and_keeps_local_facts() {
    let (mut plan, _, mut definition) = fixture();
    plan.steps = vec![Operation::DeclareSourceModifications {
        template: Source::Input("parent".into()),
        assumptions: Default::default(),
    }];
    plan.standard.as_mut().unwrap().reviews.remove(0);
    plan.standard.as_mut().unwrap().limits.max_items = 128;
    let source = Molecule::dna(
        "Literal long member roster",
        &"A".repeat(128),
        Topology::Linear,
    )
    .unwrap();
    plan.inputs[0].molecule = source.clone();
    plan.inputs[0].revision = source.revision();
    plan.target_revision = source.revision();
    let review = &mut plan.standard.as_mut().unwrap().reviews[0];
    review.views[0].axis = PartAxis::OriginalReference;
    review.views[0].prepared_source = None;
    review.views[0].roots[0].source_revision = source.revision();
    review.items = (0..128)
        .map(|index| DeclaredItem {
            id: format!("member-{index:03}-{}", "x".repeat(80)),
            slot: "cargo".into(),
            view_id: "inner".into(),
            interval: PartInterval::Range {
                start: index,
                length: 1,
            },
            reverse: false,
            body_start: 0,
            body_end: 1,
        })
        .collect();
    review.contexts[0].members = review.items.iter().map(|item| item.id.clone()).collect();
    definition.phases[0].grammar.maximum_parts = Some(128);
    definition.phases[0].grammar.slots[0].maximum = Some(128);
    definition.phases[0].grammar.transitions = vec![Transition {
        from: "cargo".into(),
        to: "cargo".into(),
    }];
    repin(&mut plan, &definition);
    let evaluation = engine::verify_with_ancestry(&plan, &source);
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    let mut budget = DeclarationBudget::new(64_000_000).unwrap();
    let mut minted = 0;
    for _ in 0..128 {
        let fresh = assess_captured(&plan, &definition, &evaluation, &mut budget);
        let review = fresh.review.as_ref().unwrap();
        assert_eq!(review.reviews[0].outcome, ReviewOutcome::Conforms);
        if let Some(witness) = fresh.witnesses.first() {
            assert!(witness.descriptor_bytes().unwrap() > 8192);
        }
        minted += fresh.witnesses.len();
        if trace.budget().phase_witness_limited() {
            break;
        }
    }
    assert!(
        minted > 0 && minted < 128,
        "descriptor bytes exhaust before witness count"
    );
    assert!(trace.budget().phase_witness_limited());
    assert_eq!(evaluation.report.steps.len(), 1);
    assert_eq!(
        evaluation.report.product(0).unwrap().sequence,
        source.sequence
    );
    assert_eq!(plan.inputs[0].molecule.sequence, source.sequence);
}

#[test]
fn actual_blunt_circle_cut_allows_one_context_rotation_without_dna_rotation_search() {
    let (mut plan, _, mut definition) = fixture();
    let circle =
        Molecule::dna("Literal one-site circle", "GATATCAAAA", Topology::Circular).unwrap();
    let target = Molecule::dna(
        "Independent EcoRV linear contour",
        "ATCAAAAGAT",
        Topology::Linear,
    )
    .unwrap();
    plan.inputs[0].revision = circle.revision();
    plan.inputs[0].molecule = circle;
    plan.target_revision = target.revision();
    plan.steps = vec![Operation::Digest {
        template: Source::Input("parent".into()),
        enzymes: vec!["EcoRV".into()],
        fragment_index: 0,
    }];
    let declaration = plan.standard.as_mut().unwrap();
    for review in &mut declaration.reviews {
        review.views[0].roots[0].source_revision = plan.inputs[0].revision.clone();
        review.items[0].body_start = 0;
        review.items[0].body_end = 10;
    }
    declaration.reviews[0].views[0].prepared_source = Some(Source::Step(0));
    declaration.reviews[1].views[0].axis = PartAxis::OriginalReference;
    declaration.reviews[1].views[0].prepared_source = None;
    // The digest consumer now declares the entire ten-call body, without the
    // original outer-PCR fixture's external AAA/GGG additions.
    definition.phases[1].grammar.slots[0].left_addition.clear();
    definition.phases[1].grammar.slots[0].right_addition.clear();
    definition.phases[0].contexts[0].topology = Topology::Circular;
    definition.phases[0].grammar.order = Order::Circular;
    definition.phases[0].grammar.transitions = vec![Transition {
        from: "cargo".into(),
        to: "cargo".into(),
    }];
    repin(&mut plan, &definition);
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    assert_eq!(
        evaluation.report.product(0).unwrap().sequence.as_str(),
        "ATCAAAAGAT"
    );
    let fresh = assess_captured(
        &plan,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_eq!(
        fresh.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied
    );
    assert_eq!(fresh.witnesses[0].context().interval.length, 10);
    assert_eq!(
        fresh.witnesses[0].coordinate().topology(),
        Topology::Circular
    );

    // A selected nine-call context is not an entire circle and cannot justify
    // cyclic normalization of the omitted call merely because its axis is circular.
    definition.phases[0].contexts[0].coverage = Coverage::SelectedInterval;
    definition.phases[0].grammar.order = Order::Linear {
        starts: vec!["cargo".into()],
        ends: vec!["cargo".into()],
    };
    let producer = &mut plan.standard.as_mut().unwrap().reviews[1];
    producer.items[0].interval = PartInterval::Range {
        start: 0,
        length: 9,
    };
    producer.items[0].body_end = 9;
    producer.contexts[0].interval = PartInterval::Range {
        start: 0,
        length: 9,
    };
    repin(&mut plan, &definition);
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    let fresh = assess_captured(
        &plan,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert_ne!(
        fresh.review.as_ref().unwrap().reviews[0].priors[0].verdict,
        PriorVerdict::Satisfied
    );
}

mod retained;

mod normalization;

mod producer_choices;

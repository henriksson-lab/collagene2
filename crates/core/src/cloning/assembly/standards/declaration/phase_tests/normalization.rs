//! Shared current payload and self-contained native profile-table association.
use super::*;

#[test]
fn repeated_native_phases_share_one_custom_profile_and_the_standalone_payload() {
    let (plan, target, definition) = fixture();
    let evaluated = engine::verify_with_ancestry(&plan, &target);
    let result = assess_captured(
        &plan,
        &definition,
        &evaluated,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    let review = result.review.unwrap();
    assert_eq!(review.profiles.len(), 1);
    assert_eq!(review.profiles[0].definition, definition);
    assert!(
        review
            .reviews
            .iter()
            .all(|row| row.outcome == ReviewOutcome::Conforms)
    );
    let DeclaredReviewState::Assessed(payload) = &review.reviews[0].state else {
        panic!("actual payload missing")
    };
    let standalone = super::super::super::Report {
        profile: review.profile_for(payload).unwrap().clone(),
        evaluation: payload.clone(),
    };
    standalone
        .validate_binding(&payload.context_revision)
        .unwrap();
    assert_eq!(
        standalone.evaluation.report_revision,
        payload.report_revision
    );
    assert_eq!(
        serde_json::to_value(&standalone.evaluation).unwrap(),
        serde_json::to_value(payload).unwrap()
    );
    assert_eq!(
        standalone.map_interval(0, 3, 11).unwrap(),
        payload.map_interval(0, 3, 11).unwrap()
    );

    let mut missing = review.clone();
    missing.profiles.clear();
    missing.review_revision = missing.identity().unwrap();
    assert!(missing.validate_documentary().is_err());
    let mut duplicate = review.clone();
    duplicate.profiles.push(duplicate.profiles[0].clone());
    duplicate.review_revision = duplicate.identity().unwrap();
    assert!(duplicate.validate_documentary().is_err());
    let mut wrong_pin = review.clone();
    wrong_pin.profiles[0].profile_identity = "0".repeat(64);
    wrong_pin.review_revision = wrong_pin.identity().unwrap();
    assert!(wrong_pin.validate_documentary().is_err());
    for altered in 0..10 {
        let mut wrong_facts = standalone.clone();
        let assessment = &mut wrong_facts.evaluation.assessment;
        match altered {
            0 => assessment.profile_revision.push_str(" edited"),
            1 => assessment.source_evidence[0].author.push_str(" edited"),
            2 => assessment.limitations.push("unbound limit".into()),
            3 => assessment.catalog_edition.push_str(" edited"),
            4 => assessment.catalog_content_hash = "0".repeat(64),
            5 => assessment.scope.push_str(" edited"),
            6 => assessment.authority.push_str(" native authority"),
            7 => {
                assessment.profile_kind =
                    collagene_assembly_standards::profile::ProfileKind::Builtin
            }
            8 => assessment.profile_id.push_str(" edited"),
            9 => assessment.profile_identity = "0".repeat(64),
            _ => unreachable!(),
        }
        wrong_facts.evaluation.report_revision = wrong_facts.evaluation.content_revision().unwrap();
        assert!(
            wrong_facts
                .validate_binding(&payload.context_revision)
                .is_err(),
            "Rehashing altered metadata {altered} must not bind it to the exact profile"
        );
    }
}

#[test]
fn fifty_seven_actual_prior_occurrences_fit_one_bounded_profile_table() {
    let (mut plan, target, definition) = fixture();
    let declaration = plan.standard.as_mut().unwrap();
    let consumer = declaration.reviews[0].clone();
    let producer = declaration.reviews[1].clone();
    declaration.reviews = (0..57)
        .map(|index| {
            let mut row = consumer.clone();
            row.id = format!("actual-consumer-{index}");
            row
        })
        .collect();
    declaration.reviews.push(producer);
    declaration.validate().unwrap();
    let evaluated = engine::verify_with_ancestry(&plan, &target);
    let result = assess_captured(
        &plan,
        &definition,
        &evaluated,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    let review = result.review.unwrap();
    review
        .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
        .unwrap();
    assert_eq!(review.reviews.len(), 58);
    assert_eq!(review.profiles.len(), 1);
    assert_eq!(
        review
            .reviews
            .iter()
            .map(|row| row.priors.len())
            .sum::<usize>(),
        57
    );
    assert!(
        review
            .reviews
            .iter()
            .all(|row| row.outcome == ReviewOutcome::Conforms)
    );
    assert_eq!(
        evaluated.report.final_product().unwrap().sequence.as_str(),
        "AAAAGTCGCATGGG"
    );
    assert!(serde_json::to_vec(&review).unwrap().len() <= MAX_DECLARED_REVIEW_BYTES);

    // Aggregate item admission is independent from the per-phase 128-item cap.
    plan.standard.as_mut().unwrap().limits.max_items = 57;
    let refusal = assess_captured(
        &plan,
        &definition,
        &evaluated,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    );
    assert!(refusal.witnesses.is_empty());
    assert!(
        refusal
            .review
            .unwrap()
            .reviews
            .iter()
            .all(|row| row.outcome == ReviewOutcome::Unavailable)
    );
}

#[test]
fn native_profile_table_admits_the_exact_bound_and_refuses_the_next_profile() {
    let profiles = crate::cloning::assembly::standards::catalogue().unwrap();
    assert!(profiles.len() > MAX_REVIEW_PROFILES);
    for count in [MAX_REVIEW_PROFILES, MAX_REVIEW_PROFILES + 1] {
        let (mut plan, _, _) = fixture();
        let input = &plan.inputs[0];
        plan.standard = Some(Declaration {
            reviews: profiles
                .iter()
                .take(count)
                .enumerate()
                .map(|(index, profile)| ReviewDeclaration {
                    id: format!("installed-{index}"),
                    profile: ProfileRef {
                        profile_id: profile.profile_id.clone(),
                        profile_identity: profile.profile_identity.clone(),
                    },
                    phase_id: profile.definition.phases[0].id.clone(),
                    views: vec![ViewDeclaration {
                        id: "original".into(),
                        role: ViewRole::Part(format!("catalogue-source-{index}")),
                        roots: vec![InputAnchor {
                            input_id: input.id.clone(),
                            source_revision: input.revision.clone(),
                        }],
                        axis: PartAxis::OriginalReference,
                        prepared_source: None,
                    }],
                    items: vec![DeclaredItem {
                        id: "explicitly-unclassified-item".into(),
                        slot: "explicitly-unclassified-slot".into(),
                        view_id: "original".into(),
                        interval: PartInterval::Full,
                        reverse: false,
                        body_start: 0,
                        body_end: input.molecule.sequence.len(),
                    }],
                    contexts: vec![],
                    prior_bindings: vec![],
                })
                .collect(),
            limits: Default::default(),
        });
        let result = assess_declared(
            &plan,
            &mut DeclarationBudget::new(64_000_000).unwrap(),
            &NativeContext::new(&[], &[], MAX_DECLARED_REVIEW_BYTES, None, &[], None),
        )
        .unwrap();
        let review = result.review.unwrap();
        review
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .unwrap();
        assert_eq!(review.profiles.len(), MAX_REVIEW_PROFILES);
        assert!(review.reviews.iter().take(MAX_REVIEW_PROFILES).all(|row| {
            matches!(row.state, DeclaredReviewState::Assessed(_))
                && row.outcome == ReviewOutcome::Violations
        }));
        assert!(result.witnesses.is_empty());
        assert!(serde_json::to_vec(&review).unwrap().len() <= MAX_DECLARED_REVIEW_BYTES);
        if count > MAX_REVIEW_PROFILES {
            assert_eq!(
                review.reviews.last().unwrap().outcome,
                ReviewOutcome::Unavailable
            );
        }
    }
}

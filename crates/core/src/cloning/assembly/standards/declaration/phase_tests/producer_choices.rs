//! Genuine selected native phase paths, not aliases for equal format or DNA.
use super::*;

fn alternatives() -> (DesignPlan, Molecule, Definition) {
    let (mut plan, target, mut definition) = fixture();
    let mut alternate_phase = definition.phases[0].clone();
    alternate_phase.id = "alternate-producer".into();
    definition.phases.push(alternate_phase);
    definition.phases[1].prior_requirements[0]
        .producers
        .push(ProducerRef::ThisDefinition {
            phase_id: "alternate-producer".into(),
            output_context_id: "cargo-output".into(),
        });
    let declaration = plan.standard.as_mut().unwrap();
    let mut alternate = declaration.reviews[1].clone();
    alternate.id = "alternate-review".into();
    alternate.phase_id = "alternate-producer".into();
    declaration.reviews.push(alternate);
    declaration.reviews[0].prior_bindings[0].producer_index = 1;
    declaration.reviews[0].prior_bindings[0].producer = ProducerBinding::Review {
        review_id: "alternate-review".into(),
    };
    repin(&mut plan, &definition);
    (plan, target, definition)
}

#[test]
fn indexed_native_manufacture_path_keeps_exact_phase_and_rejects_relabeling() {
    let (plan, target, definition) = alternatives();
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    let report = assess_captured(
        &plan,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    let row = &report.reviews[0];
    assert_eq!(row.outcome, ReviewOutcome::Conforms);
    assert_eq!(row.priors[0].producer_index, Some(1));
    assert_eq!(
        row.priors[0].producer_review_id.as_deref(),
        Some("alternate-review")
    );
    let selected = report.producer_for(row, &row.priors[0]).unwrap().unwrap();
    assert_eq!(selected.phase_id, "alternate-producer");
    assert_eq!(selected.output_context_id, "cargo-output");
    report
        .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
        .unwrap();

    // The same snapshot and DNA legitimately have two phase witnesses, but the
    // requested index must select its actual named path; no relabeling occurs.
    let mut wrong = plan.clone();
    wrong.standard.as_mut().unwrap().reviews[0].prior_bindings[0].producer_index = 0;
    let changed = engine::verify_with_ancestry(&wrong, &target);
    let refused = assess_captured(
        &wrong,
        &definition,
        &changed,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    assert_eq!(refused.reviews[0].outcome, ReviewOutcome::Unavailable);
    assert!(matches!(&refused.reviews[0].state,
        DeclaredReviewState::Unavailable { reasons } if reasons.iter().any(|r| r.kind == UnavailableKind::InvalidPriorBinding)));
    assert_eq!(
        changed.report.final_product().unwrap().sequence,
        target.sequence
    );

    let mut forged = report.clone();
    forged.reviews[0].priors[0].producer_index = Some(0);
    forged.review_revision = forged.identity().unwrap();
    assert!(
        forged
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .is_err()
    );
    let mut outside = report;
    outside.reviews[0].priors[0].producer_index = Some(3);
    outside.review_revision = outside.identity().unwrap();
    assert!(outside.validate_documentary().is_err());
}

#[test]
fn missing_native_binding_is_required_null_not_an_invented_first_choice() {
    let (mut plan, target, definition) = alternatives();
    plan.standard.as_mut().unwrap().reviews[0]
        .prior_bindings
        .clear();
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    let report = assess_captured(
        &plan,
        &definition,
        &evaluation,
        &mut DeclarationBudget::new(64_000_000).unwrap(),
    )
    .review
    .unwrap();
    let row = &report.reviews[0];
    assert_eq!(row.outcome, ReviewOutcome::Indeterminate);
    assert_eq!(row.priors[0].producer_index, None);
    assert_eq!(row.priors[0].producer_review_id, None);
    assert!(report.producer_for(row, &row.priors[0]).unwrap().is_none());
    report
        .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
        .unwrap();
    let json = serde_json::to_value(&row.priors[0]).unwrap();
    assert!(json["producer_index"].is_null());
    let mut omitted = json;
    omitted.as_object_mut().unwrap().remove("producer_index");
    assert!(serde_json::from_value::<PriorFinding>(omitted).is_err());
    let mut forged = report;
    forged.reviews[0].priors[0].producer_index = Some(0);
    forged.review_revision = forged.identity().unwrap();
    assert!(
        forged
            .validate_binding(&plan.revision(), plan.standard.as_ref().unwrap())
            .is_err()
    );
}

use super::*;
use crate::verification::{
    checks::{CheckVerdict, RuleId},
    engine,
    evidence::{Status, StepState},
};

fn manual_pcr() -> Workflow {
    let mut workflow = Workflow::new("Manual PCR".into());
    workflow.builder = None;
    workflow
        .capture(
            &source(731),
            "template".into(),
            "captured".into(),
            Some((25, 135)),
            false,
        )
        .unwrap();
    let operation = workflow
        .default_pcr(&workflow.components[0].id, false, "", "")
        .unwrap();
    workflow.plan.steps.push(operation);
    workflow
}

#[test]
fn workflow_only_reconstruction_has_no_comparison_target_or_positive_target_verdict() {
    let workflow = manual_pcr();
    let (plan, target) = workflow.request().unwrap();
    assert!(target.is_none());
    assert!(plan.target_revision.is_empty());
    let evaluation = engine::reconstruct_with_tracked(&plan);
    evaluation.report.validate_for_plan(&plan).unwrap();
    assert!(evaluation.report.target_revision.is_empty());
    assert_eq!(evaluation.report.status, Status::Incomplete);
    assert_eq!(evaluation.report.steps[0].state, StepState::Reconstructed);
    assert!(!evaluation.report.findings.iter().any(|finding| matches!(
        finding.rule,
        RuleId::TargetBinding | RuleId::TargetAgreement
    )));
    let assessment = workflow.assess(&plan, None, &evaluation.report);
    assert_eq!(assessment.status, AssessmentStatus::ProductCalculated);
    let product = assessment.product.unwrap();
    assert_eq!(
        product.sequence.as_str(),
        &source(731).sequence.as_str()[25..135]
    );
    let mut false_positive = evaluation.report.clone();
    false_positive.status = Status::ConsistentUnderAssumptions;
    assert!(false_positive.validate_documentary().is_err());
    let mut stale_binding = plan;
    stale_binding.target_revision = product.revision();
    let refused = engine::reconstruct(&stale_binding);
    assert_eq!(refused.status, Status::Invalid);
    assert!(refused.final_product().is_none());
}

#[test]
fn workflow_only_html_and_pdf_consume_one_fresh_reconstruction_each() {
    let workflow = manual_pcr();
    let fingerprint = workflow.fingerprint().unwrap();
    for format in [
        crate::output::workflow_protocol::Format::Html,
        crate::output::workflow_protocol::Format::Pdf,
    ] {
        engine::take_evaluation_count();
        let artifact =
            crate::output::workflow_protocol::export(&workflow, format, &fingerprint).unwrap();
        assert_eq!(engine::take_evaluation_count(), 1);
        assert!(!artifact.bytes.is_empty());
        if format == crate::output::workflow_protocol::Format::Html {
            let html = String::from_utf8(artifact.bytes).unwrap();
            assert!(html.contains("Manual PCR"));
            assert!(!html.contains("Calculation"));
        }
    }
}

#[test]
fn builder_verification_keeps_its_independent_target_binding() {
    let mut workflow = design(false, false);
    workflow.refresh_builder().unwrap();
    let (plan, target) = workflow.request().unwrap();
    let target = target.unwrap();
    let evaluation = engine::verify_with_tracked(&plan, &target);
    assert_eq!(evaluation.report.target_revision, target.revision());
    assert!(evaluation.report.findings.iter().any(|finding| {
        finding.rule == RuleId::TargetAgreement && finding.verdict == CheckVerdict::Pass
    }));
    let mut changed = target.clone();
    changed.sequence = collagene_model::Sequence::dna("ACGT").unwrap();
    let failed = engine::verify_with_tracked(&plan, &changed);
    assert_eq!(failed.report.status, Status::Invalid);
}

#[test]
fn workflow_prefix_inspection_reconstructs_material_without_a_comparison_target() {
    let workflow = manual_pcr();
    engine::take_target_comparison_count();
    let prefix =
        crate::planning::workflow::native_sources::PrefixReplay::new(&workflow, 1).unwrap();
    assert_eq!(
        prefix
            .reference(&Source::Step(0))
            .unwrap()
            .sequence
            .as_str(),
        &source(731).sequence.as_str()[25..135]
    );
    assert!(prefix.material(&Source::Step(0)).is_some());
    assert_eq!(engine::take_target_comparison_count(), 0);
}

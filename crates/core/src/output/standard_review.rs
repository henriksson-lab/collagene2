//! HTML/PDF render the same retained phase advice, bindings and prerequisite limits.
use crate::{
    cloning::assembly::standards::declaration::DeclaredReviewState, planning::plan::DesignPlan,
    verification::evidence::VerificationReport,
};
use collagene_model::Error;

pub(crate) fn lines(
    plan: &DesignPlan,
    verification: &VerificationReport,
) -> Result<Vec<String>, Error> {
    verification.validate_for_plan(plan)?;
    let Some(review) = &verification.standard_review else {
        return Ok(vec![]);
    };
    let mut lines = vec![
        "Declared assembly standards — advisory phase review".into(),
        review.scope.clone(),
        format!(
            "Plan {}; declaration {}; review {}; retained allowance {} bytes.",
            review.plan_revision,
            review.declaration_revision,
            review.review_revision,
            review.maximum_review_bytes
        ),
        format!(
            "Shared comparison allowance: requested {}; remaining before {}; charged {}; measured {}. Refusal reservations are not measured comparisons.",
            review.requested_limits.max_comparisons,
            review.shared_remaining_before,
            review.charged_comparisons(),
            review.observed_comparisons()
        ),
    ];
    for (review_index, row) in review.reviews.iter().enumerate() {
        lines.push(format!(
            "Review {}: {}. Native phase advice {:?}; execution order {}.",
            review_index + 1,
            row.id,
            row.outcome,
            row.execution_index + 1
        ));
        lines.push(format!("Effective comparison allowance {:?}; remaining before {}; charge {:?}; native projection lookup work {}.",
            row.effective_limits.as_ref().map(|limits| limits.max_comparisons),
            row.shared_remaining_before, row.charge, row.projection_work));
        match &row.state {
            DeclaredReviewState::Unavailable { reasons } => {
                lines.push(
                    "Phase advice unavailable; no format or prerequisite pass is established."
                        .into(),
                );
                for reason in reasons {
                    lines.push(format!(
                        "View {:?}: {:?}. {}",
                        reason.view_index.map(|i| i + 1),
                        reason.kind,
                        reason.message
                    ));
                }
            }
            DeclaredReviewState::Assessed(report) => {
                let profile = review.profile_for(report)?;
                lines.push(format!(
                    "Profile {} ({}) identity {}; phase {}; data revision {}; catalogue {} / {}.",
                    profile.name,
                    profile.profile_id,
                    profile.profile_identity,
                    report.assessment.phase_id,
                    profile.definition.revision,
                    profile.catalog_pin.edition,
                    profile.catalog_pin.content_hash
                ));
                lines.push(format!("Local sequence-format outcome {:?}; complete {}; observed violations {}, unknowns {}, advisories {}; budget hits {:?}. Native prerequisites are reported separately; this is not chemical or experimental acceptance.",
                    report.assessment.outcome, report.assessment.complete,
                    report.assessment.violations_observed, report.assessment.indeterminate_observed,
                    report.assessment.advisories_observed, report.assessment.budgets_hit));
                lines.push(report.assessment.scope.clone());
                lines.push(format!(
                    "Native request {}; local assessment {}; native report {}.",
                    report.context_revision,
                    report.assessment.request_revision,
                    report.report_revision
                ));
                for coordinate in &row.coordinates {
                    lines.push(format!(
                        "Declared view {}: {:?}.",
                        coordinate.view_id(),
                        coordinate
                    ));
                }
                for source in &report.sources {
                    lines.push(format!(
                        "Axis {}: exact view revision {}, {} calls, {:?}.",
                        source.id, source.revision, source.source_length, source.topology
                    ));
                }
                for (index, item) in report.assessment.input.items.iter().enumerate() {
                    lines.push(format!("Item {} ({}) slot {} on axis {}: start {}, length {}, reverse {}; explicit body [{}..{}).",
                        index + 1, item.id, item.slot, item.axis_id, item.interval.start,
                        item.interval.length, item.reverse, item.body_start, item.body_end));
                }
                for context in &report.assessment.input.contexts {
                    lines.push(format!("Context {} on axis {}: start {}, length {}, reverse {}; explicitly declared members {:?}.",
                        context.class_id, context.axis_id, context.interval.start, context.interval.length,
                        context.reverse, context.members));
                }
                for (index, finding) in report.assessment.findings.iter().enumerate() {
                    let mapped = review.map_finding(review_index, index)?;
                    if !mapped.is_empty() {
                        lines.push(format!(
                            "Actual declared-axis intervals (zero-based half-open): {mapped:?}."
                        ));
                    }
                    lines.push(format!(
                        "Item {:?}: {:?}; {:?}.",
                        finding.part_index.map(|i| i + 1),
                        finding.severity,
                        finding.kind
                    ));
                }
                lines.push(format!(
                    "Legal next declared roles {:?}; may finish {}; {}",
                    report.successors.allowed_slots,
                    report.successors.may_finish,
                    report.successors.scope
                ));
                lines.extend(profile.definition.limitations.iter().cloned());
                for source in &profile.definition.sources {
                    lines.push(format!("Source {}: {}; revision {}; locator {}; reviewed {}; rights {}; capture SHA256 {:?}; {}.",
                        source.id, source.url, source.revision, source.locator, source.reviewed_on,
                        source.source_license, source.upstream_sha256, source.snapshot_note));
                }
            }
        }
        for prior in &row.priors {
            let selected = match review.producer_for(row, prior)? {
                Some(path) => format!(
                    "Selected profile {} ({}), phase {}, output context {}",
                    path.profile_id, path.profile_identity, path.phase_id, path.output_context_id
                ),
                None => "No producer binding was supplied".into(),
            };
            lines.push(format!(
                "Native prerequisite {} for item {}: {:?}; producer index {:?}, producer review {:?}. {}. {}",
                prior.requirement_id,
                prior.consumer_item_id,
                prior.verdict,
                prior.producer_index,
                prior.producer_review_id,
                selected,
                prior.message
            ));
        }
    }
    Ok(lines)
}

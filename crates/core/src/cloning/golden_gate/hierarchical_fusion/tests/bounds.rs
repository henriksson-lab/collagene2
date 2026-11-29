use super::{super::*, fixtures::*};
use crate::planning::plan::{Operation, Source};
#[test]
fn global_evaluation_work_and_selection_limits_remain_explicit_and_atomic() {
    let (workspace, mut request, _) = fixture();
    request.reactions[1].weight = PositiveWeight::new(10, 1).unwrap();
    request.limits.max_native_evaluations = 3;
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(report.native_evaluations, 3);
    assert!(!report.eligibility_complete && !report.known_objective_complete);
    assert!(matches!(report.limit, Some(Stop::EvaluationLimit)));
    assert!(report.exact_pcr_work > 0 && report.cleavage_work > 0);
    let mut probe_only = request.clone();
    probe_only.limits.max_native_evaluations = 2;
    let refused = inspect(&workspace, &probe_only).unwrap();
    assert_eq!(refused.native_evaluations, 2);
    assert!(
        refused.candidates.is_empty(),
        "a private path probe never becomes selectable without its separately admitted canonical verification"
    );
    assert!(matches!(refused.limit, Some(Stop::EvaluationLimit)));
    let before = crate::encoding::bounded_json::hash(&request.plan).unwrap();
    let mut stale = report.candidates[0].selection.clone();
    stale.context_revision = "0".repeat(64);
    assert!(materialize(&workspace, &request, &stale).is_err());
    let mut changed = request.clone();
    changed.reactions[0].profile.profile_revision = "0".repeat(64);
    assert!(materialize(&workspace, &changed, &report.candidates[0].selection).is_err());
    let mut changed = request.clone();
    changed.inputs[0].event = event(&workspace, 1);
    assert!(revision(&workspace, &changed).is_err());
    let mut changed = request.clone();
    if let Operation::Pcr { template, .. } = &mut changed.plan.steps[0] {
        *template = Source::Input("b".into());
    }
    assert!(materialize(&workspace, &changed, &report.candidates[0].selection).is_err());
    assert_eq!(
        crate::encoding::bounded_json::hash(&request.plan).unwrap(),
        before
    );
    let mut forged = report.clone();
    forged.counters.feasible = usize::MAX;
    forged.report_revision.clear();
    forged.report_revision = crate::encoding::bounded_json::hash(&forged).unwrap();
    assert!(forged.validate_binding(&report.context_revision).is_err());
    let mut invalid = request;
    invalid.limits.max_candidates = usize::MAX;
    assert!(revision(&workspace, &invalid).is_err());
}

#[test]
fn shared_score_budget_refuses_before_matrix_work_and_unknown_is_not_serialized_infinity() {
    let (workspace, mut request, _) = fixture();
    request.limits.max_scoring_work = 1;
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(
        report.counters.scoring_work, 0,
        "the complete matrix operation must be admitted before its first lookup"
    );
    assert!(report.candidates.is_empty());
    assert!(matches!(report.limit, Some(Stop::ScoringWork)));
    assert!(!report.known_objective_complete);
    assert_eq!(
        serde_json::to_string(&Deficit::MeasuredZero).unwrap(),
        "\"MeasuredZero\""
    );
    assert_eq!(
        serde_json::to_string(&Deficit::Unknown).unwrap(),
        "\"Unknown\""
    );
    assert_eq!(
        PositiveWeight::new(10, 5).unwrap(),
        PositiveWeight {
            numerator: 2,
            denominator: 1
        }
    );
    assert!(
        PositiveWeight {
            numerator: 2,
            denominator: 2
        }
        .validate()
        .is_err()
    );
    assert!(PositiveWeight::new(0, 1).is_err());
    assert!(PositiveWeight::new(1, 0).is_err());
}

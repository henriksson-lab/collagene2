use super::{super::*, fixtures::*};
use crate::{
    chemistry::{
        methylation::MethylationState,
        tracked_duplex::{CleavageBudget, GenerationAssumptions},
    },
    cloning::assembly::standards::{self, declaration::*},
    material::lineage::InputEventBinding,
    planning::plan::{Operation, PlanInput, Source},
    verification::{engine, replay_budget::ReplayBudget},
};
use collagene_assembly_standards::profile::{PHYTOBRICK_2015_ID, SEVA_DEFAULT_CONTEXTS_ID};

fn profile(id: &str) -> ProfileRef {
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == id)
        .unwrap();
    ProfileRef {
        profile_id: profile.profile_id,
        profile_identity: profile.profile_identity,
    }
}
fn reviewed_cassette(request: &mut Request, first_stage: usize, include_transferred_call: bool) {
    let roots = ["a", "b", "d"]
        .into_iter()
        .map(|id| InputAnchor {
            input_id: id.into(),
            source_revision: request
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id)
                .unwrap()
                .revision
                .clone(),
        })
        .collect();
    let first_partner_base = usize::from(!include_transferred_call);
    request.plan.standard = Some(Declaration {
        reviews: vec![ReviewDeclaration {
            id: "actual first cassette body obligations".into(),
            profile: profile(PHYTOBRICK_2015_ID),
            phase_id: "declared-parts".into(),
            views: vec![ViewDeclaration {
                id: "reviewed native cassette".into(),
                role: ViewRole::Part("first cassette".into()),
                roots,
                axis: PartAxis::PreparedTop,
                prepared_source: Some(Source::Step(first_stage)),
            }],
            items: vec![
                DeclaredItem {
                    id: "first actual body".into(),
                    slot: "span-ggag-aatg".into(),
                    view_id: "reviewed native cassette".into(),
                    interval: PartInterval::Range {
                        start: 0,
                        length: A.len(),
                    },
                    reverse: false,
                    body_start: 0,
                    body_end: A.len(),
                },
                DeclaredItem {
                    id: "partner actual body".into(),
                    slot: "span-aatg-cgct".into(),
                    view_id: "reviewed native cassette".into(),
                    interval: PartInterval::Range {
                        start: A.len() + first_partner_base,
                        length: B.len() - first_partner_base,
                    },
                    reverse: false,
                    body_start: 0,
                    body_end: B.len() - first_partner_base,
                },
            ],
            contexts: Vec::new(),
            prior_bindings: Vec::new(),
        }],
        limits: DeclarationLimits::default(),
    });
}
#[test]
fn unchanged_authored_native_body_intervals_rebind_only_after_actual_source_call_proof() {
    let (workspace, mut request, stages) = fixture();
    request.reactions[1].weight = PositiveWeight::new(10, 1).unwrap();
    reviewed_cassette(&mut request, stages[0], false);
    let target =
        crate::planning::combinatorial::resolve_event(&workspace, &request.target).unwrap();
    let baseline = engine::verify(&request.plan, target);
    assert_eq!(
        baseline.standard_review.as_ref().unwrap().reviews[0].outcome,
        ReviewOutcome::Conforms
    );
    let report = inspect(&workspace, &request).unwrap();
    let best = &report.candidates[0];
    assert_eq!(best.selection.placements[0].shifts, vec![1, 0]);
    assert_eq!(best.rebound_bindings.len(), 1);
    assert_eq!(
        best.rebound_bindings[0].source_positions_checked,
        A.len() + B.len() - 1
    );
    let selected = materialize(&workspace, &request, &best.selection).unwrap();
    assert_eq!(
        selected.plan.standard, request.plan.standard,
        "explicit phase intervals/roots/profile/prior intent are unchanged"
    );
    assert_eq!(
        selected
            .verification
            .standard_review
            .as_ref()
            .unwrap()
            .reviews[0]
            .outcome,
        ReviewOutcome::Conforms
    );
    assert_eq!(selected.verification.status, baseline.status);
    assert_eq!(
        selected.verification.final_product().unwrap().sequence,
        baseline.final_product().unwrap().sequence
    );
    // Full B0 now comes from an added PCR tail, despite identical G lettering.
    // A format-only pass is insufficient to preserve that authored ancestry.
    reviewed_cassette(&mut request, stages[0], true);
    let guarded = inspect(&workspace, &request).unwrap();
    assert!(!guarded.known_objective_complete);
    assert!(guarded.diagnostics.iter().any(|diagnostic| matches!(
        diagnostic.kind,
        assessment::UnresolvedKind::DeclarationRebindRequired
    )));
    assert!(
        guarded
            .candidates
            .iter()
            .all(|candidate| candidate.selection.placements[0].shifts == vec![0, 0])
    );
}
pub(in crate::cloning::golden_gate) fn repeated_receiver(
    request: &mut Request,
    workspace: &crate::documents::workspace::Workspace,
) {
    let source =
        crate::planning::combinatorial::resolve_event(workspace, &event(workspace, 5)).unwrap();
    request.plan.inputs.push(PlanInput {
        id: "seva".into(),
        revision: source.revision(),
        molecule: source.clone(),
    });
    request.inputs.push(InputEventBinding {
        input_id: "seva".into(),
        event: event(workspace, 5),
    });
    request.plan = request
        .plan
        .clone()
        .inserted(
            0,
            Operation::DeclareSourceModifications {
                template: Source::Input("seva".into()),
                assumptions: GenerationAssumptions {
                    host: None,
                    dam: MethylationState::Unmodified,
                    dcm: MethylationState::Unmodified,
                    cpg: MethylationState::Unmodified,
                },
            },
        )
        .unwrap();
    for reaction in &mut request.reactions {
        reaction.assembly_step += 1;
    }
    for producer in &mut request.mutable_preparations {
        *producer += 1;
    }
    let rows = [
        ("cargo", 0, 144, 8),
        ("t0", 144, 127, 6),
        ("marker", 271, 1047, 8),
        ("orit", 1318, 256, 10),
        ("replication", 1574, 400, 8),
        ("t1", 1974, 120, 8),
    ];
    request.plan.standard = Some(Declaration {
        reviews: (0..42)
            .map(|index| ReviewDeclaration {
                id: format!("genuine independently declared receiver review {index}"),
                profile: profile(SEVA_DEFAULT_CONTEXTS_ID),
                phase_id: "jx560321-2-fixed-backbone-variable-cargo".into(),
                views: vec![ViewDeclaration {
                    id: "actual receiver".into(),
                    role: ViewRole::Part("actual native receiver".into()),
                    roots: vec![InputAnchor {
                        input_id: "seva".into(),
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
                        view_id: "actual receiver".into(),
                        interval: PartInterval::Range { start, length },
                        reverse: false,
                        body_start: leading,
                        body_end: length,
                    })
                    .collect(),
                contexts: vec![DeclaredContext {
                    class_id: "vector".into(),
                    view_id: "actual receiver".into(),
                    interval: PartInterval::Full,
                    reverse: false,
                    members: rows.iter().map(|row| row.0.into()).collect(),
                }],
                prior_bindings: Vec::new(),
            })
            .collect(),
        limits: DeclarationLimits::default(),
    });
    request.plan.standard.as_ref().unwrap().validate().unwrap();
}
#[test]
fn actual_builtin_capabilities_have_distinct_invocation_identity_and_monotonic_global_work() {
    let (workspace, mut request, _) = fixture();
    repeated_receiver(&mut request, &workspace);
    let target =
        crate::planning::combinatorial::resolve_event(&workspace, &request.target).unwrap();
    let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
    let mut scientific = ReplayBudget::shared_job(&mut cleavage);
    scientific.counterfactuals(5, 64 << 20).unwrap();
    let baseline = assessment::baseline(&request, target, &mut scientific).unwrap();
    assert!(
        baseline
            .report
            .standard_review
            .as_ref()
            .unwrap()
            .reviews
            .iter()
            .all(|row| row.outcome == ReviewOutcome::Conforms)
    );
    let trace = baseline.trace.as_ref().unwrap().as_ref().unwrap();
    assert!(
        trace.phase_witnesses().is_empty(),
        "baseline capabilities are dropped, not reused by another hypothesis"
    );
    let old = trace.step(0).unwrap().final_snapshot();
    let mut tokens = vec![old];
    for invocation in 1..5 {
        let evaluated = assessment::evaluate(&request.plan, target, &mut scientific, true).unwrap();
        let trace = evaluated.trace.as_ref().unwrap().as_ref().unwrap();
        assert_eq!(trace.phase_witnesses().len(), 42);
        let token = trace.step(0).unwrap().final_snapshot();
        for prior in &tokens {
            assert_ne!(token, *prior);
            assert!(
                trace.snapshot_length(*prior).is_none(),
                "released old receipts cannot alias this exact invocation"
            );
        }
        tokens.push(token);
        let usage = scientific.counterfactual_capture_usage().unwrap();
        assert_eq!(usage.witness_issues, 42 * (invocation + 1));
    }
    assert_eq!(scientific.counterfactual_evaluations(), 5);
    assert!(
        scientific
            .counterfactual_capture_usage()
            .unwrap()
            .witness_issues
            > 192
    );
    let spent = (scientific.pcr_used(), scientific.cleavage_used());
    assert!(assessment::evaluate(&request.plan, target, &mut scientific, true).is_err());
    assert_eq!(
        (scientific.pcr_used(), scientific.cleavage_used()),
        spent,
        "a refused invocation never resets spent native work"
    );
}

#[test]
fn actual_trace_copy_refusal_is_reported_without_resetting_or_recommending_a_candidate() {
    let (workspace, mut request, _) = fixture();
    repeated_receiver(&mut request, &workspace);
    request.limits.max_capture_work_bytes = 1;
    let report = inspect(&workspace, &request).unwrap();
    assert!(report.candidates.is_empty());
    assert_eq!(
        report.native_evaluations, 1,
        "only the baseline hypothesis may execute before the closed capture allowance"
    );
    assert_eq!(report.capture_work.model_bytes, 0);
    assert_eq!(report.capture_work.refused_budget_bytes, 1);
    assert!(matches!(report.limit, Some(Stop::CaptureWork)));
    assert!(!report.eligibility_complete && !report.known_objective_complete);
    assert!(report.diagnostics.iter().any(|diagnostic| matches!(
        diagnostic.kind,
        assessment::UnresolvedKind::CaptureWorkLimit
    )));
}

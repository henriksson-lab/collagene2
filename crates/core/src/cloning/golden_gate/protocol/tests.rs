use super::*;
use crate::{
    chemistry::tracked_duplex::CleavageBudget,
    cloning::golden_gate::hierarchical_fusion::tests::{
        declarations::repeated_receiver, fixtures::*,
    },
    material::{capsule, lineage::EventBinding, outputs, run::Selection as RunSelection},
    planning::plan::{DesignPlan, Operation, Source},
    verification::{
        engine,
        evidence::{Status, StepEvidence, StepReport},
        replay_budget::ReplayBudget,
    },
};

fn templates(plan: &DesignPlan, index: usize) -> &[Source] {
    match &plan.steps[index] {
        Operation::GoldenGate { templates, .. }
        | Operation::SelectedGoldenGate { templates, .. } => templates,
        _ => panic!("actual native GG"),
    }
}
fn assert_same_products(before: &engine::Evaluation, after: &engine::Evaluation) {
    assert_eq!(before.report.status, after.report.status);
    assert_eq!(before.report.steps.len(), after.report.steps.len());
    for (old, new) in before.report.steps.iter().zip(&after.report.steps) {
        assert_eq!(old.state, new.state);
        assert_eq!(old.product, new.product);
    }
    assert_eq!(before.tracked, after.tracked);
}
#[test]
fn actual_multistage_protocol_retains_intended_alternatives_and_exact_json_without_changing_material()
 {
    let (workspace, request, stages) = fixture();
    let target =
        crate::planning::combinatorial::resolve_event(&workspace, &request.target).unwrap();
    let baseline = engine::verify_with_tracked(&request.plan, target);
    assert_eq!(
        baseline.report.status,
        Status::ConsistentUnderAssumptions,
        "{:#?}",
        baseline.report
    );
    assert_eq!(
        baseline.report.final_product().unwrap().sequence.as_str(),
        format!("{A}{B}{A}{C}")
    );
    baseline.report.validate_for_plan(&request.plan).unwrap();
    for index in stages {
        let evidence = baseline
            .report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .unwrap()
            .golden_gate_protocol()
            .unwrap();
        let Evidence::Detailed(details) = evidence else {
            panic!("small real pools fit protocol bounds")
        };
        assert!(details.capture_complete);
        assert!(
            details.candidate_count > 1,
            "real self/subset/alternate orientation paths are not reduced to intended-only evidence"
        );
        let Operation::SelectedGoldenGate {
            candidate_index,
            directed_sequence_key,
            physical_sequence_key,
            ..
        } = &request.plan.steps[index]
        else {
            panic!("explicit actual path")
        };
        assert_eq!(details.accepted, Some(*candidate_index));
        let selected = details
            .candidates
            .iter()
            .find(|row| row.index == *candidate_index)
            .unwrap();
        assert_eq!(&selected.directed_sequence_key, directed_sequence_key);
        assert_eq!(&selected.physical_sequence_key, physical_sequence_key);
        assert_eq!(details.sources.len(), templates(&request.plan, index).len());
        let readable = evidence.protocol_lines().unwrap().join("\n");
        assert!(!readable.contains(&details.profile_revision));
        assert!(!readable.contains("zero based"));
        let json: serde_json::Value = serde_json::from_str(&evidence.json().unwrap()).unwrap();
        assert!(json["Detailed"]["candidates"][0].get("duplex").is_none());
        assert!(
            json["Detailed"]["fragments"][0].get("top").is_none(),
            "no candidate/fragment DNA is duplicated for protocol metadata"
        );
    }
    let html = crate::verification::output::export_protocol_html(&request.plan, target);
    assert!(html.contains("Golden Gate intended paths and alternatives"));
    assert!(html.contains("Intended product"));
    assert!(html.contains("Alternative 1"));
    let pdf = crate::output::pdf::export_protocol_pdf(&request.plan, target).unwrap();
    assert_eq!(pdf.status, baseline.report.status);
    for index in stages {
        let evidence = baseline
            .report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .unwrap()
            .golden_gate_protocol()
            .unwrap();
        let json = evidence.json().unwrap();
        assert!(
            pdf.bytes
                .windows(json.len())
                .any(|bytes| bytes == json.as_bytes()),
            "PDF embeds exact full retained compact evidence for step {}",
            index + 1
        );
        let name = format!("golden-gate-step-{:04}.json", index + 1);
        assert!(
            pdf.bytes
                .windows(name.len())
                .any(|bytes| bytes == name.as_bytes())
        );
    }
    // Real global copy refusal occurs only after native status/phase work. It
    // cannot withhold an otherwise valid product or rewrite its tracked state.
    let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
    let mut limited = ReplayBudget::shared_job(&mut cleavage);
    limited.counterfactuals(1, 1).unwrap();
    let _ = limited.begin_counterfactual().unwrap();
    let refused = engine::verify_with_tracked_scoped(&request.plan, target, &mut limited);
    assert_same_products(&baseline, &refused);
    assert!(limited.counterfactual_capture_limited());
    assert_eq!(
        limited
            .counterfactual_capture_usage()
            .unwrap()
            .documentary_bytes,
        0
    );
    assert!(
        refused
            .report
            .step_reports
            .iter()
            .filter_map(StepReport::golden_gate_protocol)
            .all(|evidence| matches!(
                evidence,
                Evidence::Limited {
                    reason: LimitReason::CaptureWork,
                    ..
                }
            ))
    );
    // Exact real serializer bound, including the outer current StepReport.
    for reason in [
        LimitReason::Budget,
        LimitReason::CaptureWork,
        LimitReason::Nested,
    ] {
        let floor = StepReport {
            step_index: 999,
            evidence: StepEvidence::GoldenGateProtocol(Evidence::Limited {
                candidates: Some(1000),
                accepted: Some(999),
                reason,
            }),
        };
        assert!(bounded_json::size(&floor, MAX_FLOOR_BYTES).unwrap() <= MAX_FLOOR_BYTES);
        let completion = baseline
            .report
            .findings
            .iter()
            .find(|finding| finding.rule == crate::verification::checks::RuleId::StepCompletion)
            .unwrap();
        assert!(
            bounded_json::size(&floor, MAX_FLOOR_BYTES).unwrap()
                + bounded_json::size(completion, 1024).unwrap()
                < 1024,
            "floor and actual mandatory completion fit the existing per-step reserve"
        );
    }
}

#[test]
fn unresolved_native_selection_and_partial_capture_never_become_absent_alternatives() {
    let (workspace, mut request, stages) = fixture();
    let target =
        crate::planning::combinatorial::resolve_event(&workspace, &request.target).unwrap();
    let mut fresh = engine::verify_with_tracked(&request.plan, target);
    let last = stages[2];
    let Evidence::Detailed(mut minimal) = fresh
        .report
        .step_reports
        .iter()
        .find(|entry| entry.step_index == last)
        .unwrap()
        .golden_gate_protocol()
        .unwrap()
        .clone()
    else {
        panic!("small full summary")
    };
    minimal
        .candidates
        .retain(|row| Some(row.index) == minimal.accepted);
    minimal.candidates_omitted = minimal.candidate_count - minimal.candidates.len();
    minimal.capture_complete = false;
    minimal.revision = minimal.identity().unwrap();
    let limit = bounded_json::size(&minimal, MAX_STEP_BYTES).unwrap() + 64;
    let pool = fresh.golden_gate.take().unwrap();
    let count = pool.candidates.len();
    let pending = Pending::from_pool(
        pool,
        templates(&request.plan, last),
        minimal.accepted,
        limit,
    )
    .unwrap();
    let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
    let mut budget = ReplayBudget::shared_job(&mut cleavage);
    let partial = pending
        .finish(templates(&request.plan, last), limit, &mut budget)
        .unwrap();
    assert!(partial.enumeration_complete && !partial.capture_complete);
    assert_eq!(partial.candidate_count, count);
    assert!(partial.candidates_omitted > 0);
    assert!(
        partial
            .candidates
            .iter()
            .any(|row| Some(row.index) == partial.accepted)
    );
    let mut tampered = partial.clone();
    tampered.accepted = Some(tampered.candidate_count);
    tampered.revision = tampered.identity().unwrap();
    assert!(tampered.validate_documentary().is_err());
    // Malformed keyed selections are rejected before that operation executes.
    // Earlier valid operations retain their independently reconstructed products.
    let mut malformed = request.plan.clone();
    if let Operation::SelectedGoldenGate {
        candidate_index,
        options,
        ..
    } = &mut malformed.steps[stages[0]]
    {
        *candidate_index = options.max_products;
    }
    let rejected = engine::verify_with_tracked(&malformed, target);
    assert_eq!(rejected.report.status, Status::Invalid);
    assert!(rejected.golden_gate.is_none());
    assert!(rejected.report.product(stages[0]).is_none());
    assert!(
        rejected.report.step_reports.iter().all(|entry| {
            entry.step_index != stages[0] || entry.golden_gate_protocol().is_none()
        })
    );
    assert_ne!(fresh.report.plan_revision, rejected.report.plan_revision);
    let original_producers = request.plan.producer_revisions().unwrap();
    let changed_producers = malformed.producer_revisions().unwrap();
    for index in 0..stages[0] {
        let expected = fresh.report.product(index).unwrap();
        let producer = original_producers
            .get(index)
            .and_then(Option::as_ref)
            .expect("valid upstream producer");
        assert_eq!(expected.metadata.get("producer_revision"), Some(producer));
        assert_eq!(original_producers[index], changed_producers[index]);
        // Changing a later consumer cannot change its ancestors' physical or
        // reference identity. The two complete reports remain separately bound.
        assert_eq!(rejected.report.product(index), Some(expected));
    }

    // An unselected raw reaction is an admitted inquiry. It really computes a
    // pool before the unavailable selector fails, so its alternatives survive.
    let Operation::SelectedGoldenGate {
        templates, options, ..
    } = &request.plan.steps[stages[0]]
    else {
        panic!("explicit selector")
    };
    request.plan.steps[stages[0]] = Operation::GoldenGate {
        templates: templates.clone(),
        candidate_index: options.max_products,
        options: options.clone(),
    };
    let refused = engine::verify_with_tracked(&request.plan, target);
    let evidence = refused
        .report
        .step_reports
        .iter()
        .find(|entry| entry.step_index == stages[0])
        .unwrap()
        .golden_gate_protocol()
        .unwrap();
    assert_eq!(evidence.accepted(), None);
    let Evidence::Detailed(details) = evidence else {
        panic!("fresh failed-step pool remains bounded evidence")
    };
    assert!(details.candidate_count > 0);
    assert_eq!(refused.report.product(stages[0]), None);
    assert!(matches!(
        refused.report.status,
        Status::Invalid | Status::Incomplete
    ));
    refused.report.validate_for_plan(&request.plan).unwrap();
}

#[test]
fn genuine_nested_saved_run_witnesses_and_outer_phase_outcomes_precede_documentary_copy_work() {
    use crate::cloning::assembly::standards::declaration::{InputAnchor, ReviewOutcome};
    use crate::planning::plan::PlanInput;
    let (workspace, mut request, _) = fixture();
    repeated_receiver(&mut request, &workspace);
    let committed = outputs::finalize(
        &workspace,
        &request.plan,
        request.target.clone(),
        request.inputs.clone(),
        &outputs::Options {
            name: "actual reviewed SEVA stock and independent three-stage GG".into(),
            show_prepared: true,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let product = &committed.receipt.run.products[0];
    let selection = RunSelection {
        run_id: committed.receipt.run.run_id.clone(),
        step_index: 0,
        event: EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        },
    };
    let origin = capsule::capsule(&committed.workspace, &selection).unwrap();
    let saved =
        crate::planning::combinatorial::resolve_event(&committed.workspace, &selection.event)
            .unwrap()
            .clone();
    let source = request
        .plan
        .inputs
        .iter_mut()
        .find(|input| input.id == "seva")
        .unwrap();
    *source = PlanInput {
        id: "seva".into(),
        revision: saved.revision(),
        molecule: saved.clone(),
    };
    request.plan.steps[0] = Operation::ReconstructRunProduct {
        template: Source::Input("seva".into()),
        origin,
    };
    for review in &mut request.plan.standard.as_mut().unwrap().reviews {
        review.views[0].roots = vec![InputAnchor {
            input_id: "seva".into(),
            source_revision: saved.revision(),
        }];
    }
    let target =
        crate::planning::combinatorial::resolve_event(&committed.workspace, &request.target)
            .unwrap();
    let evaluate = |maximum| {
        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut budget = ReplayBudget::shared_job(&mut cleavage);
        budget.counterfactuals(1, maximum).unwrap();
        let trace = budget.begin_counterfactual().unwrap();
        let result =
            engine::verify_with_tracked_ancestry_budget(&request.plan, target, &mut budget, trace);
        let usage = budget.counterfactual_capture_usage().unwrap();
        (result, usage)
    };
    let (baseline, used) = evaluate(64 << 20);
    assert_eq!(
        baseline.report.status,
        Status::ConsistentUnderAssumptions,
        "{:#?}",
        baseline.report
    );
    assert!(
        used.documentary_bytes > 0,
        "outer current-plan GG detail is copied after its phases"
    );
    let trace = baseline.trace.as_ref().unwrap().as_ref().unwrap();
    let imported = trace
        .phase_witnesses()
        .iter()
        .filter(|witness| !witness.source().scope.is_empty())
        .count();
    let local = trace
        .phase_witnesses()
        .iter()
        .filter(|witness| witness.source().scope.is_empty())
        .count();
    assert_eq!(
        (imported, local),
        (42, 42),
        "genuine same-pass nested capabilities and fresh outer capabilities are retained"
    );
    assert!(
        baseline
            .report
            .standard_review
            .as_ref()
            .unwrap()
            .reviews
            .iter()
            .all(|review| review.outcome == ReviewOutcome::Conforms)
    );
    let proof_only = used.model_bytes + used.phase_descriptor_bytes;
    let (limited, limited_used) = evaluate(proof_only);
    assert_same_products(&baseline, &limited);
    assert!(
        limited
            .report
            .standard_review
            .as_ref()
            .unwrap()
            .reviews
            .iter()
            .all(|review| review.outcome == ReviewOutcome::Conforms)
    );
    let trace = limited.trace.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(
        trace.phase_witnesses().len(),
        84,
        "optional nested documentary copies cannot deprive outer trace import or phase issuance"
    );
    assert_eq!(limited_used.documentary_bytes, 0);
    assert_eq!(limited_used.model_bytes, used.model_bytes);
    assert_eq!(
        limited_used.phase_descriptor_bytes,
        used.phase_descriptor_bytes
    );
    assert!(
        limited
            .report
            .step_reports
            .iter()
            .filter_map(StepReport::golden_gate_protocol)
            .all(|evidence| matches!(
                evidence,
                Evidence::Limited {
                    reason: LimitReason::CaptureWork,
                    ..
                }
            ))
    );
}

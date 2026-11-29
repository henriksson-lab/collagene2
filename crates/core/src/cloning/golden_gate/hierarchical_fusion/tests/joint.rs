use super::{super::*, fixtures::*};
use crate::{
    cloning::ligation::profiles,
    protocol::{
        execution::process_request,
        request::Request as WorkerRequest,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    },
    verification::{engine, evidence::Status},
};

fn rc(text: &str) -> String {
    collagene_model::Sequence::dna(text)
        .unwrap()
        .reverse_complement()
        .unwrap()
        .as_str()
        .into()
}
fn oracle(profile: &profiles::Profile, joining: &[&str], extras: &[&str]) -> f64 {
    // Independent arithmetic directly from exact published integer cells. No
    // production score/scope/objective helper determines this expected value.
    let mut physical = std::collections::BTreeSet::new();
    let mut pairs = std::collections::BTreeSet::new();
    for end in joining {
        let reverse = rc(end);
        physical.insert((*end).to_string());
        physical.insert(reverse.clone());
        pairs.insert((*end).to_string().min(reverse));
    }
    for extra in extras {
        physical.insert((*extra).to_string());
        physical.insert(rc(extra));
    }
    let mut result = 1.0;
    for end in pairs {
        let complement = rc(&end);
        assert_ne!(end, complement);
        let numerator = u128::from(profile.weight(&end, &complement).unwrap())
            + u128::from(profile.weight(&complement, &end).unwrap());
        let denominator: u128 = [&end, &complement]
            .into_iter()
            .flat_map(|from| physical.iter().map(move |to| (from, to)))
            .map(|(from, to)| u128::from(profile.weight(from, to).unwrap()))
            .sum();
        result *= numerator as f64 / denominator as f64;
    }
    result
}
#[test]
fn genuinely_coupled_three_reaction_optimum_cannot_be_built_from_independent_stage_top_one() {
    let (workspace, mut request, stages) = fixture();
    request.limits.max_candidates = 1;
    let profile = profiles::load(&request.reactions[0].profile).unwrap();
    let first = [
        oracle(&profile, &["GCTT", "AATG"], &["AAAG"]),
        oracle(&profile, &["CTTA", "AATG"], &["AAAG"]),
    ];
    let second = [
        oracle(&profile, &["GCTT", "AATG"], &["AAAC"]),
        oracle(&profile, &["CTTA", "AATG"], &["AAAC"]),
    ];
    assert!((first[0] - 625.0 / 653.0).abs() < 1e-14);
    assert!((first[1] - 677500.0 / 769887.0).abs() < 1e-14);
    assert!((second[0] - 243.0 / 248.0).abs() < 1e-14);
    assert_eq!(second[1], 1.0);
    assert!(first[0] > first[1]);
    assert!(second[1] > second[0]);
    // The one actual shared PCR cannot have both distinct literal reverse tails.
    // Local top-one choices (0,1) are physically inconsistent operation writes.
    assert_ne!("ATGCGGTCTCAAAGC", "ATGCGGTCTCATAAGC");
    let baseline = engine::verify(
        &request.plan,
        crate::planning::combinatorial::resolve_event(&workspace, &request.target).unwrap(),
    );
    assert_eq!(
        baseline.status,
        Status::ConsistentUnderAssumptions,
        "{baseline:#?}"
    );
    let context = revision(&workspace, &request).unwrap();
    let inquiry = WorkerRequest {
        id: 73,
        revision: context,
        job: AnalysisJob::InspectHierarchicalFusion {
            workspace: workspace.clone(),
            request: request.clone(),
        },
    };
    let reply = Response::decode(&process_request(&inquiry.encode().unwrap()).unwrap()).unwrap();
    assert_eq!(reply.id, 73);
    let AnalysisResult::HierarchicalFusion(equal) = reply.result else {
        panic!("Expected the native joint report over the current binary transport")
    };
    assert_eq!(equal.counters.states, 4);
    assert_eq!(
        equal.counters.feasible, 2,
        "off-diagonal shared-producer writes cannot enter verification"
    );
    assert_eq!(
        equal.native_evaluations, 5,
        "one baseline plus a native path probe and fresh canonical verification per feasible assignment"
    );
    assert!(equal.domain_complete && equal.eligibility_complete && equal.known_objective_complete);
    assert_eq!(equal.candidates.len(), 1);
    assert_eq!(
        equal.candidates[0].selection.placements[0].shifts,
        vec![0, 0]
    );
    assert_eq!(
        equal.candidates[0].selection.placements[1].shifts,
        vec![0, 0]
    );
    // Explicit engineering priority changes the minimax answer. It is NOT a
    // probability of a successful hierarchical experiment.
    request.reactions[1].weight = PositiveWeight::new(10, 1).unwrap();
    let ranked = inspect(&workspace, &request).unwrap();
    assert!(ranked.known_objective_complete);
    assert_eq!(ranked.counters.verified, 2);
    let candidate = &ranked.candidates[0];
    assert_eq!(candidate.selection.placements[0].shifts, vec![1, 0]);
    assert_eq!(candidate.selection.placements[1].shifts, vec![1, 0]);
    assert_eq!(candidate.selection.placements[2].shifts, vec![0, 0]);
    assert!(
        candidate.reactions[0]
            .scope
            .ends
            .iter()
            .any(|end| end.source_index == 2)
    );
    assert!(
        candidate.reactions[1]
            .scope
            .ends
            .iter()
            .any(|end| end.source_index == 2)
    );
    let context = revision(&workspace, &request).unwrap();
    let selection_pin = selection_revision(&context, &candidate.selection).unwrap();
    let materialization = WorkerRequest {
        id: 74,
        revision: selection_pin,
        job: AnalysisJob::MaterializeHierarchicalFusion {
            workspace: workspace.clone(),
            request: request.clone(),
            selection: candidate.selection.clone(),
        },
    };
    let reply =
        Response::decode(&process_request(&materialization.encode().unwrap()).unwrap()).unwrap();
    assert_eq!(reply.id, 74);
    let AnalysisResult::HierarchicalFusionMaterialized(selected) = reply.result else {
        panic!("Expected the exact materialized selection over the current binary transport")
    };
    selected.validate_request(&workspace, &request).unwrap();
    assert_eq!(selected.verification.status, baseline.status);
    assert_eq!(
        selected
            .verification
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}{A}{C}")
    );
    assert_eq!(
        selected
            .verification
            .product(stages[0])
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}")
    );
    assert_eq!(
        selected
            .verification
            .product(stages[1])
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{C}")
    );
    // Both live downstream PCRs still reference the actual earlier native steps.
    let sources: Vec<_> = selected
        .plan
        .steps
        .iter()
        .filter_map(|step| match step {
            crate::planning::plan::Operation::Pcr {
                template: crate::planning::plan::Source::Step(source),
                ..
            } => Some(*source),
            _ => None,
        })
        .collect();
    assert_eq!(sources, vec![stages[0], stages[1]]);
}

#[test]
fn separate_actual_pcr_steps_from_the_same_event_do_not_acquire_false_shared_end_coupling() {
    let (workspace, mut request, stages) = fixture();
    let insertion = stages[1];
    let duplicate_preparation = request.plan.steps[0].clone();
    request.plan = request
        .plan
        .clone()
        .inserted(insertion, duplicate_preparation)
        .unwrap();
    for reaction in &mut request.reactions {
        if reaction.assembly_step >= insertion {
            reaction.assembly_step += 1;
        }
    }
    for producer in &mut request.mutable_preparations {
        if *producer >= insertion {
            *producer += 1;
        }
    }
    request.mutable_preparations.push(insertion);
    let crate::planning::plan::Operation::SelectedGoldenGate { templates, .. } =
        &mut request.plan.steps[stages[1] + 1]
    else {
        panic!("actual second reaction shifted exactly once");
    };
    templates[0] = crate::planning::plan::Source::Step(insertion);
    request.limits.max_candidates = 1;
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(report.counters.states, 4);
    assert_eq!(report.counters.feasible, 4);
    assert_eq!(report.native_evaluations, 9);
    assert!(report.known_objective_complete);
    assert_eq!(
        report.candidates[0].selection.placements[0].shifts,
        vec![0, 0]
    );
    assert_eq!(
        report.candidates[0].selection.placements[1].shifts,
        vec![1, 0]
    );
    let selected = materialize(&workspace, &request, &report.candidates[0].selection).unwrap();
    assert_eq!(
        selected
            .verification
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{A}{B}{A}{C}")
    );
    let source = |step| match &selected.plan.steps[step] {
        crate::planning::plan::Operation::Pcr { template, .. } => template.clone(),
        _ => panic!("actual mutable PCR"),
    };
    assert_eq!(
        source(0),
        source(insertion),
        "same exact original source event is intentional"
    );
    let reverse = |step| match &selected.plan.steps[step] {
        crate::planning::plan::Operation::Pcr { reverse, .. } => reverse.ordered_sequence(),
        _ => panic!("actual mutable PCR"),
    };
    assert_ne!(
        reverse(0),
        reverse(insertion),
        "distinct prepared producers can choose different ends"
    );
}

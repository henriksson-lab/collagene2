//! Literal independent cut/path expectations through the actual plan executor.
use super::*;
use crate::{
    chemistry::{
        self,
        methylation::MethylationState,
        tracked_duplex::{CleavageBudget, GenerationAssumptions, TrackedDuplex},
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    verification::{self, evidence::PhysicalProcessingEvidence},
};
use collagene_model::{Molecule, Topology};
const SOURCE: &str = "AAAAGAATTCCCCCGGATCCAAAA";
const INTENDED: &str = "AATTCCCCCG";
const BOTTOM: &str = "GATCCGGGGG";
fn selection(ids: &[&str]) -> CatalogSelection {
    catalog::select(
        &catalog::builtin_catalog().unwrap(),
        &ids.iter().map(|id| (*id).to_owned()).collect::<Vec<_>>(),
    )
    .unwrap()
}
fn stage(ids: &[&str]) -> Stage {
    Stage {
        selection: selection(ids),
        conditions: None,
        after: Vec::new(),
    }
}
fn sequential() -> Request {
    Request {
        mode: Mode::AssumedComplete,
        stages: vec![stage(&["ecori"]), stage(&["ecori", "bamhi"])],
        selected_path: vec![1, 0],
        limits: Limits::default(),
    }
}
fn plan(source: &str, topology: Topology, request: Request) -> (DesignPlan, Molecule) {
    let source = Molecule::dna("Named source", source, topology).unwrap();
    let target = Molecule::dna("Independent middle fragment", INTENDED, Topology::Linear).unwrap();
    (
        DesignPlan {
            standard: None,
            name: "Literal staged restriction digest".into(),
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "source".into(),
                revision: source.revision(),
                molecule: source,
            }],
            steps: vec![Operation::StagedDigest {
                template: Source::Input("source".into()),
                request,
            }],
        },
        target,
    )
}
fn retained(report: &verification::evidence::VerificationReport) -> &Report {
    report
        .physical_processing_reports
        .iter()
        .find_map(|entry| match &entry.evidence {
            PhysicalProcessingEvidence::StagedDigest(report) => Some(report),
            _ => None,
        })
        .unwrap_or_else(|| panic!("staged pool missing: {report:?}"))
}
fn conditions(pairs: &[(&str, &str)]) -> ReactionConditions {
    ReactionConditions {
        schema_version: 2,
        formulations: pairs
            .iter()
            .map(|(enzyme, formulation)| conditions::ChosenFormulation {
                enzyme_id: (*enzyme).into(),
                formulation_id: Some((*formulation).into()),
            })
            .collect(),
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37000,
        incubation_minutes: 60,
        minimum_activity_percent: 75,
        activity_context: Some("NEB unit-assay relative activity".into()),
        temperature_context: Some("vendor recommended incubation".into()),
        setup: None,
    }
}
#[test]
fn simultaneous_and_sequential_digest_retain_the_full_pool_and_actual_staggered_strands() {
    let (plan, target) = plan(SOURCE, Topology::Linear, sequential());
    let evaluation = verification::engine::verify_with_tracked(&plan, &target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence.as_str(),
        INTENDED
    );
    let report = retained(&evaluation.report);
    report
        .validate_request(&plan.inputs[0].revision, &sequential())
        .unwrap();
    assert!(report.complete);
    assert_eq!(report.selected, Some(1));
    assert_eq!(report.products.len(), 3);
    assert_eq!(report.stages[0].parents.len(), 1);
    assert_eq!(report.stages[1].parents.len(), 2); // BOTH EcoRI fragments, no inferred purification
    assert_eq!(report.stages[1].carried_enzyme_ids, vec!["ecori"]);
    assert_eq!(report.products[1].state.duplex.top.as_str(), INTENDED);
    assert_eq!(report.products[1].state.duplex.bottom.as_str(), BOTTOM);
    assert_eq!(report.products[1].fragment.duplex.bottom_start, 4);
    assert_eq!(
        report
            .products
            .iter()
            .map(|p| p.state.duplex.top.len())
            .sum::<usize>(),
        24
    );
    assert_eq!(
        report
            .products
            .iter()
            .map(|p| p.state.duplex.bottom.len())
            .sum::<usize>(),
        24
    );
    let actual = evaluation.tracked[0].as_ref().unwrap();
    assert_eq!(actual.bottom.as_str(), BOTTOM);
    assert_eq!(actual.duplex.summary().unwrap().bottom_start, 4);
    let mut simultaneous = sequential();
    simultaneous.stages = vec![stage(&["ecori", "bamhi"])];
    simultaneous.selected_path = vec![1];
    let (one, target) = self::plan(SOURCE, Topology::Linear, simultaneous);
    let one = verification::engine::verify_with_tracked(&one, &target);
    let other = retained(&one.report);
    assert_eq!(
        report
            .products
            .iter()
            .map(|p| (&p.state.duplex.top, &p.state.duplex.bottom))
            .collect::<Vec<_>>(),
        other
            .products
            .iter()
            .map(|p| (&p.state.duplex.top, &p.state.duplex.bottom))
            .collect::<Vec<_>>()
    );
    assert_eq!(actual.top, one.tracked[0].as_ref().unwrap().top);
    assert_eq!(actual.bottom, one.tracked[0].as_ref().unwrap().bottom);
}
#[test]
fn discovery_and_unavailable_explicit_paths_never_choose_a_target_matching_fragment() {
    for path in [vec![], vec![1, 8]] {
        let mut request = sequential();
        request.selected_path = path;
        let (plan, target) = plan(SOURCE, Topology::Linear, request);
        let report = verification::engine::verify(&plan, &target);
        assert!(report.final_product().is_none());
        let evidence = retained(&report);
        assert!(evidence.complete);
        assert_eq!(evidence.products.len(), 3);
        assert!(evidence.selected.is_none());
    }
}
#[test]
fn inherited_enzyme_omission_and_changed_product_cannot_bypass_carryover() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let mut request = sequential();
    request.stages[1].selection = selection(&["bamhi"]);
    assert!(
        request
            .validate_for(&catalogue)
            .unwrap_err()
            .to_string()
            .contains("omitted")
    );
    let mut request = sequential();
    request.stages[0].conditions = Some(conditions(&[("ecori", "neb-r3101")]));
    request.stages[1].conditions = Some(conditions(&[
        ("ecori", "neb-r0101"),
        ("bamhi", "neb-r3136"),
    ]));
    assert!(
        request
            .validate_for(&catalogue)
            .unwrap_err()
            .to_string()
            .contains("formulation")
    );
}
#[test]
fn exact_heat_and_cited_cleanup_preserve_assays_paths_and_both_strands_in_human_exports() {
    let mut request = sequential();
    request.stages[0].conditions = Some(conditions(&[("ecori", "neb-r3101")]));
    request.stages[0].after=vec![
        Action::HeatInactivate {enzyme_id:"ecori".into(),instruction_index:0,temperature_milli_c:65000,minutes:20},
        Action::CleanupAndRebuffer {guidance_index:0,buffer:"rCutSmart".into(),assumption:"Complete the documented cleanup; retain all DNA </script><img src=x onerror=alert(1)>".into()},
    ];
    request.stages[1].selection = selection(&["bamhi"]);
    request.stages[1].conditions = Some(conditions(&[("bamhi", "neb-r3136")]));
    let (mut plan, target) = plan(SOURCE, Topology::Linear, request.clone());
    plan.inputs[0].molecule.name = "Source </script><img src=x onerror=alert(1)>".into();
    plan.inputs[0].revision = plan.inputs[0].molecule.revision();
    let native = verification::engine::verify(&plan, &target);
    assert_eq!(native.final_product().unwrap().sequence.as_str(), INTENDED);
    let report = retained(&native);
    assert!(report.stages[1].carried_enzyme_ids.is_empty());
    assert_eq!(report.stages[0].actions.len(), 2);
    assert!(!report.sources.is_empty());
    assert_eq!(
        report.stages[0]
            .conditions
            .as_ref()
            .unwrap()
            .options
            .temperature_milli_c,
        37000
    );
    let fasta = report.fasta().unwrap();
    assert!(fasta.contains(INTENDED));
    assert!(fasta.contains(BOTTOM));
    assert!(fasta.contains("bottom_5to3 selected path=2-1 topology=Linear"));
    let checked = verification::output::CheckedProtocol::new(&plan, &target);
    let html = checked.html();
    assert!(html.contains("65 °C"));
    assert!(html.contains("cleanup"));
    assert!(html.contains(INTENDED));
    assert!(html.contains(BOTTOM));
    assert!(!html.contains("</script><img"));
    assert!(html.contains("&lt;/script&gt;&lt;img"));
    let pdf = crate::output::pdf::export_protocol_pdf(&plan, &target).unwrap();
    assert!(pdf.bytes.starts_with(b"%PDF-"));
    assert!(
        pdf.bytes
            .windows(BOTTOM.len())
            .any(|bytes| bytes == BOTTOM.as_bytes())
    );
    let Action::HeatInactivate { minutes, .. } = &mut request.stages[0].after[0] else {
        panic!()
    };
    *minutes = 19;
    assert!(
        request
            .validate_for(&catalog::builtin_catalog().unwrap())
            .is_err()
    );
}
#[test]
fn circular_origin_cut_uses_the_same_native_strand_pool_without_rotating_by_target() {
    let mut request = sequential();
    request.selected_path = vec![0, 0];
    let (plan, target) = plan("AATTCCCCCGGATCCAAAAG", Topology::Circular, request);
    let evaluation = verification::engine::verify_with_ancestry(&plan, &target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence.as_str(),
        INTENDED
    );
    let report = retained(&evaluation.report);
    assert_eq!(report.stages[0].parents[0].products.len(), 1);
    assert_eq!(report.products.len(), 2);
    assert_eq!(report.products[0].fragment.source_top_start, 0);
    assert_eq!(report.products[0].state.duplex.bottom.as_str(), BOTTOM);
    assert!(evaluation.trace.unwrap().is_ok());
}
#[test]
fn checked_unknown_and_shared_work_or_pool_limits_withhold_all_selected_material() {
    let source = Molecule::dna("Unknown actual GATC", "AAGATCTT", Topology::Circular).unwrap();
    let unknown =
        TrackedDuplex::from_unknown_duplex(&chemistry::Duplex::from_molecule(&source).unwrap())
            .unwrap();
    let request = Request {
        mode: Mode::PositionalChecked,
        stages: vec![stage(&["dpni"])],
        selected_path: vec![0],
        limits: Limits::default(),
    };
    let mut budget = CleavageBudget::new(100_000).unwrap();
    let fresh = simulate(&source, unknown, &request, &mut budget).unwrap();
    assert!(!fresh.report.complete);
    assert!(fresh.selected.is_none());
    assert!(
        !fresh.report.stages[0].parents[0]
            .checked
            .as_ref()
            .unwrap()
            .products_determined
    );
    let source = Molecule::dna("Shared budget", SOURCE, Topology::Linear).unwrap();
    let actual = TrackedDuplex::exact_pcr(&source.sequence).unwrap();
    let mut request = sequential();
    request.limits.max_fragments = 2;
    let mut budget = CleavageBudget::new(100_000).unwrap();
    let limited = simulate(&source, actual.clone(), &request, &mut budget).unwrap();
    assert!(!limited.report.complete);
    assert!(limited.selected.is_none());
    let spent = budget.used();
    assert!(spent > 0);
    let mut tiny = CleavageBudget::new(1).unwrap();
    let limited = simulate(&source, actual, &sequential(), &mut tiny).unwrap();
    assert!(!limited.report.complete);
    assert!(limited.report.products.is_empty());
    assert!(tiny.used() > 0); // actual rejected work stays spent
}
#[test]
fn checked_stage_preserves_declared_unmodified_calls_and_rejects_retained_pool_tampering() {
    let mut request = sequential();
    request.mode = Mode::PositionalChecked;
    let (mut plan, target) = plan(SOURCE, Topology::Linear, request);
    let assumptions = GenerationAssumptions {
        host: None,
        dam: MethylationState::Unmodified,
        dcm: MethylationState::Unmodified,
        cpg: MethylationState::Unmodified,
    };
    let stage = plan.steps.pop().unwrap();
    plan.steps.push(Operation::DeclareSourceModifications {
        template: Source::Input("source".into()),
        assumptions,
    });
    let Operation::StagedDigest { request, .. } = stage else {
        panic!()
    };
    plan.steps.push(Operation::StagedDigest {
        template: Source::Step(0),
        request,
    });
    let evaluation = verification::engine::verify_with_tracked(&plan, &target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence.as_str(),
        INTENDED
    );
    let report = retained(&evaluation.report);
    assert!(report.complete);
    assert_eq!(
        evaluation.tracked[1]
            .as_ref()
            .unwrap()
            .summary()
            .unwrap()
            .unknown_eligible,
        0
    );
    // The terminal G→T substitution preserves lengths and A/C counts but
    // breaks an actual paired base. Summary-only validation used to miss it.
    let mut changed = report.clone();
    let selected = changed.selected.unwrap();
    changed.products[selected].state.duplex.bottom =
        collagene_model::Sequence::dna("GATCCGGGGT").unwrap();
    assert!(changed.validate_documentary().is_err());
    // Even a geometrically intact duplex cannot keep the old positional-state
    // hash after changing actual N6-adenine calls or generation declarations.
    let mut changed = report.clone();
    changed.products[selected]
        .state
        .top_modifications
        .n6a_default = crate::chemistry::tracked_duplex::CallState::Modified;
    assert!(changed.validate_documentary().is_err());
    let mut changed = report.clone();
    changed.products[selected]
        .state
        .duplex
        .nicks
        .push(chemistry::Nick {
            strand: chemistry::Strand::Top,
            position: 5,
            chemistry: chemistry::Terminus::CLEAVED,
        });
    assert!(changed.validate_documentary().is_err());
    let mut changed = report.clone();
    changed.stages[1].parents.pop();
    assert!(changed.validate_documentary().is_err());
    let mut changed = report.clone();
    changed.products[0].fragment.path = changed.products[1].fragment.path.clone();
    assert!(changed.validate_documentary().is_err());
    assert!(
        report
            .validate_request(&"0".repeat(64), &report.request)
            .is_err()
    );
}

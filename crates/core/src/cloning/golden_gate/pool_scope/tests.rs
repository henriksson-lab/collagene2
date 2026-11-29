use super::*;
use crate::{
    chemistry::tracked_duplex::{CleavageBudget, ModificationSpan},
    cloning::golden_gate::{self, GoldenGateOptions},
};
use collagene_model::{Molecule, Topology};

fn fixture() -> (Vec<Molecule>, Vec<TrackedDuplex>, GoldenGateOptions) {
    // First two parents have reciprocal AATG/GCTT joining ends. The third
    // parent contributes an independent TCGT/ACGA end class to the SAME tube.
    let sources = [
        ("AATG", "CCCC", "GCTT"),
        ("GCTT", "TTTT", "AATG"),
        ("TCGT", "AAAA", "TCGT"),
    ]
    .into_iter()
    .enumerate()
    .map(|(index, (left, body, right))| {
        Molecule::dna(
            format!("literal source {index}"),
            &format!("GGTCTCA{left}{body}{right}AGAGACC"),
            Topology::Linear,
        )
        .unwrap()
    })
    .collect::<Vec<_>>();
    let tracked = sources
        .iter()
        .map(|m| TrackedDuplex::exact_pcr(&m.sequence).unwrap())
        .collect();
    let options = GoldenGateOptions {
        max_products: 1000,
        max_fragments: 32,
        ..Default::default()
    };
    (sources, tracked, options)
}
fn actual_scope(
    sources: &[Molecule],
    tracked: &[TrackedDuplex],
    options: &GoldenGateOptions,
) -> (golden_gate::FreshGoldenGate, Scope) {
    let mut capture = Capture::new("0".repeat(64), [7], []).unwrap();
    let mut budget = CleavageBudget::new(100_000_000).unwrap();
    let fresh = golden_gate::simulate_native(
        sources,
        tracked,
        options,
        Some(0),
        &mut budget,
        capture.for_step(&"0".repeat(64), 7),
    )
    .unwrap();
    let scope = capture.scopes.remove(&7).unwrap().unwrap();
    (fresh, scope)
}
#[test]
fn same_native_pool_keeps_waste_ends_and_outside_assay_blunt_ends() {
    let (sources, tracked, options) = fixture();
    let (fresh, scope) = actual_scope(&sources, &tracked, &options);
    assert!(fresh.selected.is_some());
    assert_eq!(scope.ends.len(), fresh.report.fragments.len() * 2);
    assert!(
        scope
            .ends
            .iter()
            .any(|end| end.source_index == 2 && matches!(end.class, EndClass::AssayCompatible))
    );
    assert!(
        scope
            .ends
            .iter()
            .any(|end| matches!(end.class, EndClass::OutsideAssay)
                && end.end.polarity == Polarity::Blunt)
    );
    assert!(
        scope
            .scoring
            .physical_competitors
            .iter()
            .any(|end| end == "TCGT")
    );
    assert!(
        scope
            .scoring
            .physical_competitors
            .iter()
            .any(|end| end == "ACGA")
    );
    assert!(scope.unavailable.is_none());
    // Sequencing a path does not remove unused fragment competitors from a tube.
    assert!(
        fresh.report.candidates[0]
            .path
            .iter()
            .all(|part| fresh.report.fragments[part.fragment].source_index != 2)
    );
    assert_eq!(
        scope.scoring.intended_junctions.len(),
        fresh.report.candidates[0].path.len()
    );
}
#[test]
fn actual_modified_or_unknown_cohesive_call_is_not_assumed_assay_comparable() {
    let (sources, original, options) = fixture();
    let (baseline, baseline_scope) = actual_scope(&sources, &original, &options);
    assert!(baseline_scope.unavailable.is_none());
    for state in [CallState::Modified, CallState::Unknown] {
        let mut tracked = original.clone();
        // Source 0's first stored Top cohesive A is at literal source offset 7.
        // Its modification is outside the recognition motif and survives cutting.
        tracked[0].top_modifications.spans.push(ModificationSpan {
            chemical: Chemical::N6A,
            start: 7,
            end: 8,
            state,
        });
        tracked[0].validate().unwrap();
        let (fresh, scope) = actual_scope(&sources, &tracked, &options);
        assert!(matches!(
            scope.unavailable,
            Some(Unavailable::UnsupportedModification)
        ));
        assert!(
            scope
                .ends
                .iter()
                .flat_map(|end| &end.relevant_calls)
                .any(|call| call.chemical == Chemical::N6A && call.state == state)
        );
        assert_eq!(
            fresh.report.candidates[0].physical_sequence_key,
            baseline.report.candidates[0].physical_sequence_key
        );
        assert_eq!(
            fresh.report.candidates.len(),
            baseline.report.candidates.len()
        );
    }
}
#[test]
fn scope_capture_never_changes_native_search_and_ignores_other_plan_invocations() {
    let (sources, tracked, options) = fixture();
    let mut native_budget = CleavageBudget::new(100_000_000).unwrap();
    let baseline =
        golden_gate::simulate_tracked(&sources, &tracked, &options, Some(0), &mut native_budget)
            .unwrap();
    let (fresh, _) = actual_scope(&sources, &tracked, &options);
    assert_eq!(
        serde_json::to_value(baseline.report).unwrap(),
        serde_json::to_value(fresh.report).unwrap()
    );
    let mut capture = Capture::new("0".repeat(64), [7], []).unwrap();
    assert!(capture.for_step(&"1".repeat(64), 7).is_none());
    assert!(capture.for_step(&"0".repeat(64), 8).is_none());
    assert!(capture.scopes.is_empty());
}

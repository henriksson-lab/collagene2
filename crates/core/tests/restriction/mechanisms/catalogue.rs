use collagene_core::{
    chemistry::{
        Duplex, Terminus,
        methylation::Outcome,
        tracked_duplex::{self, CheckedDigestOptions, TrackedDuplex},
    },
    cloning::restriction::{catalog, inspection},
};
use collagene_model::{Molecule, Topology, restriction::Mechanism};
use std::collections::BTreeSet;

#[test]
fn current_neb_roster_is_complete_without_conflating_formulations_or_historical_stock() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let expected: BTreeSet<_> = include_str!("current_neb_product_ids.txt")
        .lines()
        .collect();
    assert_eq!(expected.len(), 266);
    let actual: BTreeSet<_> = catalogue
        .edition()
        .formulations
        .iter()
        .filter(|f| f.vendor == "New England Biolabs")
        .map(|f| f.product_code.as_str())
        .collect();
    assert_eq!(actual.len(), 267);
    assert_eq!(
        actual.difference(&expected).copied().collect::<Vec<_>>(),
        ["R0142"]
    );
    assert!(expected.is_subset(&actual));
    assert!(catalogue.edition().sources.len() > 128);
    assert!(catalogue.to_json().unwrap().len() <= 2 * 1024 * 1024);
    let ordinary = catalogue
        .edition()
        .formulations
        .iter()
        .find(|f| f.product_code == "R0539")
        .unwrap();
    let hf = catalogue
        .edition()
        .formulations
        .iter()
        .find(|f| f.product_code == "R3539")
        .unwrap();
    assert_eq!(ordinary.enzyme, hf.enzyme);
    let condition = catalog::catalog::Condition::BufferActivity {
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37_000,
    };
    match (
        catalogue.resolve(&ordinary.id, &condition, None).unwrap(),
        catalogue.resolve(&hf.id, &condition, None).unwrap(),
    ) {
        (
            catalog::catalog::Resolution::Known {
                value: catalog::catalog::FactValue::Percent(75),
                ..
            },
            catalog::catalog::Resolution::Known {
                value: catalog::catalog::FactValue::Percent(100),
                ..
            },
        ) => {}
        values => panic!("ordinary/HF activity facts must remain separate: {values:?}"),
    }
}

#[test]
fn nominal_both_sided_geometry_does_not_establish_cofactor_or_coupled_eligibility() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalogue, &["bcgi".into()]).unwrap();
    let source = Molecule::dna(
        "declared unmodified",
        "AAAAAAAAAAAAAAAAAAAACGAAAAAAATGCAAAAAAAAAAAAAAAAAAAA",
        Topology::Linear,
    )
    .unwrap();
    let tracked =
        TrackedDuplex::annealed_unmodified(&Duplex::from_molecule(&source).unwrap()).unwrap();
    let report = tracked_duplex::checked_digest(
        &tracked,
        &CheckedDigestOptions {
            selection: selection.clone(),
            max_comparisons: 100_000,
            max_sites: 100,
        },
    )
    .unwrap();
    assert_eq!(report.sites.len(), 1);
    assert_eq!(report.sites[0].cuts.len(), 2);
    assert_eq!(report.sites[0].outcome, Outcome::Unknown);
    assert!(!report.products_determined);
    assert!(report.fragments.is_empty());
    // This separate virtual pathway explicitly assumes prerequisite satisfaction.
    let enzymes = selection.assumed_cleavage_enzymes(&catalogue).unwrap();
    assert_eq!(
        collagene_core::chemistry::digest(&tracked.duplex, &enzymes)
            .unwrap()
            .len(),
        3
    );
}

#[test]
fn exact_catalogue_nicking_uses_native_checked_path_and_retains_real_groups() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalogue, &["ntbbvci".into()]).unwrap();
    let source =
        Molecule::dna("unmodified nick substrate", "AACCTCAGCTT", Topology::Linear).unwrap();
    let tracked =
        TrackedDuplex::annealed_unmodified(&Duplex::from_molecule(&source).unwrap()).unwrap();
    let report = tracked_duplex::checked_digest(
        &tracked,
        &CheckedDigestOptions {
            selection,
            max_comparisons: 100_000,
            max_sites: 100,
        },
    )
    .unwrap();
    assert!(report.products_determined);
    assert_eq!(report.fragments.len(), 1);
    assert_eq!(
        report.fragments[0].duplex.duplex.nicks[0].chemistry,
        Terminus::CLEAVED
    );
}

#[test]
fn variable_and_context_changing_products_stay_visible_without_fixed_pair_authority() {
    let catalogue = catalog::builtin_catalog().unwrap();
    for id in [
        "baei", "cspci", "bsmfi", "hphi", "nmeaiii", "bspcni", "nbbsmi", "ntcvipii", "mspji",
        "iceui",
    ] {
        let record = catalogue
            .edition()
            .enzymes
            .iter()
            .find(|e| e.id == id)
            .unwrap();
        assert!(
            matches!(record.mechanism, Mechanism::Unsupported(_)),
            "{id}"
        );
        assert!(record.mechanism.require_single_pair().is_err());
    }
    let selection = catalog::select(&catalogue, &["baei".into()]).unwrap();
    let enzymes = selection.recognition_enzymes(&catalogue).unwrap();
    let source = Molecule::dna(
        "no exemplar footprint",
        "AAAAAAAAAAAAAAAAAAAA",
        Topology::Linear,
    )
    .unwrap();
    let report = inspection::inspect("source", &source, &enzymes, &Default::default()).unwrap();
    assert!(report.scan_complete);
    assert!(report.sites.is_empty());
    assert!(!report.products_determined);
    assert!(report.fragments.is_empty());
}

#[test]
fn one_recognition_occurrence_has_two_explicit_selectable_breaks_without_first_pair_fallback() {
    use collagene_core::cloning::restriction::cut_selection::{self, Boundary, Choice};
    let catalogue = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalogue, &["bcgi".into()]).unwrap();
    let source = Molecule::dna(
        "actual conditional BcgI substrate",
        "AAAAAAAAAAAAAAAAAAAACGAAAAAAATGCAAAAAAAAAAAAAAAAAAAA",
        Topology::Linear,
    )
    .unwrap();
    let options = inspection::InspectionOptions::default();
    let batch =
        catalog::batch_revision(&catalogue, &selection, "source", &source, &options).unwrap();
    let choice = Choice {
        first: Boundary::Cut {
            site_index: 0,
            cut_index: 0,
        },
        second: Boundary::Cut {
            site_index: 0,
            cut_index: 1,
        },
        complement: false,
    };
    let result = cut_selection::preview(
        &catalogue, &selection, "source", &source, &options, &batch, &choice,
    )
    .unwrap();
    assert_eq!(result.inspection.inspection.sites.len(), 1);
    assert_eq!(result.inspection.inspection.sites[0].cuts.len(), 2);
    assert_eq!(result.product.product.fragment_index, 1);
    assert_eq!(
        result.product.product.molecule.sequence.as_str(),
        "AAAAAAAAAACGAAAAAAATGCAAAAAAAAAAAA"
    );
    let mut absent = choice;
    absent.second = Boundary::Cut {
        site_index: 0,
        cut_index: 2,
    };
    assert!(
        cut_selection::preview(
            &catalogue, &selection, "source", &source, &options, &batch, &absent
        )
        .is_err()
    );
}

#[test]
fn homing_exemplar_hits_are_lower_bounds_while_unknown_cut_geometry_keeps_full_nominal_coverage() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let homing = catalog::select(&catalogue, &["iscei".into()])
        .unwrap()
        .recognition_enzymes(&catalogue)
        .unwrap();
    for (literal, observed) in [("AAAAAAAAAAAA", 0), ("AATAGGGATAACAGGGTAATTT", 1)] {
        let source =
            Molecule::dna("literal exemplar observation", literal, Topology::Linear).unwrap();
        let report = inspection::inspect("source", &source, &homing, &Default::default()).unwrap();
        assert!(report.scan_complete);
        assert_eq!(report.sites.len(), observed);
        assert!(!report.recognition_coverage_complete());
        assert!(!report.products_determined);
    }
    let unknown_cut = catalog::select(&catalogue, &["pluti".into()])
        .unwrap()
        .recognition_enzymes(&catalogue)
        .unwrap();
    let source = Molecule::dna(
        "complete nominal footprint",
        "AAAAAGGCGCCAAAAA",
        Topology::Linear,
    )
    .unwrap();
    let report = inspection::inspect("source", &source, &unknown_cut, &Default::default()).unwrap();
    assert_eq!(report.sites.len(), 1);
    assert!(report.recognition_coverage_complete());
    assert!(!report.products_determined);
}

#[test]
fn conflicting_alwni_source_categories_remain_conflicted_without_an_arbitrary_override() {
    let catalogue = catalog::builtin_catalog().unwrap();
    let condition = catalog::catalog::Condition::Methylation {
        system: catalog::catalog::MethylationSystem::Dam,
    };
    assert!(matches!(
        catalogue.resolve("neb-r0514", &condition, None).unwrap(),
        catalog::catalog::Resolution::Conflict(_)
    ));
}

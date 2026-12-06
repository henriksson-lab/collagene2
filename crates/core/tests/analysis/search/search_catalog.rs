use collagene_core::sequence::search::{SearchKind, SearchMode, SearchOptions, search_document};
use collagene_model::{
    Molecule, Topology,
    restriction::{Cleavage, CutStrand, PairedBreak},
};

fn source(bases: &str, topology: Topology) -> Molecule {
    Molecule::dna("Catalog search", bases, topology).unwrap()
}
fn options(query: &str) -> SearchOptions {
    SearchOptions {
        query: query.into(),
        mode: SearchMode::Enzymes,
        ..Default::default()
    }
}

#[test]
fn enzyme_search_finds_asci_with_default_name_and_id_filters() {
    let molecule = source("AAAGGCGCGCCTTT", Topology::Linear);
    for selected in [vec![], vec!["AscI".into()], vec!["asci".into()]] {
        let mut options = options("AscI");
        options.enzymes = selected;
        let report = search_document(&molecule, &options).unwrap();
        report.validate().unwrap();
        assert!(report.complete);
        assert!(report.warnings.is_empty());
        assert_eq!(report.hits.len(), 1);
        let hit = &report.hits[0];
        assert_eq!(hit.kind, SearchKind::Enzyme);
        assert_eq!(hit.enzyme.as_deref(), Some("AscI"));
        assert_eq!((hit.parts[0].start, hit.parts[0].end), (3, 11));
        assert!(hit.certain);
        assert_eq!(
            hit.cuts[0].raw,
            Cleavage::Paired(PairedBreak { top: 5, bottom: 9 })
        );
        assert_eq!(hit.cuts[0].bounded, Some(hit.cuts[0].raw));
    }
    let mut all = options("AscI");
    all.mode = SearchMode::All;
    assert!(
        search_document(&molecule, &all)
            .unwrap()
            .hits
            .iter()
            .any(|hit| hit.enzyme.as_deref() == Some("AscI"))
    );
    let mut invalid = options("AscI");
    invalid.enzymes = vec!["not-an-enzyme".into()];
    assert!(search_document(&molecule, &invalid).is_err());
}

#[test]
fn enzyme_search_preserves_circular_reverse_and_signed_type_iis_cuts() {
    // AscI straddles zero: source[6..10] followed by source[0..4].
    let report =
        search_document(&source("CGCCAAGGCG", Topology::Circular), &options("AscI")).unwrap();
    report.validate().unwrap();
    assert_eq!(report.hits.len(), 1);
    let hit = &report.hits[0];
    assert_eq!(
        hit.parts
            .iter()
            .map(|part| (part.start, part.end))
            .collect::<Vec<_>>(),
        vec![(6, 10), (0, 4)]
    );
    assert_eq!(
        hit.cuts[0].raw,
        Cleavage::Paired(PairedBreak { top: 8, bottom: 12 })
    );
    assert_eq!(
        hit.cuts[0].bounded,
        Some(Cleavage::Paired(PairedBreak { top: 8, bottom: 2 }))
    );

    // AcuI is outside the former starter catalog. Its reverse-site cuts lie
    // upstream of this short linear substrate and must remain signed/missing.
    let molecule = source("AAACTTCAGAAA", Topology::Linear);
    let report = search_document(&molecule, &options("AcuI")).unwrap();
    report.validate().unwrap();
    assert_eq!(report.hits.len(), 1);
    assert!(report.hits[0].parts[0].reverse);
    assert_eq!(
        report.hits[0].cuts[0].raw,
        Cleavage::Paired(PairedBreak {
            top: -11,
            bottom: -13
        })
    );
    assert_eq!(report.hits[0].cuts[0].bounded, None);
    let mut forward_only = options("AcuI");
    forward_only.both_strands = false;
    assert!(
        search_document(&molecule, &forward_only)
            .unwrap()
            .hits
            .is_empty()
    );
}

#[test]
fn enzyme_search_retains_nicks_and_multiple_breaks_without_inventing_pairs() {
    let report = search_document(
        &source("GCTCTTCAAAAA", Topology::Linear),
        &options("Nt.BspQI"),
    )
    .unwrap();
    report.validate().unwrap();
    assert_eq!(report.hits.len(), 1);
    assert_eq!(report.hits[0].cuts.len(), 1);
    assert_eq!(
        report.hits[0].cuts[0].raw,
        Cleavage::Nick {
            strand: CutStrand::Top,
            boundary: 8
        }
    );

    let report =
        search_document(&source("CGAAAAAAATGC", Topology::Linear), &options("BcgI")).unwrap();
    report.validate().unwrap();
    assert_eq!(report.hits.len(), 1);
    assert_eq!(report.hits[0].cuts.len(), 2);
    assert_eq!(
        report.hits[0].cuts[0].raw,
        Cleavage::Paired(PairedBreak {
            top: -10,
            bottom: -12
        })
    );
    assert_eq!(
        report.hits[0].cuts[1].raw,
        Cleavage::Paired(PairedBreak {
            top: 24,
            bottom: 22
        })
    );
    assert!(report.hits[0].cuts.iter().all(|cut| cut.bounded.is_none()));
}

#[test]
fn enzyme_search_retains_unresolved_recognition_evidence_without_false_absence() {
    let report =
        search_document(&source("CAGCAGAAAA", Topology::Linear), &options("EcoP15I")).unwrap();
    report.validate().unwrap();
    assert!(!report.complete);
    assert_eq!(report.hits.len(), 1);
    assert!(report.hits[0].cuts.is_empty());
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("EcoP15I") && warning.contains("unresolved"))
    );
    assert!(
        !report
            .warnings
            .iter()
            .any(|warning| warning.contains("configured hit"))
    );

    let report = search_document(
        &source("TAGGGATAACAGGGTAAT", Topology::Linear),
        &options("I-SceI"),
    )
    .unwrap();
    report.validate().unwrap();
    assert!(!report.complete);
    assert_eq!(report.hits.len(), 1);
    assert!(!report.hits[0].certain);
    assert!(report.hits[0].cuts.is_empty());
    // Even a substrate shorter than the example cannot establish absence from
    // the unresolved recognition domain by searching that example alone.
    let report = search_document(&source("AAAA", Topology::Linear), &options("I-SceI")).unwrap();
    report.validate().unwrap();
    assert!(!report.complete);
    assert!(report.hits.is_empty());
    assert!(
        report
            .warnings
            .iter()
            .any(|warning| warning.contains("I-SceI"))
    );
}

#[test]
fn enzyme_search_charges_catalog_work_and_retains_hit_bounds() {
    let molecule = source("GGCGCGCCGGCGCGCCGGCGCGCC", Topology::Linear);
    let mut tiny = options("AscI");
    tiny.max_work = 2;
    for selected in [vec![], vec!["AscI".into()]] {
        tiny.enzymes = selected;
        let report = search_document(&molecule, &tiny).unwrap();
        report.validate().unwrap();
        assert!(!report.complete);
        assert_eq!(report.work, 2);
        assert!(report.hits.is_empty());
    }
    let mut limited = options("AscI");
    limited.max_hits = 1;
    let report = search_document(&molecule, &limited).unwrap();
    report.validate().unwrap();
    assert!(!report.complete);
    assert_eq!(report.hits.len(), 1);
    assert!(report.work <= limited.max_work);
    let mut exact = options("AscI");
    exact.max_hits = 1;
    let report = search_document(&source("GGCGCGCC", Topology::Linear), &exact).unwrap();
    assert!(
        report.complete,
        "Filling a result cap is not itself proof of omitted hits"
    );
    assert_eq!(report.hits.len(), 1);
}

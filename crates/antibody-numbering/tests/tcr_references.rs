//! Literal source-coordinate admissions, not receptor identity or activity tests.
use collagene_antibody_numbering::{
    Position, domain_candidates as d, domain_tracks as t,
    references::{self, Corpus},
    v_mapping::{self, Locus, ReferenceSelection},
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};

fn label(value: &str) -> Position {
    value.parse().unwrap()
}
fn selection(id: &str, locus: Locus) -> ReferenceSelection {
    ReferenceSelection {
        corpus: references::pin(id).unwrap(),
        loci: vec![locus],
    }
}
fn scoring() -> v_mapping::Scoring {
    v_mapping::Scoring {
        observed_reward: 5,
        frequency_bonus: 8,
        unseen_penalty: -6,
        gap_open: -12,
        gap_extend: -2,
        minimum_score: 300,
    }
}
#[test]
fn explicit_tcr_corpus_pins_preserve_taxonomy_source_loci_and_license() {
    for (id, taxon, v, j) in [
        (references::HUMAN_TCR_ID, "NCBITAXON:9606", 330, 87),
        (references::MOUSE_TCR_ID, "NCBITAXON:10090", 356, 65),
    ] {
        let pin = references::pin(id).unwrap();
        let corpus = references::load(&pin).unwrap();
        assert_eq!(corpus.taxonomy().taxonomy_id, taxon);
        assert_eq!(corpus.v_entries().len(), v);
        assert_eq!(corpus.j_entries().len(), j);
        assert_eq!(
            corpus.loci().unwrap(),
            [
                Locus::TcrAlpha,
                Locus::TcrBeta,
                Locus::TcrGamma,
                Locus::TcrDelta
            ]
        );
        let summary = corpus.summary().unwrap();
        assert_eq!(summary.license, "CC-BY-4.0");
        assert_eq!(
            summary.license_url,
            "https://creativecommons.org/licenses/by/4.0/"
        );
        assert!(
            corpus
                .sources()
                .iter()
                .all(|s| s.release_date == "2026-10-22")
        );
        let mut stale = pin.clone();
        stale.edition.push_str("-different");
        assert!(references::load(&stale).is_err());
        let mut forged = pin;
        let replacement = if &forged.content_hash[..1] == "0" {
            "1"
        } else {
            "0"
        };
        forged.content_hash.replace_range(..1, replacement);
        assert!(references::load(&forged).is_err());
    }
    assert!(
        selection(references::HUMAN_TCR_ID, Locus::Heavy)
            .validate()
            .is_err()
    );
    assert!(
        selection(references::MOUSE_IGH_ID, Locus::TcrBeta)
            .validate()
            .is_err()
    );
}
#[test]
fn mouse_extra_named_columns_are_not_raw_ordinal_labels_or_deleted_residues() {
    let corpus = references::load(&references::pin(references::MOUSE_TCR_ID).unwrap()).unwrap();
    let ordinary = corpus
        .v_entries()
        .iter()
        .find(|v| v.label == "TRAV13-4/DV7*01")
        .unwrap();
    assert_eq!(ordinary.alignment_labels.len(), 106);
    assert_eq!(ordinary.alignment_labels[8], label("8A"));
    assert_eq!(ordinary.alignment_labels[85], label("84A"));
    assert_eq!(ordinary.alignment_labels[23], label("23"));
    assert_eq!(ordinary.alignment_labels[41], label("41"));
    assert_eq!(ordinary.alignment_labels[105], label("104"));
    assert_eq!(&ordinary.aligned_nucleotides[69..72], "TGT");
    let extra8 = corpus
        .v_entries()
        .iter()
        .find(|v| v.label == "TRAV13D-3*02")
        .unwrap();
    assert_eq!(extra8.residue_at(&label("8A")), Some(b'P'));
    assert_eq!(&extra8.aligned_nucleotides[24..27], "CCC");
    let extra84 = corpus
        .v_entries()
        .iter()
        .find(|v| v.label == "TRAV4-4/DV10*01")
        .unwrap();
    assert_eq!(extra84.residue_at(&label("84A")), Some(b'R'));
    assert_eq!(&extra84.aligned_nucleotides[255..258], "CGG");
    let model = v_mapping::models(
        &selection(references::MOUSE_TCR_ID, Locus::TcrAlpha),
        &scoring(),
        &mut || false,
    )
    .unwrap()
    .remove(0);
    assert!(model.positions.contains(&label("8A")));
    assert!(model.positions.contains(&label("84A")));
    assert_eq!(t::imgt_region(&label("8A")).unwrap(), t::Region::Fr1);
    assert_eq!(t::imgt_region(&label("84A")).unwrap(), t::Region::Fr3);
}
#[test]
fn literal_j_phase_and_twelve_complete_codons_preserve_terminal_partial_base() {
    let human = references::load(&references::pin(references::HUMAN_TCR_ID).unwrap()).unwrap();
    let j = human
        .j_entries()
        .iter()
        .find(|j| j.label == "TRDJ1*01")
        .unwrap();
    assert_eq!(
        j.source_header.as_ref().unwrap(),
        "M20289|TRDJ1*01|Homo sapiens|F|J-REGION|51..101|51 nt|3| | | | |51+0=51| | |"
    );
    assert_eq!(j.provider_codon_frame, 3);
    assert_eq!(j.anchor_offset, 17);
    assert_eq!(j.fr4_protein, "FGKGTRVTVEP");
    assert_eq!(j.trailing_nucleotides, "A");
    let mouse = references::load(&references::pin(references::MOUSE_TCR_ID).unwrap()).unwrap();
    let j = mouse
        .j_entries()
        .iter()
        .find(|j| j.label == "TRAJ35*01")
        .unwrap();
    assert!(
        j.source_header
            .as_ref()
            .unwrap()
            .contains("Mus musculus_B10.D2-H2dm1")
    );
    assert_eq!(j.provider_codon_frame, 2);
    assert_eq!(j.anchor_offset, 28);
    assert_eq!(j.fr4_nucleotides, "TTTGGATCTGGCACAAAAGTCATTCCATGTCTACCA");
    assert_eq!(j.fr4_protein, "FGSGTKVIPCLP");
    assert_eq!(j.fr4_positions.last(), Some(&label("129")));
    assert_eq!(j.trailing_nucleotides, "T");
}
#[test]
fn tcr_source_policy_is_imgt_only_and_does_not_relabel_shared_v_or_mouse_strain() {
    let refs = selection(references::HUMAN_TCR_ID, Locus::TcrDelta);
    for numbering_scheme in [
        t::NumberingScheme::Kabat1991,
        t::NumberingScheme::Chothia1997,
        t::NumberingScheme::Martin2008,
    ] {
        assert!(
            t::Selection {
                numbering_scheme,
                region_definition: t::RegionDefinition::Imgt
            }
            .validate_for_references(&refs)
            .is_err()
        );
    }
    assert!(collagene_antibody_numbering::north::region(&Locus::TcrAlpha, &label("23")).is_err());
    let corpus = references::load(&refs.corpus).unwrap();
    let shared = corpus
        .v_entries()
        .iter()
        .filter(|v| v.label == "TRAV14/DV4*01")
        .map(|v| corpus.sources()[v.source].locus.as_str())
        .collect::<Vec<_>>();
    assert_eq!(shared, ["TRA", "TRD"]);
    let mouse = references::load(&references::pin(references::MOUSE_TCR_ID).unwrap()).unwrap();
    let js = mouse
        .j_entries()
        .iter()
        .filter(|j| mouse.sources()[j.source].locus == "TRD")
        .collect::<Vec<_>>();
    assert!(
        js.iter()
            .all(|j| !j.source_header.as_ref().unwrap().contains("C57BL/6J"))
    );
}
#[test]
fn conditional_tcr_pairing_retains_actual_fr4_129_and_respects_cancellation() {
    // Literal source-reference coding protein plus an authored junction and J tail;
    // the query is not constructed from a candidate or alignment result.
    let protein = "GQQVQQSPASLVLQEGENAELQCNFSSTATQLQWFYQRPGGSLVSLLYNPSGTKHTGRLTSTTVTKERRSSLHISSSQITDSGTYFCAA AFGSGTKVIPCLP".replace(' ',"");
    let source = Molecule {
        name: "conditional mouse TCR alpha".into(),
        sequence: Sequence::new(Alphabet::Protein, &protein).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let options = d::Options {
        references: selection(references::MOUSE_TCR_ID, Locus::TcrAlpha),
        v_scoring: scoring(),
        min_cdr3_residues: 2,
        max_cdr3_residues: 32,
        max_fr4_mismatches: 0,
    };
    let limits = d::Limits {
        v_mapping: v_mapping::Limits {
            max_cells: 2_000_000,
            max_endpoints_per_locus: 64,
            max_trace_states: 2_000_000,
        },
        max_scan_windows: 2_000_000,
        max_candidates: 64,
    };
    let report = d::find_candidates(&source, &options, &limits, &mut || false).unwrap();
    let candidate = report
        .candidates
        .iter()
        .find(|c| c.fr4.last().is_some_and(|r| r.position == label("129")))
        .unwrap();
    assert_eq!(
        candidate.fr4.iter().map(|r| r.residue).collect::<String>(),
        "FGSGTKVIPCLP"
    );
    assert_eq!(candidate.locus, Locus::TcrAlpha);
    assert!(d::find_candidates(&source, &options, &limits, &mut || true).is_err());
}
#[test]
fn current_corpus_fields_named_labels_and_requested_work_refuse_tampering() {
    let corpus = references::load(&references::pin(references::MOUSE_TCR_ID).unwrap()).unwrap();
    let mut value = serde_json::to_value(corpus).unwrap();
    value["v_entries"][0]
        .as_object_mut()
        .unwrap()
        .remove("source_header");
    assert!(serde_json::from_value::<Corpus>(value).is_err());
    let mut value = serde_json::to_value(corpus).unwrap();
    value["v_entries"][0]["alignment_labels"][8] =
        serde_json::json!({"number":9,"insertion":"None"});
    assert!(
        serde_json::from_value::<Corpus>(value)
            .unwrap()
            .revision()
            .is_err()
    );
    let mut value = serde_json::to_value(corpus).unwrap();
    value["j_entries"][0]["anchor_offset"] = usize::MAX.into();
    assert!(
        serde_json::from_value::<Corpus>(value)
            .unwrap()
            .revision()
            .is_err()
    );
}

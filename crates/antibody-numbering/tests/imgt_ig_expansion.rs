//! Independent pinned-source facts, not a second provider reader or classifier.
use collagene_antibody_numbering::{
    Position, domain_candidates as d, domain_tracks as t, references,
    v_mapping::{self as v, Locus, ReferenceSelection},
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
use serde_json::Value;

const ORACLE: &str = include_str!("../data/imgt-ig-202643-4/mouse-alpaca-rhesus-oracle.json");
const NAMED: &str = include_str!("../data/imgt-ig-202643-4/rhesus-named-column-facts.json");
fn s<'a>(value: &'a Value, key: &str) -> &'a str {
    value[key].as_str().unwrap()
}
fn label(value: &str) -> Position {
    value.parse().unwrap()
}
fn corpus(id: &str) -> &'static references::Corpus {
    references::load(&references::pin(id).unwrap()).unwrap()
}
fn reference_selection(id: &str, locus: Locus) -> ReferenceSelection {
    ReferenceSelection {
        corpus: references::pin(id).unwrap(),
        loci: vec![locus],
    }
}
fn scoring() -> v::Scoring {
    v::Scoring {
        observed_reward: 5,
        frequency_bonus: 8,
        unseen_penalty: -6,
        gap_open: -12,
        gap_extend: -2,
        minimum_score: 300,
    }
}
#[test]
fn all1464_primary_records_preserve_headers_named_coordinates_taxon_omissions_and_translation() {
    let facts: Value = serde_json::from_str(ORACLE).unwrap();
    let named: Value = serde_json::from_str(NAMED).unwrap();
    let records = facts["records"].as_array().unwrap();
    assert_eq!(records.len(), 1464);
    for (id, species, v_count, j_count) in [
        ("imgt-mouse-ig-202643-4", "Mus_musculus", 644, 21),
        ("imgt-alpaca-igh-202643-4", "Vicugna_pacos", 74, 6),
        ("imgt-rhesus-ig-202643-4", "Macaca_mulatta", 400, 22),
    ] {
        let corpus = corpus(id);
        assert_eq!(corpus.v_entries().len(), v_count);
        assert_eq!(corpus.j_entries().len(), j_count);
        let mut visited = 0usize;
        for fact in records.iter().filter(|row| s(row, "species") == species) {
            let group = s(fact, "group");
            let source = corpus
                .sources()
                .iter()
                .find(|source| source.url.ends_with(&format!("/{group}.fasta")))
                .unwrap();
            let capture = facts["source_captures"]
                .as_array()
                .unwrap()
                .iter()
                .find(|capture| s(capture, "file").ends_with(s(fact, "file")))
                .unwrap();
            assert_eq!(source.sha256, s(capture, "sha256"));
            let expected = s(fact, "allele_ref");
            if group.ends_with('V') {
                let actual = corpus
                    .v_entries()
                    .iter()
                    .find(|entry| entry.allele_ref == expected);
                if fact["prefix_source_policy_satisfied"] == true {
                    let actual = actual.expect(expected);
                    assert_eq!(
                        actual.source_header.as_deref(),
                        Some(s(fact, "original_header"))
                    );
                    assert_eq!(actual.aligned_nucleotides, s(fact, "aligned_nucleotides"));
                    assert_eq!(actual.aligned_protein, s(fact, "aligned_protein"));
                    let labels: Vec<Position> = if species == "Macaca_mulatta" {
                        serde_json::from_value(named["groups"][group]["ordered_labels"].clone())
                            .unwrap()
                    } else {
                        (1..=104).map(|number| label(&number.to_string())).collect()
                    };
                    assert_eq!(actual.alignment_labels, labels);
                    assert_eq!(actual.alignment_labels.last(), Some(&label("104")));
                    assert_eq!(actual.cdrs.len(), 2);
                    for (index, cdr) in actual.cdrs.iter().enumerate() {
                        assert_eq!(usize::from(cdr.kind), index + 1);
                        assert_eq!(
                            cdr.start,
                            fact["source_cdr_intervals_0_based"][index][0]
                                .as_u64()
                                .unwrap() as usize
                        );
                        assert_eq!(
                            cdr.end,
                            fact["source_cdr_intervals_0_based"][index][1]
                                .as_u64()
                                .unwrap() as usize
                        );
                    }
                } else {
                    assert!(actual.is_none(), "unsupported original {expected} admitted");
                    assert!(
                        source
                            .excluded
                            .iter()
                            .any(|entry| entry.allele_ref == expected),
                        "raw omission disappeared: {expected}"
                    );
                }
            } else {
                let actual = corpus
                    .j_entries()
                    .iter()
                    .find(|entry| entry.allele_ref == expected);
                if fact["tail_source_policy_satisfied"] == true {
                    let actual = actual.expect(expected);
                    assert_eq!(
                        actual.source_header.as_deref(),
                        Some(s(fact, "original_header"))
                    );
                    assert_eq!(
                        actual.anchor_offset,
                        fact["anchor_offset_nt"].as_u64().unwrap() as usize
                    );
                    assert_eq!(actual.fr4_nucleotides, s(fact, "fr4_nucleotides"));
                    assert_eq!(actual.fr4_protein, s(fact, "fr4_protein"));
                    assert_eq!(actual.trailing_nucleotides, s(fact, "trailing_partial"));
                    assert_eq!(actual.fr4_positions.len(), actual.fr4_protein.len());
                    assert_eq!(actual.fr4_positions.first(), Some(&label("118")));
                } else {
                    assert!(actual.is_none());
                    assert!(
                        source
                            .excluded
                            .iter()
                            .any(|entry| entry.allele_ref == expected)
                    );
                }
            }
            visited += 1;
        }
        assert_eq!(
            visited,
            corpus
                .sources()
                .iter()
                .map(|source| source.original_records)
                .sum::<usize>()
        );
    }
}

#[test]
fn exact_reference_corpora_never_substitute_provider_strain_taxon_or_vhh_identity() {
    let mouse = corpus("imgt-mouse-ig-202643-4");
    assert_ne!(
        mouse.pin().unwrap(),
        references::pin(references::MOUSE_IGH_ID).unwrap()
    );
    assert_ne!(
        mouse.pin().unwrap(),
        references::pin(references::MOUSE_IGL_ID).unwrap()
    );
    let kappa = mouse
        .v_entries()
        .iter()
        .find(|entry| entry.allele_ref == "IMGT:Mus_musculus:IGKV:M54906:IGKV10-94*01")
        .unwrap();
    assert!(
        kappa
            .source_header
            .as_ref()
            .unwrap()
            .contains("Mus musculus_A/J")
    );
    assert!(
        mouse
            .sources()
            .iter()
            .flat_map(|source| &source.excluded)
            .any(|entry| entry.allele_ref == "IMGT:Mus_musculus:IGKV:AF441461:IGKV10-94*01")
    );
    assert!(mouse.v_entries().iter().all(|entry| {
        !entry
            .source_header
            .as_ref()
            .unwrap()
            .contains("Mus spretus")
    }));
    let requested = reference_selection("imgt-mouse-ig-202643-4", Locus::Kappa);
    t::Selection {
        numbering_scheme: t::NumberingScheme::Kabat1991,
        region_definition: t::RegionDefinition::North2011,
    }
    .validate_for_references(&requested)
    .unwrap();
    assert!(
        t::Selection {
            numbering_scheme: t::NumberingScheme::AHo2001,
            region_definition: t::RegionDefinition::Imgt
        }
        .validate_for_references(&requested)
        .is_err()
    );
    let alpaca = corpus("imgt-alpaca-igh-202643-4");
    assert_eq!(alpaca.loci().unwrap(), vec![Locus::Heavy]);
    assert!(
        reference_selection("imgt-alpaca-igh-202643-4", Locus::Kappa)
            .validate()
            .is_err()
    );
    let original = alpaca
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGHV3-3*01")
        .unwrap();
    assert!(
        original
            .source_header
            .as_ref()
            .unwrap()
            .starts_with("AM773729|")
    );
    assert_ne!(
        references::pin("imgt-rhesus-ig-202643-4").unwrap(),
        references::pin(references::rhesus_lambda::ID).unwrap()
    );
}

#[test]
fn actual_rhesus_extra_calls_remain_source_facts_without_repairing_atypical_models() {
    let corpus = corpus("imgt-rhesus-ig-202643-4");
    let heavy = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGHV3-176*01")
        .unwrap();
    assert_eq!(heavy.residue_at(&label("15A")), Some(b'G'));
    assert_eq!(&heavy.aligned_nucleotides[45..48], "GGG");
    let atypical = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGHV3-162*01")
        .unwrap();
    assert_eq!(atypical.residue_at(&label("26A")), Some(b'A'));
    assert!(!atypical.non_cysteine_anchors.is_empty());
    let model = v::models(
        &reference_selection("imgt-rhesus-ig-202643-4", Locus::Heavy),
        &scoring(),
        &mut || false,
    )
    .unwrap()
    .remove(0);
    assert!(model.positions.contains(&label("15A")));
    assert!(!model.training_alleles.contains(&atypical.allele_ref));
    for (entry_name, position, expected) in [
        ("IGKV2-87*01", "20A", b'V'),
        ("IGLV4-17*01", "50A", b'S'),
        ("IGLV4-17*01", "50B", b'S'),
    ] {
        let entry = corpus
            .v_entries()
            .iter()
            .find(|entry| entry.label == entry_name)
            .unwrap();
        assert_eq!(entry.residue_at(&label(position)), Some(expected));
    }
}

#[test]
fn actual_mouse_kappa_alpaca_and_rhesus_prefixes_reach_source_bound_native_tracks() {
    // Literal primary source prefixes plus authored junctions/J tails; no native
    // candidate/model output is used to construct these sequences.
    for (id, locus, prefix, j_tail) in [
        (
            "imgt-mouse-ig-202643-4",
            Locus::Kappa,
            "DVVMTQTPLSLPVSLGDQASISCRSSQSLVHSNGNTYLHWYLQKPGQSPKLLIYKVSNRFSGVPDRFSGSGSGTDFTLKISRVEAEDLGVYFC",
            "FGGGTKLEIK",
        ),
        (
            "imgt-alpaca-igh-202643-4",
            Locus::Heavy,
            "QVQLVQPGAELRKPGALLKVSCKASGYTFTSYYIDWVRQAPGQGLGWVGRIDPEDGGTNYAQKFQGRVTLTADTSTSTAYVELSSLRSEDTAVCYC",
            "WGQGTLVTVSS",
        ),
        (
            "imgt-rhesus-ig-202643-4",
            Locus::Heavy,
            "EVQLVQSGAEVKKPGASVKISCKASGYTFTDYYLHWVRQAPGKGLEWMGRVDPEDGEAIHAQKFQDRVTITRDTSTDTAYMELSSLRSEDTAVYYC",
            "WGQGALVTVSS",
        ),
        (
            "imgt-rhesus-ig-202643-4",
            Locus::Kappa,
            "AIQMTQSPSSLSVSVGDGVTITCQASQGISNELAWYQQKPGNSPKLLIYKASNLQTGLASQFIGGGSGIDFTLTINNIQPDEVATYYC",
            "FGQGTKVEIK",
        ),
    ] {
        let sequence = format!("{prefix}ARDYGMDV{j_tail}");
        let source = Molecule {
            name: "Source-pinned germline reference with declared junction".into(),
            sequence: Sequence::new(Alphabet::Protein, &sequence).unwrap(),
            topology: Topology::Linear,
            features: vec![],
            metadata: Default::default(),
            original_genbank: None,
        };
        let options = d::Options {
            references: reference_selection(id, locus.clone()),
            v_scoring: scoring(),
            min_cdr3_residues: 2,
            max_cdr3_residues: 32,
            max_fr4_mismatches: 0,
        };
        let limits = d::Limits {
            v_mapping: v::Limits {
                max_cells: collagene_antibody_numbering::profile::MAX_CELLS,
                max_endpoints_per_locus: 64,
                max_trace_states: 2_000_000,
            },
            max_scan_windows: 2_000_000,
            max_candidates: 64,
        };
        let settings = t::Selection {
            numbering_scheme: t::NumberingScheme::Imgt,
            region_definition: t::RegionDefinition::Imgt,
        };
        let report = t::analyze(&source, &options, &limits, &settings, &mut || false).unwrap();
        report.validate_binding(&report.context_revision).unwrap();
        assert_eq!(
            report.evidence.options.references.corpus,
            references::pin(id).unwrap()
        );
        let track = report
            .tracks
            .iter()
            .find(|track| track.locus == locus && track.source_end == sequence.len())
            .expect(id);
        assert_eq!(
            track.residues.last().unwrap().source_index + 1,
            sequence.len()
        );
        assert!(
            track
                .residues
                .iter()
                .all(|row| row.residue as u8 == sequence.as_bytes()[row.source_index])
        );
        assert_eq!(
            track
                .residues
                .iter()
                .find(|row| row.source_index == prefix.len() + 8)
                .unwrap()
                .assignment
                .as_ref()
                .unwrap()
                .position,
            label("118")
        );
    }
}

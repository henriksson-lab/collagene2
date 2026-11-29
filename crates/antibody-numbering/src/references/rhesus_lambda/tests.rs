use super::*;
use crate::references::{self, Corpus};
use crate::v_mapping::{self, Locus, ReferenceSelection};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

const SOURCE: &[u8] = include_bytes!("../../../data/ogrdb-rhesus-iglvj-v2/source.json");
const FASTA: &str = include_str!("../../../data/ogrdb-rhesus-iglvj-v2/gapped.fasta");
const ORACLE: &str = include_str!("../../../data/ogrdb-rhesus-iglvj-v2/independent-oracle.json");
const LABELS: &str = include_str!("../../../data/ogrdb-rhesus-iglvj-v2/source-labels.json");

fn translate(dna: &str) -> String {
    // Ordinary code1; oracle translation was independently read from gc.prt.
    const CODE: &[u8] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    dna.as_bytes()
        .chunks_exact(3)
        .map(|codon| {
            let index = codon.iter().fold(0, |index, base| {
                index * 4 + b"TCAG".iter().position(|b| b == base).unwrap()
            });
            CODE[index] as char
        })
        .collect()
}

fn text<'a>(value: &'a Value, key: &str) -> &'a str {
    value[key].as_str().unwrap()
}

#[test]
fn rhesus_all_437_raw_records_match_independent_coordinates_translations_and_source_labels() {
    assert_eq!(SOURCE.len(), 1_723_482, "exact captured source byte length");
    let source: Value = serde_json::from_slice(SOURCE).unwrap();
    let alleles = source["GermlineSet"][0]["allele_descriptions"]
        .as_array()
        .unwrap();
    let oracle: Value = serde_json::from_str(ORACLE).unwrap();
    let expected = oracle["records"].as_array().unwrap();
    let labels: Value = serde_json::from_str(LABELS).unwrap();
    let label_rows = labels["records"].as_array().unwrap();
    let labels: BTreeMap<_, _> = label_rows
        .iter()
        .map(|row| (text(row, "allele_ref"), row))
        .collect();
    let by_ref: BTreeMap<_, _> = alleles
        .iter()
        .map(|row| (text(row, "allele_description_ref"), row))
        .collect();
    let mut fasta = BTreeMap::<&str, String>::new();
    let mut current = None;
    for line in FASTA.lines() {
        if let Some(label) = line.strip_prefix('>') {
            assert!(fasta.insert(label, String::new()).is_none());
            current = Some(label);
        } else {
            fasta.get_mut(current.unwrap()).unwrap().push_str(line);
        }
    }
    assert_eq!(alleles.len(), 437);
    assert_eq!(expected.len(), 437);
    assert_eq!(by_ref.len(), 437);
    assert_eq!(labels.len(), 437);
    assert_eq!(fasta.len(), 437);
    let mut classifications = BTreeMap::<(&str, &str), usize>::new();
    for fact in expected {
        let raw = by_ref[text(fact, "allele_ref")];
        let label = text(raw, "label");
        let coding = text(raw, "coding_sequence");
        let start = raw["gene_start"].as_u64().unwrap() as usize;
        let end = raw["gene_end"].as_u64().unwrap() as usize;
        assert_eq!(coding, &text(raw, "sequence")[start - 1..end]);
        assert_eq!(coding, fasta[label].replace('.', ""));
        assert_eq!(coding, text(fact, "coding_dna"));
        assert_eq!(raw["sequence"], fact["original_sequence"]);
        assert_eq!(raw["gene_start"], fact["gene_start"]);
        assert_eq!(raw["gene_end"], fact["gene_end"]);
        assert_eq!(raw["functional"], fact["api_functional"]);
        assert_eq!(raw["release_version"], fact["release_version"]);
        let web = labels[text(fact, "allele_ref")];
        assert_eq!(web["web_functionality"], fact["web_functionality"]);
        assert_eq!(web["api_functional"], raw["functional"]);
        assert_eq!(web["label"], raw["label"]);
        for phase in 0..3 {
            assert_eq!(
                translate(&coding[phase..]),
                fact["coding_translations"][phase].as_str().unwrap()
            );
        }
        let kind = text(raw, "sequence_type");
        *classifications
            .entry((kind, text(web, "web_functionality")))
            .or_default() += 1;
        if kind == "V" {
            let gapped = &fasta[label];
            let prefix = &gapped[..312];
            assert_eq!(prefix, text(fact, "aligned_nucleotides"));
            let protein: String = prefix
                .as_bytes()
                .chunks_exact(3)
                .map(|codon| {
                    if codon == b"..." {
                        '-'
                    } else {
                        translate(std::str::from_utf8(codon).unwrap())
                            .chars()
                            .next()
                            .unwrap()
                    }
                })
                .collect();
            assert_eq!(protein, text(fact, "aligned_protein"));
            for (index, (first, last)) in [(27, 38), (56, 65)].into_iter().enumerate() {
                let left = prefix[..(first - 1) * 3].replace('.', "").len();
                let right = prefix[..last * 3].replace('.', "").len();
                let d = &raw["v_gene_delineations"][0];
                assert_eq!(
                    d[format!("cdr{}_start", index + 1)].as_u64().unwrap(),
                    left as u64 + 1
                );
                assert_eq!(
                    d[format!("cdr{}_end", index + 1)].as_u64().unwrap(),
                    right as u64
                );
            }
        } else {
            assert_eq!(raw["j_codon_frame"], 2);
            assert_eq!(raw["j_cdr3_end"], 8);
            assert_eq!(translate(&coding[7..37]), text(fact, "fr4_protein"));
            assert_eq!(&coding[37..], "G");
        }
    }
    assert_eq!(classifications[&("V", "F")], 361);
    assert_eq!(classifications[&("V", "ORF")], 38);
    assert_eq!(classifications[&("V", "P")], 24);
    assert_eq!(classifications[&("J", "F")], 9);
    assert_eq!(classifications[&("J", "ORF")], 5);
}

#[test]
fn rhesus_compact_corpus_retains_398_v_14_j_and_precise_25_omissions_without_orf_function_claims() {
    let corpus = load().unwrap();
    let oracle: Value = serde_json::from_str(ORACLE).unwrap();
    let facts = oracle["records"].as_array().unwrap();
    let v: BTreeMap<_, _> = corpus
        .v_entries()
        .iter()
        .map(|entry| (entry.allele_ref.as_str(), entry))
        .collect();
    let j: BTreeMap<_, _> = corpus
        .j_entries()
        .iter()
        .map(|entry| (entry.allele_ref.as_str(), entry))
        .collect();
    let omitted: BTreeMap<_, _> = corpus.sources()[0]
        .excluded
        .iter()
        .map(|entry| (entry.allele_ref.as_str(), entry))
        .collect();
    assert_eq!((v.len(), j.len(), omitted.len()), (398, 14, 25));
    let mut admitted_orfs = 0;
    for fact in facts {
        let reference = text(fact, "allele_ref");
        let admitted = fact["admitted"].as_bool().unwrap();
        if !admitted {
            let exclusion = omitted[reference];
            assert!(!v.contains_key(reference) && !j.contains_key(reference));
            if fact["api_functional"] == false {
                assert!(exclusion.reason.contains("provider-functional-false"));
            } else {
                assert_eq!(text(fact, "label"), "IGLV13-RLBV*07");
                assert_eq!(text(fact, "web_functionality"), "ORF");
                assert!(exclusion.reason.contains("41=L"));
            }
            continue;
        }
        assert!(!omitted.contains_key(reference));
        if fact["web_functionality"] == "ORF" {
            admitted_orfs += 1;
        }
        if fact["sequence_type"] == "V" {
            let entry = v[reference];
            assert!(entry.source_header.is_none());
            assert_eq!(entry.source, 0);
            assert_eq!(entry.aligned_protein, text(fact, "aligned_protein"));
            assert_eq!(entry.aligned_nucleotides, text(fact, "aligned_nucleotides"));
            assert_eq!(serde_json::to_value(&entry.cdrs).unwrap(), fact["cdrs"]);
            assert_eq!(entry.alignment_labels.len(), 104);
            for (label, n) in entry.alignment_labels.iter().zip(1..=104) {
                assert_eq!(label, &crate::position(n));
            }
        } else {
            let entry = j[reference];
            assert!(entry.source_header.is_none());
            assert_eq!(entry.original_sequence, text(fact, "original_sequence"));
            assert_eq!(entry.fr4_protein, text(fact, "fr4_protein"));
            assert_eq!(entry.fr4_nucleotides, text(fact, "fr4_nucleotides"));
            assert_eq!(entry.trailing_nucleotides, "G");
            assert_eq!(entry.fr4_positions.len(), 10);
            assert_eq!(entry.fr4_positions.last(), Some(&crate::position(127)));
        }
    }
    assert_eq!(admitted_orfs, 42); //37 V +5 J; source categories do not imply activity.
    let j_alleles = corpus
        .j_entries()
        .iter()
        .map(|entry| &entry.allele_ref)
        .collect::<BTreeSet<_>>();
    let j_peptides = corpus
        .j_entries()
        .iter()
        .map(|entry| &entry.fr4_protein)
        .collect::<BTreeSet<_>>();
    assert_eq!(j_alleles.len(), 14);
    assert!(j_peptides.len() < j_alleles.len()); //Actual allele alternatives survive equal FR4.
    assert!(
        corpus
            .diagnostics()
            .unwrap()
            .iter()
            .any(|s| s.contains("F/ORF"))
    );
}

#[test]
fn rhesus_exact_corpus_pin_selects_all_398_alleles_and_refuses_stale_pin_or_cross_locus() {
    let corpus = load().unwrap();
    let pin = corpus.pin().unwrap();
    assert_eq!(references::load(&pin).unwrap().pin().unwrap(), pin);
    let selection = ReferenceSelection {
        corpus: pin.clone(),
        loci: vec![Locus::Lambda],
    };
    let models = v_mapping::models(
        &selection,
        &v_mapping::Scoring {
            observed_reward: 10,
            frequency_bonus: 1,
            unseen_penalty: -10,
            gap_open: -20,
            gap_extend: -1,
            minimum_score: 0,
        },
        &mut || false,
    )
    .unwrap();
    assert_eq!(models.len(), 1);
    assert_eq!(models[0].training_alleles.len(), 398);
    assert_eq!(models[0].corpus, pin);
    let wrong_locus = ReferenceSelection {
        corpus: pin.clone(),
        loci: vec![Locus::Heavy],
    };
    assert!(wrong_locus.validate().is_err());
    let mut stale = pin;
    stale.content_hash = "0".repeat(64);
    assert!(references::load(&stale).is_err());
}

#[test]
fn rhesus_current_ir_rejects_superseded_shape_missing_header_and_changed_source_geometry() {
    let mut value: Value = serde_json::from_slice(DATA).unwrap();
    value["version"] = 4.into();
    let old: Corpus = serde_json::from_value(value).unwrap();
    assert!(old.validate().is_err());
    let mut value: Value = serde_json::from_slice(DATA).unwrap();
    value["v_entries"][0]
        .as_object_mut()
        .unwrap()
        .remove("source_header");
    assert!(serde_json::from_value::<Corpus>(value).is_err());
    let mut changed = load().unwrap();
    changed.j_entries[0].gene_start += 1;
    assert!(changed.validate().is_err());
}

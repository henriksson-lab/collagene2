use super::*;
use crate::{references, v_mapping};
use serde_json::Value;
use std::collections::BTreeMap;

const ORACLE: &str = include_str!("../../../data/imgt-ig-202643-4/independent-oracle.json");
const RAT_GRID: &str = include_str!("../../../data/imgt-ig-202643-4/rat-grid-evidence.json");

fn raw(name: &str) -> &'static str {
    match name {
        "Rattus_norvegicus-IGHV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGHV.fasta")
        }
        "Rattus_norvegicus-IGHJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGHJ.fasta")
        }
        "Rattus_norvegicus-IGKV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGKV.fasta")
        }
        "Rattus_norvegicus-IGKJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGKJ.fasta")
        }
        "Rattus_norvegicus-IGLV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGLV.fasta")
        }
        "Rattus_norvegicus-IGLJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Rattus_norvegicus-IGLJ.fasta")
        }
        "Oryctolagus_cuniculus-IGHV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGHV.fasta")
        }
        "Oryctolagus_cuniculus-IGHJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGHJ.fasta")
        }
        "Oryctolagus_cuniculus-IGKV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGKV.fasta")
        }
        "Oryctolagus_cuniculus-IGKJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGKJ.fasta")
        }
        "Oryctolagus_cuniculus-IGLV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGLV.fasta")
        }
        "Oryctolagus_cuniculus-IGLJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Oryctolagus_cuniculus-IGLJ.fasta")
        }
        "Sus_scrofa-IGHV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGHV.fasta")
        }
        "Sus_scrofa-IGHJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGHJ.fasta")
        }
        "Sus_scrofa-IGKV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGKV.fasta")
        }
        "Sus_scrofa-IGKJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGKJ.fasta")
        }
        "Sus_scrofa-IGLV.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGLV.fasta")
        }
        "Sus_scrofa-IGLJ.fasta" => {
            include_str!("../../../data/imgt-ig-202643-4/raw/Sus_scrofa-IGLJ.fasta")
        }
        _ => panic!("unknown independent fixture source"),
    }
}
fn text<'a>(value: &'a Value, key: &str) -> &'a str {
    value[key].as_str().unwrap()
}
fn translate(dna: &str) -> String {
    const CODE: &[u8] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    dna.as_bytes()
        .chunks_exact(3)
        .map(|codon| {
            let mut index = 0;
            for base in codon {
                let Some(n) = b"TCAG".iter().position(|x| x == base) else {
                    return 'X';
                };
                index = index * 4 + n;
            }
            CODE[index] as char
        })
        .collect()
}

fn source_records(file: &str) -> BTreeMap<String, (String, String)> {
    raw(file)
        .split('>')
        .skip(1)
        .map(|block| {
            let mut lines = block.lines();
            let header = lines.next().unwrap().to_string();
            let label = header.split('|').nth(1).unwrap().to_string();
            let sequence = lines.collect::<String>().to_ascii_uppercase();
            (label, (header, sequence))
        })
        .collect()
}

#[test]
fn all_684_imgt_ig_records_match_independent_literal_headers_coordinates_and_translation() {
    let expected: Value = serde_json::from_str(ORACLE).unwrap();
    let records = expected["records"].as_array().unwrap();
    assert_eq!(records.len(), 684);
    // Parse each bounded exact file once, preserving every raw source record.
    let mut files = BTreeMap::new();
    for fact in records {
        files
            .entry(text(fact, "file"))
            .or_insert_with(|| source_records(text(fact, "file")));
    }
    let mut classifications = BTreeMap::<(&str, &str), usize>::new();
    for fact in records {
        let (header, sequence) = &files[text(fact, "file")][text(fact, "label")];
        assert_eq!(header, text(fact, "original_header"));
        assert_eq!(sequence, text(fact, "raw_sequence"));
        let fields = header.split('|').collect::<Vec<_>>();
        assert_eq!(fields[0], text(fact, "accession"));
        assert_eq!(fields[3], text(fact, "functionality"));
        let coding = sequence.replace('.', "");
        for phase in 0..3 {
            assert_eq!(
                translate(&coding[phase..]),
                fact["coding_translations"][phase].as_str().unwrap()
            );
        }
        *classifications
            .entry((text(fact, "dataset"), text(fact, "kind")))
            .or_default() += 1;
        if fact["kind"] == "V" {
            let labels = fact["alignment_labels"].as_array().unwrap();
            let prefix = &sequence[..sequence.len().min(labels.len() * 3)];
            assert_eq!(prefix, text(fact, "aligned_nucleotides"));
            let protein = prefix
                .as_bytes()
                .chunks(3)
                .map(|codon| {
                    if codon == b"..." {
                        '-'
                    } else if codon.len() < 3 {
                        'X'
                    } else {
                        translate(std::str::from_utf8(codon).unwrap())
                            .chars()
                            .next()
                            .unwrap()
                    }
                })
                .collect::<String>();
            assert_eq!(protein, text(fact, "aligned_protein"));
            if fact["dataset"] == "rat" && fact["locus"] == "IGL" {
                assert_eq!(fields[5].trim(), "");
                assert_eq!(fields[7].trim(), "");
                assert_eq!(fact["position1_cleavage_uncertain"], true);
                for point in fact["primary_register_positions"].as_array().unwrap() {
                    assert_eq!(
                        protein.as_bytes()[point["position"].as_u64().unwrap() as usize - 1]
                            as char,
                        text(point, "residue").chars().next().unwrap()
                    );
                }
            }
        } else {
            let phase = fields[7].parse::<usize>().unwrap() - 1;
            assert_eq!(
                translate(&sequence[phase..]),
                text(fact, "frame_translation")
            );
            if fact["retained"] == true {
                let start = fact["anchor_offset"].as_u64().unwrap() as usize;
                let length = fact["named_positions"].as_array().unwrap().len() * 3;
                assert_eq!(
                    &sequence[start..start + length],
                    text(fact, "fr4_nucleotides")
                );
                assert_eq!(
                    translate(&sequence[start..start + length]),
                    text(fact, "fr4_protein")
                );
                assert_eq!(&sequence[start + length..], text(fact, "terminal_partial"));
                assert_eq!(
                    text(fact, "fr4_protein")
                        .chars()
                        .next()
                        .unwrap()
                        .to_string(),
                    text(fact, "expected_anchor")
                );
            }
        }
    }
    for (key, v, j) in [("rat", 403, 15), ("rabbit", 148, 34), ("pig", 65, 19)] {
        assert_eq!(classifications[&(key, "V")], v);
        assert_eq!(classifications[&(key, "J")], j);
    }
}

#[test]
fn current_species_corpora_preserve_all_eligible_orf_p_facts_and_native_model_omissions() {
    let expected: Value = serde_json::from_str(ORACLE).unwrap();
    for (id, title, v_count, j_count, trained, omitted) in [
        (RAT_ID, "rat", 329, 12, [156, 141, 8], [17, 7, 0]),
        (RABBIT_ID, "rabbit", 134, 25, [42, 67, 25], [0, 0, 0]),
        (PIG_ID, "pig", 64, 19, [17, 22, 20], [0, 2, 3]),
    ] {
        let corpus = load(id).unwrap();
        let pin = corpus.pin().unwrap();
        assert_eq!(references::load(&pin).unwrap().pin().unwrap(), pin);
        assert_eq!(
            corpus.loci().unwrap(),
            vec![
                v_mapping::Locus::Heavy,
                v_mapping::Locus::Kappa,
                v_mapping::Locus::Lambda
            ]
        );
        assert_eq!(
            (corpus.v_entries().len(), corpus.j_entries().len()),
            (v_count, j_count)
        );
        let vs: BTreeMap<_, _> = corpus
            .v_entries()
            .iter()
            .map(|v| (v.allele_ref.as_str(), v))
            .collect();
        let js: BTreeMap<_, _> = corpus
            .j_entries()
            .iter()
            .map(|j| (j.allele_ref.as_str(), j))
            .collect();
        for fact in expected["records"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|fact| fact["dataset"] == title)
        {
            let reference = text(fact, "allele_ref");
            if fact["retained"] == false {
                let exclusion = corpus
                    .sources()
                    .iter()
                    .flat_map(|source| &source.excluded)
                    .find(|entry| entry.allele_ref == reference)
                    .unwrap();
                assert!(!vs.contains_key(reference) && !js.contains_key(reference));
                assert!(!exclusion.reason.trim().is_empty());
                continue;
            }
            if fact["kind"] == "V" {
                let entry = vs[reference];
                assert_eq!(
                    entry.source_header.as_deref(),
                    Some(text(fact, "original_header"))
                );
                assert_eq!(corpus.sources()[entry.source].locus, text(fact, "locus"));
                assert_eq!(entry.aligned_nucleotides, text(fact, "aligned_nucleotides"));
                assert_eq!(entry.aligned_protein, text(fact, "aligned_protein"));
                assert_eq!(serde_json::to_value(&entry.cdrs).unwrap(), fact["cdrs"]);
                assert_eq!(
                    serde_json::to_value(&entry.alignment_labels).unwrap(),
                    fact["alignment_labels"]
                );
            } else {
                let entry = js[reference];
                assert_eq!(
                    entry.source_header.as_deref(),
                    Some(text(fact, "original_header"))
                );
                assert_eq!(corpus.sources()[entry.source].locus, text(fact, "locus"));
                assert_eq!(
                    entry.anchor_offset,
                    fact["anchor_offset"].as_u64().unwrap() as usize
                );
                assert_eq!(entry.fr4_protein, text(fact, "fr4_protein"));
                assert_eq!(entry.trailing_nucleotides, text(fact, "terminal_partial"));
                assert_eq!(
                    entry.fr4_positions,
                    fact["named_positions"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|n| crate::position(n.as_u64().unwrap() as u16))
                        .collect::<Vec<_>>()
                );
            }
        }
        let models = v_mapping::models(
            &v_mapping::ReferenceSelection {
                corpus: pin.clone(),
                loci: corpus.loci().unwrap(),
            },
            &v_mapping::Scoring {
                observed_reward: 5,
                frequency_bonus: 8,
                unseen_penalty: -6,
                gap_open: -12,
                gap_extend: -2,
                minimum_score: 0,
            },
            &mut || false,
        )
        .unwrap();
        for model in models {
            let index = match model.locus {
                v_mapping::Locus::Heavy => 0,
                v_mapping::Locus::Kappa => 1,
                v_mapping::Locus::Lambda => 2,
                _ => panic!("unexpected locus"),
            };
            assert_eq!(model.training_alleles.len(), trained[index]);
            assert_eq!(model.omitted_alleles.len(), omitted[index]);
        }
        let mut stale = pin.clone();
        stale.content_hash = "0".repeat(64);
        assert!(references::load(&stale).is_err());
        let mut substituted = pin;
        substituted.id = if id == RAT_ID { PIG_ID } else { RAT_ID }.into();
        assert!(references::load(&substituted).is_err());
    }
}

#[test]
fn rat_actual_source_intervals_and_opposite_strands_match_primary_contigs_without_search() {
    let evidence: Value = serde_json::from_str(RAT_GRID).unwrap();
    let records = source_records("Rattus_norvegicus-IGLV.fasta");
    for (label, original, start, end, reverse, version) in [
        (
            "IGLV3S4*01",
            include_str!("../../../data/imgt-ig-202643-4/genomic/AC109901.embl"),
            137299,
            137595,
            true,
            "SV 5",
        ),
        (
            "IGLV3S5*01",
            include_str!("../../../data/imgt-ig-202643-4/genomic/AC109901.embl"),
            122770,
            123066,
            true,
            "SV 5",
        ),
        (
            "IGLV4S1*01",
            include_str!("../../../data/imgt-ig-202643-4/genomic/AC133058.embl"),
            133011,
            133299,
            false,
            "SV 3",
        ),
    ] {
        assert!(original.lines().next().unwrap().contains(version));
        let region = original.split_once("\nSQ   ").unwrap().1;
        let bases = region
            .lines()
            .skip(1)
            .take_while(|line| *line != "//")
            .flat_map(|line| line.chars().filter(char::is_ascii_alphabetic))
            .collect::<String>();
        let interval = collagene_model::Sequence::dna(&bases[start - 1..end]).unwrap();
        let oriented = if reverse {
            interval.reverse_complement().unwrap()
        } else {
            interval
        };
        assert_eq!(oriented.as_str(), records[label].1.replace('.', ""));
        let fact = evidence["records"]
            .as_array()
            .unwrap()
            .iter()
            .find(|fact| fact["allele"] == label)
            .unwrap();
        assert_eq!(
            fact["accession_interval_one_based_inclusive"],
            serde_json::json!([start, end])
        );
        assert_eq!(fact["primary_genomic_check"]["reverse"], reverse);
    }
}

#[test]
fn rat_literal_range_disagreement_and_partial_j_calls_remain_documentary_not_repaired() {
    let rat = load(RAT_ID).unwrap();
    let entry = rat
        .j_entries()
        .iter()
        .find(|entry| entry.label == "IGLJ3*01")
        .unwrap();
    assert!(
        entry
            .source_header
            .as_deref()
            .unwrap()
            .contains("178078..178117|38 nt")
    );
    assert_eq!((entry.gene_start, entry.gene_end), (1, 38));
    assert_eq!(entry.coding_nucleotides.len(), 38);
    assert_eq!(entry.fr4_protein, "FGGGTKLTVL");
    assert_eq!(entry.fr4_positions.last(), Some(&crate::position(127)));
    assert_eq!(entry.trailing_nucleotides, "G");
    let diagnostics = references::diagnostics(&rat.pin().unwrap()).unwrap();
    assert!(diagnostics.iter().any(|line| line.contains("spans40")));
    assert!(
        diagnostics
            .iter()
            .any(|line| line.contains("cleavage uncertain"))
    );
    let pig = load(PIG_ID).unwrap();
    let last = pig
        .j_entries()
        .iter()
        .find(|entry| entry.label == "IGLJ4*01")
        .unwrap();
    assert_eq!(last.trailing_nucleotides, "C");
    assert_eq!(last.fr4_positions.len(), 10);
    let first_lambda = rat
        .j_entries()
        .iter()
        .find(|entry| entry.label == "IGLJ1*01")
        .unwrap();
    assert_eq!(first_lambda.fr4_protein, entry.fr4_protein);
    assert_ne!(first_lambda.allele_ref, entry.allele_ref);
}

#[test]
fn actual_rat_named_insertions_cannot_be_relabelled_or_shorten_the_required_prefix() {
    let corpus = load(RAT_ID).unwrap();
    let source = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGHV1-11*01")
        .unwrap();
    assert_eq!(source.alignment_labels.len(), 106);
    assert_eq!(source.alignment_labels[32].to_string(), "32.1");
    assert_eq!(source.alignment_labels[103].to_string(), "102A");
    assert_eq!(source.alignment_labels[105].to_string(), "104");
    assert_eq!(source.aligned_protein.as_bytes()[105], b'C');
    let index = corpus
        .v_entries()
        .iter()
        .position(|entry| entry.allele_ref == source.allele_ref)
        .unwrap();
    let mut altered = serde_json::to_value(&corpus).unwrap();
    altered["v_entries"][index]["alignment_labels"][32]["insertion"] =
        serde_json::json!({"Decimal":2});
    let forged: Corpus = serde_json::from_value(altered).unwrap();
    assert!(forged.revision().is_err());
    let diagnostics = references::diagnostics(&references::pin(RABBIT_ID).unwrap()).unwrap();
    assert!(
        diagnostics
            .iter()
            .any(|note| note.contains("retained complete named104 prefixes")
                && note.contains("not full V-region"))
    );
}

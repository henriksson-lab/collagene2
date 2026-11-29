//! Exact C57BL/6J lambda-V and provider all-strain lambda-J curation.
//! Raw parsing is maintainer/test-only; the application loads one compact Corpus.
use super::{Capture, Join, check, input, j_segment, joins, translate, v_reference};
use crate::{
    Error, Result,
    references::{Corpus, Excluded, JReference, Source, SourcePolicy, Taxonomy},
};
use serde::Serialize;
pub const V_JSON_URL: &str =
    "https://ogrdb.airr-community.org/api_v2/germline/set/10090.C57BL.sl.6J%20IGLV.C57BL.sl.6J/1";
pub const J_JSON_URL: &str =
    "https://ogrdb.airr-community.org/api_v2/germline/set/10090.IGLJ%20%28all%20strains%29/1";
pub const V_SHA: &str = "6a669951a30c635beb84dc142e67222ad130d8bee4c4cad626ed87643ab8dd8d";
pub const V_GAPPED_SHA: &str = "487a1b335ffd369335059816a8b3d48b7eb01aefb6fcd618c8a223ebd8677e0a";
pub const J_SHA: &str = "75726a61815f14f10d9c8a7d1f2b172af5fcd4a61f873a8e9d52332a2064e652";
pub const J_GAPPED_SHA: &str = "32358f5a892dbc5d5789e06f94e3a2e13461b364a03ab410468f7640f284e1ab";
const V_JSON: &[u8] = include_bytes!("../../../data/ogrdb-mouse-c57bl6j-lambda-v1/v-source.json");
const V_FASTA: &[u8] = include_bytes!("../../../data/ogrdb-mouse-c57bl6j-lambda-v1/v-gapped.fasta");
const J_JSON: &[u8] = include_bytes!("../../../data/ogrdb-mouse-c57bl6j-lambda-v1/j-source.json");
const J_FASTA: &[u8] = include_bytes!("../../../data/ogrdb-mouse-c57bl6j-lambda-v1/j-gapped.fasta");
#[cfg(test)]
#[path = "lambda_tests.rs"]
mod tests;
#[derive(Clone, Debug, Serialize)]
pub struct ObservedJ {
    pub allele_ref: String,
    pub provider_functional: bool,
    pub provider_frame: u8,
    pub provider_anchor: usize,
    pub anchor_offset: usize,
    pub complete_translation: String,
    pub terminal_partial: String,
    pub admitted: bool,
    pub omission_reason: Option<String>,
}
pub struct Prepared {
    corpus: Corpus,
    joins: Vec<Join>,
    observations: Vec<ObservedJ>,
    captures: Vec<Capture>,
}
impl Prepared {
    pub fn new(v_json: &[u8], v_fasta: &[u8], j_json: &[u8], j_fasta: &[u8]) -> Result<Self> {
        if v_json.len() > input::MAX_JSON
            || j_json.len() > input::MAX_JSON
            || v_fasta.len() > input::MAX_FASTA
            || j_fasta.len() > input::MAX_FASTA
        {
            return Err(Error::Limit("mouse lambda source bytes"));
        }
        if v_json != V_JSON || v_fasta != V_FASTA || j_json != J_JSON || j_fasta != J_FASTA {
            return Err(Error::Binding);
        }
        let (v, vr) = input::decode(v_json, v_fasta, 3)?;
        let (j, jr) = input::decode(j_json, j_fasta, 7)?;
        check(
            v.germline_set_id == "OGRDB:G00012"
                && v.germline_set_ref == "OGRDB:C57BL/6J IGLV.1"
                && v.release_date == "2022-05-03T00:00:00"
                && v.species_subgroup.as_deref() == Some("C57BL/6J")
                && v.species_subgroup_type.as_deref() == Some("strain"),
            "exact C57BL/6J lambda V source",
        )?;
        check(
            j.germline_set_id == "OGRDB:G00055"
                && j.germline_set_ref == "OGRDB:IGLJ (all strains).1"
                && j.release_date == "2022-05-31T00:00:00"
                && j.species_subgroup.is_none()
                && j.species_subgroup_type.is_none(),
            "exact provider all-strain lambda J source",
        )?;
        let mut joined = vec![];
        let mut v_entries = vec![];
        let mut j_entries = vec![];
        let mut observations = vec![];
        let mut omitted = vec![];
        for (raw, records, count, kind) in
            [(&v, vr.as_slice(), 3, "V"), (&j, jr.as_slice(), 7, "J")]
        {
            check(
                input::version(&raw.release_version)? == 1
                    && raw.species.id == "NCBITAXON:10090"
                    && raw.species.label == "Mus musculus"
                    && raw.locus == "IGL",
                "mouse lambda exact taxonomy/locus/version",
            )?;
            for (index, gapped_index) in joins(raw, records, count)? {
                let a = &raw.allele_descriptions[index];
                let record = &records[gapped_index];
                check(
                    a.locus == "IGL"
                        && a.species.id == raw.species.id
                        && a.species.label == raw.species.label
                        && a.species_subgroup == raw.species_subgroup
                        && a.functional
                        && a.sequence_type == kind,
                    "lambda allele source association",
                )?;
                joined.push(Join {
                    allele_ref: a.allele_description_ref.clone(),
                    allele_id: a.allele_description_id.clone(),
                    provider_label: a.label.clone(),
                    gapped_label: record.label.clone(),
                    coding_dna_blake3: blake3::hash(a.coding_sequence.as_bytes())
                        .to_hex()
                        .to_string(),
                    sequence_type: kind.into(),
                    provider_functional: a.functional,
                });
                if kind == "V" {
                    let (entry, atypical) = v_reference(a, record)?;
                    check(atypical.is_empty(), "lambda V canonical observed anchors")?;
                    v_entries.push(entry);
                    continue;
                }
                // Raw frame is opaque. These exact source records declare Phe at
                // nucleotide8; no generic AIRR frame reinterpretation is performed.
                check(
                    a.j_codon_frame == Some(2) && a.j_cdr3_end == Some(8),
                    "lambda pinned opaque J fields",
                )?;
                let offset = 7;
                let remaining = a
                    .coding_sequence
                    .len()
                    .checked_sub(offset)
                    .ok_or(Error::Invalid("lambda J anchor bounds"))?;
                let complete = remaining / 3 * 3;
                let translated = translate(&a.coding_sequence[offset..offset + complete])?;
                let partial = a.coding_sequence[offset + complete..].to_string();
                let aa = translated.as_bytes();
                let admitted = aa.len() >= 4
                    && aa.len() <= 11
                    && aa[0] == b'F'
                    && aa[1] == b'G'
                    && aa[3] == b'G'
                    && !aa.contains(&b'*');
                check(
                    admitted == (a.allele_description_id != "OGRDB:A02514"),
                    "lambda exact admitted/omitted source inventory",
                )?;
                let reason = (!admitted)
                    .then(|| "provider-functional-without-canonical-J-FGxG-anchor".to_string());
                observations.push(ObservedJ {
                    allele_ref: a.allele_description_ref.clone(),
                    provider_functional: a.functional,
                    provider_frame: 2,
                    provider_anchor: 8,
                    anchor_offset: offset,
                    complete_translation: translated.clone(),
                    terminal_partial: partial.clone(),
                    admitted,
                    omission_reason: reason.clone(),
                });
                if !admitted {
                    check(
                        a.label == "IGLJ-UWMQ" && translated == "FSSNGLLYAG" && partial == "G",
                        "lambda omitted J observation",
                    )?;
                    omitted.push(Excluded {
                        allele_ref: a.allele_description_ref.clone(),
                        sequence_type: "J".into(),
                        reason: reason.unwrap(),
                    });
                    continue;
                }
                let (codons, tail) = if a.allele_description_id == "OGRDB:A02515" {
                    (11, "GA")
                } else {
                    (10, "G")
                };
                let segment = j_segment(a, b'F', codons, tail)?;
                j_entries.push(JReference {
                    source: 1,
                    allele_ref: segment.allele_ref,
                    allele_id: segment.allele_id,
                    label: segment.label,
                    release_version: segment.allele_release_version,
                    source_header: None,
                    original_sequence: segment.original_sequence,
                    coding_nucleotides: segment.coding_nucleotides,
                    gene_start: segment.gene_start,
                    gene_end: segment.gene_end,
                    provider_codon_frame: segment.provider_codon_frame,
                    provider_j_cdr3_end: segment.provider_j_cdr3_end,
                    anchor_offset: segment.anchor_offset,
                    fr4_nucleotides: segment.fr4_nucleotides,
                    fr4_protein: segment.fr4_protein,
                    fr4_positions: (118..118 + codons)
                        .map(|n| crate::position(n as u16))
                        .collect(),
                    trailing_nucleotides: segment.trailing_nucleotides,
                });
            }
        }
        v_entries.sort_by(|a, b| a.allele_ref.cmp(&b.allele_ref));
        j_entries.sort_by(|a, b| a.allele_ref.cmp(&b.allele_ref));
        joined.sort_by(|a, b| a.allele_ref.cmp(&b.allele_ref));
        observations.sort_by(|a, b| a.allele_ref.cmp(&b.allele_ref));
        let source =
            |raw: &input::RawSet, url: &str, sha: &str, v_count, j_count, excluded| Source {
                set_id: raw.germline_set_id.clone(),
                set_ref: raw.germline_set_ref.clone(),
                release_version: 1,
                release_date: raw.release_date.clone(),
                species: raw.species.label.clone(),
                taxonomy_id: raw.species.id.clone(),
                locus: raw.locus.clone(),
                author: raw.author.clone(),
                url: url.into(),
                sha256: sha.into(),
                original_records: raw.allele_descriptions.len(),
                v_records: v_count,
                j_records: j_count,
                excluded,
            };
        let corpus = Corpus {
            version: crate::references::CORPUS_VERSION,
            id: crate::references::MOUSE_IGL_ID.into(),
            edition: "IGLV1-IGLJ1".into(),
            taxonomy: Taxonomy { scientific_name: "Mus musculus".into(), taxonomy_id: "NCBITAXON:10090".into() },
            cohort: "Exact C57BL/6J IGLV plus provider all-strain IGLJ; not one strain-matched J repertoire".into(),
            source_policy: SourcePolicy::MousePinnedColumns {
                gapped_sha256: V_GAPPED_SHA.into(),
                v_label_evidence: crate::references::MOUSE_V_COLUMN_POLICY.into(),
                atypical_anchors: vec![],
                j_phase_policy: crate::references::LAMBDA_J_POLICY.into(),
            },
            license: "CC0-1.0".into(),
            license_url: "https://ogrdb.airr-community.org/render_page/licensing_statement.html"
                .into(),
            scope: "mouse-C57BL6J-IGLV-and-provider-all-strain-IGLJ".into(),
            j_label_rule: "IMGT-118-sequential-complete-J-codons".into(),
            sources: vec![
                source(&v, V_JSON_URL, V_SHA, 3, 0, vec![]),
                source(&j, J_JSON_URL, J_SHA, 0, 6, omitted),
            ],
            v_entries,
            j_entries,
        };
        corpus.validate()?;
        let captures = [(V_JSON_URL,V_SHA,"2026-11-29T11:01:58.257369+00:00",V_JSON), ("https://ogrdb.airr-community.org/api_v2/germline/set/10090.C57BL.sl.6J%20IGLV.C57BL.sl.6J/1/gapped",V_GAPPED_SHA,"2026-11-29T11:01:58.824960+00:00",V_FASTA), (J_JSON_URL,J_SHA,"2026-11-29T11:01:59.419573+00:00",J_JSON), ("https://ogrdb.airr-community.org/api_v2/germline/set/10090.IGLJ%20%28all%20strains%29/1/gapped",J_GAPPED_SHA,"2026-11-29T11:01:59.971620+00:00",J_FASTA)].into_iter().map(|(url,sha,retrieved,bytes)| Capture { url: url.into(), retrieved_at_utc: retrieved.into(), bytes: bytes.len(), sha256: sha.into(), blake3: blake3::hash(bytes).to_hex().to_string() }).collect();
        Ok(Self {
            corpus,
            joins: joined,
            observations,
            captures,
        })
    }
    pub fn runtime_corpus(&self) -> Result<Corpus> {
        self.corpus.validate()?;
        Ok(self.corpus.clone())
    }
    pub fn observations(&self) -> &[ObservedJ] {
        &self.observations
    }
    pub fn joins(&self) -> &[Join] {
        &self.joins
    }
    pub fn captures(&self) -> &[Capture] {
        &self.captures
    }
}

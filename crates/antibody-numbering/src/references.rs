//! Version-pinned, source-licensed V-prefix and J/FR4 immune-receptor facts.
//! These are germline reference facts, not complete rearranged domains, trained
//! classification profiles, species predictions or automatic numbering results.
use super::*;
use collagene_model::PROTEIN_RESIDUES;
use std::collections::BTreeSet;
pub const REFERENCE_ENGINE: &str = "antibody-reference-corpus-5";
#[cfg(all(not(target_arch = "wasm32"), any(test, feature = "reference-curation")))]
pub mod mouse_c57bl6;
pub const CORPUS_VERSION: u16 = 5;
pub const MAX_CORPUS_BYTES: usize = 4 * 1024 * 1024;
pub const MAX_V_COLUMNS: usize = 128;
/// The pinned full mouse IGHV source has174 explicit omissions.
pub const MAX_SOURCE_OMISSIONS: usize = 256;
pub const HUMAN_IG_ID: &str = "ogrdb-human-ig-vj";
pub const MOUSE_IGH_ID: &str = "ogrdb-mouse-c57bl6-igh-v5";
pub const MOUSE_IGL_ID: &str = "ogrdb-mouse-c57bl6j-lambda-v1";
pub const HUMAN_TCR_ID: &str = "imgt-human-tcr-202643-4";
pub const MOUSE_TCR_ID: &str = "imgt-mouse-tcr-202643-4";
pub mod descriptors;
#[cfg(not(target_arch = "wasm32"))]
pub mod imgt_ig;
#[cfg(not(target_arch = "wasm32"))]
mod registry;
#[cfg(not(target_arch = "wasm32"))]
pub mod rhesus_lambda;
fn required_header<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> std::result::Result<Option<String>, D::Error> {
    Option::<String>::deserialize(d)
}
data! {
    pub struct CorpusPin {
        pub id: String,
        pub edition: String,
        pub content_hash: String,
    }
}
impl CorpusPin {
    pub fn validate(&self) -> Result<()> {
        if !text(&self.id, 96) || !text(&self.edition, 96) || !digest(&self.content_hash) {
            return Err(Error::Invalid("reference corpus pin"));
        }
        Ok(())
    }
}
data! {
    pub struct Taxonomy {
        pub scientific_name: String,
        pub taxonomy_id: String,
    }
}
data! {
    pub struct CorpusSummary {
        pub pin: CorpusPin,
        pub taxonomy: Taxonomy,
        pub cohort: String,
        pub scope: String,
        pub loci: Vec<crate::v_mapping::Locus>,
        pub license: String,
        pub license_url: String,
        pub v_records: usize,
        pub j_records: usize,
    }
}
data! {
    pub struct AtypicalAnchor {
        pub allele_ref: String,
        pub imgt_column: u16,
        pub codon: String,
        pub residue: char,
        pub canonical_residue: char
    }
}
data! {
    pub enum SourcePolicy {
        PinnedColumns {
            gapped_sha256: String,
            column_policy: String,
            j_phase_policy: String,
        },
        HumanProviderLabeled,
        MousePinnedColumns {
            gapped_sha256: String,
            v_label_evidence: String,
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, AtypicalAnchor, 4>")]
            atypical_anchors: Vec<AtypicalAnchor>,
            j_phase_policy: String,
        },
    }
}

pub(crate) const MOUSE_V_COLUMN_POLICY: &str = "Ordinals 1..104 of the paired provider-declared IMGT-gapped triplet columns, crosschecked against exact source coding DNA and CDR nucleotide intervals; JSON labels are absent.";
pub(crate) const LAMBDA_J_POLICY: &str = "Exact C57BL/6J IGLV.1 plus provider all-strain IGLJ.1: raw J frame 2 is opaque; declared Phe at source nucleotide 8 gives offset 7. Authored conditional IMGT labels 118 through at most 128 cover only actual complete codons; exact per-allele terminal partial bases remain unnumbered. AIRR1.4/2.0 frame prose is retained as convention ambiguity, not a claim that the provider field is wrong. UWMQ lacks the admitted FGxG anchor and remains omitted with its source reason.";

data! {
    pub struct Excluded {
        pub allele_ref: String,
        pub reason: String,
        pub sequence_type: String
    }
}
data! {
    pub struct Source {
        pub set_id: String,
        pub set_ref: String,
        pub release_version: u32,
        pub release_date: String,
        pub species: String,
        pub taxonomy_id: String,
        pub locus: String,
        pub author: String,
        pub url: String,
        pub sha256: String,
        pub original_records: usize,
        pub v_records: usize,
        pub j_records: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Excluded, MAX_SOURCE_OMISSIONS>")]
        pub excluded: Vec<Excluded>,
    }
}
data! {
    pub struct Cdr {
        pub kind: u8,
        /// Zero-based half-open offsets in the ungapped V-prefix protein.
        pub start: usize,
        pub end: usize,
    }
}
data! {
    pub struct VReference {
        pub source: usize,
        pub allele_ref: String,
        pub allele_id: String,
        pub label: String,
        pub release_version: u32,
        #[serde(deserialize_with = "required_header")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub source_header: Option<String>,
        /// One codon per explicit ordered IMGT label. A gap codon is three dots.
        pub aligned_nucleotides: String,
        /// One residue per named column; '-' is an absent position, never a residue.
        pub aligned_protein: String,
        /// Column labels with the origin declared by Corpus::source_policy.
        /// Mouse labels are authored IMGT-column ordinals, not JSON provider labels.
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Position, 128>")]
        pub alignment_labels: Vec<Position>,
        pub cdrs: Vec<Cdr>,
        /// Retained atypical functional annotations. Do not silently repair these
        /// residues or accept this reference as a canonical conserved-anchor model.
        pub non_cysteine_anchors: Vec<u16>,
    }
}
data! {
    pub struct JReference {
        pub source: usize,
        pub allele_ref: String,
        pub allele_id: String,
        pub label: String,
        pub release_version: u32,
        #[serde(deserialize_with = "required_header")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub source_header: Option<String>,
        pub original_sequence: String,
        pub coding_nucleotides: String,
        /// Original provider gene interval: one-based inclusive, in original_sequence.
        pub gene_start: usize,
        pub gene_end: usize,
        /// Raw OGRDB values, retained without claiming generic AIRR interpretation.
        pub provider_codon_frame: u8,
        pub provider_j_cdr3_end: usize,
        /// Zero-based coding-sequence offset verified for these pinned releases.
        pub anchor_offset: usize,
        pub fr4_nucleotides: String,
        pub fr4_protein: String,
        /// Authored IMGT-118 sequential rule, not provider-supplied position labels.
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Position, 12>")]
        pub fr4_positions: Vec<Position>,
        /// Incomplete splice-junction codon; never translated or numbered as FR4.
        pub trailing_nucleotides: String,
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Corpus {
    version: u16,
    id: String,
    edition: String,
    taxonomy: Taxonomy,
    cohort: String,
    source_policy: SourcePolicy,
    license: String,
    license_url: String,
    scope: String,
    j_label_rule: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 16>")]
    sources: Vec<Source>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, VReference, 1024>")]
    v_entries: Vec<VReference>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, JReference, 256>")]
    j_entries: Vec<JReference>,
}
impl VReference {
    pub fn residue_at(&self, label: &Position) -> Option<u8> {
        self.alignment_labels
            .iter()
            .position(|p| p == label)
            .and_then(|i| self.aligned_protein.as_bytes().get(i).copied())
    }
}
fn text(value: &str, maximum: usize) -> bool {
    !value.trim().is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
#[cfg(not(target_arch = "wasm32"))]
impl Corpus {
    pub fn id(&self) -> &str {
        &self.id
    }
    pub fn edition(&self) -> &str {
        &self.edition
    }
    pub fn taxonomy(&self) -> &Taxonomy {
        &self.taxonomy
    }
    pub fn cohort(&self) -> &str {
        &self.cohort
    }
    pub fn source_policy(&self) -> &SourcePolicy {
        &self.source_policy
    }
    pub fn j_label_rule(&self) -> &str {
        &self.j_label_rule
    }
    pub fn sources(&self) -> &[Source] {
        &self.sources
    }
    pub fn v_entries(&self) -> &[VReference] {
        &self.v_entries
    }
    pub fn j_entries(&self) -> &[JReference] {
        &self.j_entries
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn pin(&self) -> Result<CorpusPin> {
        Ok(CorpusPin {
            id: self.id.clone(),
            edition: self.edition.clone(),
            content_hash: self.revision()?,
        })
    }
    pub fn loci(&self) -> Result<Vec<crate::v_mapping::Locus>> {
        let mut loci = Vec::new();
        for source in &self.sources {
            let locus = crate::v_mapping::Locus::from_source_locus(&source.locus)?;
            if !loci.contains(&locus) {
                loci.push(locus);
            }
        }
        Ok(loci)
    }
    pub fn summary(&self) -> Result<CorpusSummary> {
        self.summary_for_pin(self.pin()?)
    }
    fn summary_for_pin(&self, pin: CorpusPin) -> Result<CorpusSummary> {
        Ok(CorpusSummary {
            pin,
            taxonomy: self.taxonomy.clone(),
            cohort: self.cohort.clone(),
            scope: self.scope.clone(),
            loci: self.loci()?,
            license: self.license.clone(),
            license_url: self.license_url.clone(),
            v_records: self.v_entries.len(),
            j_records: self.j_entries.len(),
        })
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn diagnostics(&self) -> Result<Vec<String>> {
        self.validate()?;
        self.build_diagnostics()
    }
    fn build_diagnostics(&self) -> Result<Vec<String>> {
        let mut notes = vec![format!(
            "{}; cohort {}; {}; J policy {}. Correspondence is not receptor identity or biological activity.",
            self.taxonomy.scientific_name, self.cohort, self.scope, self.j_label_rule
        )];
        match &self.source_policy {
            SourcePolicy::HumanProviderLabeled => notes.push("Exact OGRDB human provider labels; atypical functional reference anchors remain documentary facts.".into()),
            SourcePolicy::MousePinnedColumns { v_label_evidence, j_phase_policy, .. } => { notes.push(v_label_evidence.clone()); notes.push(j_phase_policy.clone()); },
            SourcePolicy::PinnedColumns { column_policy, j_phase_policy, .. } => { notes.push(column_policy.clone()); notes.push(j_phase_policy.clone()); },
        }
        for (index, source) in self.sources.iter().enumerate() {
            let retained_partial = self
                .v_entries
                .iter()
                .filter(|entry| {
                    entry.source == index
                        && entry.source_header.as_ref().is_some_and(|header| {
                            header
                                .split('|')
                                .nth(13)
                                .is_some_and(|value| value.trim() == "partial in 3'")
                        })
                })
                .count();
            if retained_partial > 0 {
                notes.push(format!(
                    "{}: {} retained complete named104 prefixes have a raw partial3-prime marker; this is not full V-region/domain or downstream-tail evidence.",
                    source.set_ref, retained_partial
                ));
            }
            for omitted in &source.excluded {
                notes.push(format!(
                    "{}: omitted {} ({}): {}",
                    source.set_ref, omitted.allele_ref, omitted.sequence_type, omitted.reason
                ));
            }
        }
        if notes.len() > 256 {
            return Err(Error::Limit("reference diagnostic count"));
        }
        Ok(notes)
    }
    pub fn revision(&self) -> Result<String> {
        self.validate()?;
        hash(
            b"antibody-reference-corpus-5\0",
            &(REFERENCE_ENGINE, self),
            MAX_CORPUS_BYTES,
        )
    }
    fn validate(&self) -> Result<()> {
        struct Count(usize);
        impl std::io::Write for Count {
            fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
                self.0 = self
                    .0
                    .checked_sub(bytes.len())
                    .ok_or_else(|| std::io::Error::other("reference corpus bytes"))?;
                Ok(bytes.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        serde_json::to_writer(Count(MAX_CORPUS_BYTES), self)
            .map_err(|_| Error::Limit("embedded reference bytes"))?;
        if self.version != CORPUS_VERSION
            || !text(&self.id, 96)
            || !text(&self.edition, 96)
            || !text(&self.taxonomy.scientific_name, 128)
            || !text(&self.taxonomy.taxonomy_id, 64)
            || !text(&self.cohort, 512)
            || !text(&self.scope, 2048)
            || !text(&self.j_label_rule, 2048)
            || self.sources.is_empty()
            || self.sources.len() > 16
            || self.v_entries.is_empty()
            || self.v_entries.len() > 1024
            || self.j_entries.len() > 256
        {
            return Err(Error::Invalid("bounded current reference inventory"));
        }
        if !matches!(
            (self.license.as_str(), self.license_url.as_str()),
            (
                "CC0-1.0",
                "https://ogrdb.airr-community.org/render_page/licensing_statement.html"
            ) | ("CC-BY-4.0", "https://creativecommons.org/licenses/by/4.0/")
        ) {
            return Err(Error::Invalid("reference data license and attribution"));
        }
        match &self.source_policy {
            SourcePolicy::HumanProviderLabeled => (),
            SourcePolicy::MousePinnedColumns {
                gapped_sha256,
                v_label_evidence,
                atypical_anchors,
                j_phase_policy,
            } => {
                if !digest(gapped_sha256)
                    || !text(v_label_evidence, 2048)
                    || !text(j_phase_policy, 2048)
                    || atypical_anchors.len() > 4
                {
                    return Err(Error::Invalid("pinned mouse source-column policy"));
                }
            }
            SourcePolicy::PinnedColumns {
                gapped_sha256,
                column_policy,
                j_phase_policy,
            } => {
                if !digest(gapped_sha256)
                    || !text(column_policy, 2048)
                    || !text(j_phase_policy, 2048)
                {
                    return Err(Error::Invalid("pinned source-column policy"));
                }
            }
        }
        let mut source_ids = BTreeSet::new();
        for source in &self.sources {
            crate::v_mapping::Locus::from_source_locus(&source.locus)?;
            if !source_ids.insert(source.set_id.as_str())
                || source.release_version == 0
                || !digest(&source.sha256)
                || source.taxonomy_id != self.taxonomy.taxonomy_id
                || !text(&source.species, 128)
                || !text(&source.set_ref, 256)
                || !text(&source.author, 256)
                || !text(&source.url, 2048)
                || !text(&source.release_date, 64)
                || source.excluded.len() > MAX_SOURCE_OMISSIONS
                || source
                    .v_records
                    .checked_add(source.j_records)
                    .and_then(|n| n.checked_add(source.excluded.len()))
                    != Some(source.original_records)
            {
                return Err(Error::Invalid("reference source facts"));
            }
            for omitted in &source.excluded {
                if !text(&omitted.allele_ref, 256)
                    || !text(&omitted.reason, 2048)
                    || !text(&omitted.sequence_type, 16)
                {
                    return Err(Error::Invalid("reference omission facts"));
                }
            }
        }
        let mut identities = BTreeSet::new();
        let mut counts = vec![0usize; self.sources.len()];
        let mut grids = std::collections::BTreeMap::<&str, &[Position]>::new();
        for entry in &self.v_entries {
            let columns = entry.alignment_labels.len();
            if entry.source >= self.sources.len()
                || entry.release_version == 0
                || !text(&entry.label, 128)
                || !text(&entry.allele_id, 256)
                || !text(&entry.allele_ref, 256)
                || !identities.insert((entry.source, entry.allele_ref.as_str()))
                || columns < 104
                || columns > MAX_V_COLUMNS
                || entry.aligned_nucleotides.len() != columns * 3
                || entry.aligned_protein.len() != columns
                || entry.source_header.as_ref().is_some_and(|h| !text(h, 4096))
            {
                return Err(Error::Invalid("reference identity/named columns"));
            }
            let locus = self.sources[entry.source].locus.as_str();
            if let Some(grid) = grids.insert(locus, &entry.alignment_labels) {
                if grid != entry.alignment_labels {
                    return Err(Error::Invalid("one explicit source grid per locus"));
                }
            }
            let mut previous = (0u16, 0u8, 0u16);
            for label in &entry.alignment_labels {
                label.validate_syntax()?;
                let suffix = match &label.insertion {
                    Insertion::None => (0, 0),
                    Insertion::Letters(s) if s.len() == 1 => (1, u16::from(s.as_bytes()[0])),
                    // The actual rat V source has this named CDR1 column.
                    // Its syntax does not create a universal loop allocator.
                    Insertion::Decimal(1) if label.number == 32 => (2, 1),
                    _ => return Err(Error::Invalid("V reference insertion labels")),
                };
                let key = (label.number, suffix.0, suffix.1);
                if label.number > 104 || key <= previous {
                    return Err(Error::Invalid("ordered V reference labels"));
                }
                previous = key;
            }
            if (1..=104).any(|n| !entry.alignment_labels.contains(&position(n))) {
                return Err(Error::Invalid("complete named V grid"));
            }
            counts[entry.source] += 1;
            let mut occupied = Vec::new();
            for ((&aa, dna), label) in entry
                .aligned_protein
                .as_bytes()
                .iter()
                .zip(entry.aligned_nucleotides.as_bytes().chunks_exact(3))
                .zip(&entry.alignment_labels)
            {
                if aa == b'-' {
                    if dna != b"..." {
                        return Err(Error::Invalid("reference gap codon"));
                    }
                } else {
                    if !PROTEIN_RESIDUES.contains(&aa) || !dna.iter().all(|b| b"ACGT".contains(b)) {
                        return Err(Error::Invalid("reference alphabet/codon"));
                    }
                    occupied.push(label);
                }
            }
            if entry.non_cysteine_anchors
                != [23u16, 104]
                    .into_iter()
                    .filter(|&n| entry.residue_at(&position(n)) != Some(b'C'))
                    .collect::<Vec<_>>()
            {
                return Err(Error::Invalid("reference atypical anchor ledger"));
            }
            if entry.cdrs.len() != 2 {
                return Err(Error::Invalid("reference CDR delineations"));
            }
            for (cdr, &(kind, low, high)) in entry.cdrs.iter().zip(&[(1, 27, 38), (2, 56, 65)]) {
                let selected = occupied
                    .iter()
                    .enumerate()
                    .filter_map(|(i, p)| (low..=high).contains(&p.number).then_some(i))
                    .collect::<Vec<_>>();
                if cdr.kind != kind
                    || selected.first() != Some(&cdr.start)
                    || selected.last().map(|i| i + 1) != Some(cdr.end)
                {
                    return Err(Error::Invalid("reference CDR/label disagreement"));
                }
            }
        }
        let mut j_counts = vec![0usize; self.sources.len()];
        for entry in &self.j_entries {
            if entry.source >= self.sources.len()
                || entry.release_version == 0
                || !text(&entry.label, 128)
                || !text(&entry.allele_id, 256)
                || !text(&entry.allele_ref, 256)
                || !identities.insert((entry.source, entry.allele_ref.as_str()))
                || entry.original_sequence.len() > 512
                || entry.coding_nucleotides.is_empty()
                || entry.coding_nucleotides.len() > 256
                || entry.gene_start == 0
                || entry
                    .original_sequence
                    .get(entry.gene_start - 1..entry.gene_end)
                    != Some(entry.coding_nucleotides.as_str())
                || !entry
                    .original_sequence
                    .bytes()
                    .all(|b| b"ACGT".contains(&b))
                || !(1..=3).contains(&entry.provider_codon_frame)
                || entry.anchor_offset >= entry.coding_nucleotides.len()
                || entry.anchor_offset.checked_add(1) != Some(entry.provider_j_cdr3_end)
                || entry.source_header.as_ref().is_some_and(|h| !text(h, 4096))
            {
                return Err(Error::Invalid("J source interval/anchor/frame"));
            }
            // The exact historical lambda source uses an explicitly retained opaque AIRR frame convention.
            if self.id == MOUSE_IGL_ID {
                if entry.provider_codon_frame != 2 || entry.anchor_offset != 7 {
                    return Err(Error::Invalid("pinned lambda source-frame policy"));
                }
            } else if entry.anchor_offset % 3 != usize::from(entry.provider_codon_frame - 1) {
                return Err(Error::Invalid("J source-frame phase"));
            }
            let n = entry.fr4_protein.len();
            let end = entry
                .anchor_offset
                .checked_add(entry.fr4_nucleotides.len())
                .ok_or(Error::Binding)?;
            if !(10..=12).contains(&n)
                || entry.fr4_nucleotides.len() != n * 3
                || entry.fr4_positions != (118..118 + n as u16).map(position).collect::<Vec<_>>()
                || entry.coding_nucleotides.get(entry.anchor_offset..end)
                    != Some(entry.fr4_nucleotides.as_str())
                || entry.coding_nucleotides.get(end..) != Some(entry.trailing_nucleotides.as_str())
                || entry.trailing_nucleotides.len() > 2
                || !entry
                    .fr4_protein
                    .bytes()
                    .all(|b| PROTEIN_RESIDUES.contains(&b))
            {
                return Err(Error::Invalid("J FR4 source-complete extent/labels"));
            }
            let aa = entry.fr4_protein.as_bytes();
            let heavy = self.sources[entry.source].locus == "IGH";
            if aa[0] != if heavy { b'W' } else { b'F' } || aa[1] != b'G' || aa[3] != b'G' {
                return Err(Error::Invalid("J FR4 anchor motif"));
            }
            j_counts[entry.source] += 1;
        }
        if counts
            .iter()
            .zip(&self.sources)
            .any(|(&n, s)| n != s.v_records)
            || j_counts
                .iter()
                .zip(&self.sources)
                .any(|(&n, s)| n != s.j_records)
        {
            return Err(Error::Invalid("reference source record counts"));
        }
        Ok(())
    }
}
/// Finite installed data registry; imported JSON never registers a new reference model.
#[cfg(not(target_arch = "wasm32"))]
pub fn installed() -> Result<Vec<CorpusSummary>> {
    registry::installed()
}
#[cfg(not(target_arch = "wasm32"))]
pub fn pin(id: &str) -> Result<CorpusPin> {
    registry::pin(id)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn load(pin: &CorpusPin) -> Result<&'static Corpus> {
    registry::load(pin)
}

/// Cached documentary facts for one exact immutable installed corpus; no model work.
#[cfg(not(target_arch = "wasm32"))]
pub fn diagnostics(pin: &CorpusPin) -> Result<&'static [String]> {
    registry::diagnostics(pin)
}

//! Fresh source-bound nucleotide projection of an exactly reconstructed retained translation.
//! A decoded report never supplies translation, ancestry, or physical-stock authority.
use crate::{
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::lineage::{self, EventBinding},
    sequence::translation::TranslationOptions,
};
use collagene_model::{
    Alphabet, Error, Location, Molecule,
    annotations::biological_path::{BiologicalPath, PathLimits},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
mod origin;
#[cfg(not(target_arch = "wasm32"))]
pub use export::export;
pub use export::{Exported, Format, export_revision};
#[cfg(test)]
mod tests;

pub const ENGINE: &str = "linked-reference-translation-1";
pub const MAX_INTERVALS: usize = 16;
pub const MAX_MAPPED_RESIDUES: usize = 8192;
pub const MAX_REPORT_BYTES: usize = 4 * 1024 * 1024;
const MAX_SOURCE_BYTES: usize = 32 * 1024 * 1024;
pub const STATEMENT: &str = "Exact current protein calls match a fresh reconstruction of the retained native translation policy and source event. Codon coordinates follow that actual source-reference path, not inferred genomic ancestry, expression, protein function or physical stock. Numbering/CDR interpretation remains conditional and is not established by this projection. Unnumbered frame/trailing bases and an omitted CDS terminal stop do not acquire protein residue indices.";
macro_rules! dto { ($($item:tt)*) => {
    #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
    #[cfg_attr(feature="json-schema", derive(schemars::JsonSchema))]
    #[serde(deny_unknown_fields)] $($item)*
}; }
mod export;

dto! {
    pub struct ProteinInterval {
        pub start: usize,
        pub end: usize,
    }
}
dto! { pub struct Limits {
    pub max_translated_bases: usize,
    pub max_mapped_residues: usize,
    pub max_report_bytes: usize,
} }
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_translated_bases: 1_000_000,
            max_mapped_residues: 4096,
            max_report_bytes: 1024 * 1024,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if !(1..=collagene_model::MAX_SEQUENCE_LEN).contains(&self.max_translated_bases)
            || !(1..=MAX_MAPPED_RESIDUES).contains(&self.max_mapped_residues)
            || !(4096..=MAX_REPORT_BYTES).contains(&self.max_report_bytes)
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
dto! { pub struct Request {
    pub protein: EventBinding,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, ProteinInterval, MAX_INTERVALS>")]
    pub intervals: Vec<ProteinInterval>,
    pub limits: Limits,
} }
impl Request {
    fn shape(&self, protein_length: usize) -> Result<usize, Error> {
        self.limits.validate()?;
        if self.intervals.is_empty() || self.intervals.len() > MAX_INTERVALS {
            return Err(Error::TooLarge);
        }
        self.intervals.iter().try_fold(0usize, |n, r| {
            if r.start >= r.end || r.end > protein_length {
                return Err(bad(
                    "Requested protein interval is outside the current protein",
                ));
            }
            n.checked_add(r.end - r.start)
                .filter(|n| *n <= self.limits.max_mapped_residues)
                .ok_or(Error::TooLarge)
        })
    }
}
dto! { pub struct NucleotideCall {
    pub biological_ordinal: usize,
    pub source_index: usize,
    pub reverse: bool,
} }
dto! { pub struct Codon {
    pub protein_index: usize,
    pub amino_acid: char,
    pub codon: String,
    pub calls: [NucleotideCall; 3],
    pub initiator_recoded: bool,
} }
dto! { pub struct MappedInterval {
    pub interval: ProteinInterval,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Codon, MAX_MAPPED_RESIDUES>")]
    pub codons: Vec<Codon>,
} }
dto! { pub struct Report {
    pub engine: String,
    pub context_revision: String,
    pub workspace_fingerprint: String,
    pub protein: EventBinding,
    pub source: EventBinding,
    pub translation_event: EventBinding,
    pub source_alphabet: Alphabet,
    pub source_length: usize,
    pub effective_location: Location,
    pub selection: super::Selection,
    pub options: TranslationOptions,
    pub code: crate::construct_qc::CodePin,
    pub translation_context_revision: String,
    pub translation_output_revision: String,
    pub output_name: String,
    pub protein_length: usize,
    pub translated_bases: usize,
    pub trailing_bases: usize,
    pub terminal_stop_omitted: bool,
    pub initiator_methionine_applied: bool,
    pub limits: Limits,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, MappedInterval, MAX_INTERVALS>")]
    pub intervals: Vec<MappedInterval>,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, String, 64>")]
    pub warnings: Vec<String>,
    pub statement: String,
} }
fn bad(message: &str) -> Error {
    Error::Format(format!("Linked nucleotide detail: {message}"))
}
fn unsupported(message: &str) -> Error {
    Error::Unsupported(format!("Linked nucleotide detail: {message}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn event_id(value: &str) -> bool {
    value.strip_prefix("event-").is_some_and(digest)
}
fn context(fingerprint: &str, request: &Request) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE, fingerprint, request))
}

/// Historical navigation alone does not validate a current protein or grant codon coordinates.
pub fn declared_origin<'a>(
    workspace: &'a Workspace,
    protein: &EventBinding,
    source: &EventBinding,
) -> Result<&'a Molecule, Error> {
    origin::historical(workspace, protein, source)
}
fn metadata(
    outputs: &super::Outputs,
    source: &EventBinding,
) -> Result<BTreeMap<String, String>, Error> {
    outputs.validate_binding(&outputs.context_revision)?;
    if outputs.report.source_revision != source.revision
        || source.document_id.trim().is_empty()
        || source.document_id.len() > 1024
        || source.document_id.chars().any(char::is_control)
        || !event_id(&source.event_id)
        || !digest(&source.revision)
    {
        return Err(bad("Prepared translation and declared source event differ"));
    }
    let fields = [
        ("translation:source_document", source.document_id.clone()),
        ("translation:source_event", source.event_id.clone()),
        (
            "translation:source_location",
            serde_json::to_string(&outputs.report.effective_location)
                .map_err(|_| Error::TooLarge)?,
        ),
        (
            "translation:selection",
            serde_json::to_string(&outputs.report.selection).map_err(|_| Error::TooLarge)?,
        ),
        (
            "translation:options",
            serde_json::to_string(&outputs.report.translation.options)
                .map_err(|_| Error::TooLarge)?,
        ),
        ("translation:output_name", outputs.protein.name.clone()),
        (
            "translation:warnings",
            serde_json::to_string(&outputs.report.warnings).map_err(|_| Error::TooLarge)?,
        ),
    ];
    let mut metadata = outputs.protein.metadata.clone();
    for (key, value) in fields {
        let cap = match key {
            "translation:source_location" | "translation:selection" => 512 * 1024,
            "translation:warnings" => 256 * 1024,
            _ => 4096,
        };
        if value.len() > cap {
            return Err(Error::TooLarge);
        }
        metadata.insert(key.into(), value);
    }
    Ok(metadata)
}
/// Stores the existing native output's exact declared origin; the caller owns actual event resolution.
/// Later inspection still requires retained native ancestry and fresh native translation.
pub fn retain_origin(outputs: &super::Outputs, source: &EventBinding) -> Result<Molecule, Error> {
    let metadata = metadata(outputs, source)?;
    bounded_json::preflight(&(&outputs.protein, &metadata), MAX_SOURCE_BYTES)?;
    let mut protein = outputs.protein.clone();
    protein.metadata = metadata;
    collagene_model::bounds::model_preflight(&[&protein])?;
    Ok(protein)
}
pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    request.limits.validate()?;
    let fingerprint = lineage::workspace_receipt_fingerprint(workspace)?;
    let resolved = origin::resolve_validated(workspace, &request.protein)?;
    request.shape(resolved.protein.sequence.len())?;
    let policy = origin::policy(&resolved)?;
    let bases = super::location_length(&policy.effective_location, resolved.source.sequence.len())?;
    if bases > request.limits.max_translated_bases {
        return Err(Error::TooLarge);
    }
    bounded_json::preflight(resolved.source, MAX_SOURCE_BYTES)?;
    context(&fingerprint, request)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    workspace.validate()?;
    request.limits.validate()?;
    let fingerprint = lineage::workspace_receipt_fingerprint(workspace)?;
    let resolved = origin::resolve_validated(workspace, &request.protein)?;
    request.shape(resolved.protein.sequence.len())?;
    let policy = origin::policy(&resolved)?;
    let bases = super::location_length(&policy.effective_location, resolved.source.sequence.len())?;
    if bases > request.limits.max_translated_bases {
        return Err(Error::TooLarge);
    }
    bounded_json::preflight(resolved.source, MAX_SOURCE_BYTES)?;
    let original = super::Request {
        source: resolved.source.clone(),
        selection: policy.selection,
    };
    // Exactly one call to the existing native translation/initialization/CDS owner.
    let outputs = super::prepare(&original, &policy.name)?;
    let expected = metadata(&outputs, &resolved.source_binding)?;
    if outputs.protein.sequence != resolved.protein.sequence
        || outputs.report.effective_location != policy.effective_location
        || outputs.report.translation.options != policy.options
        || origin::KEYS
            .iter()
            .any(|key| resolved.protein.metadata.get(*key) != expected.get(*key))
    {
        return Err(unsupported(
            "Fresh retained-source translation does not reproduce the exact current protein and policy",
        ));
    }
    let path = BiologicalPath::from_location(
        &outputs.report.effective_location,
        resolved.source.sequence.len(),
        PathLimits {
            max_calls: request.limits.max_translated_bases,
            max_spans: 4096,
        },
    )?;
    if path.len() != outputs.report.translation.nucleotide_length {
        return Err(bad("Native effective path length differs"));
    }
    let code = crate::construct_qc::CodePin::for_id(policy.options.genetic_code)?;
    let mut report = Report {
        engine: ENGINE.into(),
        context_revision: context(&fingerprint, request)?,
        workspace_fingerprint: fingerprint,
        protein: request.protein.clone(),
        source: resolved.source_binding,
        translation_event: resolved.translation_binding,
        source_alphabet: resolved.source.sequence.alphabet(),
        source_length: resolved.source.sequence.len(),
        effective_location: outputs.report.effective_location,
        selection: original.selection,
        options: policy.options,
        code,
        translation_context_revision: policy.translation_context,
        translation_output_revision: policy.output_context,
        output_name: policy.name,
        protein_length: resolved.protein.sequence.len(),
        translated_bases: bases,
        trailing_bases: outputs.report.translation.trailing_bases,
        terminal_stop_omitted: outputs
            .report
            .cds
            .as_ref()
            .is_some_and(|c| c.has_terminal_stop),
        initiator_methionine_applied: outputs.report.translation.initiator_methionine_applied,
        limits: request.limits.clone(),
        intervals: request
            .intervals
            .iter()
            .map(|interval| MappedInterval {
                interval: interval.clone(),
                codons: vec![],
            })
            .collect(),
        warnings: outputs.report.warnings,
        statement: STATEMENT.into(),
    };
    let mut used = bounded_json::size(&report, request.limits.max_report_bytes)?;
    for mapped in &mut report.intervals {
        for protein_index in mapped.interval.start..mapped.interval.end {
            let ordinal = protein_index
                .checked_mul(3)
                .and_then(|n| n.checked_add(usize::from(report.options.frame)))
                .ok_or(Error::TooLarge)?;
            let [a, b, c] = [0, 1, 2].map(|offset| -> Result<NucleotideCall, Error> {
                let call = path
                    .call_at(ordinal + offset)
                    .ok_or_else(|| bad("Protein residue exceeds complete native codons"))?;
                Ok(NucleotideCall {
                    biological_ordinal: ordinal + offset,
                    source_index: call.position,
                    reverse: call.reverse,
                })
            });
            let calls = [a?, b?, c?];
            let mut codon = String::with_capacity(3);
            for call in &calls {
                let mut base = resolved.source.sequence.as_str().as_bytes()[call.source_index];
                if call.reverse {
                    base = collagene_model::complement(base, report.source_alphabet);
                }
                codon.push(base as char);
            }
            let row = Codon {
                protein_index,
                amino_acid: resolved.protein.sequence.as_str().as_bytes()[protein_index] as char,
                codon,
                calls,
                initiator_recoded: report.initiator_methionine_applied && protein_index == 0,
            };
            used = used
                .checked_add(bounded_json::size(&row, request.limits.max_report_bytes)? + 1)
                .filter(|n| *n <= request.limits.max_report_bytes)
                .ok_or(Error::TooLarge)?;
            mapped.codons.push(row);
        }
    }
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}

impl Report {
    /// Bounded documentary consistency only. Decoded output is not a translation capability.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.limits.validate()?;
        collagene_model::bounds::ModelBudget::default().location(&self.effective_location)?;
        if let super::Selection::Region { location, .. } = &self.selection {
            collagene_model::bounds::ModelBudget::default().location(location)?;
        }
        bounded_json::preflight(self, self.limits.max_report_bytes)?;
        let request = Request {
            protein: self.protein.clone(),
            intervals: self.intervals.iter().map(|m| m.interval.clone()).collect(),
            limits: self.limits.clone(),
        };
        request.shape(self.protein_length)?;
        if self.engine != ENGINE
            || self.context_revision != expected
            || !digest(expected)
            || !digest(&self.workspace_fingerprint)
            || !digest(&self.translation_context_revision)
            || !digest(&self.translation_output_revision)
            || self.source_alphabet == Alphabet::Protein
            || self.source_length == 0
            || self.source_length > collagene_model::MAX_SEQUENCE_LEN
            || self.translated_bases > self.limits.max_translated_bases
            || self.translated_bases == 0
            || self.options.frame > 2
            || self.code != crate::construct_qc::CodePin::for_id(self.options.genetic_code)?
            || !super::name_valid(&self.output_name)
            || self.statement != STATEMENT
            || self.warnings.len() > 64
            || self.warnings.iter().any(|s| s.len() > 4096)
            || context(&self.workspace_fingerprint, &request)? != expected
            || bounded_json::hash(&(
                super::ENGINE_VERSION,
                &self.source.revision,
                &self.selection,
            ))? != self.translation_context_revision
            || bounded_json::hash(&(
                super::ENGINE_VERSION,
                "outputs",
                &self.translation_context_revision,
                &self.output_name,
            ))? != self.translation_output_revision
        {
            return Err(bad("Linked report context or declared policy differs"));
        }
        for binding in [&self.protein, &self.source, &self.translation_event] {
            if binding.document_id.trim().is_empty()
                || binding.document_id.len() > 1024
                || binding.document_id.chars().any(char::is_control)
                || !event_id(&binding.event_id)
                || !digest(&binding.revision)
            {
                return Err(bad("Linked report event identity is malformed"));
            }
        }
        let remaining = self
            .translated_bases
            .saturating_sub(usize::from(self.options.frame));
        let codons = remaining / 3;
        if self
            .protein_length
            .checked_add(usize::from(self.terminal_stop_omitted))
            != Some(codons)
            || self.trailing_bases != remaining % 3
            || self.terminal_stop_omitted
                && !matches!(&self.selection, super::Selection::Cds { .. })
            || self.initiator_methionine_applied
                && self.options.initiation
                    == crate::sequence::translation::InitiationPolicy::Ordinary
        {
            return Err(bad("Linked protein/frame/terminal-stop extents differ"));
        }
        let length = super::location_length(&self.effective_location, self.source_length)?;
        if length != self.translated_bases {
            return Err(bad("Linked effective location length differs"));
        }
        let path = BiologicalPath::from_location(
            &self.effective_location,
            self.source_length,
            PathLimits {
                max_calls: self.limits.max_translated_bases,
                max_spans: 4096,
            },
        )?;
        for mapped in &self.intervals {
            if mapped.codons.len() != mapped.interval.end - mapped.interval.start {
                return Err(bad(
                    "Linked codon roster differs from requested protein interval",
                ));
            }
            for (i, row) in mapped.codons.iter().enumerate() {
                if row.protein_index != mapped.interval.start + i
                    || row.codon.len() != 3
                    || !row.codon.is_ascii()
                    || !(row.amino_acid.is_ascii_uppercase() || row.amino_acid == '*')
                    || row.initiator_recoded
                        != (self.initiator_methionine_applied && row.protein_index == 0)
                    || row.initiator_recoded && row.amino_acid != 'M'
                {
                    return Err(bad("Linked codon row shape differs"));
                }
                collagene_model::Sequence::new(self.source_alphabet, &row.codon)?;
                let start = usize::from(self.options.frame) + row.protein_index * 3;
                for (offset, call) in row.calls.iter().enumerate() {
                    let actual = path
                        .call_at(start + offset)
                        .ok_or_else(|| bad("Linked codon path exceeds source extent"))?;
                    if call.biological_ordinal != start + offset
                        || call.source_index != actual.position
                        || call.reverse != actual.reverse
                    {
                        return Err(bad(
                            "Linked codon coordinates differ from actual named biological path",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
    /// Display footprint only; biological codon order remains in the report rows.
    pub fn source_spans(&self) -> Result<Vec<(usize, usize)>, Error> {
        self.validate_binding(&self.context_revision)?;
        let mut positions = self
            .intervals
            .iter()
            .flat_map(|interval| &interval.codons)
            .flat_map(|row| &row.calls)
            .map(|call| call.source_index)
            .collect::<Vec<_>>();
        positions.sort_unstable();
        positions.dedup();
        let mut spans: Vec<(usize, usize)> = Vec::new();
        for position in positions {
            if let Some(last) = spans.last_mut().filter(|last| last.1 == position) {
                last.1 += 1;
            } else {
                if spans.len() == 4096 {
                    return Err(Error::TooLarge);
                }
                spans.push((position, position + 1));
            }
        }
        Ok(spans)
    }
    /// Actual source/metadata/call association, without rerunning translation or numbering.
    /// This documentary check does not grant imported reports native computation authority.
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        let revision = revision(workspace, request)?;
        self.validate_binding(&revision)?;
        let resolved = origin::resolve_validated(workspace, &request.protein)?;
        let policy = origin::policy(&resolved)?;
        if self.protein != request.protein
            || self.source != resolved.source_binding
            || self.translation_event != resolved.translation_binding
            || self.protein_length != resolved.protein.sequence.len()
            || self.source_length != resolved.source.sequence.len()
            || self.source_alphabet != resolved.source.sequence.alphabet()
            || self.selection != policy.selection
            || self.options != policy.options
            || self.effective_location != policy.effective_location
            || self.output_name != policy.name
            || self.translation_context_revision != policy.translation_context
            || self.translation_output_revision != policy.output_context
            || self.limits != request.limits
            || !self
                .intervals
                .iter()
                .map(|m| &m.interval)
                .eq(&request.intervals)
        {
            return Err(bad("Linked reply source or request differs"));
        }
        for mapped in &self.intervals {
            for row in &mapped.codons {
                if resolved.protein.sequence.as_str().as_bytes()[row.protein_index]
                    != row.amino_acid as u8
                {
                    return Err(bad("Linked residue differs from actual current protein"));
                }
                for (offset, call) in row.calls.iter().enumerate() {
                    let mut actual =
                        resolved.source.sequence.as_str().as_bytes()[call.source_index];
                    if call.reverse {
                        actual = collagene_model::complement(actual, self.source_alphabet);
                    }
                    if row.codon.as_bytes()[offset] != actual {
                        return Err(bad(
                            "Linked codon differs from actual retained nucleotide calls",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

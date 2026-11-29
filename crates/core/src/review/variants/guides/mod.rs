//! Bounded supplied-collection guide assessment. No decoded report restores
//! collection authority, edits DNA or supplies a measured sample haplotype.
mod assessment;
mod model;
mod projection;
mod records;
mod validation;

use crate::sequence::crispr;
use collagene_model::{Alphabet, Error};
pub use model::*;
use std::collections::BTreeSet;

pub const ENGINE_VERSION: &str = "variant-guide-batch-1";
pub const MAX_REPORT_BYTES: usize = 8 << 20;
pub const MAX_REQUEST_BYTES: usize = 256 << 10;

pub(super) fn bad(reason: impl Into<String>) -> Error {
    Error::Unsupported(format!("variant guide batch: {}", reason.into()))
}
pub(super) fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
pub(super) fn text(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 1024 && !s.chars().any(char::is_control)
}
pub(super) fn hash(value: &impl serde::Serialize) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(value)
}
pub(super) fn bounded(value: &impl serde::Serialize, cap: usize) -> Result<(), Error> {
    crate::encoding::bounded_json::preflight(value, cap)
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_contexts == 0
            || self.max_contexts > 512
            || self.max_context_bases == 0
            || self.max_context_bases > 16_384
            || self.max_total_bases == 0
            || self.max_total_bases > 20_000_000
            || self.max_queries == 0
            || self.max_queries > 256
            || self.max_comparisons == 0
            || self.max_comparisons > 500_000_000
            || self.max_record_admission_bytes == 0
            || self.max_record_admission_bytes > 256 << 20
            || self.max_report_bytes < 256 << 10
            || self.max_report_bytes > MAX_REPORT_BYTES
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.limits.validate()?;
        self.guide.validate()?;
        self.screening.validate()?;
        if !hex(&self.source_blake3)
            || self.mappings.is_empty()
            || self.mappings.len() > 64
            || self.contexts.is_empty()
            || self.contexts.len() > 128
            || self.flank_bases > 2048
        {
            return Err(bad("invalid collection/roster bounds"));
        }
        if self.guide.profile != self.screening.profile || self.screening.intended.is_some() {
            return Err(bad(
                "screening must use the same design profile without invented intended-target tags",
            ));
        }
        let mut ids = BTreeSet::new();
        for mapping in &self.mappings {
            if !text(&mapping.id)
                || mapping.id.len() > 256
                || !text(&mapping.reference_name)
                || !hex(&mapping.expected_reference_revision)
                || !ids.insert(mapping.id.as_str())
            {
                return Err(bad("invalid or repeated source mapping"));
            }
        }
        for context in &self.contexts {
            if !ids.contains(context.mapping_id()) {
                return Err(bad("context has no explicit source mapping"));
            }
            match context {
                ContextRequest::Allele {
                    record_index,
                    alternative_index,
                    ..
                } => {
                    if *record_index >= 100_000
                        || *alternative_index == 0
                        || *alternative_index > 64
                    {
                        return Err(bad("invalid selected record/ALT"));
                    }
                }
                ContextRequest::Phased {
                    sample,
                    record_indices,
                    ..
                } => {
                    if !text(sample)
                        || record_indices.is_empty()
                        || record_indices.len() > 64
                        || record_indices.iter().any(|i| *i >= 100_000)
                        || record_indices
                            .iter()
                            .copied()
                            .collect::<BTreeSet<_>>()
                            .len()
                            != record_indices.len()
                    {
                        return Err(bad("invalid explicit sample/record roster"));
                    }
                }
            }
        }
        bounded(self, MAX_REQUEST_BYTES)
    }
}
/// Borrowed resource admission precedes source clones and canonical hashing.
pub fn preflight(references: &[crispr::ReferenceInput], request: &Request) -> Result<(), Error> {
    request.validate()?;
    if references.is_empty() || references.len() > 64 || references.len() != request.mappings.len()
    {
        return Err(bad("exact mapped reference roster required"));
    }
    collagene_model::bounds::model_preflight(
        &references.iter().map(|r| &r.molecule).collect::<Vec<_>>(),
    )?;
    let mut ids = BTreeSet::new();
    let mut bases = 0usize;
    for reference in references {
        let mapping = request
            .mappings
            .iter()
            .find(|m| m.id == reference.id)
            .ok_or_else(|| bad("reference has no explicit mapping"))?;
        if !text(&reference.id)
            || !ids.insert(reference.id.as_str())
            || reference.molecule.sequence.alphabet() != Alphabet::Dna
            || reference.molecule.name.len() > 4096
            || reference.build.as_ref().is_some_and(|s| !text(s))
            || reference.accession.as_ref().is_some_and(|s| !text(s))
        {
            return Err(bad("invalid supplied reference role"));
        }
        reference.molecule.validate()?;
        if reference.molecule.revision() != mapping.expected_reference_revision {
            return Err(bad("mapped source revision changed"));
        }
        mapping
            .source_start
            .checked_add(reference.molecule.sequence.len() as u64)
            .ok_or(Error::TooLarge)?;
        bases = bases
            .checked_add(reference.molecule.sequence.len())
            .filter(|n| *n <= 20_000_000)
            .ok_or(Error::TooLarge)?;
    }
    bounded(&(references, request), 32 << 20)
}
pub fn revision(references: &[crispr::ReferenceInput], request: &Request) -> Result<String, Error> {
    preflight(references, request)?;
    hash(&(ENGINE_VERSION, source_records(references), request))
}
fn source_records(references: &[crispr::ReferenceInput]) -> Vec<crispr::ReferenceRecord> {
    references
        .iter()
        .map(|r| crispr::ReferenceRecord {
            id: r.id.clone(),
            revision: r.molecule.revision(),
            name: r.molecule.name.clone(),
            length: r.molecule.sequence.len(),
            circular: r.molecule.topology == collagene_model::Topology::Circular,
            build: r.build.clone(),
            accession: r.accession.clone(),
        })
        .collect()
}
pub fn assess(
    collection: &super::reference::exchange::Collection,
    references: &[crispr::ReferenceInput],
    request: &Request,
) -> Result<Report, Error> {
    assessment::assess(collection, references, request)
}
pub fn export_revision(report: &Report) -> Result<String, Error> {
    report.validate_binding(&report.context_revision)?;
    hash(&(
        ENGINE_VERSION,
        "json-export",
        &report.context_revision,
        &report.report_revision,
    ))
}
pub fn export(report: &Report) -> Result<Exported, Error> {
    let revision = export_revision(report)?;
    bounded(report, report.request.limits.max_report_bytes)?;
    let bytes = serde_json::to_vec_pretty(report).map_err(|e| bad(e.to_string()))?;
    if bytes.len() > MAX_REPORT_BYTES * 2 {
        return Err(Error::TooLarge);
    }
    Ok(Exported {
        revision,
        context_revision: report.context_revision.clone(),
        report_revision: report.report_revision.clone(),
        content_blake3: blake3::hash(&bytes).to_hex().to_string(),
        bytes,
    })
}
#[cfg(test)]
mod tests;

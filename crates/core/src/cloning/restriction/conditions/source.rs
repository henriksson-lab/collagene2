//! Documentary conditions attached to the exact material entering a plan step.
//! Retained hashes establish integrity; only fresh reassessment establishes the
//! current catalogue association. Neither establishes experimental compatibility.
use super::{ConditionsReport, EvidenceStatus, ReactionConditions, catalog};
use crate::chemistry::tracked_duplex::TrackedDuplex;
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceReport {
    pub source_revision: String,
    pub material_revision: String,
    pub context_revision: String,
    pub report: ConditionsReport,
}
impl SourceReport {
    fn context(source: &str, material: &str, report: &ConditionsReport) -> String {
        let mut h = blake3::Hasher::new();
        h.update(b"plan-documentary-conditions-2\0");
        for value in [
            source,
            material,
            &report.request_revision,
            &report.batch_revision,
        ] {
            h.update(&(value.len() as u64).to_le_bytes());
            h.update(value.as_bytes());
        }
        h.finalize().to_hex().to_string()
    }
    pub fn assess(
        catalog: &catalog::Catalog,
        source: &Molecule,
        material: &TrackedDuplex,
        selection: &super::super::catalog::CatalogSelection,
        options: &ReactionConditions,
    ) -> Result<Self, Error> {
        collagene_model::bounds::model_preflight(&[source])?;
        if material.duplex.top != source.sequence || material.duplex.topology != source.topology {
            return Err(Error::Format(
                "documentary source differs from actual material top reference".into(),
            ));
        }
        let report = super::assess(catalog, selection, options)?;
        let source_revision = source.revision();
        let material_revision = material.summary()?.state_revision;
        let context_revision = Self::context(&source_revision, &material_revision, &report);
        Ok(Self {
            source_revision,
            material_revision,
            context_revision,
            report,
        })
    }
    /// Historical integrity only; does not confer current catalogue authority.
    pub fn validate_historical(&self) -> Result<(), Error> {
        self.report.validate()?;
        let valid_hash = |s: &str| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit());
        if !valid_hash(&self.source_revision)
            || !valid_hash(&self.material_revision)
            || self.context_revision
                != Self::context(&self.source_revision, &self.material_revision, &self.report)
        {
            return Err(Error::Format(
                "documentary reaction-condition source binding differs".into(),
            ));
        }
        Ok(())
    }
    pub fn validate_for(
        &self,
        catalog: &catalog::Catalog,
        source: &Molecule,
        material: &TrackedDuplex,
        selection: &super::super::catalog::CatalogSelection,
        options: &ReactionConditions,
    ) -> Result<(), Error> {
        self.validate_historical()?;
        if self != &Self::assess(catalog, source, material, selection, options)? {
            return Err(Error::Format(
                "documentary reaction-condition evidence is stale".into(),
            ));
        }
        Ok(())
    }
    pub fn satisfies_request(&self) -> bool {
        self.report.documentary_status == EvidenceStatus::Known
    }
    /// Plain text: HTML callers must escape it; PDF callers use their text encoder.
    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_historical()?;
        reaction_lines(&self.report)
    }
}

/// Shared presentation of validated chosen conditions, independent of how those
/// conditions are bound to a digest or parental-template treatment.
pub(crate) fn reaction_lines(report: &super::ConditionsReport) -> Result<Vec<String>, Error> {
    report.validate()?;
    let mut lines = vec![format!(
        "{} buffer; {} °C for {} minutes.",
        report.options.buffer,
        report.options.temperature_milli_c as f64 / 1000.0,
        report.options.incubation_minutes
    )];
    for (index, formulation) in report.formulations.iter().enumerate() {
        let name = formulation
            .formulation
            .as_ref()
            .map(|form| form.name.clone())
            .or_else(|| {
                report
                    .selection
                    .enzymes
                    .iter()
                    .find(|enzyme| enzyme.id == formulation.enzyme_id)
                    .map(|enzyme| enzyme.enzyme.name.clone())
            })
            .unwrap_or_else(|| format!("Enzyme {}", index + 1));
        lines.push(format!("Enzyme: {name}."));
        if formulation.activity.status != EvidenceStatus::Known
            || formulation.temperature.status != EvidenceStatus::Known
        {
            lines.push(format!(
                "{name}: buffer activity {}; temperature {}.",
                formulation.activity.status.label(),
                formulation.temperature.status.label()
            ));
        }
        if let Some(form) = &formulation.formulation {
            for index in &formulation.activity.evidence_indices {
                let fact = &form.evidence[*index];
                let activity = match &fact.value {
                    catalog::FactValue::Percent(value) => format!("{value}% relative activity"),
                    catalog::FactValue::LessThanPercent(value) => {
                        format!("<{value}% relative activity")
                    }
                    catalog::FactValue::Untested => "buffer activity not tested".into(),
                    catalog::FactValue::Unknown(reason) => {
                        format!("buffer activity unknown: {reason}")
                    }
                    _ => continue,
                };
                let line = format!("{name}: {activity}.");
                if !lines.contains(&line) {
                    lines.push(line);
                }
                for qualifier in &fact.qualifiers {
                    if !lines.contains(qualifier) {
                        lines.push(qualifier.clone());
                    }
                }
            }
        }
        for warning in &formulation.incubation_duration.warnings {
            lines.push(format!(
                "Recorded guidance: no additional benefit beyond {} minutes for {name}.",
                warning.minutes
            ));
        }
        if formulation.incubation_duration.status != EvidenceStatus::Known {
            lines.push(format!(
                "{name}: duration guidance is unavailable for this incubation."
            ));
        }
    }
    if let Some(setup) = &report.setup {
        lines.extend(setup.protocol_lines(&report.formulations)?);
    }
    for source in &report.sources {
        lines.push(format!("{}: {}", source.publisher, source.url));
    }
    Ok(lines)
}

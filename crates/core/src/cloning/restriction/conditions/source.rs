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
        let mut lines = vec![
            format!("Reaction conditions: {}.", self.report.documentary_status.label()),
            format!("Catalogue edition {}.", self.report.catalog_edition),
            format!("{} at {}.{:03} °C for {} minutes; minimum recorded activity {}%; activity assay {}; temperature assay {}.", self.report.options.buffer, self.report.options.temperature_milli_c / 1000, self.report.options.temperature_milli_c % 1000, self.report.options.incubation_minutes, self.report.options.minimum_activity_percent, self.report.options.activity_context.as_deref().unwrap_or("not selected"), self.report.options.temperature_context.as_deref().unwrap_or("not selected")),
            "Assay activity does not predict digestion yield; methylation and star activity require separate review.".into(),
        ];
        let names = self
            .report
            .formulations
            .iter()
            .map(|row| {
                row.formulation
                    .as_ref()
                    .map(|form| form.name.clone())
                    .unwrap_or_else(|| row.enzyme_id.clone())
            })
            .collect::<Vec<_>>();
        lines.extend(self.report.recommendations.protocol_lines(&names));
        for formulation in &self.report.formulations {
            lines.push(format!(
                "{}: activity {}; incubation temperature {}.",
                formulation
                    .formulation
                    .as_ref()
                    .map(|form| form.name.as_str())
                    .unwrap_or(&formulation.enzyme_id),
                formulation.activity.status.label(),
                formulation.temperature.status.label()
            ));
            if let Some(form) = &formulation.formulation {
                if let Some(setup) = &form.setup {
                    for instruction in &setup.heat_inactivation {
                        lines.push(format!("Heat-inactivation guidance for {}: {} °C for {} minutes; complete inactivation in this mixture is not established.", form.name, instruction.temperature_milli_c as f64 / 1000.0, instruction.minutes));
                    }
                }
                for index in &formulation.activity.evidence_indices {
                    let fact = &form.evidence[*index];
                    lines.push(format!(
                        "Activity assay {}: {}.",
                        fact.context,
                        match &fact.value {
                            catalog::FactValue::Percent(value) =>
                                format!("{value}% relative activity"),
                            catalog::FactValue::LessThanPercent(value) =>
                                format!("<{value}% relative activity"),
                            catalog::FactValue::Untested => "Not tested".into(),
                            catalog::FactValue::Unknown(reason) => reason.clone(),
                            _ => "No relative activity value".into(),
                        }
                    ));
                    lines.extend(fact.qualifiers.iter().cloned());
                }
            }
        }
        if let Some(setup) = &self.report.setup {
            lines.extend(setup.protocol_lines()?);
        }
        for formulation in &self.report.formulations {
            lines.push(format!(
                "Incubation guidance for {}: {}. {}",
                formulation.enzyme_id,
                formulation.incubation_duration.status.label(),
                formulation.incubation_duration.explanation
            ));
            lines.extend(
                formulation
                    .incubation_duration
                    .warnings
                    .iter()
                    .map(|warning| warning.message.clone()),
            );
            lines.extend(formulation.star_risk.reasons.iter().cloned());
        }
        for source in &self.report.sources {
            lines.push(format!(
                "Source: {} — {} ({}; reviewed {}).",
                source.publisher, source.url, source.edition, source.retrieved_on
            ));
        }
        Ok(lines)
    }
}

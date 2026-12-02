//! Exact arithmetic over explicitly declared components, not reaction kinetics.
use super::{ChosenFormulation, bad, bounded, hash, text};
use collagene_model::Error;
use collagene_protocol_units::{Mass, MassUnit, Rational, Volume, VolumeUnit};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const ENGINE_VERSION: &str = "restriction-setup-1";
pub const MAX_CONTEXT_BYTES: usize = 32 * 1024;
pub const MAX_REPORT_BYTES: usize = 128 * 1024;
const STATEMENT: &str = "Exact arithmetic over caller-declared components and stock units only. Known partial sums are not complete concentrations. Catalogue stock glycerol and unit assays are documentary context, never autofilled quantities. Enzyme units and units per microgram do not predict fractional digestion, completion, star activity, methylation or experimental success.";
macro_rules! dto {
    ($item:item) => {
        #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
dto! {
    pub struct Context {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub final_volume: Option<Volume>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Component, 128>")]
        pub components: Vec<Component>,
        pub components_complete: bool,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub substrate: Option<Substrate>,
    }
}
dto! {
    pub struct Component {
        pub id: String,
        pub label: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub volume: Option<Volume>,
        /// Explicit v/v fraction, not a percentage and not inferred from the catalogue.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub glycerol_fraction: Option<Rational>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub enzyme: Option<EnzymeStock>,
    }
}
dto! {
    pub struct EnzymeStock {
        pub enzyme_id: String,
        pub formulation_id: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub units_per_microliter: Option<Rational>,
    }
}
dto! {
    pub struct Substrate {
        pub description: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub mass: Option<Mass>,
    }
}
dto! {
    pub struct VolumeTotal {
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value"))]
        pub known: Volume,
        pub complete: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub missing_components: Vec<String>,
    }
}
dto! {
    pub struct ComponentResult {
        pub id: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub glycerol_volume: Option<Volume>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub enzyme_units: Option<Rational>,
    }
}
dto! {
    pub struct EnzymeTotal {
        pub enzyme_id: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub formulation_id: Option<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub component_ids: Vec<String>,
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value"))]
        pub known_units: Rational,
        pub complete: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub missing_components: Vec<String>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub units_per_microgram: Option<Rational>,
    }
}
dto! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub components_complete: bool,
        pub component_volume: VolumeTotal,
        pub glycerol_volume: VolumeTotal,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub known_glycerol_fraction: Option<Rational>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(with = "serde_json::Value", required))]
        pub final_glycerol_fraction: Option<Rational>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ComponentResult, 128>")]
        pub components: Vec<ComponentResult>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, EnzymeTotal, 64>")]
        pub enzymes: Vec<EnzymeTotal>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 512>")]
        pub unknowns: Vec<String>,
        pub statement: String,
        pub report_revision: String,
    }
}
fn arithmetic(error: collagene_protocol_units::Error) -> Error {
    bad(&format!("exact setup arithmetic: {error}"))
}
impl Context {
    pub fn validate(&self) -> Result<(), Error> {
        if self.components.len() > 128 {
            return Err(Error::TooLarge);
        }
        bounded(self, MAX_CONTEXT_BYTES)?;
        if self.final_volume.is_some_and(Volume::is_zero) {
            return Err(bad("declared final volume must be positive"));
        }
        let mut ids = BTreeSet::new();
        let mut volumes = Vec::with_capacity(self.components.len());
        for component in &self.components {
            if !text(&component.id, 96)
                || !text(&component.label, 256)
                || !ids.insert(&component.id)
            {
                return Err(bad(
                    "component IDs must be distinct and bounded; labels must be explicit",
                ));
            }
            if component
                .glycerol_fraction
                .is_some_and(|fraction| fraction > Rational::ONE)
            {
                return Err(bad("glycerol fraction must be between zero and one v/v"));
            }
            if let Some(volume) = component.volume {
                volumes.push(volume.canonical());
            }
            if let Some(stock) = &component.enzyme {
                if !text(&stock.enzyme_id, 96) || !text(&stock.formulation_id, 96) {
                    return Err(bad(
                        "enzyme stock requires exact enzyme and formulation IDs",
                    ));
                }
            }
        }
        let known = Rational::checked_sum(&volumes).map_err(arithmetic)?;
        if self
            .final_volume
            .is_some_and(|volume| known > volume.canonical())
        {
            return Err(bad(
                "known component volumes exceed the declared final volume",
            ));
        }
        if let Some(substrate) = &self.substrate {
            if !text(&substrate.description, 1024) || substrate.mass.is_some_and(Mass::is_zero) {
                return Err(bad(
                    "substrate description must be explicit and a declared mass positive",
                ));
            }
        }
        Ok(())
    }
    pub fn validate_for(&self, choices: &[ChosenFormulation]) -> Result<(), Error> {
        self.validate()?;
        if choices.is_empty() || choices.len() > 64 {
            return Err(Error::TooLarge);
        }
        let mut ids = BTreeSet::new();
        for choice in choices {
            if !text(&choice.enzyme_id, 96)
                || !ids.insert(&choice.enzyme_id)
                || choice
                    .formulation_id
                    .as_ref()
                    .is_some_and(|id| !text(id, 96))
            {
                return Err(bad("invalid setup formulation choices"));
            }
        }
        for component in &self.components {
            if let Some(stock) = &component.enzyme {
                if !choices.iter().any(|choice| {
                    choice.enzyme_id == stock.enzyme_id
                        && choice.formulation_id.as_ref() == Some(&stock.formulation_id)
                }) {
                    return Err(bad(
                        "enzyme stock differs from the explicitly selected exact formulation",
                    ));
                }
            }
        }
        Ok(())
    }
}
impl Report {
    fn identity(&self) -> Result<String, Error> {
        hash(&(
            ENGINE_VERSION,
            &self.context_revision,
            self.components_complete,
            &self.component_volume,
            &self.glycerol_volume,
            &self.known_glycerol_fraction,
            &self.final_glycerol_fraction,
            &self.components,
            &self.enzymes,
            &self.unknowns,
            &self.statement,
        ))
    }
    pub fn assess(context: &Context, choices: &[ChosenFormulation]) -> Result<Self, Error> {
        context.validate_for(choices)?;
        let mut components = Vec::with_capacity(context.components.len());
        let mut volumes = Vec::with_capacity(context.components.len());
        let mut glycerol = Vec::with_capacity(context.components.len());
        let mut missing_volumes = Vec::new();
        let mut missing_glycerol = Vec::new();
        let mut unknowns = Vec::new();
        for component in &context.components {
            match component.volume {
                Some(volume) => volumes.push(volume.canonical()),
                None => missing_volumes.push(component.id.clone()),
            }
            let glycerol_volume = match (component.volume, component.glycerol_fraction) {
                (Some(volume), Some(fraction)) => Some(volume.scale(fraction).map_err(arithmetic)?),
                _ => {
                    missing_glycerol.push(component.id.clone());
                    None
                }
            };
            if let Some(volume) = glycerol_volume {
                glycerol.push(volume.canonical());
            }
            let enzyme_units = match (&component.enzyme, component.volume) {
                (Some(stock), Some(volume)) => stock
                    .units_per_microliter
                    .map(|units| {
                        volume
                            .in_unit(VolumeUnit::Microliter)
                            .and_then(|volume| volume.checked_mul(units))
                    })
                    .transpose()
                    .map_err(arithmetic)?,
                _ => None,
            };
            if component.volume.is_none() {
                unknowns.push(format!(
                    "Component {} has no declared volume.",
                    component.id
                ));
            }
            if component.glycerol_fraction.is_none() {
                unknowns.push(format!(
                    "Component {} has no declared glycerol fraction.",
                    component.id
                ));
            }
            if component
                .enzyme
                .as_ref()
                .is_some_and(|stock| stock.units_per_microliter.is_none())
            {
                unknowns.push(format!(
                    "Component {} has no declared enzyme stock units per microliter.",
                    component.id
                ));
            }
            components.push(ComponentResult {
                id: component.id.clone(),
                glycerol_volume,
                enzyme_units,
            });
        }
        let mut component_volume = VolumeTotal {
            known: Volume::from_unit(
                Rational::checked_sum(&volumes).map_err(arithmetic)?,
                VolumeUnit::Nanoliter,
            )
            .map_err(arithmetic)?,
            complete: context.components_complete && missing_volumes.is_empty(),
            missing_components: missing_volumes,
        };
        let mut glycerol_volume = VolumeTotal {
            known: Volume::from_unit(
                Rational::checked_sum(&glycerol).map_err(arithmetic)?,
                VolumeUnit::Nanoliter,
            )
            .map_err(arithmetic)?,
            complete: context.components_complete && missing_glycerol.is_empty(),
            missing_components: missing_glycerol,
        };
        if context
            .final_volume
            .is_some_and(|volume| volume != component_volume.known)
            && component_volume.missing_components.is_empty()
        {
            component_volume.complete = false;
            glycerol_volume.complete = false;
            unknowns.push("Known component volumes do not equal the declared final volume; unaccounted volume is not assumed to be glycerol-free water.".into());
        }
        let known_glycerol_fraction = context
            .final_volume
            .map(|volume| {
                glycerol_volume
                    .known
                    .canonical()
                    .checked_div(volume.canonical())
            })
            .transpose()
            .map_err(arithmetic)?;
        let final_glycerol_fraction = if glycerol_volume.complete && component_volume.complete {
            known_glycerol_fraction
        } else {
            None
        };
        let mass = context
            .substrate
            .as_ref()
            .and_then(|substrate| substrate.mass)
            .map(|mass| mass.in_unit(MassUnit::Microgram))
            .transpose()
            .map_err(arithmetic)?;
        let mut enzymes = Vec::with_capacity(choices.len());
        for choice in choices {
            let mut values = Vec::new();
            let mut component_ids = Vec::new();
            let mut missing_components = Vec::new();
            for (component, result) in context.components.iter().zip(&components) {
                if component
                    .enzyme
                    .as_ref()
                    .is_none_or(|stock| stock.enzyme_id != choice.enzyme_id)
                {
                    continue;
                }
                component_ids.push(component.id.clone());
                match result.enzyme_units {
                    Some(units) => values.push(units),
                    None => missing_components.push(component.id.clone()),
                }
            }
            let known_units = Rational::checked_sum(&values).map_err(arithmetic)?;
            let complete = context.components_complete
                && !component_ids.is_empty()
                && missing_components.is_empty();
            let units_per_microgram = if complete {
                mass.map(|mass| known_units.checked_div(mass))
                    .transpose()
                    .map_err(arithmetic)?
            } else {
                None
            };
            if component_ids.is_empty() {
                unknowns.push(format!(
                    "No exact stock component was declared for enzyme {}.",
                    choice.enzyme_id
                ));
            }
            enzymes.push(EnzymeTotal {
                enzyme_id: choice.enzyme_id.clone(),
                formulation_id: choice.formulation_id.clone(),
                component_ids,
                known_units,
                complete,
                missing_components,
                units_per_microgram,
            });
        }
        if !context.components_complete {
            unknowns.push("All contributors have not been declared; sums remain partial.".into());
        }
        if context.final_volume.is_none() {
            unknowns.push(
                "Final volume is unknown; no final glycerol fraction can be calculated.".into(),
            );
        }
        if mass.is_none() {
            unknowns.push(
                "Positive substrate mass is unknown; no units per microgram are calculated.".into(),
            );
        }
        let mut report = Self {
            engine_version: ENGINE_VERSION.into(),
            context_revision: hash(&(ENGINE_VERSION, context, choices))?,
            components_complete: context.components_complete,
            component_volume,
            glycerol_volume,
            known_glycerol_fraction,
            final_glycerol_fraction,
            components,
            enzymes,
            unknowns,
            statement: STATEMENT.into(),
            report_revision: String::new(),
        };
        report.report_revision = report.identity()?;
        report.validate()?;
        Ok(report)
    }
    pub fn validate(&self) -> Result<(), Error> {
        bounded(self, MAX_REPORT_BYTES)?;
        if self.engine_version != ENGINE_VERSION
            || self.statement != STATEMENT
            || self.components.len() > 128
            || self.enzymes.is_empty()
            || self.enzymes.len() > 64
            || self.unknowns.len() > 512
            || self.unknowns.iter().any(|value| !text(value, 1024))
            || self.component_volume.missing_components.len() > 128
            || self.glycerol_volume.missing_components.len() > 128
            || self.context_revision.len() != 64
            || !self
                .context_revision
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
            || self.report_revision != self.identity()?
        {
            return Err(bad("invalid exact setup report identity or bounds"));
        }
        let mut component_ids = BTreeSet::new();
        for component in &self.components {
            if !text(&component.id, 96) || !component_ids.insert(component.id.as_str()) {
                return Err(bad("invalid or duplicate setup component witness"));
            }
        }
        for total in [&self.component_volume, &self.glycerol_volume] {
            let mut missing = BTreeSet::new();
            if total
                .missing_components
                .iter()
                .any(|id| !component_ids.contains(id.as_str()) || !missing.insert(id))
                || (total.complete
                    && (!self.components_complete || !total.missing_components.is_empty()))
            {
                return Err(bad("invalid setup partial volume witness"));
            }
        }
        let glycerol = self
            .components
            .iter()
            .filter_map(|component| component.glycerol_volume.map(Volume::canonical))
            .collect::<Vec<_>>();
        if Rational::checked_sum(&glycerol).map_err(arithmetic)?
            != self.glycerol_volume.known.canonical()
            || self.glycerol_volume.known > self.component_volume.known
            || self
                .known_glycerol_fraction
                .is_some_and(|value| value > Rational::ONE)
            || self.final_glycerol_fraction.is_some_and(|value| {
                Some(value) != self.known_glycerol_fraction
                    || !self.glycerol_volume.complete
                    || !self.component_volume.complete
            })
        {
            return Err(bad("invalid exact glycerol witness"));
        }
        let mut enzymes = BTreeSet::new();
        let mut assigned = BTreeSet::new();
        for enzyme in &self.enzymes {
            if !text(&enzyme.enzyme_id, 96)
                || !enzymes.insert(&enzyme.enzyme_id)
                || enzyme
                    .formulation_id
                    .as_ref()
                    .is_some_and(|id| !text(id, 96))
                || enzyme.component_ids.len() > 128
                || enzyme.missing_components.len() > 128
            {
                return Err(bad("invalid enzyme amount witness"));
            }
            let mut values = Vec::new();
            let mut missing = Vec::new();
            for id in &enzyme.component_ids {
                let component = self
                    .components
                    .iter()
                    .find(|component| &component.id == id)
                    .ok_or_else(|| bad("enzyme component witness unavailable"))?;
                if !assigned.insert(id) {
                    return Err(bad("enzyme component counted more than once"));
                }
                match component.enzyme_units {
                    Some(value) => values.push(value),
                    None => missing.push(id.clone()),
                }
            }
            if missing != enzyme.missing_components
                || Rational::checked_sum(&values).map_err(arithmetic)? != enzyme.known_units
                || (enzyme.complete
                    && (!self.components_complete
                        || enzyme.component_ids.is_empty()
                        || !missing.is_empty()))
                || (!enzyme.component_ids.is_empty() && enzyme.formulation_id.is_none())
                || (!enzyme.complete && enzyme.units_per_microgram.is_some())
            {
                return Err(bad("invalid exact/partial enzyme total"));
            }
        }
        if self
            .components
            .iter()
            .any(|component| component.enzyme_units.is_some() && !assigned.contains(&component.id))
        {
            return Err(bad("enzyme unit witness has no exact formulation total"));
        }
        Ok(())
    }
    pub fn validate_for(
        &self,
        context: &Context,
        choices: &[ChosenFormulation],
    ) -> Result<(), Error> {
        self.validate()?;
        if self != &Self::assess(context, choices)? {
            return Err(bad("setup arithmetic differs from exact declared operands"));
        }
        Ok(())
    }
    pub fn protocol_lines(
        &self,
        formulations: &[super::FormulationAssessment],
    ) -> Result<Vec<String>, Error> {
        self.validate()?;
        let mut lines = vec![
            format!(
                "Component volume: {} nL{}; glycerol: {} nL{}.",
                self.component_volume.known.canonical(),
                if self.component_volume.complete {
                    ""
                } else {
                    " (partial)"
                },
                self.glycerol_volume.known.canonical(),
                if self.glycerol_volume.complete {
                    ""
                } else {
                    " (partial)"
                }
            ),
            format!(
                "Final glycerol (v/v): {}.",
                self.final_glycerol_fraction
                    .map_or_else(|| "unspecified".into(), |value| value.to_string())
            ),
        ];
        for (index, enzyme) in self.enzymes.iter().enumerate() {
            let name = formulations
                .iter()
                .find(|form| form.enzyme_id == enzyme.enzyme_id)
                .and_then(|form| form.formulation.as_ref())
                .map(|form| form.name.clone())
                .unwrap_or_else(|| format!("Enzyme {}", index + 1));
            lines.push(format!(
                "{name}: {} U{}; U/µg {}.",
                enzyme.known_units,
                if enzyme.complete { "" } else { " (partial)" },
                enzyme
                    .units_per_microgram
                    .map_or_else(|| "unspecified".into(), |value| value.to_string())
            ));
            if enzyme.component_ids.is_empty() {
                lines.push(format!("{name}: stock amount not specified."));
            }
        }
        if !self.components_complete {
            lines.push("Some reaction components are not specified.".into());
        }
        Ok(lines)
    }
}

#[cfg(test)]
mod tests;

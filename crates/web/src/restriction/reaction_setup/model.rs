//! Persist incomplete/disabled numeric text; native context validation owns science.
use crate::protocol::protocol_quantities_model::{optional_number, volume};
use collagene_core::{
    cloning::restriction::conditions::{ChosenFormulation, setup as native},
    output::quantities::units,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct StockDraft {
    pub enzyme_id: String,
    pub formulation_id: String,
    pub units_per_microliter: String,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ComponentDraft {
    pub id: String,
    pub label: String,
    pub volume: String,
    pub volume_unit: String,
    pub glycerol_fraction: String,
    #[serde(deserialize_with = "Option::deserialize")]
    pub enzyme: Option<StockDraft>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct SetupDraft {
    pub enabled: bool,
    pub final_volume: String,
    pub final_volume_unit: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ComponentDraft, 128>")]
    pub components: Vec<ComponentDraft>,
    pub components_complete: bool,
    pub substrate_enabled: bool,
    pub substrate_description: String,
    pub substrate_mass: String,
    pub substrate_mass_unit: String,
    pub next_id: u64,
}
impl Default for SetupDraft {
    fn default() -> Self {
        Self {
            enabled: false,
            final_volume: String::new(),
            final_volume_unit: "uL".into(),
            components: Vec::new(),
            components_complete: false,
            substrate_enabled: false,
            substrate_description: String::new(),
            substrate_mass: String::new(),
            substrate_mass_unit: "ng".into(),
            next_id: 1,
        }
    }
}
impl SetupDraft {
    pub fn validate_raw(&self) -> Result<(), String> {
        let mut ids = BTreeSet::new();
        if self.components.len() > 128
            || self.substrate_description.len() > 256
            || [&self.final_volume, &self.substrate_mass]
                .iter()
                .any(|value| value.len() > 64)
            || [&self.final_volume_unit, &self.substrate_mass_unit]
                .iter()
                .any(|value| value.len() > 16)
        {
            return Err("Reaction quantities exceed their editable field bounds.".into());
        }
        for row in &self.components {
            if row.id.is_empty()
                || row.id.len() > 128
                || !ids.insert(&row.id)
                || row.label.len() > 256
                || row.volume_unit.len() > 16
                || [&row.volume, &row.glycerol_fraction]
                    .iter()
                    .any(|value| value.len() > 64)
                || row.enzyme.as_ref().is_some_and(|enzyme| {
                    enzyme.enzyme_id.len() > 256
                        || enzyme.formulation_id.len() > 256
                        || enzyme.units_per_microliter.len() > 64
                })
            {
                return Err("A reaction component exceeds its editable field bounds or repeats an identity.".into());
            }
        }
        Ok(())
    }
    pub fn context(
        &self,
        choices: &[ChosenFormulation],
    ) -> Result<Option<native::Context>, String> {
        self.validate_raw()?;
        if !self.enabled {
            return Ok(None);
        }
        let components = self
            .components
            .iter()
            .map(|row| {
                Ok(native::Component {
                    id: row.id.clone(),
                    label: row.label.clone(),
                    volume: volume(&row.volume, &row.volume_unit)?,
                    glycerol_fraction: optional_number(&row.glycerol_fraction)?,
                    enzyme: row
                        .enzyme
                        .as_ref()
                        .map(|enzyme| {
                            Ok::<_, String>(native::EnzymeStock {
                                enzyme_id: enzyme.enzyme_id.clone(),
                                formulation_id: enzyme.formulation_id.clone(),
                                units_per_microliter: optional_number(
                                    &enzyme.units_per_microliter,
                                )?,
                            })
                        })
                        .transpose()?,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let substrate = if self.substrate_enabled {
            Some(native::Substrate {
                description: self.substrate_description.clone(),
                mass: optional_number(&self.substrate_mass)?
                    .map(|value| {
                        let unit = units::MassUnit::parse(&self.substrate_mass_unit)
                            .map_err(|error| error.to_string())?;
                        units::Mass::from_unit(value, unit).map_err(|error| error.to_string())
                    })
                    .transpose()?,
            })
        } else {
            None
        };
        let context = native::Context {
            final_volume: volume(&self.final_volume, &self.final_volume_unit)?,
            components,
            components_complete: self.components_complete,
            substrate,
        };
        context
            .validate_for(choices)
            .map_err(|error| error.to_string())?;
        Ok(Some(context))
    }
    pub fn from_saved(context: native::Context) -> Self {
        Self {
            enabled: true,
            final_volume: context
                .final_volume
                .map(|value| value.canonical().to_string())
                .unwrap_or_default(),
            final_volume_unit: "nL".into(),
            components: context
                .components
                .into_iter()
                .map(|row| ComponentDraft {
                    id: row.id,
                    label: row.label,
                    volume: row
                        .volume
                        .map(|value| value.canonical().to_string())
                        .unwrap_or_default(),
                    volume_unit: "nL".into(),
                    glycerol_fraction: row
                        .glycerol_fraction
                        .map(|value| value.to_string())
                        .unwrap_or_default(),
                    enzyme: row.enzyme.map(|enzyme| StockDraft {
                        enzyme_id: enzyme.enzyme_id,
                        formulation_id: enzyme.formulation_id,
                        units_per_microliter: enzyme
                            .units_per_microliter
                            .map(|value| value.to_string())
                            .unwrap_or_default(),
                    }),
                })
                .collect(),
            components_complete: context.components_complete,
            substrate_enabled: context.substrate.is_some(),
            substrate_description: context
                .substrate
                .as_ref()
                .map(|value| value.description.clone())
                .unwrap_or_default(),
            substrate_mass: context
                .substrate
                .and_then(|value| value.mass)
                .map(|value| value.canonical().to_string())
                .unwrap_or_default(),
            substrate_mass_unit: "ng".into(),
            next_id: 1,
        }
    }
    pub fn add_component(
        &mut self,
        enzyme: Option<(String, String, String)>,
    ) -> Result<(), String> {
        self.validate_raw()?;
        if enzyme.as_ref().is_some_and(|(enzyme, formulation, label)| {
            enzyme.len() > 256 || formulation.len() > 256 || label.len() > 256
        }) {
            return Err("Stock component identity/label exceeds its field bound.".into());
        }
        if self.components.len() == 128 {
            return Err("At most 128 reaction components.".into());
        }
        let id = loop {
            let id = format!("reaction-component-{}", self.next_id);
            self.next_id = self
                .next_id
                .checked_add(1)
                .ok_or("Component identity counter exhausted.")?;
            if !self.components.iter().any(|row| row.id == id) {
                break id;
            }
        };
        let (label, enzyme) = match enzyme {
            Some((enzyme_id, formulation_id, label)) => (
                label,
                Some(StockDraft {
                    enzyme_id,
                    formulation_id,
                    units_per_microliter: String::new(),
                }),
            ),
            None => (String::new(), None),
        };
        self.components.push(ComponentDraft {
            id,
            label,
            volume: String::new(),
            volume_unit: "uL".into(),
            glycerol_fraction: String::new(),
            enzyme,
        });
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn choices() -> Vec<ChosenFormulation> {
        vec![ChosenFormulation {
            enzyme_id: "enzyme".into(),
            formulation_id: Some("stock-form".into()),
        }]
    }
    #[test]
    fn exact_units_roundtrip_preserves_missing_facts_and_stock_pins() {
        let mut draft = SetupDraft {
            enabled: true,
            final_volume: "25/2".into(),
            ..SetupDraft::default()
        };
        draft
            .add_component(Some((
                "enzyme".into(),
                "stock-form".into(),
                "Declared stock".into(),
            )))
            .unwrap();
        draft.components[0].volume = "0.25".into();
        draft.components[0].glycerol_fraction = "1/2".into();
        draft.components[0]
            .enzyme
            .as_mut()
            .unwrap()
            .units_per_microliter = "20".into();
        draft.substrate_enabled = true;
        draft.substrate_description = "Declared DNA".into();
        draft.substrate_mass = "0.125".into();
        draft.substrate_mass_unit = "ug".into();
        let context = draft.context(&choices()).unwrap().unwrap();
        assert_eq!(
            context.final_volume.unwrap().canonical(),
            units::Rational::integer(12500)
        );
        assert_eq!(
            context.components[0].volume.unwrap().canonical(),
            units::Rational::integer(250)
        );
        assert_eq!(
            context
                .substrate
                .as_ref()
                .unwrap()
                .mass
                .unwrap()
                .canonical(),
            units::Rational::integer(125)
        );
        assert_eq!(
            SetupDraft::from_saved(context.clone())
                .context(&choices())
                .unwrap(),
            Some(context)
        );
        draft.components[0].glycerol_fraction.clear();
        draft.components[0]
            .enzyme
            .as_mut()
            .unwrap()
            .units_per_microliter
            .clear();
        let unknown = draft.context(&choices()).unwrap().unwrap();
        assert!(unknown.components[0].glycerol_fraction.is_none());
        assert!(
            unknown.components[0]
                .enzyme
                .as_ref()
                .unwrap()
                .units_per_microliter
                .is_none()
        );
        let changed = vec![ChosenFormulation {
            enzyme_id: "enzyme".into(),
            formulation_id: Some("other-stock".into()),
        }];
        assert!(draft.context(&changed).is_err());
    }
    #[test]
    fn disabled_incomplete_text_is_retained_but_still_bounded() {
        let mut draft = SetupDraft::default();
        draft.final_volume = "1.".into();
        draft.add_component(None).unwrap();
        draft.components[0].label = "Unspecified contributor".into();
        let raw = serde_json::to_vec(&draft).unwrap();
        assert_eq!(serde_json::from_slice::<SetupDraft>(&raw).unwrap(), draft);
        assert!(draft.context(&[]).unwrap().is_none());
        draft.components[0].glycerol_fraction = "0".repeat(65);
        assert!(draft.validate_raw().is_err());
    }
}

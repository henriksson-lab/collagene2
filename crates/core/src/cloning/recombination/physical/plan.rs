//! One source-prefix compiler for physical exchange plans. These declarations
//! confer no material authority: the verifier reconstructs every saved origin.
use crate::{
    chemistry::tracked_duplex::GenerationAssumptions,
    material::run::MaterialOrigin,
    planning::plan::{Operation, PlanInput, Source, TopoSource},
};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Parent {
    pub input_id: String,
    pub role: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub origin: Option<MaterialOrigin>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub generation: Option<GenerationAssumptions>,
}

/// Prepare a standalone prefix. Callers append the physical exchange operation
/// using returned sources; indexes are relative to this new prefix, not an
/// existing arbitrary plan. No scientific search or saved replay runs here.
pub fn prepare_sources(
    inputs: &[PlanInput],
    parents: &[Parent],
) -> Result<(Vec<Operation>, Vec<TopoSource>), Error> {
    if !(2..=5).contains(&parents.len()) || inputs.len() > 1000 {
        return Err(Error::TooLarge);
    }
    crate::material::capsule::native_origins_preflight(parents.iter().filter_map(|parent| {
        parent.origin.as_ref().map(|origin| match origin {
            MaterialOrigin::Run(origin) => crate::material::capsule::NativeOriginRef::Run(origin),
            MaterialOrigin::Derived(origin) => {
                crate::material::capsule::NativeOriginRef::Derived(origin)
            }
        })
    }))?;
    crate::encoding::bounded_json::preflight(&parents, 32 << 20)?;
    let selected = parents
        .iter()
        .filter_map(|parent| {
            inputs
                .iter()
                .find(|input| input.id == parent.input_id)
                .map(|input| &input.molecule)
        })
        .collect::<Vec<_>>();
    collagene_model::bounds::model_preflight(&selected)?;
    let mut roles = BTreeSet::new();
    let mut input_ids = BTreeSet::new();
    for input in inputs {
        if input.id.trim().is_empty()
            || input.id.len() > 128
            || input.id.chars().any(char::is_control)
            || !input_ids.insert(input.id.as_str())
        {
            return Err(Error::Format(
                "Physical exchange input identifiers must be bounded and unique".into(),
            ));
        }
    }
    for parent in parents {
        if parent.role.trim().is_empty()
            || parent.role.len() > 256
            || parent.role.chars().any(char::is_control)
            || !roles.insert(parent.role.as_str())
            || !input_ids.contains(parent.input_id.as_str())
        {
            return Err(Error::Format(
                "Physical exchange requires unique roles and available exact input identifiers"
                    .into(),
            ));
        }
        let input = inputs
            .iter()
            .find(|input| input.id == parent.input_id)
            .ok_or_else(|| Error::Format("Physical exchange input disappeared".into()))?;
        input.molecule.validate()?;
        if input.revision != input.molecule.revision() {
            return Err(Error::Format(
                "Physical exchange input revision changed".into(),
            ));
        }
        if parent.origin.is_some() && parent.generation.is_some() {
            return Err(Error::Format(
                "Saved native exchange material cannot receive an original-generation reset".into(),
            ));
        }
        if let Some(generation) = &parent.generation {
            generation.validate()?;
        }
        if let Some(origin) = &parent.origin {
            origin.validate_documentary()?;
            if origin.event().revision != input.revision {
                return Err(Error::Format(
                    "Physical exchange origin differs from its selected input revision".into(),
                ));
            }
        }
    }
    let mut steps = Vec::with_capacity(parents.len());
    let mut sources = Vec::with_capacity(parents.len());
    for parent in parents {
        let original = Source::Input(parent.input_id.clone());
        let operation = match (&parent.origin, &parent.generation) {
            (Some(MaterialOrigin::Run(origin)), None) => Some(Operation::ReconstructRunProduct {
                template: original.clone(),
                origin: origin.clone(),
            }),
            (Some(MaterialOrigin::Derived(origin)), None) => Some(Operation::ReconstructMaterial {
                template: original.clone(),
                origin: origin.clone(),
            }),
            (None, Some(assumptions)) => Some(Operation::DeclareSourceModifications {
                template: original.clone(),
                assumptions: assumptions.clone(),
            }),
            (None, None) => None,
            _ => {
                return Err(Error::Format(
                    "Physical exchange source policy changed".into(),
                ));
            }
        };
        let source = if let Some(operation) = operation {
            let index = steps.len();
            steps.push(operation);
            Source::Step(index)
        } else {
            original
        };
        sources.push(TopoSource {
            role: parent.role.clone(),
            source,
        });
    }
    Ok((steps, sources))
}

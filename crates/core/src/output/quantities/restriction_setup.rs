//! Exact comparison of retained digest setup declarations and quantity arithmetic.
//! A match connects two declarations; it does not establish reaction success.
use super::{Reaction, ReactionReport, Request, encode};
use crate::{
    cloning::restriction::{catalog, conditions},
    planning::plan::{DesignPlan, Operation},
};
use collagene_model::Error;
use collagene_protocol_units::Volume;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Status {
    ExactVolumeMatch,
    MissingDeclaration,
    VolumeMismatch,
}

impl Status {
    fn combined(values: impl Iterator<Item = Self>) -> Self {
        let mut result = Self::ExactVolumeMatch;
        for value in values {
            match value {
                Self::VolumeMismatch => return value,
                Self::MissingDeclaration => result = value,
                Self::ExactVolumeMatch => {}
            }
        }
        result
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct VolumeComparison {
    pub component_id: String,
    pub declared_component: bool,
    pub quantity_component: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(
        feature = "json-schema",
        schemars(with = "serde_json::Value", required)
    )]
    pub declared: Option<Volume>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(
        feature = "json-schema",
        schemars(with = "serde_json::Value", required)
    )]
    pub quantity: Option<Volume>,
    pub status: Status,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Review {
    pub reaction_id: String,
    pub step_index: usize,
    /// Documentary choices from the retained operation, never a reconstructed product.
    pub conditions: conditions::ConditionsReport,
    pub final_volume: VolumeComparison,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, VolumeComparison, 257>")]
    pub components: Vec<VolumeComparison>,
    pub status: Status,
}

impl VolumeComparison {
    fn new(
        component_id: String,
        declared_component: bool,
        quantity_component: bool,
        declared: Option<Volume>,
        quantity: Option<Volume>,
    ) -> Self {
        let status = match (declared, quantity) {
            (Some(a), Some(b)) if declared_component && quantity_component => {
                if a == b {
                    Status::ExactVolumeMatch
                } else {
                    Status::VolumeMismatch
                }
            }
            _ => Status::MissingDeclaration,
        };
        Self {
            component_id,
            declared_component,
            quantity_component,
            declared,
            quantity,
            status,
        }
    }
}

impl Review {
    fn new(
        reaction: &Reaction,
        quantities: &ReactionReport,
        conditions: conditions::ConditionsReport,
    ) -> Result<Self, Error> {
        let setup = conditions.options.setup.as_ref().ok_or_else(|| {
            super::bad("restriction setup comparison requires an explicit setup declaration")
        })?;
        let mut declared = BTreeMap::new();
        for component in &setup.components {
            declared.insert(component.id.as_str(), component.volume);
        }
        let mut actual = BTreeMap::new();
        for component in &quantities.components {
            actual.insert(component.component_id.as_str(), component.volume);
        }
        if let Some(fill) = &quantities.fill {
            actual.insert(fill.component_id.as_str(), Some(fill.volume));
        }
        let mut ids: Vec<_> = declared.keys().chain(actual.keys()).copied().collect();
        ids.sort_unstable();
        ids.dedup();
        let components: Vec<_> = ids
            .into_iter()
            .map(|id| {
                VolumeComparison::new(
                    id.into(),
                    declared.contains_key(id),
                    actual.contains_key(id),
                    declared.get(id).copied().flatten(),
                    actual.get(id).copied().flatten(),
                )
            })
            .collect();
        let final_volume = VolumeComparison::new(
            "Final reaction volume".into(),
            true,
            true,
            setup.final_volume,
            reaction.final_volume,
        );
        let status = Status::combined(
            std::iter::once(final_volume.status)
                .chain(components.iter().map(|component| component.status)),
        );
        Ok(Self {
            reaction_id: reaction.id.clone(),
            step_index: reaction.step_index,
            conditions,
            final_volume,
            components,
            status,
        })
    }

    fn validate_integrity(&self) -> Result<(), Error> {
        self.conditions.validate()?;
        if !super::text(&self.reaction_id, 128)
            || self.step_index >= 1000
            || self.components.len() > 257
        {
            return Err(super::bad(
                "restriction comparison shape exceeds its current profile",
            ));
        }
        let mut ids = std::collections::BTreeSet::new();
        for comparison in std::iter::once(&self.final_volume).chain(&self.components) {
            if !super::text(&comparison.component_id, 128) {
                return Err(super::bad("invalid setup comparison component ID"));
            }
            let rebuilt = VolumeComparison::new(
                comparison.component_id.clone(),
                comparison.declared_component,
                comparison.quantity_component,
                comparison.declared,
                comparison.quantity,
            );
            if &rebuilt != comparison {
                return Err(super::bad(
                    "setup volume comparison status contradicts its operands",
                ));
            }
        }
        for component in &self.components {
            if !ids.insert(&component.component_id) {
                return Err(super::bad("duplicate setup volume comparison component"));
            }
        }
        if self.status
            != Status::combined(
                std::iter::once(self.final_volume.status)
                    .chain(self.components.iter().map(|component| component.status)),
            )
        {
            return Err(super::bad(
                "setup comparison summary contradicts its components",
            ));
        }
        encode(self)?;
        Ok(())
    }

    fn validate(&self, request: &Request, reports: &[ReactionReport]) -> Result<(), Error> {
        self.validate_integrity()?;
        let index = request
            .reactions
            .iter()
            .position(|r| r.id == self.reaction_id && r.step_index == self.step_index)
            .ok_or_else(|| super::bad("setup comparison names an absent quantity reaction"))?;
        let rebuilt = Self::new(
            &request.reactions[index],
            &reports[index],
            self.conditions.clone(),
        )?;
        if self != &rebuilt {
            return Err(super::bad("restriction setup volume comparison changed"));
        }
        Ok(())
    }

    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_integrity()?;
        let mut lines = vec![
            format!("Restriction setup / reaction {} / operation {}: {:?}.", self.reaction_id, self.step_index + 1, self.status),
            "Setup calculations use the retained plan declaration. Only ExactVolumeMatch connects every declared component and final volume to this quantity document; it does not establish chemistry, substrate identity or experimental success.".into(),
            format!("Final volume: declared {}; quantity {}; {:?}.", super::volume(self.final_volume.declared), super::volume(self.final_volume.quantity), self.final_volume.status),
        ];
        for comparison in &self.components {
            lines.push(format!(
                "Setup component {}: declared {}; quantity {}; {:?}.",
                comparison.component_id,
                super::volume(comparison.declared),
                super::volume(comparison.quantity),
                comparison.status
            ));
        }
        if let Some(setup) = &self.conditions.setup {
            lines.extend(setup.protocol_lines(&self.conditions.formulations)?);
        }
        lines.push(format!(
            "Exact condition request {}; catalogue {} / {}; documentary activity/temperature {:?}.",
            self.conditions.request_revision,
            self.conditions.catalog_edition,
            self.conditions.catalog_content_hash,
            self.conditions.documentary_status
        ));
        for formulation in &self.conditions.formulations {
            lines.push(format!(
                "Retained formulation guidance: {}",
                String::from_utf8(encode(formulation)?).map_err(|_| Error::TooLarge)?
            ));
        }
        Ok(lines)
    }
}

/// Declared input pins only: no installed catalogue lookup or assessment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(super) struct RequestPin {
    reaction_id: String,
    step_index: usize,
    catalog_edition: String,
    catalog_content_hash: String,
    request_revision: String,
}
impl RequestPin {
    fn new(
        reaction_id: &str,
        step_index: usize,
        selection: &catalog::CatalogSelection,
        options: &conditions::ReactionConditions,
    ) -> Result<Self, Error> {
        selection.validate()?;
        options.validate(selection)?;
        Ok(Self {
            reaction_id: reaction_id.into(),
            step_index,
            catalog_edition: selection.catalog_edition.clone(),
            catalog_content_hash: selection.catalog_content_hash.clone(),
            request_revision: conditions::documentary_revision(selection, options)?,
        })
    }
}
pub(super) fn declared_pins(
    plan: &DesignPlan,
    request: &Request,
) -> Result<Vec<RequestPin>, Error> {
    request
        .reactions
        .iter()
        .filter_map(|reaction| {
            plan.steps
                .get(reaction.step_index)
                .and_then(declared_setup)
                .map(|(selection, options)| {
                    RequestPin::new(&reaction.id, reaction.step_index, selection, options)
                })
        })
        .collect()
}
pub(super) fn retained_pins(reviews: &[Review]) -> Result<Vec<RequestPin>, Error> {
    reviews
        .iter()
        .map(|review| {
            RequestPin::new(
                &review.reaction_id,
                review.step_index,
                &review.conditions.selection,
                &review.conditions.options,
            )
        })
        .collect()
}

/// The single extraction rule for the current catalogue-bound digest operations.
/// Modification-aware cleavage and ordinary catalogue cleavage retain the same
/// documentary setup shape; neither branch is reconstructed by this bridge.
fn declared_setup(
    operation: &Operation,
) -> Option<(&catalog::CatalogSelection, &conditions::ReactionConditions)> {
    match operation {
        Operation::CatalogDigest {
            selection,
            conditions: Some(options),
            ..
        }
        | Operation::CheckedDigest {
            selection,
            conditions: Some(options),
            ..
        } if options.setup.is_some() => Some((selection, options)),
        _ => None,
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn assess(
    plan: &DesignPlan,
    request: &Request,
    reports: &[ReactionReport],
) -> Result<Vec<Review>, Error> {
    if !request.reactions.iter().any(|reaction| {
        plan.steps
            .get(reaction.step_index)
            .and_then(declared_setup)
            .is_some()
    }) {
        return Ok(Vec::new());
    }
    let catalogue = catalog::builtin_catalog()?;
    let mut reviews = Vec::new();
    for (reaction, quantities) in request.reactions.iter().zip(reports) {
        let Some((selection, options)) =
            plan.steps.get(reaction.step_index).and_then(declared_setup)
        else {
            continue;
        };
        let conditions = conditions::assess(&catalogue, selection, options)?;
        reviews.push(Review::new(reaction, quantities, conditions)?);
        // Do not accumulate 128 maximum-sized condition reports before admission.
        encode(&reviews)?;
    }
    Ok(reviews)
}

pub(super) fn validate(
    request: &Request,
    reports: &[ReactionReport],
    reviews: &[Review],
) -> Result<(), Error> {
    if reviews.len() > request.reactions.len() {
        return Err(Error::TooLarge);
    }
    let mut indexes = std::collections::BTreeSet::new();
    for review in reviews {
        if !indexes.insert(review.step_index) {
            return Err(super::bad("duplicate restriction setup comparison"));
        }
        review.validate(request, reports)?;
    }
    Ok(())
}

/// Read one explicitly selected operation from exact retained plan/event bindings.
/// Copies declarations only; it performs no molecular reconstruction.
pub fn declared_context(
    workspace: &crate::documents::workspace::Workspace,
    request: &Request,
    step_index: usize,
) -> Result<Option<conditions::setup::Context>, Error> {
    if !request
        .reactions
        .iter()
        .any(|reaction| reaction.step_index == step_index)
    {
        return Err(super::bad(
            "choose the setup operation explicitly in this quantity request",
        ));
    }
    let mut scope = super::Scope::new(workspace)?;
    let plan = scope.resolve(request)?;
    let operation = plan
        .steps
        .get(step_index)
        .ok_or_else(|| super::bad("setup operation is absent"))?;
    let Some((selection, options)) = declared_setup(operation) else {
        return Ok(None);
    };
    options.validate(selection)?;
    Ok(options.setup.clone())
}

/// Current-format retained evidence is associated with the exact stored operation.
/// Reopening a document does not promote historical catalogue facts to a fresh assessment.
pub(super) fn validate_plan_binding(
    plan: &DesignPlan,
    request: &Request,
    reviews: &[Review],
) -> Result<(), Error> {
    let mut expected = 0usize;
    for reaction in &request.reactions {
        let Some((selection, options)) =
            plan.steps.get(reaction.step_index).and_then(declared_setup)
        else {
            continue;
        };
        expected = expected.checked_add(1).ok_or(Error::TooLarge)?;
        let retained = reviews
            .iter()
            .find(|review| {
                review.reaction_id == reaction.id && review.step_index == reaction.step_index
            })
            .ok_or_else(|| super::bad("retained digest setup review is missing"))?;
        if &retained.conditions.selection != selection || &retained.conditions.options != options {
            return Err(super::bad(
                "retained setup choices differ from the exact plan operation",
            ));
        }
    }
    if reviews.len() != expected {
        return Err(super::bad(
            "retained setup review roster differs from selected operations",
        ));
    }
    Ok(())
}

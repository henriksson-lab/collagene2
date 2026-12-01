//! Native source resolution for one explicitly authored Golden Gate pool.
use super::{Design, IndependentIntent, Recipe, SelectedConstruct};
use crate::{
    cloning::golden_gate::reaction,
    documents::{transfer::Candidate, workspace::Workspace},
    material::lineage::{self, InputEventBinding},
    planning::plan::{DesignPlan, PlanInput},
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PoolResolution {
    pub context_revision: String,
    pub inputs: Vec<PlanInput>,
    pub target: Molecule,
    pub bindings: Vec<InputEventBinding>,
    pub intent: Option<IndependentIntent>,
    pub request: reaction::Request,
    pub source_revision: String,
    pub plan: Option<DesignPlan>,
}
fn bad(message: &str) -> Error {
    Error::Format(format!("assembly pool: {message}"))
}
pub fn revision(
    design: &Design,
    construct: &SelectedConstruct,
    workspace: &Workspace,
) -> Result<String, Error> {
    design.validate()?;
    if construct.id.is_empty()
        || construct.id.len() > 96
        || construct.name.len() > 256
        || construct.choices.len() > super::MAX_BINS
    {
        return Err(bad("construct declaration exceeds supported bounds"));
    }
    crate::encoding::bounded_json::hash(&(
        "assembly-pool-resolution-1",
        design,
        construct,
        lineage::workspace_receipt_fingerprint(workspace)?,
    ))
}
impl PoolResolution {
    pub fn validate_receipt(&self, expected: &str) -> Result<(), Error> {
        if self.context_revision != expected
            || expected.len() != 64
            || !expected.bytes().all(|byte| byte.is_ascii_hexdigit())
            || self.inputs.is_empty()
            || self.inputs.len() > super::MAX_BINS
            || self.bindings.len() != self.inputs.len()
            || self.source_revision.len() != 64
            || !self
                .source_revision
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
        {
            return Err(bad("resolution receipt context or source bounds changed"));
        }
        collagene_model::bounds::model_preflight(
            &self
                .inputs
                .iter()
                .map(|input| &input.molecule)
                .chain(std::iter::once(&self.target))
                .collect::<Vec<_>>(),
        )?;
        self.target.validate()?;
        for (input, binding) in self.inputs.iter().zip(&self.bindings) {
            input.molecule.validate()?;
            if input.id != binding.input_id
                || input.revision != input.molecule.revision()
                || input.revision != binding.event.revision
            {
                return Err(bad("resolved input differs from its original event"));
            }
        }
        reaction::preflight(
            &self
                .inputs
                .iter()
                .map(|input| (input.id.as_str(), &input.molecule))
                .collect::<Vec<_>>(),
            &self.target,
            &self.request,
        )?;
        if let Some(intent) = &self.intent {
            let target = match intent {
                IndependentIntent::Regions(value) => {
                    value.validate_binding(&value.context_revision)?;
                    &value.target
                }
                IndependentIntent::Junctions(value) => {
                    value.validate_binding(&value.context_revision)?;
                    &value.target
                }
                IndependentIntent::Substitutions(value) => {
                    value.validate_binding(&value.context_revision)?;
                    &value.target
                }
                IndependentIntent::Edits(value) => {
                    value.validate_binding(&value.context_revision)?;
                    &value.target
                }
            };
            if target.revision() != self.target.revision() {
                return Err(bad("resolved intended target changed"));
            }
        }
        if let Some(plan) = &self.plan {
            Candidate::from_declaration(plan.clone()).validate_receipt()?;
            if plan.target_revision != self.target.revision()
                || crate::encoding::bounded_json::hash(&plan.inputs)?
                    != crate::encoding::bounded_json::hash(&self.inputs)?
            {
                return Err(bad(
                    "compiled pool declaration differs from resolved inputs/target",
                ));
            }
        }
        crate::encoding::bounded_json::preflight(self, 32 * 1024 * 1024)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self, expected: &str) -> Result<(), Error> {
        self.validate_receipt(expected)?;
        if let Some(plan) = &self.plan {
            Candidate::from_declaration(plan.clone()).validate()?;
        }
        Ok(())
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub fn resolve(
    design: &Design,
    construct: &SelectedConstruct,
    workspace: &Workspace,
) -> Result<PoolResolution, Error> {
    workspace.validate()?;
    let context_revision = revision(design, construct, workspace)?;
    let resolved = super::resolve_pool(design, construct, workspace)?;
    let Recipe::GoldenGatePool {
        request,
        selection,
        source_revision,
    } = &resolved.recipe
    else {
        return Err(bad("construct is not a Golden Gate pool"));
    };
    let plan = selection.as_ref().map(|_| resolved.compile()).transpose()?;
    let result = PoolResolution {
        context_revision,
        inputs: resolved.inputs.clone(),
        target: resolved.target.clone(),
        bindings: resolved.bindings.clone(),
        intent: resolved.intent.clone(),
        request: request.clone(),
        source_revision: source_revision.clone(),
        plan,
    };
    result.validate_native(&result.context_revision)?;
    Ok(result)
}

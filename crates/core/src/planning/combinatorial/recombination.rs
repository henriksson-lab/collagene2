//! Whole-parent physical exchange compilation; target regions remain separate
//! from the actual parents consumed by the native exchange graph.
use super::*;
use crate::cloning::recombination::physical;

#[derive(Clone, Debug)]
pub struct PhysicalRecipe {
    pub request: crate::cloning::recombination::multisite::Request,
    pub selection: Option<MultiSiteSelection>,
    pub source_revision: String,
    pub parents: Vec<physical::plan::Parent>,
    pub hypothesis: physical::Hypothesis,
    pub capture_limits: physical::CaptureLimits,
}

impl Method {
    pub(crate) fn recombination(
        &self,
    ) -> Option<(
        &crate::cloning::recombination::multisite::Request,
        &Option<MultiSiteSelection>,
    )> {
        match self {
            Self::MultiSiteReference { request, selection }
            | Self::PhysicalRecombination {
                request, selection, ..
            } => Some((request, selection)),
            _ => None,
        }
    }
}

impl PhysicalRecipe {
    pub fn inputs(
        &self,
        resolved: &Resolved,
    ) -> Result<Vec<crate::cloning::recombination::reference::Input>, Error> {
        self.parents
            .iter()
            .map(|parent| {
                let input = resolved
                    .inputs
                    .iter()
                    .find(|input| input.id == parent.input_id)
                    .ok_or_else(|| bad("physical exchange parent input is absent"))?;
                Ok(crate::cloning::recombination::reference::Input {
                    role: parent.role.clone(),
                    molecule: input.molecule.clone(),
                })
            })
            .collect()
    }

    pub fn compile(&self, resolved: &Resolved) -> Result<crate::planning::plan::DesignPlan, Error> {
        let pin = self.selection.as_ref().ok_or_else(|| bad("inspect the exchange network and explicitly select its intended reciprocal component"))?;
        if pin.source_revision != self.source_revision {
            return Err(bad(
                "physical exchange selection belongs to changed source events, origins, hypotheses or independent intent",
            ));
        }
        let exchange = physical::Exchange::MultiSite(self.request.clone());
        if physical::geometry_revision(&self.inputs(resolved)?, &exchange)?
            != pin.selection.batch_revision
        {
            return Err(bad("physical exchange geometry selection changed"));
        }
        let (mut steps, sources) =
            physical::plan::prepare_sources(&resolved.inputs, &self.parents)?;
        let request = physical::Request {
            exchange,
            selection: pin.selection.clone(),
            hypothesis: self.hypothesis.clone(),
            capture_limits: self.capture_limits.clone(),
        };
        request.validate()?;
        let rows = sources
            .iter()
            .map(|source| (source.role.clone(), source.source.clone()))
            .collect::<Vec<_>>();
        steps.push(crate::planning::plan::Operation::PhysicalRecombine { sources, request });
        let mut plan = crate::planning::plan::DesignPlan {
            standard: resolved.standard.clone(),
            name: resolved.construct_name.clone(),
            target_revision: resolved.target.revision(),
            inputs: resolved.inputs.clone(),
            steps,
        };
        plan.bind_standard_contexts(rows.iter().map(|(role, source)| {
            crate::cloning::assembly::standards::declaration::CompiledRole {
                role,
                prepared_source: source,
                first_step: match source {
                    crate::planning::plan::Source::Step(index) => Some(*index),
                    _ => None,
                },
            }
        }))?;
        Ok(plan)
    }
}

pub(super) fn recipe(
    design: &Design,
    construct: &SelectedConstruct,
    identities: &[(String, String)],
    target: &Molecule,
    request: &crate::cloning::recombination::multisite::Request,
    selection: &Option<MultiSiteSelection>,
    hypothesis: &physical::Hypothesis,
    capture_limits: &physical::CaptureLimits,
) -> Result<PhysicalRecipe, Error> {
    let chosen = design.selected(&construct.choices)?;
    let parents = chosen
        .iter()
        .zip(identities)
        .map(|((bin, choice), (input_id, role))| {
            let generation = preparation_override(construct, &bin.id)
                .map(|override_| override_.generation.clone())
                .unwrap_or_else(|| choice.generation.clone());
            let origin =
                material_binding(design, &choice.source).map(|binding| binding.origin.clone());
            if origin.is_some() && generation.is_some() {
                return Err(bad(
                    "saved physical exchange parent cannot receive a generation reset",
                ));
            }
            Ok(physical::plan::Parent {
                input_id: input_id.clone(),
                role: role.clone(),
                origin,
                generation,
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let source_revision = crate::encoding::bounded_json::hash(&(
        "combinatorial-physical-exchange-intent-1",
        &design.id,
        &construct.id,
        &construct.name,
        &construct.choices,
        &construct.target,
        design.selected_input_bindings(construct)?,
        effective(design, construct).1,
        chosen
            .iter()
            .map(|(bin, choice)| (&bin.id, &choice.selector, choice.preparation_reverse))
            .collect::<Vec<_>>(),
        target.revision(),
        request,
        &parents,
        hypothesis,
        capture_limits,
    ))?;
    Ok(PhysicalRecipe {
        request: request.clone(),
        selection: selection.clone(),
        source_revision,
        parents,
        hypothesis: hypothesis.clone(),
        capture_limits: capture_limits.clone(),
    })
}

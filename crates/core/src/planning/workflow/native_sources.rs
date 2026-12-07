//! Private native source state for builder compilation. Never serialized.
use super::Workflow;
use crate::{
    chemistry::{
        Duplex, FivePrime, Strand, Terminus, ThreePrime,
        methylation::MethylationState,
        tracked_duplex::{CallState, GenerationAssumptions, TrackedDuplex},
    },
    material::run::MaterialOrigin,
    planning::plan::{Operation, Source, TopoSource},
};
use collagene_model::Molecule;
use std::{cell::RefCell, collections::BTreeMap};

#[cfg(test)]
thread_local! {
    static SOURCE_REPLAYS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static PREFIX_STEPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}
#[cfg(test)]
pub(super) fn take_replay_count() -> usize {
    SOURCE_REPLAYS.with(|count| count.replace(0))
}

#[cfg(test)]
pub(super) fn take_prefix_step_count() -> usize {
    PREFIX_STEPS.with(|count| count.replace(0))
}

#[derive(Clone)]
pub(super) enum Kind {
    Original,
    Retained(MaterialOrigin),
    Intermediate,
}
#[derive(Clone)]
pub(super) struct PreparedInput {
    pub molecule: Molecule,
    pub material: Option<TrackedDuplex>,
    pub kind: Kind,
}
/// Exact emitted preparation and source frame for one native consumer.
/// Step-bound molecules are outputs of this very prefix, not saved snapshots.
pub(super) struct BoundSources {
    pub steps: Vec<Operation>,
    pub bindings: Vec<TopoSource>,
    pub inputs: Vec<(String, PreparedInput)>,
}
/// Overrides can only come from native replay of the actual enclosing plan.
/// Ordinary documents resolve their frozen original/capsule source on demand.
pub(super) struct NativeSources<'a> {
    workflow: &'a Workflow,
    actual: BTreeMap<String, PreparedInput>,
    cache: RefCell<BTreeMap<String, PreparedInput>>,
    captures: RefCell<Option<Result<(), String>>>,
}
impl<'a> NativeSources<'a> {
    pub fn frozen(workflow: &'a Workflow) -> Self {
        Self {
            workflow,
            actual: BTreeMap::new(),
            cache: RefCell::new(BTreeMap::new()),
            captures: RefCell::new(None),
        }
    }
    pub fn replayed(
        workflow: &'a Workflow,
        actual: BTreeMap<String, PreparedInput>,
    ) -> Result<Self, String> {
        for (id, input) in &actual {
            if workflow.source_input(id)? != id {
                return Err("Native stage bindings must name original local source roots.".into());
            }
            let frozen = workflow
                .plan
                .inputs
                .iter()
                .find(|source| &source.id == id)
                .ok_or("Missing stage input.")?;
            if frozen.revision != input.molecule.revision() {
                return Err("Stage input changed after native replay.".into());
            }
            if let Some(material) = &input.material {
                material.validate().map_err(|e| e.to_string())?;
                if material.top != input.molecule.sequence
                    || material.topology != input.molecule.topology
                {
                    return Err("Stage source differs from its actual strands.".into());
                }
            }
        }
        Ok(Self {
            workflow,
            actual,
            cache: RefCell::new(BTreeMap::new()),
            captures: RefCell::new(None),
        })
    }
    /// Admit documentary capture geometry once for this immutable native phase.
    /// A fingerprint/transport receipt never replays material or supplies this state.
    pub fn admit_captures(&self) -> Result<(), String> {
        if let Some(result) = self.captures.borrow().as_ref() {
            return result.clone();
        }
        let result = self.inspect_captures();
        *self.captures.borrow_mut() = Some(result.clone());
        result
    }
    fn inspect_captures(&self) -> Result<(), String> {
        self.workflow.validate_structure()?;
        let mut groups = BTreeMap::<String, Vec<_>>::new();
        for component in &self.workflow.components {
            let Some(capture) = &component.digest_capture else {
                continue;
            };
            let source = &self
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == component.id)
                .ok_or("Captured source is unavailable.")?
                .molecule;
            let key = capture
                .recipe
                .inspection_revision(source)
                .map_err(|error| error.to_string())?;
            groups.entry(key).or_default().push((source, capture));
        }
        // Retain only one inspection at a time, even when many recipes differ.
        for group in groups.values() {
            let (source, first) = group[0];
            let preview = first.inspect_source(source)?;
            for (_, capture) in group {
                capture.validate_inspection(&preview)?;
            }
        }
        Ok(())
    }
    pub fn input(&self, id: &str) -> Result<PreparedInput, String> {
        let root = self.workflow.source_input(id)?;
        if root != id {
            return self.input(root);
        }
        if let Some(input) = self.actual.get(id) {
            return Ok(input.clone());
        }
        if let Some(input) = self.cache.borrow().get(id) {
            return Ok(input.clone());
        }
        let source = self
            .workflow
            .plan
            .inputs
            .iter()
            .find(|source| source.id == id)
            .ok_or("Captured source is unavailable.")?;
        let prepared = if let Some(origin) = self.workflow.source_material_origin(id) {
            #[cfg(test)]
            SOURCE_REPLAYS.with(|count| count.set(count.get() + 1));
            let fresh = origin.replay(&source.molecule).map_err(|e| e.to_string())?;
            if fresh.incomplete() {
                return Err(
                    "The saved material does not determine a complete reusable product.".into(),
                );
            }
            PreparedInput {
                molecule: source.molecule.clone(),
                material: Some(fresh.tracked().clone()),
                kind: Kind::Retained(origin.clone()),
            }
        } else {
            PreparedInput {
                molecule: source.molecule.clone(),
                material: None,
                kind: Kind::Original,
            }
        };
        self.cache.borrow_mut().insert(id.into(), prepared.clone());
        Ok(prepared)
    }

    pub fn is_original(&self, id: &str) -> Result<bool, String> {
        Ok(matches!(self.input(id)?.kind, Kind::Original))
    }
    pub fn template(&self, id: &str, steps: &mut Vec<Operation>) -> Result<Source, String> {
        let id = self.workflow.source_input(id)?;
        match self.input(id)?.kind {
            Kind::Retained(origin) => {
                let template = Source::Input(id.into());
                let operation = match origin {
                    MaterialOrigin::Run(origin) => {
                        Operation::ReconstructRunProduct { template, origin }
                    }
                    MaterialOrigin::Derived(origin) => {
                        Operation::ReconstructMaterial { template, origin }
                    }
                };
                let source = Source::Step(steps.len());
                steps.push(operation);
                Ok(source)
            }
            _ => Ok(Source::Input(id.into())),
        }
    }
    pub fn bind_sources(&self, roles: &[TopoSource]) -> Result<BoundSources, String> {
        self.admit_captures()?;
        if roles.len() > 32 {
            return Err("Too many native source roles.".into());
        }
        let mut steps = Vec::new();
        let mut bindings = Vec::with_capacity(roles.len());
        for binding in roles {
            let Source::Input(id) = &binding.source else {
                return Err("Bind native source roles to current workflow inputs.".into());
            };
            bindings.push(TopoSource {
                role: binding.role.clone(),
                source: self.template(id, &mut steps)?,
            });
        }
        let mut preparation = self.workflow.clone();
        preparation.builder = None;
        preparation.topo_preparations.clear();
        preparation.plan.steps = steps.clone();
        // This local plan changes only derived steps and builder state; its
        // immutable captures were admitted by this source owner above.
        let prefix = PrefixReplay::reconstruct(&preparation, steps.len())?;
        let mut inputs = Vec::with_capacity(bindings.len());
        for binding in &bindings {
            let input = match &binding.source {
                Source::Input(id) => self.input(id)?,
                source @ Source::Step(_) => PreparedInput {
                    molecule: prefix.reference(source)?.clone(),
                    material: prefix.material(source).cloned(),
                    kind: Kind::Intermediate,
                },
            };
            inputs.push((binding.role.clone(), input));
        }
        Ok(BoundSources {
            steps,
            bindings,
            inputs,
        })
    }
    pub fn material(&self, id: &str) -> Result<TrackedDuplex, String> {
        let input = self.input(id)?;
        if let Some(material) = input.material {
            return Ok(material);
        }
        if matches!(input.kind, Kind::Intermediate) {
            return Err("This intermediate has no reconstructed strand material.".into());
        }
        let duplex = Duplex::from_molecule(&input.molecule).map_err(|e| e.to_string())?;
        TrackedDuplex::from_unknown_duplex(&duplex).map_err(|e| e.to_string())
    }
    pub fn material_input(
        &self,
        id: &str,
        steps: &mut Vec<Operation>,
    ) -> Result<(Source, Duplex), String> {
        Ok((self.template(id, steps)?, self.material(id)?.duplex))
    }
    /// Original declarations remain explicit operations. On native descendants
    /// they are assertions only; unspecified fields preserve all actual state.
    pub fn prepare(
        &self,
        id: &str,
        generation: Option<&GenerationAssumptions>,
        termini: Option<(Terminus, Terminus)>,
        steps: &mut Vec<Operation>,
    ) -> Result<(Source, TrackedDuplex), String> {
        let input = self.input(id)?;
        let mut source = self.template(id, steps)?;
        if matches!(input.kind, Kind::Original) {
            let mut material = if let Some(generation) = generation {
                TrackedDuplex::from_input(&input.molecule, generation).map_err(|e| e.to_string())?
            } else {
                self.material(id)?
            };
            let operation = if let Some((left, right)) = termini {
                material.duplex.left = left;
                material.duplex.right = right;
                Some(Operation::DeclareSourceTermini {
                    template: source.clone(),
                    generation: generation.cloned(),
                    left,
                    right,
                })
            } else {
                generation.map(|assumptions| Operation::DeclareSourceModifications {
                    template: source.clone(),
                    assumptions: assumptions.clone(),
                })
            };
            if let Some(operation) = operation {
                source = Source::Step(steps.len());
                steps.push(operation);
            }
            material.validate().map_err(|e| e.to_string())?;
            Ok((source, material))
        } else {
            let material = self.material(id)?;
            if let Some(generation) = generation {
                assert_generation(&input.molecule, &material, generation)?;
            }
            if let Some((left, right)) = termini {
                if !terminus_fulfills(material.left, left)
                    || !terminus_fulfills(material.right, right)
                {
                    return Err(
                        "The intermediate's terminal chemistry contradicts this preparation."
                            .into(),
                    );
                }
            }
            Ok((source, material))
        }
    }
}
pub(super) fn terminus_fulfills(actual: Terminus, requested: Terminus) -> bool {
    (requested.five_prime == FivePrime::Unknown || actual.five_prime == requested.five_prime)
        && (requested.three_prime == ThreePrime::Unknown
            || actual.three_prime == requested.three_prime)
}
pub(super) fn assert_generation(
    source: &Molecule,
    actual: &TrackedDuplex,
    requested: &GenerationAssumptions,
) -> Result<(), String> {
    requested.validate().map_err(|e| e.to_string())?;
    for (category, state) in [(0, requested.dam), (1, requested.dcm), (2, requested.cpg)] {
        let wanted = match state {
            MethylationState::Unmodified => CallState::Unmodified,
            MethylationState::FullyModified => CallState::Modified,
            _ => continue,
        };
        let mut selector = GenerationAssumptions {
            host: None,
            dam: MethylationState::Unmodified,
            dcm: MethylationState::Unmodified,
            cpg: MethylationState::Unmodified,
        };
        match category {
            0 => selector.dam = MethylationState::FullyModified,
            1 => selector.dcm = MethylationState::FullyModified,
            _ => selector.cpg = MethylationState::FullyModified,
        };
        let selected = TrackedDuplex::from_input(source, &selector).map_err(|e| e.to_string())?;
        for (strand, modifications) in [
            (Strand::Top, &selected.top_modifications),
            (Strand::Bottom, &selected.bottom_modifications),
        ] {
            for span in modifications
                .spans
                .iter()
                .filter(|span| span.state == CallState::Modified)
            {
                for position in span.start..span.end {
                    let position = if strand == Strand::Bottom {
                        let native = actual.bottom_start + actual.bottom.len() as i64
                            - source.sequence.len() as i64
                            + position as i64;
                        if native < 0 || native >= actual.bottom.len() as i64 {
                            continue;
                        }
                        native as usize
                    } else {
                        position
                    };
                    if actual
                        .state_at(strand, span.chemical, position)
                        .map_err(|e| e.to_string())?
                        != Some(wanted)
                    {
                        return Err("The intermediate's positional modifications contradict this preparation.".into());
                    }
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::Topology;
    #[test]
    fn unspecified_derived_chemistry_preserves_native_calls_and_rejects_contradictions() {
        let source = Molecule::dna("PCR", "ACGTCGATCGTA", Topology::Linear).unwrap();
        let physical = TrackedDuplex::exact_pcr(&source.sequence).unwrap();
        let mut workflow = Workflow::new("Stage".into());
        workflow
            .capture(&source, String::new(), String::new(), None, false)
            .unwrap();
        let sources = NativeSources::replayed(
            &workflow,
            BTreeMap::from([(
                "component-1".into(),
                PreparedInput {
                    molecule: source,
                    material: Some(physical.clone()),
                    kind: Kind::Intermediate,
                },
            )]),
        )
        .unwrap();
        let mut steps = Vec::new();
        let (_, preserved) = sources
            .prepare(
                "component-1",
                Some(&GenerationAssumptions::default()),
                Some((Terminus::UNKNOWN, Terminus::UNKNOWN)),
                &mut steps,
            )
            .unwrap();
        assert!(steps.is_empty());
        assert_eq!(preserved, physical);
        assert!(
            sources
                .prepare(
                    "component-1",
                    None,
                    Some((Terminus::CLEAVED, Terminus::CLEAVED)),
                    &mut steps
                )
                .is_err()
        );
        let wrong = GenerationAssumptions {
            cpg: MethylationState::FullyModified,
            ..Default::default()
        };
        assert!(
            sources
                .prepare("component-1", Some(&wrong), None, &mut steps)
                .is_err()
        );
    }
}

/// One native replay of a finite prefix for sequence inspection and preparation.
/// Ordinary prefixes reconstruct without target comparison. Checked TOPO
/// requires the existing independent builder target.
pub(super) struct PrefixReplay<'a> {
    workflow: &'a Workflow,
    end: usize,
    evaluation: Option<PrefixEvaluation<'a>>,
}
enum PrefixEvaluation<'a> {
    Reconstructed(crate::verification::engine::Evaluation),
    Current(&'a crate::verification::engine::Evaluation),
}
impl PrefixEvaluation<'_> {
    fn current(&self) -> &crate::verification::engine::Evaluation {
        match self {
            Self::Reconstructed(evaluation) => evaluation,
            Self::Current(evaluation) => evaluation,
        }
    }
}
impl<'a> PrefixReplay<'a> {
    pub fn new(workflow: &'a Workflow, end: usize) -> Result<Self, String> {
        let sources = NativeSources::frozen(workflow);
        Self::with_sources(workflow, end, &sources)
    }
    pub fn with_sources(
        workflow: &'a Workflow,
        end: usize,
        sources: &NativeSources<'_>,
    ) -> Result<Self, String> {
        if !std::ptr::eq(workflow, sources.workflow) {
            return Err("The native source owner belongs to another workflow.".into());
        }
        sources.admit_captures()?;
        Self::reconstruct(workflow, end)
    }
    fn reconstruct(workflow: &'a Workflow, end: usize) -> Result<Self, String> {
        if end > workflow.plan.steps.len() {
            return Err("The requested workflow prefix is unavailable.".into());
        }
        let evaluation = if end == 0 {
            None
        } else {
            let mut prefix = workflow.plan.clone();
            prefix.steps.truncate(end);
            let checked = prefix
                .steps
                .iter()
                .any(|operation| matches!(operation, Operation::CheckedTopo { .. }));
            Some(PrefixEvaluation::Reconstructed(if checked {
                if !workflow.builder_enabled() {
                    return Err("Convert checked TOPO to a projection before inspecting this manual workflow.".into());
                }
                let target = workflow.target()?;
                prefix.target_revision = target.revision();
                crate::verification::engine::verify_with_tracked(&prefix, &target)
            } else {
                prefix.target_revision.clear();
                crate::verification::engine::reconstruct_with_tracked(&prefix)
            }))
        };
        #[cfg(test)]
        PREFIX_STEPS.with(|count| {
            count.set(
                count.get()
                    + evaluation
                        .as_ref()
                        .map(|evaluation| evaluation.current().report.steps.len())
                        .unwrap_or(0),
            )
        });
        Ok(Self {
            workflow,
            end,
            evaluation,
        })
    }
    /// Borrow the exact current evaluation. This does not accept a documentary
    /// report, and source access remains bounded to the requested prior steps.
    pub fn from_evaluation(
        workflow: &'a Workflow,
        end: usize,
        evaluation: &'a crate::verification::engine::Evaluation,
    ) -> Result<Self, String> {
        if end > workflow.plan.steps.len() {
            return Err("The requested workflow prefix is unavailable.".into());
        }
        workflow.validate_structure()?;
        let (plan, _) = workflow.request_context()?;
        evaluation
            .report
            .validate_for_plan(&plan)
            .map_err(|error| error.to_string())?;
        Ok(Self {
            workflow,
            end,
            evaluation: Some(PrefixEvaluation::Current(evaluation)),
        })
    }
    pub fn reference(&self, source: &Source) -> Result<&Molecule, String> {
        match source {
            Source::Input(id) => self
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| &input.id == id)
                .map(|input| &input.molecule),
            Source::Step(index) if *index < self.end => self
                .evaluation
                .as_ref()
                .and_then(|evaluated| evaluated.current().report.steps.get(*index))
                .and_then(|step| step.product.as_ref()),
            _ => None,
        }
        .ok_or_else(|| {
            "The selected source has no reconstructed sequence in this workflow prefix.".into()
        })
    }
    pub fn material(&self, source: &Source) -> Option<&TrackedDuplex> {
        match source {
            Source::Step(index) if *index < self.end => self
                .evaluation
                .as_ref()
                .and_then(|evaluated| evaluated.current().tracked.get(*index))
                .and_then(Option::as_ref),
            _ => None,
        }
    }
}

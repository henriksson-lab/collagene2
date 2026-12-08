//! Ephemeral method builders append directly to the single existing cloning plan.
//! Every bound intermediate is replayed; snapshots never confer strand authority.
use super::{Assessment, ResolvedWorkflow, Workflow};
use crate::planning::plan::Source;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Binding {
    pub component: String,
    pub source: Source,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Draft {
    pub workflow: Workflow,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Binding, 32>")]
    pub bindings: Vec<Binding>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum Task {
    Prepare {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 32>")]
        sources: Vec<Source>,
    },
    Preview {
        draft: Draft,
    },
    Append {
        draft: Draft,
        topo_projection: bool,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub parent: Workflow,
    pub task: Task,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum Outcome {
    Prepared(Draft),
    Preview(ResolvedWorkflow),
    Appended {
        workflow: Workflow,
        assessment: Assessment,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub outcome: Outcome,
}

fn source_exists(parent: &Workflow, source: &Source) -> bool {
    match source {
        Source::Input(id) => parent.plan.inputs.iter().any(|input| &input.id == id),
        Source::Step(index) => *index < parent.plan.steps.len(),
    }
}
impl Draft {
    fn validate(&self, parent: &Workflow) -> Result<(), String> {
        self.workflow.validate_structure()?;
        if !self.workflow.builder_enabled() || self.bindings.is_empty() || self.bindings.len() > 32
        {
            return Err("Use the method builder to define this stage.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        for binding in &self.bindings {
            if !ids.insert(&binding.component) || !source_exists(parent, &binding.source) {
                return Err("Stage source binding is unavailable.".into());
            }
            self.workflow.component(&binding.component)?;
            if self.workflow.source_input(&binding.component)? != binding.component {
                return Err("Stage bindings must name their original local source roots.".into());
            }
            if !self
                .workflow
                .plan
                .inputs
                .iter()
                .any(|input| input.id == binding.component)
            {
                return Err("Stage source is unavailable.".into());
            }
        }
        for input in &self.workflow.plan.inputs {
            if self.bindings.iter().any(|binding| {
                self.workflow.source_input(&input.id).ok() == Some(binding.component.as_str())
            }) {
                continue;
            }
            let root = self.workflow.source_input(&input.id)?;
            let original = self
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == root)
                .ok_or("Missing stage input source.")?;
            if original
                .molecule
                .metadata
                .get("acquisition:kind")
                .map(String::as_str)
                != Some("planned_synthesis")
            {
                return Err(
                    "Additional stage DNA must be explicitly designed for synthesis.".into(),
                );
            }
        }
        Ok(())
    }
}
impl Request {
    pub fn revision(&self) -> Result<String, String> {
        self.parent.validate_structure()?;
        match &self.task {
            Task::Prepare { sources } => {
                if sources.is_empty()
                    || sources.len() > 32
                    || sources
                        .iter()
                        .any(|source| !source_exists(&self.parent, source))
                {
                    return Err("Choose one to 32 existing inputs or intermediates.".into());
                }
                for (index, source) in sources.iter().enumerate() {
                    if sources[..index].contains(source) {
                        return Err("Choose each stage source once.".into());
                    }
                }
            }
            Task::Preview { draft } | Task::Append { draft, .. } => draft.validate(&self.parent)?,
        }
        crate::encoding::bounded_json::preflight(self, 24 << 20)
            .and_then(|()| crate::encoding::bounded_json::hash(&("workflow-method-stage-1", self)))
            .map_err(|e| e.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Report, String> {
        use super::{
            BuilderChoices,
            native_sources::{Kind, NativeSources, PreparedInput},
        };
        use crate::{
            planning::plan::{Operation, PlanInput},
            verification::engine,
        };
        use std::collections::BTreeMap;
        let request_fingerprint = self.revision()?;
        let parent_sources = NativeSources::frozen(&self.parent);
        self.parent.validate_with_sources(&parent_sources)?;
        if self
            .parent
            .plan
            .steps
            .iter()
            .any(|operation| matches!(operation, Operation::CheckedTopo { .. }))
        {
            return Err(
                "Convert the checked TOPO step to a projection before adding another stage.".into(),
            );
        }
        let referenced = match &self.task {
            Task::Prepare { sources } => sources.iter().collect::<Vec<_>>(),
            Task::Preview { draft } | Task::Append { draft, .. } => draft
                .bindings
                .iter()
                .map(|binding| &binding.source)
                .collect(),
        };
        let end = referenced
            .into_iter()
            .filter_map(|source| match source {
                Source::Step(index) => Some(index + 1),
                Source::Input(_) => None,
            })
            .max()
            .unwrap_or(0);
        let prefix_replay =
            super::native_sources::PrefixReplay::with_sources(&self.parent, end, &parent_sources)?;
        let actual = |source: &Source| -> Result<PreparedInput, String> {
            match source {
                Source::Input(id) => parent_sources.input(id),
                Source::Step(_) => {
                    let molecule = prefix_replay.reference(source)?.clone();
                    let material = prefix_replay.material(source).cloned();
                    Ok(PreparedInput {
                        molecule,
                        material,
                        kind: Kind::Intermediate,
                    })
                }
            }
        };
        if let Task::Prepare { sources } = &self.task {
            let mut workflow = Workflow::new("Cloning stage".into());
            workflow.source_context = self.parent.source_context.clone();
            workflow.lab_settings = self.parent.lab_settings.clone();
            let mut bindings = Vec::new();
            for source in sources {
                let frozen = actual(source)?;
                let original = match source {
                    Source::Input(id) => self
                        .parent
                        .components
                        .iter()
                        .find(|component| &component.id == id),
                    _ => None,
                };
                workflow.capture(
                    &frozen.molecule,
                    original.map(|c| c.document.clone()).unwrap_or_default(),
                    original.map(|c| c.event.clone()).unwrap_or_default(),
                    original.map(|c| (c.start, c.end)),
                    original.is_some_and(|c| c.reverse),
                )?;
                let component = workflow
                    .components
                    .last_mut()
                    .ok_or("Missing stage component.")?;
                if let Some(original) = original {
                    component.material_origin = original.material_origin.clone();
                    component.digest_capture = original.digest_capture.clone();
                }
                bindings.push(Binding {
                    component: component.id.clone(),
                    source: source.clone(),
                });
            }
            let report = Report {
                request_fingerprint,
                outcome: Outcome::Prepared(Draft { workflow, bindings }),
            };
            report.validate_for(self)?;
            return Ok(report);
        }
        let (draft, append, topo_projection) = match &self.task {
            Task::Preview { draft } => (draft, false, false),
            Task::Append {
                draft,
                topo_projection,
            } => (draft, true, *topo_projection),
            _ => unreachable!(),
        };
        let mut native_inputs = BTreeMap::new();
        let mut mapping = BTreeMap::new();
        for binding in &draft.bindings {
            let frozen = actual(&binding.source)?;
            let input = draft
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == binding.component)
                .ok_or("Missing stage source.")?;
            if input.revision != frozen.molecule.revision() {
                return Err(
                    "A stage source changed. Collect the current intermediate again.".into(),
                );
            }
            let component = draft.workflow.component(&binding.component)?;
            component.source_spans(&frozen.molecule)?;
            if matches!(binding.source, Source::Step(_))
                && (!component.document.is_empty()
                    || !component.event.is_empty()
                    || component.material_origin.is_some()
                    || component.digest_capture.is_some())
            {
                return Err(
                    "Unrecorded intermediates cannot claim saved document or event identities."
                        .into(),
                );
            }
            native_inputs.insert(binding.component.clone(), frozen);
            mapping.insert(binding.component.clone(), binding.source.clone());
        }
        let sources = NativeSources::replayed(&draft.workflow, native_inputs)?;
        let choices = BuilderChoices::calculate_with_sources(&draft.workflow, &sources);
        let target = draft.workflow.target();
        let compiled = draft.workflow.generate_with_sources(&sources);
        let mut local = draft.workflow.clone();
        let generated = match compiled {
            Ok(steps) => steps,
            Err(error) if !append => {
                local.plan.steps.clear();
                let resolved = ResolvedWorkflow {
                    request_fingerprint: draft.workflow.fingerprint()?,
                    workflow: local,
                    assessment: Assessment {
                        status: crate::planning::workflow::AssessmentStatus::CannotCheck,
                        detail: error,
                        product: None,
                        protocol_target: None,
                    },
                    choices,
                };
                let report = Report {
                    request_fingerprint,
                    outcome: Outcome::Preview(resolved),
                };
                report.validate_for(self)?;
                return Ok(report);
            }
            Err(error) => return Err(error),
        };
        let target = target?;
        local.plan.steps = generated.clone();
        let mut edited = self.parent.clone();
        // Reagents belong to the whole workflow, including its existing steps.
        edited.lab_settings = draft.workflow.lab_settings.clone();
        if let Some(builder) = &mut edited.builder {
            builder.enabled = false;
        }
        for input in &draft.workflow.plan.inputs {
            let root = draft.workflow.source_input(&input.id)?;
            let source = if let Some(source) = mapping.get(root) {
                source.clone()
            } else {
                let original = draft
                    .workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == root)
                    .ok_or("Missing synthesis source.")?;
                let mut id = format!(
                    "stage-{}-{}",
                    edited.plan.steps.len() + 1,
                    edited.plan.inputs.len() + 1
                );
                while edited.plan.inputs.iter().any(|input| input.id == id) {
                    id.push('n');
                }
                edited.plan.inputs.push(PlanInput {
                    id: id.clone(),
                    revision: original.revision.clone(),
                    molecule: original.molecule.clone(),
                });
                let source = Source::Input(id);
                mapping.insert(root.into(), source.clone());
                source
            };
            mapping.insert(input.id.clone(), source);
        }
        let prefix = edited.plan.steps.len();
        let mut producers: Vec<Source> = Vec::new();
        for mut operation in generated {
            for source in operation.sources_mut() {
                *source = match source {
                    Source::Input(id) => mapping.get(id).cloned().ok_or("Unbound stage input.")?,
                    Source::Step(index) => producers
                        .get(*index)
                        .cloned()
                        .ok_or("Stage dependency must precede its consumer.")?,
                };
            }
            // The interval remains exact after source remapping. Local draft
            // component IDs do not belong to the enclosing manual workflow.
            if let Operation::Pcr {
                binding: Some(binding),
                ..
            } = &mut operation
            {
                binding.component = None;
            }
            let assertion = match &operation {
                Operation::DeclareSourceModifications {
                    template: Source::Step(index),
                    assumptions,
                } => Some((*index, Some(assumptions), None)),
                Operation::DeclareSourceTermini {
                    template: Source::Step(index),
                    generation,
                    left,
                    right,
                } => Some((*index, generation.as_ref(), Some((*left, *right)))),
                _ => None,
            };
            if let Some((index, generation, ends)) = assertion {
                let reference = Source::Step(index);
                let material = prefix_replay
                    .material(&reference)
                    .ok_or("The intermediate has no native strand state.")?;
                let source = prefix_replay.reference(&reference)?;
                if let Some(generation) = generation {
                    super::native_sources::assert_generation(source, material, generation)?;
                }
                if let Some((left, right)) = ends {
                    if !super::native_sources::terminus_fulfills(material.left, left)
                        || !super::native_sources::terminus_fulfills(material.right, right)
                    {
                        return Err(
                            "The intermediate's terminal chemistry contradicts this stage.".into(),
                        );
                    }
                }
                producers.push(Source::Step(index));
                continue;
            }
            if append && matches!(operation, Operation::CheckedTopo { .. }) {
                if !topo_projection {
                    return Err("Choose TOPO projection to append this reference stage.".into());
                }
                operation = match operation {
                    Operation::CheckedTopo {
                        sources,
                        request,
                        selection,
                        ..
                    } => Operation::Topo {
                        sources,
                        request,
                        selection,
                    },
                    _ => unreachable!(),
                };
            }
            if let Operation::Topo {
                sources,
                request,
                selection,
            }
            | Operation::CheckedTopo {
                sources,
                request,
                selection,
                ..
            } = &mut operation
            {
                let frame = edited
                    .topo_frame(edited.plan.steps.len(), sources)
                    .map_err(|error| error.to_string())?;
                selection.batch_revision =
                    frame.revision(request).map_err(|error| error.to_string())?;
                if append {
                    if let Some(super::BuilderMethod::Topo(settings)) = local
                        .builder
                        .as_ref()
                        .and_then(|builder| builder.method.as_ref())
                    {
                        if let Some(preparation) = &settings.preparation {
                            edited.remember_topo_preparation(preparation.clone(), request)?;
                        }
                    }
                }
            }
            producers.push(Source::Step(edited.plan.steps.len()));
            edited.plan.steps.push(operation);
        }
        edited.lab_settings.validate_for_plan(&edited.plan)?;
        edited.validate_structure()?;
        if edited.plan.steps.len() == prefix {
            return Err("This stage has no experimental steps.".into());
        }
        let mut plan = edited.plan.clone();
        plan.target_revision = target.revision();
        let evaluation = engine::verify_with_tracked(&plan, &target);
        evaluation
            .report
            .validate_for_plan(&plan)
            .map_err(|e| e.to_string())?;
        let stage_assessment = local.assess(&plan, Some(&target), &evaluation.report);
        if append {
            if !stage_assessment.ready(true) {
                return Err(
                    "The stage does not reconstruct its independently declared product.".into(),
                );
            }
            let assessment = edited.assess(&plan, Some(&target), &evaluation.report);
            let report = Report {
                request_fingerprint,
                outcome: Outcome::Appended {
                    workflow: edited,
                    assessment,
                },
            };
            report.validate_for(self)?;
            Ok(report)
        } else {
            let resolved = ResolvedWorkflow {
                request_fingerprint: draft.workflow.fingerprint()?,
                workflow: local,
                assessment: stage_assessment,
                choices,
            };
            let report = Report {
                request_fingerprint,
                outcome: Outcome::Preview(resolved),
            };
            report.validate_for(self)?;
            Ok(report)
        }
    }
}
impl Report {
    pub fn validate_receipt(&self, revision: &str) -> Result<(), String> {
        if self.request_fingerprint != revision || revision.len() != 64 {
            return Err("The method stage belongs to another request.".into());
        }
        match &self.outcome {
            Outcome::Prepared(draft) => {
                draft.workflow.validate_structure()?;
                let mut ids = std::collections::BTreeSet::new();
                for binding in &draft.bindings {
                    if binding.component.is_empty()
                        || binding.component.len() > 256
                        || !ids.insert(&binding.component)
                        || !draft
                            .workflow
                            .plan
                            .inputs
                            .iter()
                            .any(|input| input.id == binding.component)
                        || matches!(&binding.source,Source::Input(id) if id.is_empty()||id.len()>256)
                        || matches!(binding.source,Source::Step(index) if index>=256)
                    {
                        return Err("Invalid stage source binding.".into());
                    }
                }
                if draft.bindings.len() > 32 {
                    return Err("Too many stage bindings.".into());
                }
            }
            Outcome::Preview(resolved) => resolved.validate_receipt()?,
            Outcome::Appended {
                workflow,
                assessment,
            } => {
                workflow.validate_structure()?;
                ResolvedWorkflow {
                    request_fingerprint: workflow.fingerprint()?,
                    workflow: workflow.clone(),
                    assessment: assessment.clone(),
                    choices: None,
                }
                .validate_receipt()?;
            }
        }
        Ok(())
    }
    pub fn validate_for(&self, request: &Request) -> Result<(), String> {
        self.validate_receipt(&request.revision()?)?;
        match (&request.task, &self.outcome) {
            (Task::Prepare { sources }, Outcome::Prepared(draft)) => {
                draft.validate(&request.parent)?;
                if draft.workflow.lab_settings != request.parent.lab_settings {
                    return Err("The prepared stage changed the workflow reagents.".into());
                }
                if draft.bindings.len() != sources.len()
                    || draft
                        .bindings
                        .iter()
                        .map(|binding| &binding.source)
                        .ne(sources.iter())
                {
                    return Err("The prepared stage names different source dependencies.".into());
                }
                for binding in &draft.bindings {
                    if let Source::Input(id) = &binding.source {
                        let parent = request
                            .parent
                            .plan
                            .inputs
                            .iter()
                            .find(|input| &input.id == id)
                            .ok_or("Missing parent source.")?;
                        let local = draft
                            .workflow
                            .plan
                            .inputs
                            .iter()
                            .find(|input| input.id == binding.component)
                            .ok_or("Missing stage source.")?;
                        if local.revision != parent.revision {
                            return Err("The prepared stage changed its source.".into());
                        }
                    }
                }
            }
            (Task::Preview { draft }, Outcome::Preview(resolved)) => {
                resolved.validate_for(&draft.workflow)?
            }
            (Task::Append { draft, .. }, Outcome::Appended { workflow, .. }) => {
                if workflow.builder_enabled()
                    || workflow.plan.steps.len() <= request.parent.plan.steps.len()
                    || workflow.plan.inputs.len() < request.parent.plan.inputs.len()
                {
                    return Err("The appended workflow is invalid.".into());
                }
                for (old, new) in request.parent.plan.steps.iter().zip(&workflow.plan.steps) {
                    if crate::encoding::bounded_json::hash(old).map_err(|e| e.to_string())?
                        != crate::encoding::bounded_json::hash(new).map_err(|e| e.to_string())?
                    {
                        return Err("An existing workflow step changed during append.".into());
                    }
                }
                for (old, new) in request.parent.plan.inputs.iter().zip(&workflow.plan.inputs) {
                    if old.id != new.id || old.revision != new.revision {
                        return Err("An existing workflow input changed during append.".into());
                    }
                }
                let mut expected = request.parent.clone();
                let received = workflow.clone();
                for old in &request.parent.topo_preparations {
                    let old =
                        crate::encoding::bounded_json::hash(old).map_err(|e| e.to_string())?;
                    if !workflow.topo_preparations.iter().any(|entry| {
                        crate::encoding::bounded_json::hash(entry).ok().as_ref() == Some(&old)
                    }) {
                        return Err("An existing TOPO preparation changed during append.".into());
                    }
                }
                expected.lab_settings = draft.workflow.lab_settings.clone();
                expected.topo_preparations = received.topo_preparations.clone();
                expected.plan = received.plan.clone();
                if let Some(builder) = &mut expected.builder {
                    builder.enabled = false;
                }
                if received.plan.name != request.parent.plan.name
                    || received.plan.target_revision != request.parent.plan.target_revision
                {
                    return Err("Existing plan metadata changed during append.".into());
                }
                if expected.fingerprint()? != received.fingerprint()? {
                    return Err("Unrelated workflow data changed during append.".into());
                }
                draft.validate(&request.parent)?;
            }
            _ => return Err("Unexpected method-stage response.".into()),
        }
        Ok(())
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        documents::history::DocumentHistory,
        planning::workflow::{BuilderMethod, Placement, overlap},
    };
    use collagene_model::{Molecule, Topology};
    fn parent() -> Workflow {
        let source = Molecule::dna(
            "Template",
            "ACGTTGCAAGTCCGATCGTAGCTAGGCTAACCGTTAGCGA",
            Topology::Linear,
        )
        .unwrap();
        let history = DocumentHistory::new("template", source.clone()).unwrap();
        let binding = history.binding();
        let mut workflow = Workflow::new("Two PCR stages".into());
        workflow
            .capture(&source, binding.document_id, binding.event_id, None, false)
            .unwrap();
        workflow.plan.steps = vec![workflow.default_pcr("component-1", false, "", "").unwrap()];
        workflow.builder.as_mut().unwrap().enabled = false;
        workflow
    }
    fn draft(parent: &Workflow) -> Draft {
        let report = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Step(0)],
            },
        }
        .execute()
        .unwrap();
        let Outcome::Prepared(mut draft) = report.outcome else {
            panic!("stage draft")
        };
        let builder = draft.workflow.builder.as_mut().unwrap();
        builder.method = Some(BuilderMethod::Overlap(overlap::Settings::new(
            crate::cloning::overlap::profiles::OverlapMethod::HiFi,
            20,
        )));
        builder.arrangement = vec![Placement::Component {
            component: "component-1".into(),
            reverse: false,
        }];
        builder.circular = false;
        draft
    }

    #[test]
    fn preparing_original_inputs_does_not_execute_the_parent_graph() {
        let parent = parent();
        crate::verification::engine::take_evaluation_count();
        super::super::native_sources::take_prefix_step_count();
        let request = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Input("component-1".into())],
            },
        };
        let report = request.execute().unwrap();
        report.validate_for(&request).unwrap();
        let Outcome::Prepared(draft) = report.outcome else {
            panic!("Prepared input")
        };
        assert_eq!(
            draft.workflow.plan.inputs[0].revision,
            parent.plan.inputs[0].revision
        );
        assert_eq!(crate::verification::engine::take_evaluation_count(), 0);
        assert_eq!(super::super::native_sources::take_prefix_step_count(), 0);
    }

    #[test]
    fn preparing_an_early_intermediate_omits_later_unrelated_steps() {
        let mut parent = parent();
        parent
            .plan
            .steps
            .push(crate::planning::plan::Operation::TreatEnds {
                template: Source::Step(0),
                treatment: crate::chemistry::EndTreatment::Phosphorylate,
            });
        crate::verification::engine::take_evaluation_count();
        super::super::native_sources::take_prefix_step_count();
        let request = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Step(0)],
            },
        };
        let report = request.execute().unwrap();
        report.validate_for(&request).unwrap();
        let Outcome::Prepared(draft) = report.outcome else {
            panic!("Prepared intermediate")
        };
        assert_eq!(draft.bindings[0].source, Source::Step(0));
        assert_eq!(
            draft.workflow.plan.inputs[0].molecule.sequence,
            parent.plan.inputs[0].molecule.sequence
        );
        assert_eq!(crate::verification::engine::take_evaluation_count(), 1);
        assert_eq!(
            super::super::native_sources::take_prefix_step_count(),
            1,
            "Only the requested producer's actual prefix may be reconstructed"
        );
    }
    #[test]
    fn a_stage_uses_the_actual_prior_producer_without_copying_it_into_an_input() {
        let parent = parent();
        let draft = draft(&parent);
        assert!(draft.workflow.components[0].document.is_empty());
        assert!(draft.workflow.components[0].event.is_empty());
        let preview = Request {
            parent: parent.clone(),
            task: Task::Preview {
                draft: draft.clone(),
            },
        }
        .execute()
        .unwrap();
        assert!(
            matches!(preview.outcome,Outcome::Preview(ref resolved) if resolved.assessment.status == crate::planning::workflow::AssessmentStatus::MatchesBuilder||resolved.assessment.status == crate::planning::workflow::AssessmentStatus::SequenceMatches)
        );
        let report = Request {
            parent: parent.clone(),
            task: Task::Append {
                draft,
                topo_projection: false,
            },
        }
        .execute()
        .unwrap();
        let Outcome::Appended {
            workflow,
            assessment,
        } = report.outcome
        else {
            panic!("appended plan")
        };
        assert_eq!(workflow.plan.inputs.len(), parent.plan.inputs.len());
        assert_eq!(workflow.plan.steps.len(), 2);
        assert!(matches!(
            workflow.plan.steps[1],
            crate::planning::plan::Operation::Pcr {
                template: Source::Step(0),
                ..
            }
        ));
        assert_eq!(
            assessment.status,
            crate::planning::workflow::AssessmentStatus::ProductCalculated
        );
        let crate::planning::plan::Operation::Pcr {
            template,
            binding: Some(binding),
            forward,
            reverse,
            ..
        } = &workflow.plan.steps[1]
        else {
            panic!("An appended PCR retains its exact interval.");
        };
        assert!(
            binding.component.is_none(),
            "Local draft component IDs cannot be reinterpreted in the parent workflow."
        );
        let analysis = super::super::primer_analysis::Request {
            workflow: workflow.clone(),
            source: template.clone(),
            binding: Some(binding.clone()),
            forward: super::super::preparation::OrderedPrimer::from_primer(forward).unwrap(),
            reverse: super::super::preparation::OrderedPrimer::from_primer(reverse).unwrap(),
            conditions: workflow.lab_settings.primer_conditions.clone(),
            binding_options: Default::default(),
        }
        .execute()
        .unwrap();
        assert!(
            analysis
                .primers
                .iter()
                .all(|primer| primer.analysis.tm.is_some())
        );
        let revision = workflow.fingerprint().unwrap();
        for format in [
            crate::output::workflow_protocol::Format::Html,
            crate::output::workflow_protocol::Format::Pdf,
        ] {
            let artifact =
                crate::output::workflow_protocol::export(&workflow, format, &revision).unwrap();
            if format == crate::output::workflow_protocol::Format::Html {
                let html = String::from_utf8(artifact.bytes).unwrap();
                assert!(
                    html.contains("PCR of PCR 1 (step 1)"),
                    "The appended PCR names its actual prior producer."
                );
            } else {
                assert!(artifact.bytes.starts_with(b"%PDF-"));
            }
        }
    }
    #[test]
    fn stage_reagents_are_shared_and_checked_against_existing_steps() {
        use crate::{
            chemistry::Terminus,
            planning::workflow::{
                lab_settings::PcrPolymerase,
                ligation,
                preparation::{Acquisition, ComponentPreparation, Preparation},
            },
        };
        let mut parent = parent();
        parent.lab_settings.pcr_polymerase = PcrPolymerase::KapaHiFiHotStartReadyMix;
        let mut draft = draft(&parent);
        assert_eq!(draft.workflow.lab_settings, parent.lab_settings);
        draft.workflow.lab_settings.pcr_polymerase =
            PcrPolymerase::ThermoPlatinumSuperFiIIMasterMix;
        let edited = complete_stage(&parent, draft.clone());
        assert_eq!(edited.lab_settings, draft.workflow.lab_settings);
        assert_eq!(edited.plan.steps.len(), 2);

        // This stage only phosphorylates and circularizes the prepared DNA.
        // DreamTaq must still be rejected for the earlier, explicitly blunt PCR.
        let mut settings = ligation::Settings::default();
        settings.preparations.push(ComponentPreparation {
            component: "component-1".into(),
            preparation: Preparation::Supplied {
                input: "component-1".into(),
                generation: None,
                acquisition: Acquisition::Supplied,
                left: Terminus::UNKNOWN,
                right: Terminus::UNKNOWN,
            },
        });
        let builder = draft.workflow.builder.as_mut().unwrap();
        builder.method = Some(BuilderMethod::BluntLigation(settings));
        builder.circular = true;
        draft.workflow.lab_settings.pcr_polymerase = PcrPolymerase::ThermoDreamTaqMasterMix;
        for task in [
            Task::Preview {
                draft: draft.clone(),
            },
            Task::Append {
                draft,
                topo_projection: false,
            },
        ] {
            let error = Request {
                parent: parent.clone(),
                task,
            }
            .execute()
            .unwrap_err();
            assert!(error.contains("DreamTaq adds A tails"), "{error}");
        }
    }
    #[test]
    fn renamed_or_fabricated_snapshots_cannot_replace_the_actual_parent_model() {
        let parent = parent();
        let mut draft = draft(&parent);
        draft.workflow.plan.inputs[0].molecule.name = "Forged input".into();
        draft.workflow.plan.inputs[0].revision = draft.workflow.plan.inputs[0].molecule.revision();
        assert!(
            Request {
                parent,
                task: Task::Append {
                    draft,
                    topo_projection: false
                }
            }
            .execute()
            .is_err()
        );
    }
    fn complete_stage(parent: &Workflow, draft: Draft) -> Workflow {
        let preview = Request {
            parent: parent.clone(),
            task: Task::Preview {
                draft: draft.clone(),
            },
        }
        .execute()
        .unwrap();
        let Outcome::Preview(preview) = preview.outcome else {
            panic!("stage preview")
        };
        assert!(
            matches!(
                preview.assessment.status,
                crate::planning::workflow::AssessmentStatus::MatchesBuilder
                    | crate::planning::workflow::AssessmentStatus::SequenceMatches
            ),
            "{}",
            preview.assessment.detail
        );
        let appended = Request {
            parent: parent.clone(),
            task: Task::Append {
                draft,
                topo_projection: false,
            },
        }
        .execute()
        .unwrap();
        let Outcome::Appended { workflow, .. } = appended.outcome else {
            panic!("appended stage")
        };
        assert_eq!(workflow.plan.inputs.len(), parent.plan.inputs.len());
        for (old, new) in parent.plan.inputs.iter().zip(&workflow.plan.inputs) {
            assert_eq!((&old.id, &old.revision), (&new.id, &new.revision));
        }
        for (old, new) in parent.plan.steps.iter().zip(&workflow.plan.steps) {
            assert_eq!(
                crate::encoding::bounded_json::hash(old).unwrap(),
                crate::encoding::bounded_json::hash(new).unwrap()
            );
        }
        workflow
    }
    #[test]
    fn inverse_pcr_mutagenesis_consumes_a_native_pcr_then_recircularized_intermediate() {
        use crate::{
            chemistry::EndTreatment,
            planning::plan::{Operation, OrientedSource},
            planning::workflow::mutagenesis,
        };
        let source = mutagenesis::tests::template();
        let binding = DocumentHistory::new("template", source.clone())
            .unwrap()
            .binding();
        let mut parent = Workflow::new("PCR, circularize, mutate".into());
        parent
            .capture(&source, binding.document_id, binding.event_id, None, false)
            .unwrap();
        parent.plan.steps = vec![
            parent.default_pcr("component-1", false, "", "").unwrap(),
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Phosphorylate,
            },
            Operation::Ligate {
                fragments: vec![OrientedSource {
                    source: Source::Step(1),
                    reverse: false,
                }],
                circular: true,
                allow_nicked: false,
                options: Default::default(),
            },
        ];
        parent.builder.as_mut().unwrap().enabled = false;
        let prepared = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Step(2)],
            },
        }
        .execute()
        .unwrap();
        let Outcome::Prepared(mut draft) = prepared.outcome else {
            panic!("draft")
        };
        draft.workflow.place_component("component-1").unwrap();
        let mut settings = mutagenesis::Settings::suggested(&draft.workflow);
        settings.options.edit_start = 50;
        settings.options.edit_end = 53;
        settings.options.inserted = "TTC".into();
        draft.workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::Mutagenesis(settings));
        let expected = draft.workflow.target().unwrap();
        let Some(BuilderMethod::Mutagenesis(settings)) = draft
            .workflow
            .builder
            .as_ref()
            .and_then(|builder| builder.method.as_ref())
        else {
            panic!("mutagenesis settings")
        };
        assert!(
            crate::cloning::pcr::mutagenesis::compile_inverse_pcr(
                &draft.workflow.plan.inputs[0].molecule,
                &expected,
                None,
                &settings.options
            )
            .is_err(),
            "A serialized intermediate model alone must not supply native source authority"
        );
        let appended = complete_stage(&parent, draft);
        assert!(matches!(
            appended.plan.steps[3],
            Operation::Pcr {
                template: Source::Step(2),
                ..
            }
        ));
        let resolved = super::super::resolve(appended).unwrap();
        assert_eq!(
            resolved.assessment.product.unwrap().sequence.len(),
            expected.sequence.len()
        );
    }
    #[test]
    fn gateway_stage_uses_an_actual_pcr_product_and_preserves_reciprocal_products() {
        use crate::{
            planning::{plan::Operation, workflow::recombination},
            sequence::analysis::Primer,
        };
        let (mut parent, settings) = recombination::tests::bp();
        let input = &parent.plan.inputs[0].molecule;
        let bases = input.sequence.as_str();
        parent.plan.steps = vec![Operation::Pcr {
            binding: None,
            template: Source::Input("component-1".into()),
            forward: Primer::new("F", &bases[..20], "").unwrap(),
            reverse: Primer::new(
                "R",
                &super::super::reverse_complement(&bases[bases.len() - 20..]).unwrap(),
                "",
            )
            .unwrap(),
            template_strand: crate::chemistry::Strand::Top,
            parental_template_treatment: None,
        }];
        parent.builder.as_mut().unwrap().enabled = false;
        let prepared = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Step(0), Source::Input("component-2".into())],
            },
        }
        .execute()
        .unwrap();
        let Outcome::Prepared(mut draft) = prepared.outcome else {
            panic!("draft")
        };
        draft.workflow.components[0].start = 8;
        draft.workflow.components[0].end = 51;
        draft.workflow.builder.as_mut().unwrap().arrangement =
            parent.builder.as_ref().unwrap().arrangement.clone();
        draft.workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::Recombination(settings.clone()));
        let choices = settings.choices(&draft.workflow).unwrap();
        let candidate = &choices.candidates[0];
        let product = candidate
            .products
            .iter()
            .find(|product| product.topology == Topology::Circular)
            .unwrap();
        choices
            .apply_product(
                &mut draft.workflow,
                &settings,
                candidate.id,
                product.component_id,
            )
            .unwrap();
        assert!(
            draft
                .workflow
                .components
                .iter()
                .any(|component| component.parent_input.is_some())
        );
        let count = draft.workflow.components.len();
        choices
            .apply_product(
                &mut draft.workflow,
                &settings,
                candidate.id,
                product.component_id,
            )
            .unwrap();
        assert_eq!(draft.workflow.components.len(), count);
        let appended = complete_stage(&parent, draft);
        assert!(
            matches!(appended.plan.steps.last().unwrap(),Operation::PhysicalRecombine{sources,..} if sources.iter().any(|binding|binding.source==Source::Step(0)))
        );
        let resolved = super::super::resolve(appended.clone()).unwrap();
        let target = resolved.assessment.protocol_target.unwrap();
        let mut plan = appended.plan.clone();
        plan.target_revision = target.revision();
        let report = crate::verification::engine::verify(&plan, &target);
        let exchange = report
            .step_reports
            .iter()
            .find_map(|step| step.physical_recombination())
            .unwrap();
        assert_eq!(exchange.components.len(), 2);
    }
    #[test]
    fn typed_source_edges_keep_identical_dna_from_distinct_physical_steps_separate() {
        use super::super::native_sources::{Kind, NativeSources, PreparedInput};
        use crate::{
            chemistry::{EndTreatment, FivePrime},
            planning::plan::Operation,
        };
        let mut parent = parent();
        parent.plan.steps.push(Operation::TreatEnds {
            template: Source::Step(0),
            treatment: EndTreatment::Phosphorylate,
        });
        let prepared = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![Source::Step(0), Source::Step(1)],
            },
        }
        .execute()
        .unwrap();
        let Outcome::Prepared(mut draft) = prepared.outcome else {
            panic!("draft")
        };
        assert_eq!(
            draft.workflow.plan.inputs[0].molecule.sequence,
            draft.workflow.plan.inputs[1].molecule.sequence
        );
        for (root, index) in [("component-1", 0), ("component-2", 1)] {
            let molecule = draft.workflow.plan.inputs[index].molecule.clone();
            draft
                .workflow
                .capture(&molecule, String::new(), String::new(), None, false)
                .unwrap();
            draft.workflow.components.last_mut().unwrap().parent_input = Some(root.into());
        }
        let mut plan = parent.plan.clone();
        plan.target_revision.clear();
        let evaluated = crate::verification::engine::reconstruct_with_tracked(&plan);
        let actual = (0..2)
            .map(|index| {
                (
                    format!("component-{}", index + 1),
                    PreparedInput {
                        molecule: draft.workflow.plan.inputs[index].molecule.clone(),
                        material: evaluated.tracked[index].clone(),
                        kind: Kind::Intermediate,
                    },
                )
            })
            .collect();
        let sources = NativeSources::replayed(&draft.workflow, actual).unwrap();
        assert_eq!(
            sources.material("component-3").unwrap().left.five_prime,
            FivePrime::Hydroxyl
        );
        assert_eq!(
            sources.material("component-4").unwrap().left.five_prime,
            FivePrime::Phosphate
        );
        drop(sources);
        assert!(draft.workflow.remove_component("component-1").is_err());
        draft.workflow.components[0].parent_input = Some("component-3".into());
        assert!(draft.workflow.validate_structure().is_err());
    }
}

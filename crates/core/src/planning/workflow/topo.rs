//! TOPO builder declarations over the existing source-backed physical engine.
use super::Workflow;
use crate::{
    cloning::topo::{self as native, preparation, run_preparation},
    planning::plan::{Operation, Source, TopoSource},
};
use serde::{Deserialize, Serialize};

/// Original preparation data bound to one canonical request, independently of
/// step numbers, moved producer references, selection and builder visibility.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PreparationDeclaration {
    pub request_revision: String,
    pub preparation: preparation::PreparationRequest,
}
impl PreparationDeclaration {
    pub fn new(
        preparation: preparation::PreparationRequest,
        request: &native::Request,
    ) -> Result<Self, String> {
        crate::encoding::bounded_json::preflight(&preparation, 1 << 20)
            .map_err(|e| e.to_string())?;
        Ok(Self {
            request_revision: crate::encoding::bounded_json::hash(request)
                .map_err(|e| e.to_string())?,
            preparation,
        })
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) struct InspectedPreparation {
    pub frame: SourceFrame,
    pub inspection: native::OrientationInspection,
    pub orientation: usize,
    pub selected: native::Product,
}
#[cfg(test)]
thread_local! { static PROJECTIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) }; }
#[cfg(test)]
pub(crate) fn take_projection_count() -> usize {
    PROJECTIONS.with(|count| count.replace(0))
}
/// Native-only source frame. Its tracked strands come from actual enclosing
/// workflow replay or attested retained material, never from serialized metadata.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) struct SourceFrame {
    pub inputs: Vec<native::Input>,
    templates: Vec<(String, crate::chemistry::tracked_duplex::TrackedDuplex)>,
}
#[cfg(not(target_arch = "wasm32"))]
impl SourceFrame {
    fn from_prefix(
        workflow: &Workflow,
        sources: &[TopoSource],
        prefix: &super::native_sources::PrefixReplay<'_>,
    ) -> Result<Self, collagene_model::Error> {
        use collagene_model::Error;
        if sources.len() > 32 {
            return Err(Error::TooLarge);
        }
        let frozen = super::native_sources::NativeSources::frozen(workflow);
        let mut frame = SourceFrame {
            inputs: Vec::new(),
            templates: Vec::new(),
        };
        for binding in sources {
            let molecule = prefix
                .reference(&binding.source)
                .map_err(Error::Format)?
                .clone();
            let material = match &binding.source {
                Source::Step(_) => prefix.material(&binding.source).cloned(),
                Source::Input(id) => frozen.input(id).map_err(Error::Format)?.material,
            };
            if let Some(material) = material {
                frame.templates.push((binding.role.clone(), material));
            }
            frame.inputs.push(native::Input {
                role: binding.role.clone(),
                molecule,
            });
        }
        Ok(frame)
    }
    fn templates(&self) -> Vec<(String, &crate::chemistry::tracked_duplex::TrackedDuplex)> {
        self.templates
            .iter()
            .map(|(role, material)| (role.clone(), material))
            .collect()
    }
    pub(crate) fn inspect(
        &self,
        task: &run_preparation::Task,
    ) -> Result<run_preparation::Reply, collagene_model::Error> {
        #[cfg(test)]
        if matches!(task, run_preparation::Task::Project { .. }) {
            PROJECTIONS.with(|count| count.set(count.get() + 1));
        }
        native::inspect_reconstructed_task(&self.inputs, &self.templates(), task)
    }
    pub(crate) fn revision(
        &self,
        request: &native::Request,
    ) -> Result<String, collagene_model::Error> {
        native::batch_revision_reconstructed(&self.inputs, request, &self.templates())
    }
}
impl Workflow {
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn inspect_topo_preparation(
        &self,
        index: usize,
        preparation: &preparation::PreparationRequest,
        evaluation: &crate::verification::engine::Evaluation,
    ) -> Result<InspectedPreparation, collagene_model::Error> {
        use collagene_model::Error;
        let (sources, request, selection) = match self.plan.steps.get(index) {
            Some(Operation::Topo {
                sources,
                request,
                selection,
            })
            | Some(Operation::CheckedTopo {
                sources,
                request,
                selection,
                ..
            }) => (sources, request, selection),
            _ => return Err(Error::Format("Choose a current TOPO operation.".into())),
        };
        let prefix = super::native_sources::PrefixReplay::from_evaluation(self, index, evaluation)
            .map_err(Error::Format)?;
        let frame = SourceFrame::from_prefix(self, sources, &prefix)?;
        let compiled = preparation::compile(preparation)?;
        let report = frame.inspect(&run_preparation::Task::Orientations {
            request: compiled.request,
            vector: compiled.vector_strands,
            insert: compiled.insert_strands,
            directional: compiled.directional,
        })?;
        let run_preparation::Reply::Orientations(inspection) = report else {
            return Err(Error::Format(
                "Unexpected TOPO preparation inspection.".into(),
            ));
        };
        if !inspection.reference.orientation_search_complete {
            return Err(Error::Format(
                "TOPO orientation inspection did not finish within its limits.".into(),
            ));
        }
        let key = crate::encoding::bounded_json::hash(request)?;
        let orientation = inspection
            .candidate_requests
            .iter()
            .position(|candidate| {
                crate::encoding::bounded_json::hash(candidate).is_ok_and(|hash| hash == key)
            })
            .ok_or_else(|| {
                Error::Format(
                    "The original TOPO preparation differs from the current selected request."
                        .into(),
                )
            })?;
        if frame.revision(request)? != selection.batch_revision {
            return Err(Error::Format(
                "The TOPO selection differs from its current source material.".into(),
            ));
        }
        // Validate the actual selected component and strand direction freshly.
        let selected = match frame.inspect(&run_preparation::Task::Project {
            request: request.clone(),
            selection: selection.clone(),
        })? {
            run_preparation::Reply::Projected(product) => product,
            _ => {
                return Err(Error::Format(
                    "Unexpected TOPO component projection.".into(),
                ));
            }
        };
        Ok(InspectedPreparation {
            frame,
            inspection,
            orientation,
            selected,
        })
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn topo_frame(
        &self,
        index: usize,
        sources: &[TopoSource],
    ) -> Result<SourceFrame, collagene_model::Error> {
        use collagene_model::Error;
        if sources.len() > 32 {
            return Err(Error::TooLarge);
        }
        let prefix =
            super::native_sources::PrefixReplay::new(self, index).map_err(Error::Format)?;
        SourceFrame::from_prefix(self, sources, &prefix)
    }
    pub fn remember_topo_preparation(
        &mut self,
        preparation: preparation::PreparationRequest,
        request: &native::Request,
    ) -> Result<(), String> {
        let declaration = PreparationDeclaration::new(preparation, request)?;
        if let Some(existing) = self
            .topo_preparations
            .iter_mut()
            .find(|entry| entry.request_revision == declaration.request_revision)
        {
            *existing = declaration;
        } else {
            if self.topo_preparations.len() >= 256 {
                return Err("Too many TOPO preparations.".into());
            }
            self.topo_preparations.push(declaration);
        }
        Ok(())
    }
    fn topo_requests(&self) -> Result<std::collections::BTreeSet<String>, String> {
        self.plan
            .steps
            .iter()
            .filter_map(|operation| match operation {
                Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                    Some(request)
                }
                _ => None,
            })
            .map(|request| crate::encoding::bounded_json::hash(request).map_err(|e| e.to_string()))
            .collect()
    }
    pub fn prune_topo_preparations(&mut self) -> Result<(), String> {
        let requests = self.topo_requests()?;
        self.topo_preparations
            .retain(|declaration| requests.contains(&declaration.request_revision));
        Ok(())
    }
    pub(crate) fn validate_topo_preparations(&self) -> Result<(), String> {
        if self.topo_preparations.len() > 256 {
            return Err("Too many TOPO preparations.".into());
        }
        crate::encoding::bounded_json::preflight(&self.topo_preparations, 4 << 20)
            .map_err(|e| e.to_string())?;
        let requests = self.topo_requests()?;
        let mut keys = std::collections::BTreeSet::new();
        for declaration in &self.topo_preparations {
            if !requests.contains(&declaration.request_revision)
                || !keys.insert(&declaration.request_revision)
            {
                return Err("TOPO preparation has no unique current operation.".into());
            }
            crate::encoding::bounded_json::preflight(&declaration.preparation, 1 << 20)
                .map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub preparation: Option<preparation::PreparationRequest>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, 32>")]
    pub sources: Vec<TopoSource>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub orientation: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub component: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub seed: Option<native::physical::Call>,
    pub policy: native::AcceptancePolicy,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Choice {
    pub orientation: usize,
    pub component: usize,
    pub chains: usize,
    pub paired_bases: usize,
    pub unpaired_bases: usize,
    pub applied: bool,
    pub seeds: Vec<native::physical::Call>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Choices {
    pub context_revision: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Choice, 128>")]
    pub choices: Vec<Choice>,
}
impl Settings {
    pub fn validate(&self) -> Result<(), String> {
        if self.sources.len() > 32
            || self.orientation.is_some_and(|i| i > 1)
            || self.component.is_some_and(|i| i >= 64)
            || self
                .seed
                .is_some_and(|call| call.strand >= 64 || call.index >= 100_000)
        {
            return Err("Choose bounded TOPO sources and a product path.".into());
        }
        let mut roles = std::collections::BTreeSet::new();
        for binding in &self.sources {
            if binding.role.is_empty()
                || binding.role.len() > 128
                || !roles.insert(&binding.role)
                || !matches!(&binding.source, Source::Input(id) if !id.is_empty() && id.len() <= 128)
            {
                return Err("Choose distinct original TOPO sources.".into());
            }
        }
        if let Some(preparation) = &self.preparation {
            crate::encoding::bounded_json::preflight(preparation, 1 << 20)
                .map_err(|e| e.to_string())?;
            let compiled = preparation::compile(preparation).map_err(|e| e.to_string())?;
            // Neither Unknown nor an uncharacterized enzyme establishes activation.
            if let preparation::PreparationSource::Original { vector, .. } = &preparation.source {
                for strand in &vector.strands {
                    if !matches!(
                        &strand.three_prime,
                        native::physical::ThreePrime::Phosphotyrosyl {
                            enzyme: native::physical::Enzyme::VacciniaTypeIBTyr274,
                            ..
                        }
                    ) {
                        return Err("Declare the actual activated vector termini.".into());
                    }
                }
            }
            if compiled.request.recipe.materials.is_empty() {
                return Err("Choose a TOPO preparation.".into());
            }
        }
        Ok(())
    }
    fn context_revision(&self, workflow: &Workflow) -> Result<String, String> {
        self.validate()?;
        crate::encoding::bounded_json::hash(&("workflow-topo-1", self, &workflow.plan.inputs))
            .map_err(|e| e.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn inspection(
        &self,
        workflow: &Workflow,
    ) -> Result<(Vec<native::Input>, native::OrientationInspection), String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        let (_, frame, inspection) = self.inspection_with_sources(&sources)?;
        Ok((frame.inputs, inspection))
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn inspection_with_sources(
        &self,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<
        (
            super::native_sources::BoundSources,
            SourceFrame,
            native::OrientationInspection,
        ),
        String,
    > {
        self.validate()?;
        let declared = self
            .preparation
            .as_ref()
            .ok_or("Choose the vector strands and insert primers.")?;
        let compiled = preparation::compile(declared).map_err(|e| e.to_string())?;
        let bound = sources.bind_sources(&self.sources)?;
        let frame = SourceFrame {
            inputs: bound
                .inputs
                .iter()
                .map(|(role, input)| native::Input {
                    role: role.clone(),
                    molecule: input.molecule.clone(),
                })
                .collect(),
            templates: bound
                .inputs
                .iter()
                .filter_map(|(role, input)| {
                    input
                        .material
                        .as_ref()
                        .map(|material| (role.clone(), material.clone()))
                })
                .collect(),
        };
        let report = frame
            .inspect(&run_preparation::Task::Orientations {
                request: compiled.request,
                vector: compiled.vector_strands,
                insert: compiled.insert_strands,
                directional: compiled.directional,
            })
            .map_err(|e| e.to_string())?;
        let run_preparation::Reply::Orientations(report) = report else {
            return Err("Unexpected TOPO preparation result.".into());
        };
        Ok((bound, frame, report))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn matches_operation(&self, workflow: &Workflow, index: usize) -> Result<bool, String> {
        let (sources, request, selection, policy) = match workflow.plan.steps.get(index) {
            Some(Operation::Topo {
                sources,
                request,
                selection,
            }) => (sources, request, selection, None),
            Some(Operation::CheckedTopo {
                sources,
                request,
                selection,
                policy,
            }) => (sources, request, selection, Some(policy)),
            _ => return Ok(false),
        };
        let Some(orientation) = self.orientation else {
            return Ok(false);
        };
        let (Some(component), Some(reference_seed)) = (self.component, self.seed) else {
            return Ok(false);
        };
        let native_sources = super::native_sources::NativeSources::frozen(workflow);
        let (bound, frame, inspection) = self.inspection_with_sources(&native_sources)?;
        let expected_sources = bound.bindings;
        let candidate = inspection
            .candidate_requests
            .get(orientation)
            .ok_or("TOPO orientation unavailable")?;
        let expected = native::Selection {
            batch_revision: frame.revision(candidate).map_err(|e| e.to_string())?,
            component,
            reference_seed,
        };
        let hash = |value| crate::encoding::bounded_json::hash(value).map_err(|e| e.to_string());
        Ok(
            crate::encoding::bounded_json::hash(&(&expected_sources, candidate, &expected))
                .map_err(|e| e.to_string())?
                == crate::encoding::bounded_json::hash(&(sources, request, selection))
                    .map_err(|e| e.to_string())?
                && policy.map(hash).transpose()?.is_none_or(|value| {
                    crate::encoding::bounded_json::hash(&self.policy)
                        .is_ok_and(|expected| expected == value)
                }),
        )
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn choices(&self, workflow: &Workflow) -> Result<Choices, String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        self.choices_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn choices_with_sources(
        &self,
        workflow: &Workflow,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<Choices, String> {
        let (_, _, inspection) = self.inspection_with_sources(sources)?;
        let mut choices = Vec::new();
        for (orientation, report) in inspection.reference.candidates.iter().enumerate() {
            for (component, graph) in report.product.components.iter().enumerate() {
                let seeds = graph
                    .chains
                    .iter()
                    .filter_map(|index| report.product.chains.get(*index))
                    .filter_map(|chain| chain.sources.first())
                    .map(|source| native::physical::Call {
                        strand: source.source_strand,
                        index: source.start,
                    })
                    .collect();
                choices.push(Choice {
                    orientation,
                    component,
                    chains: graph.chains.len(),
                    paired_bases: graph.paired_nucleotides / 2,
                    unpaired_bases: graph.unpaired_nucleotides,
                    applied: report.all_requested_steps_applied && !report.unsupported_or_unknown,
                    seeds,
                });
            }
        }
        let report = Choices {
            context_revision: self.context_revision(workflow)?,
            choices,
        };
        report.validate_receipt(workflow, self)?;
        Ok(report)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(&self, workflow: &Workflow) -> Result<Vec<Operation>, String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<Vec<Operation>, String> {
        sources.admit_captures()?;
        let target = workflow.target()?;
        let (bound, frame, inspection) = self.inspection_with_sources(sources)?;
        let request = inspection
            .candidate_requests
            .get(self.orientation.ok_or("Choose a TOPO orientation.")?)
            .ok_or("TOPO orientation unavailable.")?
            .clone();
        let selection = native::Selection {
            batch_revision: frame.revision(&request).map_err(|e| e.to_string())?,
            component: self.component.ok_or("Choose a TOPO component.")?,
            reference_seed: self.seed.ok_or("Choose a TOPO strand direction.")?,
        };
        frame
            .inspect(&run_preparation::Task::Check {
                request: request.clone(),
                selection: selection.clone(),
                target,
                policy: self.policy.clone(),
            })
            .map_err(|e| e.to_string())?;
        let mut steps = bound.steps;
        let bindings = bound.bindings;
        steps.push(Operation::CheckedTopo {
            sources: bindings,
            request,
            selection,
            policy: self.policy.clone(),
        });
        Ok(steps)
    }
}
impl Choices {
    pub fn validate_receipt(&self, workflow: &Workflow, settings: &Settings) -> Result<(), String> {
        if self.context_revision != settings.context_revision(workflow)? || self.choices.len() > 128
        {
            return Err("TOPO preparation changed.".into());
        }
        let mut seen = std::collections::BTreeSet::new();
        for choice in &self.choices {
            if choice.orientation > 1
                || choice.component >= 64
                || choice.chains > 64
                || choice.paired_bases > 100_000
                || choice.unpaired_bases > 200_000
                || choice.seeds.len() > 64
                || choice
                    .seeds
                    .iter()
                    .any(|seed| seed.strand >= 64 || seed.index >= 100_000)
                || !seen.insert((choice.orientation, choice.component))
            {
                return Err("Invalid TOPO product choices.".into());
            }
        }
        Ok(())
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{cloning::topo::physical as graph, sequence::analysis::Primer};
    use collagene_model::{Molecule, Topology};
    fn fixture() -> (Workflow, Settings) {
        let mut workflow = Workflow::new("TOPO source roles".into());
        let mut sources = vec![];
        for (index, (role, bases)) in [
            ("vt", "AAGGGGCATCCCTT"),
            ("vb", "GGTGAAGGGATGCCCCTT"),
            ("template", "CACCATGACG"),
        ]
        .into_iter()
        .enumerate()
        {
            let molecule = Molecule::dna(role, bases, Topology::Linear).unwrap();
            workflow
                .capture(
                    &molecule,
                    format!("doc{index}"),
                    "original".into(),
                    None,
                    false,
                )
                .unwrap();
            sources.push(TopoSource {
                role: role.into(),
                source: Source::Input(format!("component-{}", index + 1)),
            });
        }
        let strand = |role: &str, length| native::PreparedStrand {
            id: role.into(),
            segments: vec![native::SourceInterval {
                source_role: role.into(),
                start: 0,
                length,
                reverse: false,
            }],
            five_prime: graph::FivePrime::Phosphate,
            three_prime: graph::ThreePrime::Phosphotyrosyl {
                enzyme: graph::Enzyme::VacciniaTypeIBTyr274,
                activation_id: format!("{role}-activation"),
            },
        };
        let settings = Settings {
            sources,
            preparation: Some(preparation::PreparationRequest {
                mode: preparation::PreparationMode::DirectionalCacc,
                source: preparation::PreparationSource::Original {
                    vector: preparation::PreparedVectorDeclaration {
                        declaration_id: "vector-activation".into(),
                        assumption: "Actual declared activated strands".into(),
                        strands: vec![strand("vt", 14), strand("vb", 18)],
                        pairing: vec![graph::PairSpan {
                            strand_a: 0,
                            start_a: 0,
                            strand_b: 1,
                            start_b: 4,
                            length: 14,
                        }],
                    },
                    insert: preparation::ExactPcrDeclaration {
                        material_id: "insert".into(),
                        template_role: "template".into(),
                        forward: Primer::new("F", "CACCA", "").unwrap(),
                        reverse: Primer::new("R", "CGTCA", "").unwrap(),
                        tail: None,
                    },
                },
                engine_limits: graph::Limits::default(),
                projection_options: graph::projection::Options::default(),
            }),
            ..Default::default()
        };
        (workflow, settings)
    }
    #[test]
    fn fresh_choices_keep_both_physical_paths_and_reject_changed_source_receipts() {
        let (mut workflow, settings) = fixture();
        let choices = settings.choices(&workflow).unwrap();
        assert!(choices.choices.iter().any(|choice| choice.orientation == 0));
        assert!(choices.choices.iter().any(|choice| choice.orientation == 1));
        assert!(
            choices
                .choices
                .iter()
                .all(|choice| !choice.seeds.is_empty())
        );
        assert!(settings.compile(&workflow).is_err());
        workflow.plan.inputs[0].molecule.name = "Other original".into();
        workflow.plan.inputs[0].revision = workflow.plan.inputs[0].molecule.revision();
        assert!(choices.validate_receipt(&workflow, &settings).is_err());
    }
    #[test]
    fn nested_topo_pcr_checks_polymerase_terminal_chemistry() {
        use crate::planning::workflow::lab_settings::{LabSettings, PcrPolymerase};
        let (workflow, mut settings) = fixture();
        let choice = settings.choices(&workflow).unwrap().choices.remove(0);
        settings.orientation = Some(choice.orientation);
        settings.component = Some(choice.component);
        settings.seed = choice.seeds.first().copied();
        let (inputs, inspection) = settings.inspection(&workflow).unwrap();
        let request = inspection.candidate_requests[choice.orientation].clone();
        let operations = vec![Operation::Topo {
            sources: settings.sources.clone(),
            selection: native::Selection {
                batch_revision: native::batch_revision(&inputs, &request).unwrap(),
                component: choice.component,
                reference_seed: choice.seeds[0],
            },
            request,
        }];
        let dreamtaq = LabSettings {
            pcr_polymerase: PcrPolymerase::ThermoDreamTaqMasterMix,
            ..Default::default()
        };
        assert!(
            dreamtaq.validate_for_steps(&operations).is_err(),
            "A CACC/blunt insert cannot silently acquire DreamTaq A overhangs."
        );
        let mut operations = operations;
        for operation in &mut operations {
            let Operation::Topo { request, .. } = operation else {
                continue;
            };
            for material in &mut request.recipe.materials {
                if let native::MaterialRecipe::ExactPcr { tail, .. } = material {
                    *tail = Some(crate::cloning::ligation::tailing::TailingBase::A);
                }
            }
        }
        // The chemistry guard accepts an explicitly A-tailed recipe; native
        // TOPO geometry still separately decides whether its mode is coherent.
        assert!(dreamtaq.validate_for_steps(&operations).is_ok());
    }
    #[test]
    fn unknown_or_uncharacterized_activation_is_never_an_accepted_builder_declaration() {
        let (_, mut settings) = fixture();
        settings.validate().unwrap();
        let preparation::PreparationSource::Original { vector, .. } =
            &mut settings.preparation.as_mut().unwrap().source
        else {
            panic!()
        };
        vector.strands[0].three_prime = graph::ThreePrime::Unknown;
        assert!(settings.validate().is_err());
        let preparation::PreparationSource::Original { vector, .. } =
            &mut settings.preparation.as_mut().unwrap().source
        else {
            panic!()
        };
        vector.strands[0].three_prime = graph::ThreePrime::Phosphotyrosyl {
            enzyme: graph::Enzyme::Uncharacterized,
            activation_id: "unknown".into(),
        };
        assert!(settings.validate().is_err());
    }
}

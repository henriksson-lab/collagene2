//! Editing and inspecting the single cloning dependency graph.
use super::Workflow;
use crate::planning::plan::{Operation, Source};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Edit {
    Inspect,
    Insert { index: usize, operation: Operation },
    Replace { index: usize, operation: Operation },
    Remove { index: usize },
    Move { from: usize, to: usize },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub workflow: Workflow,
    pub edit: Edit,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StepSummary {
    pub index: usize,
    pub label: String,
    pub dependencies: Vec<Source>,
    pub consumers: Vec<usize>,
    pub state: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub bases: Option<usize>,
    pub physical_material: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub workflow: Workflow,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, StepSummary, 256>")]
    pub steps: Vec<StepSummary>,
}
impl Request {
    pub fn revision(&self) -> Result<String, String> {
        self.workflow.validate_structure()?;
        crate::encoding::bounded_json::preflight(self, 16 << 20)
            .and_then(|()| crate::encoding::bounded_json::hash(self))
            .map_err(|error| error.to_string())
    }
    /// Apply graph edits atomically. Reordering retains producer identities and
    /// refuses forward dependencies; removal refuses referenced producers.
    pub fn apply(&self) -> Result<Workflow, String> {
        self.revision()?;
        let mut workflow = self.workflow.clone();
        workflow.plan = match &self.edit {
            Edit::Inspect => return Ok(workflow),
            Edit::Insert { index, operation } => workflow.plan.inserted(*index, operation.clone()),
            Edit::Replace { index, operation } => workflow.plan.replaced(*index, operation.clone()),
            Edit::Remove { index } => workflow.plan.removed(*index),
            Edit::Move { from, to } => workflow.plan.moved(*from, *to),
        }
        .map_err(|error| error.to_string())?;
        if let Some(builder) = &mut workflow.builder {
            builder.enabled = false;
        }
        workflow.prune_topo_preparations()?;
        workflow.validate_structure()?;
        Ok(workflow)
    }
}
impl Report {
    /// Documentary binding only; transported summaries do not confer material.
    pub fn validate_for(&self, request: &Request) -> Result<(), String> {
        if self.request_fingerprint != request.revision()?
            || self.workflow.fingerprint()? != request.apply()?.fingerprint()?
            || self.steps.len() != self.workflow.plan.steps.len()
        {
            return Err("Workflow steps changed during inspection.".into());
        }
        for (index, summary) in self.steps.iter().enumerate() {
            let operation = &self.workflow.plan.steps[index];
            let dependencies = operation.sources().into_iter().cloned().collect::<Vec<_>>();
            if summary.index != index
                || summary.label != operation.label()
                || summary.dependencies != dependencies
                || summary.consumers != consumers(&self.workflow, index)
                || !matches!(
                    summary.state.as_str(),
                    "Reconstructed"
                        | "Rejected"
                        | "Not reconstructed"
                        | "Blocked by an earlier step"
                        | "Not evaluated"
                )
                || summary.bases.is_some_and(|bases| bases > 2_000_000)
                || summary.physical_material && summary.bases.is_none()
            {
                return Err("Invalid workflow step inspection.".into());
            }
        }
        Ok(())
    }
}
fn consumers(workflow: &Workflow, index: usize) -> Vec<usize> {
    workflow
        .plan
        .steps
        .iter()
        .enumerate()
        .filter_map(|(consumer, operation)| {
            operation
                .sources()
                .iter()
                .any(|source| **source == Source::Step(index))
                .then_some(consumer)
        })
        .collect()
}
#[cfg(not(target_arch = "wasm32"))]
pub fn execute(request: &Request) -> Result<Report, String> {
    let workflow = request.apply()?;
    super::native_sources::NativeSources::frozen(&workflow).admit_captures()?;
    workflow.validate_manual_target()?;
    let mut plan = workflow.plan.clone();
    let evaluation = if workflow.builder_enabled() {
        let target = workflow.target()?;
        plan.target_revision = target.revision();
        crate::verification::engine::verify_with_tracked(&plan, &target)
    } else {
        plan.target_revision.clear();
        crate::verification::engine::reconstruct_with_tracked(&plan)
    };
    let steps = workflow
        .plan
        .steps
        .iter()
        .enumerate()
        .map(|(index, operation)| {
            let outcome = evaluation.report.steps.get(index);
            StepSummary {
                index,
                label: operation.label().into(),
                dependencies: operation.sources().into_iter().cloned().collect(),
                consumers: consumers(&workflow, index),
                state: outcome
                    .map(|step| step.state.label())
                    .unwrap_or("Not evaluated")
                    .into(),
                bases: outcome
                    .and_then(|step| step.product.as_ref())
                    .map(|molecule| molecule.sequence.len()),
                physical_material: evaluation.tracked.get(index).is_some_and(Option::is_some),
            }
        })
        .collect();
    let report = Report {
        request_fingerprint: request.revision()?,
        workflow,
        steps,
    };
    report.validate_for(request)?;
    Ok(report)
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{chemistry::EndTreatment, planning::plan::Source};
    use collagene_model::{Molecule, Topology};

    fn branched() -> Workflow {
        let mut workflow = Workflow::new("Branched preparation".into());
        let original = Molecule::dna(
            "Template",
            "ACGTTGCAAGTCCGATCGTAGCTAGGCTAACCGTTAGCGA",
            Topology::Linear,
        )
        .unwrap();
        workflow
            .capture(
                &original,
                "template-doc".into(),
                "source-event".into(),
                None,
                false,
            )
            .unwrap();
        let pcr = workflow.default_pcr("component-1", false, "", "").unwrap();
        workflow.plan.steps = vec![
            pcr,
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Phosphorylate,
            },
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Dephosphorylate,
            },
        ];
        workflow.builder.as_mut().unwrap().enabled = false;
        workflow
    }
    #[test]
    fn independently_replayed_branches_report_real_material_and_keep_producer_identity() {
        let original = branched();
        let request = Request {
            workflow: original,
            edit: Edit::Move { from: 2, to: 1 },
        };
        let report = execute(&request).unwrap();
        assert_eq!(report.steps.len(), 3);
        assert_eq!(report.steps[0].consumers, vec![1, 2]);
        for step in &report.steps {
            assert_eq!(step.state, "Reconstructed");
            assert!(step.physical_material);
            assert_eq!(step.bases, Some(40));
        }
        assert!(matches!(
            report.workflow.plan.steps[1],
            Operation::TreatEnds {
                treatment: EndTreatment::Dephosphorylate,
                ..
            }
        ));
        let remove = Request {
            workflow: report.workflow.clone(),
            edit: Edit::Remove { index: 0 },
        };
        assert!(remove.apply().is_err());
        let forward = Request {
            workflow: report.workflow.clone(),
            edit: Edit::Move { from: 0, to: 2 },
        };
        assert!(forward.apply().is_err());
        let mut changed = request.clone();
        changed.workflow.plan.inputs[0].molecule.name = "Changed source".into();
        changed.workflow.plan.inputs[0].revision =
            changed.workflow.plan.inputs[0].molecule.revision();
        assert!(report.validate_for(&changed).is_err());
    }
    #[test]
    fn manual_graph_inspection_neither_invents_nor_requires_a_comparison_target() {
        let mut workflow = branched();
        workflow.builder = None;
        workflow.plan.target_revision = "f".repeat(64);
        crate::verification::engine::take_target_comparison_count();
        let report = execute(&Request {
            workflow,
            edit: Edit::Inspect,
        })
        .unwrap();
        assert_eq!(
            crate::verification::engine::take_target_comparison_count(),
            0
        );
        assert!(
            report
                .steps
                .iter()
                .all(|step| step.state == "Reconstructed")
        );
        let mut empty = Workflow::new("Unfinished manual graph".into());
        empty.builder = None;
        let report = execute(&Request {
            workflow: empty,
            edit: Edit::Inspect,
        })
        .unwrap();
        assert!(report.steps.is_empty());
        assert!(report.workflow.plan.inputs.is_empty());
    }
    #[test]
    fn manual_replacement_disables_builder_and_refuses_unavailable_intermediate() {
        let mut workflow = branched();
        workflow.builder.as_mut().unwrap().enabled = true;
        let operation = workflow.plan.steps[0].clone();
        let request = Request {
            workflow: workflow.clone(),
            edit: Edit::Replace {
                index: 0,
                operation,
            },
        };
        assert!(!request.apply().unwrap().builder_enabled());
        let request = Request {
            workflow,
            edit: Edit::Replace {
                index: 1,
                operation: Operation::TreatEnds {
                    template: Source::Step(2),
                    treatment: EndTreatment::Phosphorylate,
                },
            },
        };
        assert!(request.apply().is_err());
    }
    #[test]
    fn checked_topo_requires_explicit_projection_before_workflow_only_execution() {
        use crate::{cloning::topo, planning::plan::TopoSource};
        let mut workflow = branched();
        let request = topo::Request {
            recipe: topo::GenerationRecipe {
                schema_version: 1,
                materials: vec![],
            },
            steps: vec![],
            engine_limits: Default::default(),
            projection_options: Default::default(),
        };
        let selection = topo::Selection {
            batch_revision: "0".repeat(64),
            component: 0,
            reference_seed: topo::physical::Call {
                strand: 0,
                index: 0,
            },
        };
        let sources = vec![TopoSource {
            role: "template".into(),
            source: Source::Input("component-1".into()),
        }];
        let expected =
            crate::encoding::bounded_json::hash(&(&sources, &request, &selection)).unwrap();
        workflow.plan.steps.push(Operation::CheckedTopo {
            sources,
            request,
            selection,
            policy: Default::default(),
        });
        assert!(
            workflow
                .request()
                .unwrap_err()
                .contains("Convert checked TOPO")
        );
        let inspection = Request {
            workflow: workflow.clone(),
            edit: Edit::Inspect,
        };
        assert!(
            execute(&inspection)
                .unwrap_err()
                .contains("Convert checked TOPO")
        );
        workflow.convert_topo_projection(3).unwrap();
        assert!(!workflow.builder_enabled());
        let Operation::Topo {
            sources,
            request,
            selection,
        } = &workflow.plan.steps[3]
        else {
            panic!()
        };
        assert_eq!(
            crate::encoding::bounded_json::hash(&(sources, request, selection)).unwrap(),
            expected
        );
        workflow.validate_manual_target().unwrap();
        // Conversion withdraws target acceptance. It does not purport to make
        // this deliberately incomplete draft a physically admitted TOPO recipe.
    }
    #[test]
    fn selecting_an_independent_leaf_as_final_retains_other_branches_and_edges() {
        let request = Request {
            workflow: branched(),
            edit: Edit::Move { from: 1, to: 2 },
        };
        let report = execute(&request).unwrap();
        assert_eq!(report.steps.len(), 3);
        assert_eq!(report.steps[0].consumers, vec![1, 2]);
        assert!(report.steps.iter().all(|step| step.physical_material));
        assert!(matches!(
            report.workflow.plan.steps[2],
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Phosphorylate
            }
        ));
        assert!(matches!(
            report.workflow.plan.steps[1],
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Dephosphorylate
            }
        ));
    }
}

/// Native schema discovery shared by MCP and the thin browser bridge.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum SchemaSubject {
    Builder,
    StepEdit,
    LabSettings,
}
#[cfg(all(not(target_arch = "wasm32"), feature = "json-schema"))]
pub fn schema_json(subject: SchemaSubject) -> Result<String, String> {
    let schema = match subject {
        SchemaSubject::Builder => schemars::schema_for!(super::Builder),
        SchemaSubject::StepEdit => schemars::schema_for!(Edit),
        SchemaSubject::LabSettings => schemars::schema_for!(super::lab_settings::LabSettings),
    };
    crate::encoding::bounded_json::preflight(&schema, 8 << 20)
        .map_err(|error| error.to_string())?;
    serde_json::to_string(&schema).map_err(|error| error.to_string())
}

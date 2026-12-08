//! Workflow-bound human protocols, including source-backed alternative orientations.
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Format {
    Html,
    Pdf,
}
#[cfg(not(target_arch = "wasm32"))]
use crate::{
    cloning::topo::{self, run_preparation},
    planning::{
        plan::Operation,
        workflow::{self, BuilderMethod, Workflow},
    },
    verification::output::{CheckedProtocol, ProtocolAppendix, ProtocolTable},
};
#[cfg(not(target_arch = "wasm32"))]
use collagene_model::{Error, Topology};

#[cfg(not(target_arch = "wasm32"))]
fn bad(message: &str) -> Error {
    Error::Format(message.into())
}

/// Reconstruct every declared TOPO preparation against the actual role sources
/// at that point in the plan. A raw selected request alone cannot establish the
/// other orientation, and retained disabled-builder settings are not authority.
#[cfg(not(target_arch = "wasm32"))]
fn orientation_appendix(
    workflow: &Workflow,
    evaluation: &crate::verification::engine::Evaluation,
) -> Result<Option<ProtocolAppendix>, Error> {
    let mut tables = Vec::new();
    let builder_settings = workflow
        .builder
        .as_ref()
        .and_then(|b| b.method.as_ref())
        .and_then(|method| match method {
            BuilderMethod::Topo(settings) => Some(settings),
            _ => None,
        });
    for (index, operation) in workflow.plan.steps.iter().enumerate() {
        let (request, selection) = match operation {
            Operation::Topo {
                request, selection, ..
            } => (request, selection),
            Operation::CheckedTopo {
                request, selection, ..
            } => (request, selection),
            _ => continue,
        };
        let key = crate::encoding::bounded_json::hash(request)?;
        let declared = workflow
            .topo_preparations
            .iter()
            .find(|declaration| declaration.request_revision == key);
        let preparation = if let Some(declaration) = declared {
            Some(&declaration.preparation)
        } else if let Some(settings) = builder_settings {
            let matches = settings
                .matches_operation(workflow, index)
                .map_err(Error::Format);
            match matches {
                Ok(true) => settings.preparation.as_ref(),
                _ if !workflow.builder_enabled() => None,
                _ => {
                    return Err(bad(
                        "The TOPO preparation does not match the selected workflow path.",
                    ));
                }
            }
        } else {
            None
        };
        let Some(preparation) = preparation else {
            continue;
        };
        let inspected = workflow.inspect_topo_preparation(index, preparation, evaluation)?;
        tables.push(orientation_table(
            inspected,
            selection,
            super::lab_protocol::laboratory_product_stage(&workflow.plan, index),
        )?);
    }
    if tables.is_empty() {
        return Ok(None);
    }
    let appendix = ProtocolAppendix {
        heading: "TOPO orientation products".into(),
        paragraphs: Vec::new(),
        tables,
    };
    appendix.validate()?;
    Ok(Some(appendix))
}
#[cfg(not(target_arch = "wasm32"))]
fn orientation_table(
    inspected: workflow::topo::InspectedPreparation,
    selection: &topo::Selection,
    index: usize,
) -> Result<ProtocolTable, Error> {
    let frame = &inspected.frame;
    let inspection = &inspected.inspection;
    let orientation_selected = inspected.orientation;
    let topo::Product {
        selection: selected_path,
        reference,
        ..
    } = inspected.selected;
    if selected_path.batch_revision != selection.batch_revision
        || selected_path.component != selection.component
        || selected_path.reference_seed != selection.reference_seed
    {
        return Err(bad(
            "TOPO intended projection belongs to another selected path.",
        ));
    }
    // Rendering retains only the selected contour, not another full preparation
    // and physical projection while the alternative products are inspected.
    let mut intended_reference = Some(reference);
    let mut rows = Vec::new();
    for (orientation, candidate) in inspection.reference.candidates.iter().enumerate() {
        let request = inspection
            .candidate_requests
            .get(orientation)
            .ok_or_else(|| bad("Missing TOPO orientation request."))?;
        for (component, graph) in candidate.product.components.iter().enumerate() {
            if rows.len() >= 128 {
                return Err(Error::TooLarge);
            }
            let intended = orientation == orientation_selected && component == selection.component;
            let seed = if intended {
                Some(selection.reference_seed)
            } else {
                graph
                    .chains
                    .iter()
                    .filter_map(|index| candidate.product.chains.get(*index))
                    .filter_map(|chain| chain.sources.first())
                    .map(|source| topo::physical::Call {
                        strand: source.source_strand,
                        index: source.start,
                    })
                    .next()
            };
            let mut topology = "Unresolved contour".to_string();
            let mut length = String::new();
            let mut sequence = String::new();
            if let Some(seed) = seed {
                let selected = topo::Selection {
                    batch_revision: frame.revision(request)?,
                    component,
                    reference_seed: seed,
                };
                let reference = if intended {
                    if selected.batch_revision != selection.batch_revision
                        || selected.component != selection.component
                        || selected.reference_seed != selection.reference_seed
                    {
                        return Err(bad(
                            "TOPO intended row differs from its admitted projection.",
                        ));
                    }
                    intended_reference
                        .take()
                        .ok_or_else(|| bad("TOPO intended product was already consumed."))?
                } else {
                    match frame.inspect(&run_preparation::Task::Project {
                        request: request.clone(),
                        selection: selected,
                    })? {
                        run_preparation::Reply::Projected(product) => product.reference,
                        _ => return Err(bad("Unexpected TOPO orientation projection.")),
                    }
                };
                if let Some(reference) = reference {
                    topology = match reference.topology {
                        Topology::Circular => "Circular",
                        Topology::Linear => "Linear",
                    }
                    .into();
                    length = reference.sequence.len().to_string();
                    sequence = reference.sequence.as_str().to_string();
                }
            }
            rows.push(vec![
                if intended { "Intended" } else { "Alternative" }.into(),
                format!("{}", orientation + 1),
                format!("{}", component + 1),
                topology,
                length,
                format!(
                    "{} paired bp; {} unpaired bases; {} chains",
                    graph.paired_nucleotides / 2,
                    graph.unpaired_nucleotides,
                    graph.chains.len()
                ),
                if candidate.work_complete
                    && candidate.all_requested_steps_applied
                    && !candidate.unsupported_or_unknown
                {
                    "Transfers applied"
                } else {
                    "Partial reconstruction"
                }
                .into(),
                sequence,
            ]);
        }
    }
    if intended_reference.is_some() {
        return Err(bad(
            "The selected TOPO component is absent from the orientation table.",
        ));
    }
    Ok(ProtocolTable {
        heading: format!(
            "Step {}: intended path and the other declared vector/insert orientation",
            index
        ),
        columns: vec![
            "Path".into(),
            "Orientation".into(),
            "Component".into(),
            "Topology".into(),
            "Length (bp)".into(),
            "Physical component".into(),
            "Status".into(),
            "Sequence 5′→3′".into(),
        ],
        rows,
    })
}

#[cfg(not(target_arch = "wasm32"))]
pub fn export(
    workflow: &Workflow,
    format: Format,
    context_revision: &str,
) -> Result<crate::formats::sequence::file_service::Artifact, Error> {
    workflow.validate().map_err(Error::Format)?;
    let fingerprint = workflow.fingerprint().map_err(Error::Format)?;
    if context_revision != fingerprint {
        return Err(bad("Workflow protocol source changed."));
    }
    let (resolved, evaluation) = workflow::resolve_for_protocol(workflow.clone())?;
    let target = resolved
        .assessment
        .protocol_target
        .as_ref()
        .ok_or_else(|| bad("Complete the workflow to export its protocol."))?;
    if !resolved
        .assessment
        .ready(resolved.workflow.builder_enabled())
    {
        return Err(bad(
            "The workflow product does not match its intended path.",
        ));
    }
    let mut plan = resolved.workflow.plan.clone();
    plan.name = resolved.workflow.name.clone();
    plan.target_revision = if resolved.workflow.builder_enabled() {
        target.revision()
    } else {
        String::new()
    };
    let evaluation = evaluation.ok_or_else(|| bad("Protocol evaluation is unavailable."))?;
    let appendix = orientation_appendix(&resolved.workflow, &evaluation)?;
    let checked = CheckedProtocol::from_evaluation(&plan, target, evaluation)?;
    let checked = match &appendix {
        Some(appendix) => checked.with_appendix(appendix)?,
        None => checked,
    };
    let document = super::bench_protocol::BenchProtocol::new(&checked, &resolved.workflow)?;
    let (extension, mime, bytes, warnings) = match format {
        Format::Html => (
            ".html",
            "text/html",
            document.html()?.into_bytes(),
            Vec::new(),
        ),
        Format::Pdf => {
            let report = super::pdf::bench::export(&document)?;
            (".pdf", "application/pdf", report.bytes, report.warnings)
        }
    };
    crate::formats::sequence::file_service::Artifact::new(
        context_revision.into(),
        fingerprint,
        &format!("{}-protocol", workflow.name),
        extension,
        mime,
        bytes,
        warnings,
    )
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        cloning::topo::{physical, preparation},
        planning::{
            plan::{Source, TopoSource},
            workflow::{Builder, topo::Settings},
        },
        sequence::analysis::Primer,
    };
    use collagene_model::Molecule;

    fn current_appendix(workflow: &Workflow) -> Result<Option<ProtocolAppendix>, Error> {
        let mut plan = workflow.plan.clone();
        plan.name = workflow.name.clone();
        let target = workflow
            .builder_enabled()
            .then(|| workflow.target().ok())
            .flatten();
        plan.target_revision = target.as_ref().map(Molecule::revision).unwrap_or_default();
        let evaluation = match target {
            Some(target) => crate::verification::engine::verify_with_tracked(&plan, &target),
            None => crate::verification::engine::reconstruct_with_tracked(&plan),
        };
        orientation_appendix(workflow, &evaluation)
    }

    fn topo_workflow(mode: preparation::PreparationMode) -> Workflow {
        let ta = mode == preparation::PreparationMode::Ta;
        let mut workflow = Workflow::new("TOPO <construct>".into());
        let mut sources = Vec::new();
        for (index, (role, bases)) in if ta {
            [
                ("vt", "AGGGGCATCCCTT"),
                ("vb", "AGGGATGCCCCTT"),
                ("template", "CGAATG"),
            ]
        } else {
            [
                ("vt", "AAGGGGCATCCCTT"),
                ("vb", "GGTGAAGGGATGCCCCTT"),
                ("template", "CACCATGACG"),
            ]
        }
        .into_iter()
        .enumerate()
        {
            workflow
                .capture(
                    &Molecule::dna(role, bases, Topology::Linear).unwrap(),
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
        let strand = |role: &str, length| topo::PreparedStrand {
            id: role.into(),
            segments: vec![topo::SourceInterval {
                source_role: role.into(),
                start: 0,
                length,
                reverse: false,
            }],
            five_prime: physical::FivePrime::Phosphate,
            three_prime: physical::ThreePrime::Phosphotyrosyl {
                enzyme: physical::Enzyme::VacciniaTypeIBTyr274,
                activation_id: format!("{role}-activation"),
            },
        };
        let mut settings = Settings {
            sources,
            preparation: Some(preparation::PreparationRequest {
                mode,
                source: preparation::PreparationSource::Original {
                    vector: preparation::PreparedVectorDeclaration {
                        declaration_id: "actual-vector".into(),
                        assumption: "Actual activated termini".into(),
                        strands: vec![
                            strand("vt", if ta { 13 } else { 14 }),
                            strand("vb", if ta { 13 } else { 18 }),
                        ],
                        pairing: vec![physical::PairSpan {
                            strand_a: 0,
                            start_a: 0,
                            strand_b: 1,
                            start_b: if ta { 0 } else { 4 },
                            length: if ta { 12 } else { 14 },
                        }],
                    },
                    insert: preparation::ExactPcrDeclaration {
                        material_id: "insert".into(),
                        template_role: "template".into(),
                        forward: Primer::new("F", if ta { "CGA" } else { "CACCA" }, "").unwrap(),
                        reverse: Primer::new("R", if ta { "CAT" } else { "CGTCA" }, "").unwrap(),
                        tail: ta.then_some(crate::cloning::ligation::tailing::TailingBase::A),
                    },
                },
                engine_limits: Default::default(),
                projection_options: Default::default(),
            }),
            ..Default::default()
        };
        let (inputs, inspection) = settings.inspection(&workflow).unwrap();
        let first = settings.choices(&workflow).unwrap().choices.remove(0);
        settings.orientation = Some(first.orientation);
        settings.component = Some(first.component);
        settings.seed = Some(first.seeds[0]);
        let request = inspection.candidate_requests[first.orientation].clone();
        workflow.plan.steps = vec![Operation::Topo {
            sources: settings.sources.clone(),
            selection: topo::Selection {
                batch_revision: run_preparation::preparation_revision(&inputs, None, &request)
                    .unwrap(),
                component: first.component,
                reference_seed: first.seeds[0],
            },
            request,
        }];
        workflow.builder = Some(Builder {
            enabled: false,
            method: Some(BuilderMethod::Topo(settings)),
            arrangement: Vec::new(),
            circular: false,
        });
        workflow
    }
    #[test]
    fn topo_orientation_headings_name_the_product_stage_after_preparatory_pcr_and_tailing() {
        for (mode, number) in [
            (preparation::PreparationMode::DirectionalCacc, 2),
            (preparation::PreparationMode::Ta, 3),
        ] {
            let workflow = topo_workflow(mode);
            let appendix = current_appendix(&workflow).unwrap().unwrap();
            assert!(
                appendix.tables[0]
                    .heading
                    .starts_with(&format!("Step {number}:"))
            );
        }
    }
    #[test]
    fn original_preparation_enumerates_both_orientations_and_binds_the_intended_concrete_path() {
        let mut workflow = topo_workflow(preparation::PreparationMode::DirectionalCacc);
        crate::planning::workflow::topo::take_projection_count();
        let appendix = current_appendix(&workflow).unwrap().unwrap();
        let rows = &appendix.tables[0].rows;
        assert_eq!(
            crate::planning::workflow::topo::take_projection_count(),
            rows.len(),
            "Each component is freshly projected once; the intended product is retained from admission."
        );
        assert!(rows.iter().any(|row| row[1] == "1"));
        assert!(rows.iter().any(|row| row[1] == "2"));
        assert_eq!(rows.iter().filter(|row| row[0] == "Intended").count(), 1);
        // This directional declaration leaves unresolved contours. Report their
        // actual state rather than inventing a sequence for an open graph.
        assert!(rows.iter().all(|row| !row[5].is_empty()));
        assert!(
            rows.iter()
                .all(|row| (row[3] == "Unresolved contour") == row[7].is_empty())
        );
        let target = workflow.plan.inputs[0].molecule.clone();
        let checked = CheckedProtocol::new(&workflow.plan, &target)
            .with_appendix(&appendix)
            .unwrap();
        assert!(checked.html().contains("TOPO orientation products"));
        let pdf = super::super::pdf::export_protocol_pdf_checked(&checked).unwrap();
        assert!(pdf.bytes.starts_with(b"%PDF-"));
        if let Operation::Topo { selection, .. } = &mut workflow.plan.steps[0] {
            selection.batch_revision = "a".repeat(64);
        }
        assert!(current_appendix(&workflow).unwrap().is_none());
        workflow.builder.as_mut().unwrap().enabled = true;
        assert!(current_appendix(&workflow).is_err());
    }
    #[test]
    fn edited_preparation_cannot_claim_alternatives_for_a_different_selected_request() {
        let mut workflow = topo_workflow(preparation::PreparationMode::DirectionalCacc);
        let Some(BuilderMethod::Topo(settings)) =
            workflow.builder.as_mut().unwrap().method.as_mut()
        else {
            panic!()
        };
        let preparation::PreparationSource::Original { insert, .. } =
            &mut settings.preparation.as_mut().unwrap().source
        else {
            panic!()
        };
        insert.forward.tail = "GG".into();
        assert!(current_appendix(&workflow).unwrap().is_none());
        workflow.builder.as_mut().unwrap().enabled = true;
        assert!(current_appendix(&workflow).is_err());
        workflow.builder = None;
        assert!(current_appendix(&workflow).unwrap().is_none());
    }
    #[test]
    fn persisted_preparation_follows_a_fresh_intermediate_and_prunes_after_removal() {
        let mut workflow = topo_workflow(preparation::PreparationMode::DirectionalCacc);
        let Some(BuilderMethod::Topo(settings)) =
            workflow.builder.as_ref().and_then(|b| b.method.as_ref())
        else {
            panic!()
        };
        let preparation = settings.preparation.clone().unwrap();
        workflow.builder = None;
        let pcr = Operation::Pcr {
            binding: None,
            template: Source::Input("component-3".into()),
            forward: Primer::new("F", "CACCA", "").unwrap(),
            reverse: Primer::new("R", "CGTCA", "").unwrap(),
            template_strand: crate::chemistry::Strand::Top,
            parental_template_treatment: None,
        };
        workflow.plan = workflow.plan.inserted(0, pcr).unwrap();
        let Operation::Topo {
            sources, request, ..
        } = &mut workflow.plan.steps[1]
        else {
            panic!()
        };
        sources[2].source = Source::Step(0);
        let sources = sources.clone();
        let request = request.clone();
        let frame = workflow.topo_frame(1, &sources).unwrap();
        let Operation::Topo { selection, .. } = &mut workflow.plan.steps[1] else {
            panic!()
        };
        selection.batch_revision = frame.revision(&request).unwrap();
        workflow
            .remember_topo_preparation(preparation, &request)
            .unwrap();
        workflow.validate_structure().unwrap();
        let appendix = current_appendix(&workflow).unwrap().unwrap();
        assert_eq!(appendix.tables.len(), 1);
        // Upstream PCR, declared TOPO insert PCR, then the TOPO reaction.
        assert!(appendix.tables[0].heading.starts_with("Step 3:"));
        assert!(appendix.tables[0].rows.iter().any(|row| row[1] == "2"));
        workflow.plan.steps.pop();
        assert!(workflow.validate_structure().is_err());
        workflow.prune_topo_preparations().unwrap();
        assert!(workflow.topo_preparations.is_empty());
        workflow.validate_structure().unwrap();
    }
    #[test]
    fn topo_stage_after_pcr_previews_appends_and_keeps_both_protocol_orientations() {
        use crate::planning::workflow::{
            Placement,
            method_stage::{Outcome, Request, Task},
        };
        const FINAL: &str = "AGGGGCATCCCTTCGAATGA";
        let mut parent = topo_workflow(preparation::PreparationMode::Ta);
        let Some(BuilderMethod::Topo(mut settings)) =
            parent.builder.as_ref().and_then(|b| b.method.clone())
        else {
            panic!()
        };
        parent.builder = None;
        parent.plan.steps = vec![Operation::Pcr {
            binding: None,
            template: Source::Input("component-3".into()),
            forward: Primer::new("First PCR F", "CGA", "").unwrap(),
            reverse: Primer::new("First PCR R", "CAT", "").unwrap(),
            template_strand: crate::chemistry::Strand::Top,
            parental_template_treatment: None,
        }];
        let request = Request {
            parent: parent.clone(),
            task: Task::Prepare {
                sources: vec![
                    Source::Input("component-1".into()),
                    Source::Input("component-2".into()),
                    Source::Step(0),
                ],
            },
        };
        let prepared = request.execute().unwrap();
        prepared.validate_for(&request).unwrap();
        let Outcome::Prepared(mut draft) = prepared.outcome else {
            panic!()
        };
        settings.policy.allow_nicks = true;
        draft.workflow.builder = Some(Builder {
            enabled: true,
            method: Some(BuilderMethod::Topo(settings)),
            circular: true,
            arrangement: vec![
                Placement::Component {
                    component: "component-1".into(),
                    reverse: false,
                },
                Placement::Component {
                    component: "component-3".into(),
                    reverse: false,
                },
                Placement::Spacer { bases: "A".into() },
            ],
        });
        let initial_request = Request {
            parent: parent.clone(),
            task: Task::Preview {
                draft: draft.clone(),
            },
        };
        let initial = initial_request.execute().unwrap();
        initial.validate_for(&initial_request).unwrap();
        let Outcome::Preview(initial) = initial.outcome else {
            panic!()
        };
        let Some(workflow::BuilderChoices::Topo {
            choices: Some(choices),
            error: None,
        }) = initial.choices
        else {
            panic!("Native TOPO choices unavailable")
        };
        let Some(BuilderMethod::Topo(settings)) =
            draft.workflow.builder.as_mut().unwrap().method.as_mut()
        else {
            panic!()
        };
        let choice = choices
            .choices
            .iter()
            .find(|choice| {
                choice.orientation == 0 && choice.paired_bases == FINAL.len() && choice.applied
            })
            .unwrap();
        settings.orientation = Some(choice.orientation);
        settings.component = Some(choice.component);
        settings.seed = choice
            .seeds
            .iter()
            .find(|seed| seed.strand == 0 && seed.index == 0)
            .copied()
            .or_else(|| choice.seeds.first().copied());
        assert_eq!(draft.workflow.target().unwrap().sequence.as_str(), FINAL);
        let preview_request = Request {
            parent: parent.clone(),
            task: Task::Preview {
                draft: draft.clone(),
            },
        };
        let preview = preview_request.execute().unwrap();
        preview.validate_for(&preview_request).unwrap();
        let Outcome::Preview(preview) = preview.outcome else {
            panic!()
        };
        assert!(
            matches!(
                preview.assessment.status,
                crate::planning::workflow::AssessmentStatus::MatchesBuilder
                    | crate::planning::workflow::AssessmentStatus::SequenceMatches
            ),
            "{}: {}; native findings: {:#?}",
            preview.assessment.label(),
            preview.assessment.detail,
            {
                let mut plan = parent.plan.clone();
                let mut consumer = preview.workflow.plan.steps.last().unwrap().clone();
                for source in consumer.sources_mut() {
                    if *source == Source::Input("component-3".into()) {
                        *source = Source::Step(0);
                    }
                }
                plan.steps.push(consumer);
                let target = draft.workflow.target().unwrap();
                plan.target_revision = target.revision();
                crate::verification::engine::verify(&plan, &target).findings
            }
        );
        draft.workflow = preview.workflow;
        let append_request = Request {
            parent: parent.clone(),
            task: Task::Append {
                draft,
                topo_projection: true,
            },
        };
        let appended = append_request.execute().unwrap();
        appended.validate_for(&append_request).unwrap();
        let Outcome::Appended {
            workflow,
            assessment,
        } = appended.outcome
        else {
            panic!()
        };
        assert_eq!(workflow.plan.steps.len(), 2);
        assert!(matches!(workflow.plan.steps[1], Operation::Topo { .. }));
        assert_eq!(workflow.topo_preparations.len(), 1);
        assert_eq!(
            assessment.product.as_ref().unwrap().sequence.as_str(),
            FINAL
        );
        let mut prefix_plan = parent.plan.clone();
        prefix_plan.target_revision.clear();
        let mut complete_plan = workflow.plan.clone();
        complete_plan.target_revision.clear();
        let prefix_producers = prefix_plan.producer_revisions().unwrap();
        let complete_producers = complete_plan.producer_revisions().unwrap();
        let producer = prefix_producers[0]
            .as_ref()
            .expect("PCR has bound dependencies");
        assert_eq!(Some(producer), complete_producers[0].as_ref());
        let prefix = crate::verification::engine::reconstruct(&prefix_plan);
        let complete = crate::verification::engine::reconstruct(&complete_plan);
        assert_eq!(
            complete
                .product(0)
                .unwrap()
                .metadata
                .get("producer_revision"),
            Some(producer)
        );
        assert_eq!(
            prefix.product(0).unwrap().revision(),
            complete.product(0).unwrap().revision(),
            "Adding a downstream TOPO consumer must preserve its producer's exact identity"
        );
        let appendix = current_appendix(&workflow).unwrap().unwrap();
        assert_eq!(appendix.tables.len(), 1);
        // Upstream PCR, insert PCR, dA-tailing, then the TOPO reaction.
        assert!(appendix.tables[0].heading.starts_with("Step 4:"));
        assert!(
            appendix.tables[0]
                .rows
                .iter()
                .any(|row| row[0] == "Alternative" && row[1] == "2")
        );
        assert_eq!(
            appendix.tables[0]
                .rows
                .iter()
                .filter(|row| row[0] == "Intended")
                .count(),
            1
        );
        let other_evaluation = crate::verification::engine::reconstruct_with_tracked(&prefix_plan);
        assert!(
            orientation_appendix(&workflow, &other_evaluation).is_err(),
            "A fresh evaluation of a different plan must not supply TOPO preparation material"
        );
        for format in [Format::Html, Format::Pdf] {
            crate::verification::engine::take_evaluation_count();
            let artifact = export(&workflow, format, &workflow.fingerprint().unwrap()).unwrap();
            assert_eq!(
                crate::verification::engine::take_evaluation_count(),
                1,
                "The common PCR prefix must not replay while constructing TOPO orientation output"
            );
            if format == Format::Html {
                let html = String::from_utf8(artifact.bytes).unwrap();
                assert!(
                    html.contains("Intended and alternative products")
                        && html.contains("Alternative")
                );
            } else {
                assert!(artifact.bytes.starts_with(b"%PDF-"));
            }
        }
    }
    #[test]
    fn saved_native_pcr_template_keeps_its_reconstructed_identity_in_topo_protocols() {
        use crate::{
            documents::workspace::Workspace,
            material::{
                capsule,
                lineage::{EventBinding, InputEventBinding},
                outputs,
                run::{MaterialOrigin, Selection},
            },
            planning::{
                plan::{DesignPlan, PlanInput},
                workflow::Placement,
            },
        };
        let mut workflow = topo_workflow(preparation::PreparationMode::Ta);
        let original = workflow.plan.inputs[2].molecule.clone();
        let target = Molecule::dna("Independent PCR target", "CGAATG", Topology::Linear).unwrap();
        let plan = DesignPlan {
            name: "Original PCR".into(),
            standard: None,
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "template".into(),
                revision: original.revision(),
                molecule: original.clone(),
            }],
            steps: vec![Operation::Pcr {
                binding: None,
                template: Source::Input("template".into()),
                forward: Primer::new("F", "CGA", "").unwrap(),
                reverse: Primer::new("R", "CAT", "").unwrap(),
                template_strand: crate::chemistry::Strand::Top,
                parental_template_treatment: None,
            }],
        };
        let workspace =
            Workspace::from_documents("Saved stock", vec![original, target], 0).unwrap();
        let binding = |index: usize| {
            let document = &workspace.documents[index];
            EventBinding {
                document_id: document.id.clone(),
                event_id: document.head_event.clone().unwrap(),
                revision: document.head.clone(),
            }
        };
        let committed = outputs::finalize(
            &workspace,
            &plan,
            binding(1),
            vec![InputEventBinding {
                input_id: "template".into(),
                event: binding(0),
            }],
            &outputs::Options {
                name: "Saved PCR stock".into(),
                save_primers: false,
                show_prepared: false,
                allow_incomplete: false,
            },
        )
        .unwrap();
        let event = committed.receipt.construct.clone();
        let origin = capsule::capsule(
            &committed.workspace,
            &Selection {
                run_id: committed.receipt.run.run_id,
                step_index: 0,
                event: event.clone(),
            },
        )
        .unwrap();
        let saved = committed.workspace.revisions[&event.revision].clone();
        assert_eq!(saved.name, "Saved PCR stock");
        workflow.plan.inputs[2].revision = saved.revision();
        workflow.plan.inputs[2].molecule = saved;
        workflow.components[2].document = event.document_id;
        workflow.components[2].event = event.event_id;
        workflow.components[2].material_origin = Some(MaterialOrigin::Run(origin));
        workflow.plan.steps.clear();
        let Some(BuilderMethod::Topo(mut settings)) =
            workflow.builder.as_ref().and_then(|b| b.method.clone())
        else {
            panic!()
        };
        let choices = settings.choices(&workflow).unwrap();
        let chosen = choices
            .choices
            .iter()
            .find(|choice| choice.orientation == 0 && choice.paired_bases == 20 && choice.applied)
            .unwrap();
        settings.orientation = Some(chosen.orientation);
        settings.component = Some(chosen.component);
        settings.seed = chosen
            .seeds
            .iter()
            .find(|seed| seed.strand == 0 && seed.index == 0)
            .copied();
        assert!(settings.seed.is_some());
        settings.policy.allow_nicks = true;
        workflow.builder = Some(Builder {
            enabled: true,
            method: Some(BuilderMethod::Topo(settings)),
            circular: true,
            arrangement: vec![
                Placement::Component {
                    component: "component-1".into(),
                    reverse: false,
                },
                Placement::Component {
                    component: "component-3".into(),
                    reverse: false,
                },
                Placement::Spacer { bases: "A".into() },
            ],
        });
        let resolved = workflow::resolve(workflow).unwrap();
        assert!(
            matches!(
                resolved.assessment.status,
                crate::planning::workflow::AssessmentStatus::MatchesBuilder
                    | crate::planning::workflow::AssessmentStatus::SequenceMatches
            ),
            "{}: {}",
            resolved.assessment.label(),
            resolved.assessment.detail
        );
        assert!(matches!(
            resolved.workflow.plan.steps[0],
            Operation::ReconstructRunProduct { .. }
        ));
        assert!(matches!(
            resolved.workflow.plan.steps[1],
            Operation::CheckedTopo { .. }
        ));
        let Some(BuilderMethod::Topo(settings)) = resolved
            .workflow
            .builder
            .as_ref()
            .and_then(|b| b.method.as_ref())
        else {
            panic!()
        };
        let (inspected, _) = settings.inspection(&resolved.workflow).unwrap();
        let template = inspected
            .iter()
            .find(|input| input.role == "template")
            .unwrap();
        let target = resolved.workflow.target().unwrap();
        let mut bound = resolved.workflow.plan.clone();
        bound.target_revision = target.revision();
        let checked = crate::verification::engine::verify(&bound, &target);
        assert_eq!(
            template.molecule.revision(),
            checked
                .product(0)
                .expect("Saved PCR reconstruction must succeed")
                .revision()
        );
        assert_eq!(
            checked.product(1).unwrap().sequence.as_str(),
            "AGGGGCATCCCTTCGAATGA"
        );
        let appendix = current_appendix(&resolved.workflow).unwrap().unwrap();
        assert!(
            appendix.tables[0]
                .rows
                .iter()
                .any(|row| row[1] == "1" && row[0] == "Intended")
        );
        assert!(
            appendix.tables[0]
                .rows
                .iter()
                .any(|row| row[1] == "2" && row[0] == "Alternative")
        );
        let html = export(
            &resolved.workflow,
            Format::Html,
            &resolved.workflow.fingerprint().unwrap(),
        )
        .unwrap();
        assert!(
            String::from_utf8(html.bytes)
                .unwrap()
                .contains("Intended and alternative products")
        );
    }
    #[test]
    fn workflow_protocol_artifacts_are_bound_to_the_full_workflow_and_format() {
        let mut workflow = Workflow::new("PCR workflow".into());
        workflow.builder = None;
        workflow
            .capture(
                &Molecule::dna(
                    "Source",
                    "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
                    Topology::Linear,
                )
                .unwrap(),
                "source".into(),
                "event".into(),
                None,
                false,
            )
            .unwrap();
        workflow.plan.steps.push(Operation::Pcr {
            binding: None,
            template: Source::Input(workflow.components[0].id.clone()),
            forward: Primer::new("F", "AGTCCGAT", "").unwrap(),
            reverse: Primer::new("R", "TGACGATC", "").unwrap(),
            template_strand: crate::chemistry::Strand::Top,
            parental_template_treatment: None,
        });
        let revision = workflow.fingerprint().unwrap();
        for format in [Format::Html, Format::Pdf] {
            let artifact = export(&workflow, format, &revision).unwrap();
            artifact.validate_binding(&revision).unwrap();
            assert_eq!(artifact.source_revision, revision);
            assert!(artifact.filename.ends_with(if format == Format::Html {
                ".html"
            } else {
                ".pdf"
            }));
            assert_eq!(
                artifact.mime,
                if format == Format::Html {
                    "text/html"
                } else {
                    "application/pdf"
                }
            );
        }
        workflow.name = "Changed".into();
        assert!(export(&workflow, Format::Html, &revision).is_err());
    }
}

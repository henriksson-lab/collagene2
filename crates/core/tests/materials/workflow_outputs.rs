use collagene_core::{
    cloning::overlap::profiles::OverlapMethod,
    documents::workspace::Workspace,
    material::{
        outputs,
        workflow_outputs::{Capture, Request},
    },
    planning::workflow::{BuilderMethod, Workflow, overlap::Settings},
};
use collagene_model::{Feature, Location, Molecule, Topology};

fn source(seed: u64) -> Molecule {
    let mut state = seed;
    let bases = (0..180)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize] as char
        })
        .collect::<String>();
    let mut molecule = Molecule::dna(format!("Source {seed}"), &bases, Topology::Linear).unwrap();
    molecule.features.push(Feature {
        kind: "misc_feature".into(),
        location: Location::range(30, 75),
        qualifiers: vec![("label".into(), Some(format!("Feature {seed}")))],
        needs_review: false,
    });
    molecule
}
fn design() -> Request {
    let workspace =
        Workspace::from_documents("Workflow", vec![source(731), source(879)], 0).unwrap();
    let mut workflow = Workflow::new("Product".into());
    for (index, document) in workspace.documents.iter().enumerate() {
        let binding = collagene_core::material::lineage::EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event.clone().unwrap(),
            revision: document.head.clone(),
        };
        workflow = Capture {
            workspace: workspace.clone(),
            workflow,
            source: binding,
            selection: None,
            range: Some((25, 135)),
            reverse: index == 1,
        }
        .execute()
        .unwrap()
        .workflow;
    }
    let ids = workflow
        .components
        .iter()
        .map(|component| component.id.clone())
        .collect::<Vec<_>>();
    for id in ids {
        workflow.place_component(&id).unwrap();
    }
    workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(Settings::new(
        OverlapMethod::HiFi,
        20,
    )));
    workflow.refresh_builder().unwrap();
    Request {
        workspace,
        workflow,
        options: outputs::Options {
            name: "Finished vector".into(),
            ..Default::default()
        },
    }
}
#[test]
fn products_keep_annotations_history_and_replayable_source_origins() {
    let request = design();
    let commit = request.execute().unwrap();
    commit.validate_for(&request).unwrap();
    let output = &commit.output;
    let construct = &output.receipt.construct;
    let molecule = output.workspace.head(&construct.document_id).unwrap();
    assert_eq!(molecule.name, "Finished vector");
    assert_eq!(
        molecule
            .features
            .iter()
            .filter(|feature| feature.kind == "misc_feature")
            .count(),
        2
    );
    assert_eq!(molecule.topology, Topology::Circular);
    assert!(
        !outputs::load_hidden(&output.workspace)
            .unwrap()
            .contains(&construct.document_id)
    );
    let collected = Capture {
        workspace: output.workspace.clone(),
        workflow: Workflow::new("Next stage".into()),
        source: construct.clone(),
        selection: None,
        range: None,
        reverse: false,
    }
    .execute()
    .unwrap();
    assert!(collected.workflow.components[0].material_origin.is_some());
    assert_eq!(
        collected.workflow.plan.inputs[0].revision,
        molecule.revision()
    );
    let selected = collected.workflow.components[0]
        .material_origin
        .as_ref()
        .unwrap()
        .selection();
    let explicit = Capture {
        workspace: output.workspace.clone(),
        workflow: Workflow::new("Explicit next stage".into()),
        source: construct.clone(),
        selection: Some(selected.clone()),
        range: None,
        reverse: false,
    }
    .execute()
    .unwrap();
    assert_eq!(
        explicit.workflow.components[0]
            .material_origin
            .as_ref()
            .unwrap()
            .selection(),
        selected
    );
    let mut changed = request.clone();
    changed.workflow.name = "Changed".into();
    assert!(commit.validate_for(&changed).is_err());
}
#[test]
fn creating_the_same_product_reopens_its_run_without_duplicate_documents() {
    let mut request = design();
    let first = request.execute().unwrap();
    request.workspace = first.output.workspace.clone();
    let second = request.execute().unwrap();
    assert_eq!(
        first.output.receipt.run.run_id,
        second.output.receipt.run.run_id
    );
    assert_eq!(
        first.output.receipt.construct,
        second.output.receipt.construct
    );
    assert_eq!(
        first.output.workspace.documents.len(),
        second.output.workspace.documents.len()
    );
    assert!(second.output.receipt.run.already_recorded);
}
#[test]
fn missing_reference_history_is_imported_without_fabricated_event_identity() {
    let mut request = design();
    request.workspace =
        Workspace::from_documents("Separate workspace", vec![source(19)], 0).unwrap();
    let commit = request.execute().unwrap();
    let run = collagene_core::material::lineage::load_run_receipt(
        &commit.output.workspace,
        &commit.output.receipt.run.run_id,
    )
    .unwrap();
    for binding in run.inputs {
        assert!(
            request
                .workflow
                .components
                .iter()
                .all(|component| component.event != binding.event.event_id)
        );
    }
    assert!(
        outputs::load_hidden(&commit.output.workspace)
            .unwrap()
            .iter()
            .any(|id| id.starts_with("workflow-source-"))
    );
}
#[test]
fn incomplete_and_mismatched_declarations_cannot_be_published() {
    let mut request = design();
    request.workflow.builder.as_mut().unwrap().method = None;
    request.workflow.plan.steps.clear();
    assert!(request.execute().is_err());
}

#[test]
fn capture_receipt_rejects_replaced_components_and_injected_builder_steps() {
    let request = design();
    let document = &request.workspace.documents[0];
    let capture = Capture {
        workspace: request.workspace.clone(),
        workflow: request.workflow,
        source: collagene_core::material::lineage::EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event.clone().unwrap(),
            revision: document.head.clone(),
        },
        selection: None,
        range: Some((40, 100)),
        reverse: false,
    };
    let captured = capture.execute().unwrap();
    captured.validate_for(&capture).unwrap();
    let mut replaced = captured.clone();
    replaced.workflow.components[0].label = "Different component".into();
    assert!(replaced.validate_for(&capture).is_err());
    let mut injected = captured;
    injected
        .workflow
        .plan
        .steps
        .push(collagene_core::planning::plan::Operation::Tail3Prime {
            template: collagene_core::planning::plan::Source::Input("component-1".into()),
            base: collagene_core::cloning::ligation::tailing::TailingBase::A,
        });
    assert!(injected.validate_for(&capture).is_err());
}

#[test]
fn product_receipt_binds_recorded_plan_and_independent_target_to_resolution() {
    let request = design();
    let commit = request.execute().unwrap();
    let mut wrong_plan = commit.clone();
    let collagene_core::planning::plan::Operation::Pcr { forward, .. } =
        &mut wrong_plan.resolved.workflow.plan.steps[0]
    else {
        panic!("expected component PCR")
    };
    forward.tail.push_str("ACGT");
    assert!(wrong_plan.validate_for(&request).is_err());
    let mut wrong_target = commit;
    wrong_target.resolved.assessment.protocol_target =
        Some(Molecule::dna("Unrelated target", "ACGT", Topology::Circular).unwrap());
    assert!(wrong_target.validate_for(&request).is_err());
}

#[test]
fn saved_material_cannot_be_rebound_to_an_unrelated_workspace_with_equal_dna() {
    let request = design();
    let commit = request.execute().unwrap();
    let captured = Capture {
        workspace: commit.output.workspace.clone(),
        workflow: Workflow::new("Reuse product".into()),
        source: commit.output.receipt.construct.clone(),
        selection: None,
        range: None,
        reverse: false,
    }
    .execute()
    .unwrap();
    assert!(captured.workflow.components[0].material_origin.is_some());
    let product = commit
        .output
        .workspace
        .head(&commit.output.receipt.construct.document_id)
        .unwrap()
        .clone();
    let unrelated =
        Workspace::from_documents("Equal DNA without retained origins", vec![product], 0).unwrap();
    let forged = Request {
        workspace: unrelated,
        workflow: captured.workflow,
        options: outputs::Options::default(),
    };
    assert!(forged.execute().is_err());
}

#[test]
fn explicit_portable_context_reopens_material_without_replacing_live_heads() {
    let original = design().execute().unwrap();
    let mut collected = Capture {
        workspace: original.output.workspace.clone(),
        workflow: Workflow::new("Reuse portable product".into()),
        source: original.output.receipt.construct.clone(),
        selection: None,
        range: None,
        reverse: false,
    }
    .execute()
    .unwrap()
    .workflow;
    let mut context = original.output.workspace;
    context.candidates.clear();
    context.active_candidate = None;
    context
        .attachments
        .retain(|_, attachment| attachment.kind != outputs::VISIBILITY_KIND);
    for document in &mut context.documents {
        document.undo.clear();
        document.redo.clear();
        document.undo_events.clear();
        document.redo_events.clear();
    }
    collagene_core::material::workflow_sources::validate_context(&context).unwrap();
    collected.source_context = Some(context);
    let component = collected.components[0].id.clone();
    collected.place_component(&component).unwrap();
    let builder = collected.builder.as_mut().unwrap();
    builder.circular = false;
    builder.method = Some(BuilderMethod::Overlap(Settings::new(
        OverlapMethod::HiFi,
        20,
    )));
    let local = Workspace::from_documents("Fresh local workspace", vec![source(443)], 0).unwrap();
    let local_head = local.documents[0].clone();
    let request = Request {
        workspace: local,
        workflow: collected,
        options: outputs::Options::default(),
    };
    let mut unbound = request.workflow.clone();
    unbound.refresh_builder().unwrap();
    assert!(unbound.plan.target_revision.is_empty());
    let merged = collagene_core::material::workflow_sources::merge(
        &request.workspace,
        unbound.source_context.as_ref().unwrap(),
    )
    .unwrap();
    collagene_core::material::capsule::validate_operations_origins(&merged, &unbound.plan.steps)
        .unwrap();
    assert!(
        collagene_core::material::capsule::validate_plan_origins(&merged, &unbound.plan).is_err()
    );
    let output = request.execute().unwrap();
    output.validate_for(&request).unwrap();
    let retained = output
        .output
        .workspace
        .documents
        .iter()
        .find(|document| document.id == local_head.id)
        .unwrap();
    assert_eq!(retained.head, local_head.head);
    assert_eq!(retained.head_event, local_head.head_event);
    let mut recursive = request.workflow.source_context.unwrap();
    recursive.attachments.insert(
        "fake-session".into(),
        collagene_core::documents::workspace::WorkspaceAttachment {
            kind: collagene_core::documents::workflow_session::ATTACHMENT_KIND.into(),
            name: "Unrelated workflow tabs".into(),
            media_type: "application/octet-stream".into(),
            bytes: vec![],
        },
    );
    assert!(collagene_core::material::workflow_sources::validate_context(&recursive).is_err());
}

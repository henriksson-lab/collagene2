//! Only actual native graph consumers own graph dependency publication.
#[path = "../../core/tests/common/topo_graph.rs"]
mod literal;
use collagene_core::{
    cloning::topo::{self as t, graph_history as g},
    documents::workspace,
    material::outputs as cloning_outputs,
    planning::plan::{DesignPlan, Operation},
    verification,
};
use collagene_library_sharing as sharing;
fn selected(e: &collagene_core::material::lineage::EventBinding) -> sharing::Selection {
    sharing::Selection {
        document_id: e.document_id.clone(),
        revision: e.revision.clone(),
        head_event: Some(e.event_id.clone()),
    }
}
#[test]
fn unrelated_plasmid_never_expands_to_saved_activated_graph_or_private_sources() {
    let first = literal::captured();
    let p = sharing::project_document_closure(
        &first.workspace,
        &selected(&literal::event(&first.workspace, 5)),
    )
    .unwrap();
    assert!(p.workspace.attachments.is_empty());
    assert_eq!(p.inventory.omitted.attachments, 1);
    assert_eq!(p.workspace.documents.len(), 1);
    assert!(
        !p.workspace
            .revisions
            .contains_key(&literal::event(&first.workspace, 0).revision)
    );
    assert!(
        first
            .workspace
            .attachments
            .contains_key(&first.receipt.record_hash)
    );
}
#[test]
fn graph_consuming_run_closes_both_records_and_exact_sources_then_replays() {
    let first = literal::captured();
    let second = g::prepare_capture(
        &first.workspace,
        &literal::partial(&first.workspace, &first.receipt.selection),
    )
    .unwrap();
    let request = literal::continuation(&second.workspace, &second.receipt.selection);
    let plan = DesignPlan {
        standard: None,
        name: "Independent target check of actual graph continuation".into(),
        target_revision: literal::event(&second.workspace, 4).revision,
        inputs: vec![],
        steps: vec![Operation::CheckedTopo {
            sources: vec![],
            selection: t::Selection {
                batch_revision: t::batch_revision(&[], &request).unwrap(),
                component: 0,
                reference_seed: t::physical::Call {
                    strand: 0,
                    index: 0,
                },
            },
            request,
            policy: t::AcceptancePolicy {
                allow_nicks: true,
                ..Default::default()
            },
        }],
    };
    let captured = cloning_outputs::finalize(
        &second.workspace,
        &plan,
        literal::event(&second.workspace, 4),
        vec![],
        &cloning_outputs::Options {
            name: "Native graph checked reference".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: true,
        },
    )
    .unwrap();
    let p = sharing::project_document_closure(
        &captured.workspace,
        &selected(&captured.receipt.construct),
    )
    .unwrap();
    assert!(
        p.workspace
            .attachments
            .contains_key(&first.receipt.record_hash)
    );
    assert!(
        p.workspace
            .attachments
            .contains_key(&second.receipt.record_hash)
    );
    assert!(
        !p.workspace
            .documents
            .iter()
            .any(|d| d.id == captured.workspace.documents[5].id)
    );
    let reopened =
        workspace::load_workspace(&workspace::save_workspace(&p.workspace).unwrap()).unwrap();
    let inspected = g::inspect(&reopened, &second.receipt.selection).unwrap();
    assert_eq!(inspected.summary.source_bases, 40);
    let target = &reopened.revisions[&plan.target_revision];
    let replayed = verification::engine::verify(&plan, target);
    assert!(verification::engine::plan_target_matches(
        &plan,
        replayed
            .final_product()
            .expect("final declared step must reconstruct"),
        target
    ));
    assert_eq!(
        replayed
            .final_product()
            .expect("final declared step must reconstruct")
            .sequence
            .as_str(),
        literal::FINAL
    );
    let mut missing = captured.workspace.clone();
    missing.attachments.remove(&first.receipt.record_hash);
    assert!(
        sharing::project_document_closure(&missing, &selected(&captured.receipt.construct))
            .is_err()
    );
}

#[test]
fn unfinished_and_broken_workflows_retain_only_declared_saved_vector_history() {
    use collagene_core::{
        cloning::{ligation::tailing::TailingBase, topo::preparation},
        planning::{
            plan::Source,
            workflow::{BuilderMethod, Workflow, topo::Settings},
        },
        sequence::analysis::Primer,
    };
    let captured = literal::captured();
    let source = literal::event(&captured.workspace, 2);
    let molecule = captured.workspace.revisions.get(&source.revision).unwrap();
    let mut workflow = Workflow::new("Unfinished saved-vector design".into());
    workflow
        .capture(
            molecule,
            source.document_id.clone(),
            source.event_id.clone(),
            None,
            false,
        )
        .unwrap();
    workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Topo(Settings {
        sources: vec![collagene_core::planning::plan::TopoSource {
            role: "template".into(),
            source: Source::Input(workflow.components[0].id.clone()),
        }],
        preparation: Some(preparation::PreparationRequest {
            mode: preparation::PreparationMode::Ta,
            source: preparation::PreparationSource::SavedVector {
                material_id: "actual retained vector".into(),
                origin: g::documentary_capsule(&captured.workspace, &captured.receipt.selection)
                    .unwrap(),
                vector_strands: [0, 1],
                insert: preparation::ExactPcrDeclaration {
                    material_id: "insert PCR".into(),
                    template_role: "template".into(),
                    forward: Primer::new("F", "CGA", "").unwrap(),
                    reverse: Primer::new("R", "CAT", "").unwrap(),
                    tail: Some(TailingBase::A),
                },
            },
            engine_limits: Default::default(),
            projection_options: Default::default(),
        }),
        ..Default::default()
    }));
    assert!(workflow.plan.steps.is_empty());
    let context =
        sharing::workflow_sources::project_workflow_sources(&captured.workspace, &workflow)
            .unwrap()
            .unwrap();
    assert!(
        context
            .attachments
            .contains_key(&captured.receipt.record_hash)
    );
    assert!(
        !context
            .revisions
            .contains_key(&literal::event(&captured.workspace, 5).revision)
    );
    assert!(
        !context
            .revisions
            .contains_key(&literal::event(&captured.workspace, 4).revision)
    );
    sharing::workflow_sources::validate_workflow_sources(&context, &workflow).unwrap();
    let mut missing = captured.workspace.clone();
    missing.attachments.remove(&captured.receipt.record_hash);
    assert!(sharing::workflow_sources::project_workflow_sources(&missing, &workflow).is_err());

    let Some(BuilderMethod::Topo(settings)) =
        workflow.builder.as_ref().and_then(|b| b.method.as_ref())
    else {
        panic!()
    };
    let declaration = settings.preparation.clone().unwrap();
    let compiled = preparation::compile(&declaration).unwrap();
    let inputs = vec![t::Input {
        role: "template".into(),
        molecule: molecule.clone(),
    }];
    let inspected = t::inspect_orientations(
        &inputs,
        &compiled.request,
        compiled.vector_strands,
        compiled.insert_strands,
        compiled.directional,
    )
    .unwrap();
    let request = inspected.candidate_requests[0].clone();
    let component = &inspected.reference.candidates[0].product.components[0];
    let call =
        inspected.reference.candidates[0].product.chains[component.chains[0]].sources[0].clone();
    let selection = t::Selection {
        batch_revision: t::run_preparation::preparation_revision(&inputs, None, &request).unwrap(),
        component: 0,
        reference_seed: t::physical::Call {
            strand: call.source_strand,
            index: call.start,
        },
    };
    workflow.builder = None;
    workflow.plan.steps = vec![
        Operation::Pcr {
            binding: None,
            template: Source::Input(workflow.components[0].id.clone()),
            forward: Primer::new("Missing F", "AAAAAA", "").unwrap(),
            reverse: Primer::new("Missing R", "CCCCCC", "").unwrap(),
            template_strand: collagene_core::chemistry::Strand::Top,
            parental_template_treatment: None,
        },
        Operation::Topo {
            sources: vec![collagene_core::planning::plan::TopoSource {
                role: "template".into(),
                source: Source::Step(0),
            }],
            request: request.clone(),
            selection,
        },
    ];
    workflow
        .remember_topo_preparation(declaration, &request)
        .unwrap();
    workflow.source_context =
        sharing::workflow_sources::project_workflow_sources(&captured.workspace, &workflow)
            .unwrap();
    let restored = Workflow::decode(&workflow.encode().unwrap()).unwrap();
    assert_eq!(restored.plan.steps.len(), 2);
    assert_eq!(restored.topo_preparations.len(), 1);
    let context = restored.source_context.as_ref().unwrap();
    sharing::workflow_sources::validate_workflow_sources(context, &restored).unwrap();
    assert!(
        context
            .attachments
            .contains_key(&captured.receipt.record_hash)
    );
    assert!(
        !context
            .revisions
            .contains_key(&literal::event(&captured.workspace, 5).revision)
    );
    assert!(
        collagene_core::output::workflow_protocol::export(
            &restored,
            collagene_core::output::workflow_protocol::Format::Html,
            &restored.fingerprint().unwrap()
        )
        .is_err()
    );
}

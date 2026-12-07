use super::*;
use crate::{
    cloning::restriction::{
        catalog,
        inspection::InspectionOptions,
        setups::{CleavageMode, Recipe},
    },
    documents::workflow_session,
    material::{derivation::SourceOrigin, lineage::EventBinding},
    planning::workflow::enzyme_selection::{DigestCapture, take_capture_inspection_count},
    protocol::{
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    },
    verification::engine,
};

fn captured_digest() -> Workflow {
    let source = Molecule::dna(
        "Digest source",
        "AAAAAAGAATTCACGTCGATCGTAGCTAGCTACGATCGTACGATGAATTCTTTTTT",
        Topology::Linear,
    )
    .unwrap();
    let binding = EventBinding {
        document_id: "document-digest".into(),
        event_id: format!("event-{}", "1".repeat(64)),
        revision: source.revision(),
    };
    let recipe = Recipe {
        source: binding.clone(),
        origin: SourceOrigin::OriginalReference,
        selection: catalog::select(&catalog::builtin_catalog().unwrap(), &["ecori".into()])
            .unwrap(),
        options: InspectionOptions::default(),
        cleavage_mode: CleavageMode::AssumedCompleteMethylationUnassessed,
        conditions: None,
    };
    let preview = recipe.inspect(&source).unwrap();
    let fragment = &preview.inspection.fragments[1];
    let mut workflow = Workflow::new("Captured digest".into());
    workflow.builder = None;
    workflow
        .capture(
            &source,
            binding.document_id,
            binding.event_id,
            Some((
                fragment.top_start,
                fragment.top_start + fragment.duplex.top_length,
            )),
            false,
        )
        .unwrap();
    workflow.components[0].digest_capture = Some(DigestCapture {
        recipe: recipe.clone(),
        context_revision: preview.context_revision,
        fragment_index: fragment.index,
        top_start: fragment.top_start,
        top_length: fragment.duplex.top_length,
        bottom_start: fragment.bottom_start,
        bottom_length: fragment.duplex.bottom_length,
    });
    workflow.plan.steps = vec![Operation::CatalogDigest {
        template: Source::Input(workflow.components[0].id.clone()),
        selection: recipe.selection,
        conditions: None,
        fragment_index: fragment.index,
    }];
    workflow
}

#[test]
fn fingerprints_and_current_receipts_do_not_reinspect_captured_digests() {
    let workflow = captured_digest();
    take_capture_inspection_count();
    workflow.validate_structure().unwrap();
    let revision = workflow.fingerprint().unwrap();
    let request = Request {
        id: 1,
        revision: revision.clone(),
        job: AnalysisJob::ResolveWorkflow {
            workflow: workflow.clone(),
        },
    };
    Request::decode(&request.encode().unwrap()).unwrap();
    assert_eq!(take_capture_inspection_count(), 0);

    engine::take_evaluation_count();
    let resolved = resolve(workflow.clone()).unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    assert_eq!(
        engine::take_evaluation_count(),
        1,
        "Capture admission must not replace independent execution of the emitted plan"
    );
    resolved.validate_for(&workflow).unwrap();
    let response = Response {
        id: 1,
        revision,
        result: AnalysisResult::WorkflowResolved(resolved),
    };
    Response::decode(&response.encode().unwrap()).unwrap();
    assert_eq!(take_capture_inspection_count(), 0);
}

#[test]
fn exact_recipe_admission_is_shared_but_every_selected_geometry_is_checked() {
    let mut workflow = captured_digest();
    let first = workflow.components[0].clone();
    let source = workflow.plan.inputs[0].molecule.clone();
    workflow
        .capture(
            &source,
            first.document,
            first.event,
            Some((first.start, first.end)),
            false,
        )
        .unwrap();
    workflow.components[1].digest_capture = first.digest_capture;
    let sources = native_sources::NativeSources::frozen(&workflow);
    take_capture_inspection_count();
    sources.admit_captures().unwrap();
    sources.admit_captures().unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    drop(sources);

    workflow.components[1]
        .digest_capture
        .as_mut()
        .unwrap()
        .bottom_start += 1;
    workflow.validate_structure().unwrap();
    take_capture_inspection_count();
    assert!(workflow.validate_captures_native().is_err());
    assert_eq!(
        take_capture_inspection_count(),
        1,
        "Sharing an inspection must not skip the second fragment's geometry"
    );
}

#[test]
fn native_file_save_import_and_workspace_admission_reject_forged_captures() {
    let workflow = captured_digest();
    take_capture_inspection_count();
    let bytes = workflow.encode().unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    Workflow::decode(&bytes).unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    let mut refreshed = workflow.clone();
    refreshed.refresh_and_encode().unwrap();
    assert_eq!(take_capture_inspection_count(), 1);

    for changed_context in [false, true] {
        let mut forged = workflow.clone();
        let capture = forged.components[0].digest_capture.as_mut().unwrap();
        if changed_context {
            capture.context_revision = "f".repeat(64);
        } else {
            capture.bottom_start += 1;
        }
        forged.validate_structure().unwrap();
        assert!(forged.encode().is_err());
        assert!(forged.refresh_and_encode().is_err());
        let mut raw = MAGIC.to_vec();
        raw.extend(postcard::to_allocvec(&forged).unwrap());
        assert!(Workflow::decode(&raw).is_err());
        let session = workflow_session::Session {
            documents: vec![workflow_session::Document {
                id: 1,
                workflow: forged.clone(),
            }],
            ..Default::default()
        };
        session.validate_receipt().unwrap();
        assert!(session.validate_native().is_err());
        assert!(resolve(forged.clone()).is_err());
        let revision = forged.fingerprint().unwrap();
        assert!(
            crate::output::workflow_protocol::export(
                &forged,
                crate::output::workflow_protocol::Format::Html,
                &revision
            )
            .is_err()
        );
    }
}

#[test]
fn native_save_and_import_admit_once_before_emitting_their_receipts() {
    let workflow = captured_digest();
    let request = Request {
        id: 1,
        revision: workflow.fingerprint().unwrap(),
        job: AnalysisJob::SaveWorkflow { workflow },
    };
    take_capture_inspection_count();
    let response = crate::protocol::execution::process_request(&request.encode().unwrap()).unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    let AnalysisResult::SequenceFileExported(artifact) =
        Response::decode(&response).unwrap().result
    else {
        panic!("Saved workflow")
    };
    let request = Request {
        id: 2,
        revision: blake3::hash(&artifact.bytes).to_hex().to_string(),
        job: AnalysisJob::LoadWorkflow {
            bytes: artifact.bytes,
        },
    };
    let response = crate::protocol::execution::process_request(&request.encode().unwrap()).unwrap();
    assert_eq!(take_capture_inspection_count(), 1);
    assert!(matches!(
        Response::decode(&response).unwrap().result,
        AnalysisResult::WorkflowLoaded(_)
    ));
    assert_eq!(take_capture_inspection_count(), 0);
}

//! Appended physical discovery and ordinary current-plan compilation transport.
use super::combinatorial_physical::pinned;
use collagene_core::{
    cloning::recombination::physical,
    planning::{
        combinatorial::{self as library, Recipe},
        plan::Operation,
    },
    protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        session::AnalysisSession,
    },
    verification::{self, evidence::Status},
};
fn wire(magic: &[u8; 4], version: u16, value: &impl serde::Serialize) -> Vec<u8> {
    let payload = postcard::to_allocvec(value).unwrap();
    let mut bytes = magic.to_vec();
    bytes.extend(version.to_le_bytes());
    bytes.extend((payload.len() as u32).to_le_bytes());
    bytes.extend(blake3::hash(&payload).as_bytes());
    bytes.extend(payload);
    bytes
}
fn tag(bytes: &[u8]) -> u32 {
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
    selector
}
fn roundtrip(request: &Request, request_tag: u32, result_tag: u32) -> Response {
    let encoded = request.encode().unwrap();
    assert_eq!(tag(&encoded), request_tag);
    assert_eq!(&encoded[4..6], &WORKER_SCHEMA_VERSION.to_le_bytes());
    let bytes = process_request(&encoded).unwrap();
    assert_eq!(tag(&bytes), result_tag);
    let response = Response::decode(&bytes).unwrap();
    assert_eq!(response.id, request.id);
    assert_eq!(response.revision, request.revision);
    let session = AnalysisSession::default()
        .process_request(&encoded)
        .unwrap();
    assert_eq!(tag(&session), result_tag);
    assert_eq!(
        serde_json::to_value(Response::decode(&session).unwrap()).unwrap(),
        serde_json::to_value(&response).unwrap()
    );
    assert!(process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION - 1, request)).is_err());
    assert!(
        AnalysisSession::default()
            .process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION - 1, request))
            .is_err()
    );
    assert!(Response::decode(&wire(b"CGR\0", WORKER_SCHEMA_VERSION - 1, &response)).is_err());
    response
}
#[test]
fn geometry_job219_result209_bind_actual_sources_and_refuse_stale_current_frames() {
    let (workspace, design, construct) = pinned();
    let resolved = library::resolve_multisite(&design, &construct, &workspace).unwrap();
    let Recipe::PhysicalRecombination(recipe) = &resolved.recipe else {
        panic!()
    };
    let inputs = recipe.inputs(&resolved).unwrap();
    let exchange = physical::Exchange::MultiSite(recipe.request.clone());
    let request = Request {
        id: 925,
        revision: physical::geometry_revision(&inputs, &exchange).unwrap(),
        job: AnalysisJob::InspectPhysicalRecombinationGeometry {
            inputs: inputs.clone(),
            exchange: exchange.clone(),
        },
    };
    let response = roundtrip(&request, 219, 209);
    let AnalysisResult::PhysicalRecombinationGeometry(report) = &response.result else {
        panic!("geometry")
    };
    report.validate_geometry(&inputs, &exchange).unwrap();
    assert!(report.complete());
    let discovered = library::inspect_multisite(&design, &construct, &workspace).unwrap();
    assert_eq!(report.geometry_revision(), discovered.selection_revision);
    let mut stale = request.clone();
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
    assert!(process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION, &stale)).is_err());
    let mut tampered = response;
    tampered.revision = "0".repeat(64);
    assert!(Response::decode(&wire(b"CGR\0", WORKER_SCHEMA_VERSION, &tampered)).is_err());
}
#[test]
fn compile_job220_result210_retains_native_source_prefix_and_independent_target() {
    let (workspace, design, construct) = pinned();
    let compiled = library::compile(&design, &construct, &workspace).unwrap();
    let request = Request {
        id: 926,
        revision: library::inspect_multisite_revision(&design, &construct, &workspace).unwrap(),
        job: AnalysisJob::CompileCombinatorialRecombination {
            workspace: workspace.clone(),
            design: design.clone(),
            construct: construct.clone(),
        },
    };
    let response = roundtrip(&request, 220, 210);
    let AnalysisResult::CombinatorialRecombinationCompiled(plan) = &response.result else {
        panic!("compiled plan")
    };
    assert_eq!(plan.revision(), compiled.plan.revision());
    assert!(matches!(
        plan.steps[0],
        Operation::ReconstructMaterial { .. }
    ));
    assert!(matches!(
        plan.steps[1],
        Operation::DeclareSourceModifications { .. }
    ));
    assert!(matches!(plan.steps[2], Operation::PhysicalRecombine { .. }));
    let verified = verification::engine::verify(plan, &compiled.resolved.target);
    assert_eq!(
        verified.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        verified.findings
    );
    let mut malformed = response;
    let AnalysisResult::CombinatorialRecombinationCompiled(plan) = &mut malformed.result else {
        panic!()
    };
    plan.inputs[0].revision = "0".repeat(64);
    assert!(Response::decode(&wire(b"CGR\0", WORKER_SCHEMA_VERSION, &malformed)).is_err());
    let mut stale = request;
    let AnalysisJob::CompileCombinatorialRecombination { construct, .. } = &mut stale.job else {
        panic!()
    };
    construct.name = "Changed exact construct intent after request capture".into();
    assert!(
        stale
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
}

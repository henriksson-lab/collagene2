//! Current route transport binds exact retained recipes without adopting material.
use collagene_core::{
    chemistry::Strand,
    documents::workspace::Workspace,
    material::{
        lineage::{EventBinding, InputEventBinding},
        outputs, route,
        run::{MaterialSelection, Selection},
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        session::AnalysisSession,
    },
    sequence::analysis::Primer,
};
use collagene_model::{Error, Molecule, Topology};
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn fixture() -> (Workspace, route::Request) {
    let source = Molecule::dna("Original template", "ACGACCCCGGGGTAAC", Topology::Linear).unwrap();
    let target = Molecule::dna(
        "Independent intended PCR reference",
        "ACGACCCCGGGGTAAC",
        Topology::Linear,
    )
    .unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Source-bound actual PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "template".into(),
            revision: source.revision(),
            molecule: source.clone(),
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("template".into()),
            forward: Primer::new("F", "ACGACCCC", "").unwrap(),
            reverse: Primer::new("R", "GTTACCCC", "").unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        }],
    };
    let workspace =
        Workspace::from_documents("Worker route source", vec![source, target], 1).unwrap();
    let commit = outputs::finalize(
        &workspace,
        &plan,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "template".into(),
            event: event(&workspace, 0),
        }],
        &outputs::Options {
            name: "Saved actual PCR product".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let request = route::Request {
        root: MaterialSelection::Run(Selection {
            run_id: commit.receipt.run.run_id,
            step_index: 0,
            event: commit.receipt.construct,
        }),
        limits: Default::default(),
    };
    (commit.workspace, request)
}
fn request(workspace: &Workspace, query: &route::Request) -> Request {
    Request {
        id: 933,
        revision: route::revision(workspace, query).unwrap(),
        job: AnalysisJob::ProjectAssemblyRoute {
            workspace: workspace.clone(),
            request: query.clone(),
        },
    }
}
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
    let ((_, _, tag), _) = postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
    tag
}
fn execute(request: &Request) -> Response {
    let encoded = request.encode().unwrap();
    assert_eq!(tag(&encoded), 221);
    let bytes = process_request(&encoded).unwrap();
    assert_eq!(tag(&bytes), 211);
    assert_eq!(
        Response::admitted_frame_limit(&bytes, bytes.len()).unwrap(),
        32 * 1024 * 1024,
        "compact route replies use the ordinary frame profile"
    );
    let response = Response::decode(&bytes).unwrap();
    assert_eq!(response.id, request.id);
    assert_eq!(response.revision, request.revision);
    response
}
#[test]
fn route_job221_result211_preserve_exact_selection_and_documentary_scope_with_old147_refusal() {
    let (workspace, query) = fixture();
    let request = request(&workspace, &query);
    let response = execute(&request);
    let AnalysisResult::AssemblyRoute(report) = &response.result else {
        panic!("route report")
    };
    report.validate_request(&workspace, &query).unwrap();
    assert_eq!(
        serde_json::to_value(&report.request.root).unwrap(),
        serde_json::to_value(&query.root).unwrap()
    );
    assert!(report.complete);
    assert!(!report.fresh_assessment_performed);
    assert!(report.nodes.iter().any(|node|matches!(&node.identity,route::Identity::OriginalOperand{event:input}if *input==event(&workspace,0))));
    let session = AnalysisSession::default()
        .process_request(&request.encode().unwrap())
        .unwrap();
    assert_eq!(tag(&session), 211);
    assert_eq!(
        serde_json::to_value(Response::decode(&session).unwrap()).unwrap(),
        serde_json::to_value(&response).unwrap()
    );
    let previous = WORKER_SCHEMA_VERSION - 1;
    let obsolete = wire(b"CGQ\0", previous, &request);
    assert!(matches!(
        process_request(&obsolete),
        Err(Error::Unsupported(_))
    ));
    assert!(
        AnalysisSession::default()
            .process_request(&obsolete)
            .is_err()
    );
    assert!(matches!(
        Response::decode(&wire(b"CGR\0", previous, &response)),
        Err(Error::Unsupported(_))
    ));
}
#[test]
fn changed_route_context_workspace_selection_and_evidence_cannot_pass_current_binding() {
    let (workspace, query) = fixture();
    let baseline = request(&workspace, &query);
    let mut stale = baseline.clone();
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
    assert!(process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION, &stale)).is_err());
    let mut stale = baseline.clone();
    let AnalysisJob::ProjectAssemblyRoute {
        workspace: changed_workspace,
        ..
    } = &mut stale.job
    else {
        panic!()
    };
    changed_workspace.name = "Changed actual workspace fingerprint".into();
    assert!(
        stale
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
    assert!(process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION, &stale)).is_err());
    let mut bad = baseline.clone();
    let AnalysisJob::ProjectAssemblyRoute {
        request: changed_request,
        ..
    } = &mut bad.job
    else {
        panic!()
    };
    changed_request.limits.max_nodes = 0;
    assert!(
        bad.encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
    assert!(process_request(&wire(b"CGQ\0", WORKER_SCHEMA_VERSION, &bad)).is_err());
    // An actual original event with identical DNA is not the chosen saved product.
    let mut unrelated = query.clone();
    let MaterialSelection::Run(selection) = &mut unrelated.root else {
        panic!()
    };
    selection.event = event(&workspace, 0);
    let wrong = request(&workspace, &unrelated);
    assert!(process_request(&wrong.encode().unwrap()).is_err());
    let response = execute(&baseline);
    for defect in ["content", "fresh", "bound", "context"] {
        let mut changed = response.clone();
        let AnalysisResult::AssemblyRoute(report) = &mut changed.result else {
            panic!()
        };
        match defect {
            "content" => report.nodes[0].title.value.push_str("tampered"),
            "fresh" => report.fresh_assessment_performed = true,
            "bound" => report.request.limits.max_report_bytes = route::MAX_REPORT_BYTES + 1,
            _ => changed.revision = "0".repeat(64),
        }
        assert!(
            Response::decode(&wire(b"CGR\0", WORKER_SCHEMA_VERSION, &changed)).is_err(),
            "{defect}"
        );
    }
}
#[test]
fn admitted_small_route_caps_return_explicit_frontier_without_fresh_material_claim() {
    let (workspace, mut query) = fixture();
    query.limits.max_nodes = 1;
    let response = execute(&request(&workspace, &query));
    let AnalysisResult::AssemblyRoute(report) = response.result else {
        panic!()
    };
    report.validate_request(&workspace, &query).unwrap();
    assert!(!report.complete);
    assert!(!report.fresh_assessment_performed);
    assert_eq!(report.nodes.len(), 1);
    assert!(report.edges.is_empty());
    assert!(report.limits_hit.contains(&route::LimitKind::Nodes));
    assert_eq!(report.boundaries.len(), 1);
    assert_eq!(report.boundaries[0].omitted_direct_occurrences, 1);
}

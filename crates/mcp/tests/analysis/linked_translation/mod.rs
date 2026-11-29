//! Real memory-only SDK over native retained translation ancestry.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    documents::{
        history::{
            DocumentHistory,
            transition::{AnalysisOrigin, AnalysisProducer},
        },
        workspace::{self, Workspace},
    },
    material::lineage::EventBinding,
    sequence::translation_reference::{self as translation, linked as native},
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Location, Molecule, Topology};
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn call(client: &Client, name: &str, args: Value) -> Value {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(result.is_error, Some(true), "{name}: {:?}", result.content);
    result.structured_content.unwrap()
}
async fn artifact(client: &Client, id: &Value) -> String {
    let mut result = String::new();
    let mut start = 0;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        result.push_str(page["text"].as_str().unwrap());
        assert!(result.len() <= native::MAX_REPORT_BYTES);
        if page["done"] == true {
            return result;
        }
        start = page["next_start"].as_u64().unwrap();
    }
}
#[tokio::test]
async fn linked_codons_sdk_requires_retained_native_translation_and_exports_actual_reverse_calls() {
    let dna = Molecule::dna("reverse", "AGCCAT", Topology::Linear).unwrap();
    let source = DocumentHistory::new("dna", dna.clone()).unwrap();
    let binding = EventBinding {
        document_id: source.id.clone(),
        event_id: source.head_event().into(),
        revision: source.head_revision().into(),
    };
    let outputs = translation::prepare(
        &translation::Request {
            source: dna.clone(),
            selection: translation::Selection::Region {
                location: Location::Complement(Box::new(Location::range(0, 6))),
                options: Default::default(),
            },
        },
        "protein",
    )
    .unwrap();
    let protein = native::retain_origin(&outputs, &binding).unwrap();
    let derived = source
        .derive_event(
            &binding.event_id,
            "protein",
            protein.clone(),
            "Computed translation",
            AnalysisOrigin::preview(AnalysisProducer::Translation, protein.revision()),
        )
        .unwrap();
    let selected = EventBinding {
        document_id: derived.id.clone(),
        event_id: derived.head_event().into(),
        revision: derived.head_revision().into(),
    };
    let mut frame = Workspace::from_documents("linked", vec![dna], 0).unwrap();
    frame.documents.clear();
    frame.history.clear();
    frame.revisions.clear();
    frame.active_document = "protein".into();
    source.contribute(&mut frame).unwrap();
    derived.contribute(&mut frame).unwrap();
    let imported = DocumentHistory::new("metadata-only", protein).unwrap();
    let unbound = EventBinding {
        document_id: imported.id.clone(),
        event_id: imported.head_event().into(),
        revision: imported.head_revision().into(),
    };
    imported.contribute(&mut frame).unwrap();
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&frame).unwrap())}),
    )
    .await;
    let reference =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let request = native::Request {
        protein: selected,
        intervals: vec![native::ProteinInterval { start: 0, end: 2 }],
        limits: Default::default(),
    };
    let summary = call(
        &client,
        "inspect_linked_translation",
        json!({"workspace":reference,"request":request,"action":"Inspect"}),
    )
    .await;
    let full: native::Report =
        serde_json::from_str(&artifact(&client, &summary["artifact_id"]).await).unwrap();
    full.validate_request(&frame, &request).unwrap();
    assert_eq!(full.intervals[0].codons[0].codon, "ATG");
    assert_eq!(
        full.intervals[0].codons[0]
            .calls
            .iter()
            .map(|call| (call.source_index, call.reverse))
            .collect::<Vec<_>>(),
        [(5, true), (4, true), (3, true)]
    );
    let exported=call(&client,"inspect_linked_translation",json!({"workspace":reference,"request":request,"action":{"Export":{"format":"NucleotideFasta"}}})).await;
    let fasta = artifact(&client, &exported["artifact_id"]).await;
    assert!(fasta.starts_with('>'));
    assert!(fasta.ends_with("ATGGCT\n"));
    let invalid = native::Request {
        protein: unbound,
        ..request
    };
    let result = client
        .call_tool(
            CallToolRequestParams::new("inspect_linked_translation").with_arguments(
                json!({"workspace":reference,"request":invalid,"action":"Inspect"})
                    .as_object()
                    .unwrap()
                    .clone(),
            ),
        )
        .await;
    match result {
        Ok(reply) => assert_eq!(reply.is_error, Some(true)),
        Err(_) => {}
    }
    client.cancel().await.unwrap();
    server.await.unwrap();
}

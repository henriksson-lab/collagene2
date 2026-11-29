//! Real SDK/compiler/export path with independently specified AA target.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    documents::workspace::{self, Workspace},
    material::lineage::EventBinding,
    protein::design as native,
    sequence::{codon_design, translation},
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn call(c: &Client, name: &str, args: Value) -> Value {
    let reply = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(reply.is_error, Some(true), "{name}: {:?}", reply.content);
    reply.structured_content.unwrap()
}
async fn reject(c: &Client, name: &str, args: Value) {
    let reply = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(reply.is_err() || reply.unwrap().is_error == Some(true));
}
async fn text(c: &Client, id: &Value) -> String {
    let mut start = 0;
    let mut text = String::new();
    loop {
        let chunk = call(
            c,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        assert_eq!(chunk["encoding"], "utf-8");
        text.push_str(chunk["text"].as_str().unwrap());
        if chunk["done"] == true {
            break;
        }
        start = chunk["next_start"].as_u64().unwrap();
    }
    text
}
fn source(name: &str) -> Molecule {
    Molecule {
        name: name.into(),
        sequence: Sequence::new(Alphabet::Protein, "MKW").unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    }
}
#[tokio::test]
async fn protein_design_sdk_compiles_literal_target_checks_host_variant_and_refuses_stale_exports_atomically()
 {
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
    let frame = Workspace::from_documents("independent sources", vec![source("A"), source("B")], 0)
        .unwrap();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&frame).unwrap())}),
    )
    .await;
    let workspace =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let event = |i: usize| {
        let d = &frame.documents[i];
        EventBinding {
            document_id: d.id.clone(),
            event_id: d.head_event.clone().unwrap(),
            revision: d.head.clone(),
        }
    };
    let host = codon_design::hosts::catalogue().unwrap().remove(0);
    let request = native::Request {
        name: "<MKGSKW> declared target".into(),
        sources: vec![
            native::Source {
                id: "a".into(),
                event: event(0),
            },
            native::Source {
                id: "b".into(),
                event: event(1),
            },
        ],
        segments: vec![
            native::Segment {
                id: "N".into(),
                kind: native::SegmentKind::Source {
                    source_id: "a".into(),
                    start: 0,
                    end: 2,
                },
            },
            native::Segment {
                id: "literal GS".into(),
                kind: native::SegmentKind::Linker {
                    sequence: "GS".into(),
                },
            },
            native::Segment {
                id: "C".into(),
                kind: native::SegmentKind::Source {
                    source_id: "b".into(),
                    start: 1,
                    end: 3,
                },
            },
        ],
        terminal_stop: false,
        variants: vec![native::Variant {
            id: "actual MG1655".into(),
            options: codon_design::DesignOptions {
                genetic_code: host.genetic_code,
                preferences: codon_design::CodonPreferences::ReferenceHost {
                    reference: host.reference,
                },
                beam_width: 32,
                max_work: 100_000,
                ..Default::default()
            },
        }],
        limits: Default::default(),
    };
    let output = call(
        &client,
        "compile_protein_design",
        json!({"workspace":workspace,"request":request,"install_sequences":true}),
    )
    .await;
    assert_eq!(output["target_preview"], "MKGSKW");
    assert_eq!(output["documents"].as_array().unwrap().len(), 2);
    let raw = text(&client, &output["report"]["id"]).await;
    let report: native::Report = serde_json::from_str(&raw).unwrap();
    report.validate_request(&frame, &request).unwrap();
    let dna = report.variants[0].design.candidate.as_ref().unwrap();
    assert_eq!(
        translation::translate(
            &dna.sequence,
            &translation::TranslationOptions {
                genetic_code: 11,
                ..Default::default()
            }
        )
        .unwrap()
        .protein,
        "MKGSKW"
    );
    let exported = call(
        &client,
        "export_protein_design",
        json!({"workspace":workspace,"report":output["report"],"format":"Html"}),
    )
    .await;
    let html = text(&client, &exported["artifact_id"]).await;
    assert!(html.contains("&lt;MKGSKW&gt;"));
    assert!(!html.contains("<MKGSKW>"));
    let before = call(&client, "list_documents", json!({})).await;
    let mut stale = workspace.clone();
    stale["revision"] = json!("0".repeat(64));
    reject(
        &client,
        "compile_protein_design",
        json!({"workspace":stale,"request":request,"install_sequences":true}),
    )
    .await;
    let mut stale_report = output["report"].clone();
    stale_report["revision"] = json!("0".repeat(64));
    reject(
        &client,
        "export_protein_design",
        json!({"workspace":workspace,"report":stale_report,"format":"TargetFasta"}),
    )
    .await;
    let mut wrong = request.clone();
    wrong.sources[0].event.document_id = wrong.sources[1].event.document_id.clone();
    reject(
        &client,
        "compile_protein_design",
        json!({"workspace":workspace,"request":wrong,"install_sequences":true}),
    )
    .await;
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

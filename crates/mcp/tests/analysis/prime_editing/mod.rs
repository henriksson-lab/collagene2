use collagene_core::sequence::{
    crispr::{self, design_export::ExportFormat, prime_editing as native},
    literal_edit::Edit,
    template::GuideBinding,
};
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn setup() -> (Client, tokio::task::JoinHandle<()>) {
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
    (().serve(b).await.unwrap(), server)
}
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
async fn reject(client: &Client, name: &str, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(result.is_err() || result.unwrap().is_error == Some(true));
}
async fn text(client: &Client, id: &Value) -> String {
    let mut start = 0;
    let mut text = String::new();
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        assert_eq!(page["encoding"], "utf-8");
        text.push_str(page["text"].as_str().unwrap());
        if page["done"] == true {
            break;
        }
        start = page["next_start"].as_u64().unwrap();
    }
    text
}

async fn bytes(client: &Client, id: &Value) -> Vec<u8> {
    use base64::Engine;
    let mut output = Vec::new();
    let mut start = 0;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        if page["encoding"] == "base64" {
            output.extend(
                base64::engine::general_purpose::STANDARD
                    .decode(page["text"].as_str().unwrap())
                    .unwrap(),
            );
        } else {
            output.extend_from_slice(page["text"].as_str().unwrap().as_bytes());
        }
        if page["done"] == true {
            break;
        }
        start = page["next_start"].as_u64().unwrap();
    }
    output
}
#[tokio::test]
async fn prime_sdk_uses_discovered_profile_actual_selected_guide_and_literal_rna_components() {
    let (client, server) = setup().await;
    let source_import = call(
        &client,
        "import_document",
        json!({"text":">source\nACGTACGTACGTACGTACGTTGGAACCGGTTAACC\n"}),
    )
    .await;
    let target_import = call(
        &client,
        "import_document",
        json!({"text":">target\nACGTACGTACGTACGTACGTAGGAACCGGTTAACC\n"}),
    )
    .await;
    let doc = |value: &Value| json!({"id":value["documents"][0]["id"],"revision":value["documents"][0]["revision"]});
    let source = doc(&source_import);
    let target = doc(&target_import);
    let before = call(&client, "export_document", source.clone()).await;
    let profiles = call(&client, "list_prime_editing_profiles", json!({})).await;
    let profile: native::Profile = serde_json::from_value(profiles["profiles"][0].clone()).unwrap();
    let options = crispr::GuideOptions::default();
    let found = call(
        &client,
        "design_crispr_guides",
        json!({"document":source,"options":options,"max_candidates":25}),
    )
    .await;
    let guides: crispr::GuideReport =
        serde_json::from_str(&text(&client, &found["artifact_id"]).await).unwrap();
    let guide = guides
        .candidates
        .into_iter()
        .find(|guide| !guide.reverse && guide.guide_positions[0] == 0)
        .unwrap();
    let request = native::Request {
        source_revision: source["revision"].as_str().unwrap().into(),
        intended_target_revision: target["revision"].as_str().unwrap().into(),
        guide: GuideBinding {
            options,
            candidate: guide,
        },
        profile: profile.pin,
        edit: Edit {
            start: 20,
            delete_length: 1,
            replacement: "A".into(),
        },
        pbs_length: 8,
        rtt_length: 10,
        post_edit_homology: 5,
        limits: native::Limits::default(),
    };
    let query = json!({"source":source,"target":target,"request":request,"origin_start":0,"max_origins":7,"format":ExportFormat::RnaFasta});
    let result = call(&client, "design_prime_guide", query.clone()).await;
    assert_eq!(result["mutation"], "none");
    assert_eq!(result["physical_product_created"], false);
    assert_eq!(result["checks"]["intended_target_matches"], true);
    assert_eq!(result["nick"]["stored_boundary"], 17);
    assert_eq!(result["origins"].as_array().unwrap().len(), 7);
    assert_eq!(result["origins_done"], false);
    let report_text = text(&client, &result["artifact_id"]).await;
    let report: native::Report = serde_json::from_str(&report_text).unwrap();
    report
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    let component = |kind| {
        report
            .components
            .iter()
            .find(|component| component.kind == kind)
            .map(|component| &report.rna[component.start..component.end])
            .unwrap()
    };
    assert_eq!(component(native::ComponentKind::Rtt), "GGUUCCUACG");
    assert_eq!(component(native::ComponentKind::Pbs), "UACGUACG");
    let rna = String::from_utf8(bytes(&client, &result["export_artifact_id"]).await).unwrap();
    assert!(rna.contains('U'));
    assert!(
        !rna.lines()
            .filter(|line| !line.starts_with('>'))
            .collect::<String>()
            .contains('T')
    );
    let mut json_query = query.clone();
    json_query["format"] = json!(ExportFormat::Json);
    let json_result = call(&client, "design_prime_guide", json_query).await;
    assert_eq!(
        bytes(&client, &json_result["export_artifact_id"]).await,
        text(&client, &json_result["artifact_id"]).await.as_bytes()
    );
    let mut stale = query.clone();
    stale["request"]["profile"]["revision"] = json!("0".repeat(64));
    reject(&client, "design_prime_guide", stale).await;
    let mut short = query.clone();
    short["request"]["rtt_length"] = json!(2);
    reject(&client, "design_prime_guide", short).await;
    let wrong_import = call(
        &client,
        "import_document",
        json!({"text":">independent mismatch\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"}),
    )
    .await;
    let mut mismatch = query.clone();
    mismatch["target"] = doc(&wrong_import);
    mismatch["request"]["intended_target_revision"] = mismatch["target"]["revision"].clone();
    let mismatch = call(&client, "design_prime_guide", mismatch).await;
    assert_eq!(mismatch["checks"]["intended_target_matches"], false);
    assert_eq!(call(&client, "export_document", source).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

//! Real SDK action routing; no paths, provider requests or imported-report authority.
use base64::{Engine as _, engine::general_purpose::STANDARD};
use collagene_core::{
    documents::workspace::{self, Workspace},
    formats::migration,
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Molecule, Topology};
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
async fn call(c: &Client, name: &str, args: Value) -> Value {
    let result = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(result.is_error, Some(true), "{name}: {:?}", result.content);
    result.structured_content.unwrap()
}
async fn reject(c: &Client, args: Value) {
    let result = c
        .call_tool(
            CallToolRequestParams::new("migrate_sequence_files".to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(result.is_err() || result.unwrap().is_error == Some(true));
}
async fn imported(c: &Client, frame: &Workspace) -> Value {
    let result = call(
        c,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(frame).unwrap())}),
    )
    .await;
    json!({"id":result["workspace"]["id"],"revision":result["workspace"]["revision"]})
}
async fn exported(c: &Client, reference: &Value) -> Workspace {
    let artifact = call(c, "export_workspace_archive", reference.clone()).await;
    let mut encoded = String::new();
    let mut start = 0;
    loop {
        let chunk = call(
            c,
            "read_artifact",
            json!({"artifact_id":artifact["artifact_id"],"start":start,"max_bytes":16384}),
        )
        .await;
        encoded.push_str(chunk["text"].as_str().unwrap());
        if chunk["done"] == true {
            break;
        }
        let next = chunk["next_start"].as_u64().unwrap();
        assert!(next > start);
        start = next;
    }
    workspace::load_workspace(&STANDARD.decode(encoded).unwrap()).unwrap()
}
#[tokio::test]
async fn reviewed_file_batch_sdk_keeps_sources_immutable_and_rejects_stale_partial_and_cross_client_actions()
 {
    let (client, server) = setup().await;
    let tools = client.list_all_tools().await.unwrap();
    assert_eq!(tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    let tool = tools
        .iter()
        .find(|t| t.name == "migrate_sequence_files")
        .unwrap();
    assert_eq!(tool.input_schema["additionalProperties"], false);
    let frame = Workspace::from_documents(
        "source",
        vec![Molecule::dna("source", "ACGTAC", Topology::Circular).unwrap()],
        0,
    )
    .unwrap();
    let source = imported(&client, &frame).await;
    let mut other = frame.clone();
    other.name = "different workspace".into();
    let other_ref = imported(&client, &other).await;
    let raw = b"\xef\xbb\xbf >literal\r\n acgt \r\n";
    let begin_args = json!({"workspace":source,"action":{"Begin":{"files":[
        {"id":"one","relative_name":"folder/one.fa","data_base64":STANDARD.encode(raw)},
        {"id":"foreign","relative_name":"folder/unsupported.cm5","data_base64":STANDARD.encode(b"\x1aSESnotadmitted")}
    ]}}});
    let begun = call(&client, "migrate_sequence_files", begin_args.clone()).await;
    let job = begun["job"].clone();
    reject(&client, begin_args.clone()).await;
    reject(
        &client,
        json!({"workspace":other_ref,"action":{"Inspect":{"job":job,"index":0}}}),
    )
    .await;
    call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Advance":{"job":job,"index":0,"profile":"Detect"}}}),
    )
    .await;
    let old = call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Inspect":{"job":job,"index":0}}}),
    )
    .await;
    assert_eq!(old["inspection"]["row"]["state"], "NeedsOptions");
    call(&client,"migrate_sequence_files",json!({"workspace":source,"action":{"Advance":{"job":job,"index":0,"profile":{"Fasta":{"alphabet":"Dna"}}}}})).await;
    call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Advance":{"job":job,"index":1,"profile":"Detect"}}}),
    )
    .await;
    let one = call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Inspect":{"job":job,"index":0}}}),
    )
    .await;
    let foreign = call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Inspect":{"job":job,"index":1}}}),
    )
    .await;
    assert_eq!(one["inspection"]["records"][0]["length"], 4);
    assert_eq!(foreign["inspection"]["row"]["state"], "Unsupported");
    let docs = call(&client, "list_documents", json!({})).await;
    let workspaces = call(&client, "list_workspaces", json!({})).await;
    let stale = json!([{"entry_id":"one","entry_revision":old["inspection"]["row"]["entry_revision"],"action":"Import"}]);
    reject(
        &client,
        json!({"workspace":source,"action":{"Apply":{"job":job,"decisions":stale}}}),
    )
    .await;
    let decisions = json!([
        {"entry_id":"one","entry_revision":one["inspection"]["row"]["entry_revision"],"action":"Import"},
        {"entry_id":"foreign","entry_revision":foreign["inspection"]["row"]["entry_revision"],"action":"Skip"}
    ]);
    let mut wrong = decisions.clone();
    wrong[1]["action"] = json!("Import");
    reject(
        &client,
        json!({"workspace":source,"action":{"Apply":{"job":job,"decisions":wrong}}}),
    )
    .await;
    assert_eq!(call(&client, "list_documents", json!({})).await, docs);
    assert_eq!(
        call(&client, "list_workspaces", json!({})).await,
        workspaces
    );
    let (second, second_server) = setup().await;
    let second_ref = imported(&second, &frame).await;
    reject(
        &second,
        json!({"workspace":second_ref,"action":{"Inspect":{"job":job,"index":0}}}),
    )
    .await;
    second.cancel().await.unwrap();
    second_server.await.unwrap();
    let applied = call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Apply":{"job":job,"decisions":decisions}}}),
    )
    .await;
    let output =
        json!({"id":applied["workspace"]["id"],"revision":applied["workspace"]["revision"]});
    assert_ne!(output, source);
    assert_eq!(applied["receipt"]["imported_records"], 1);
    reject(
        &client,
        json!({"workspace":source,"action":{"Inspect":{"job":job,"index":0}}}),
    )
    .await;
    let result = exported(&client, &output).await;
    assert_eq!(result.documents.len(), 2);
    assert_eq!(
        result.attachments[&blake3::hash(raw).to_hex().to_string()].bytes,
        raw
    );
    assert!(
        result
            .attachments
            .values()
            .any(|a| a.kind == migration::RECEIPT_KIND)
    );
    assert_eq!(
        collagene_core::material::lineage::workspace_fingerprint(&exported(&client, &source).await)
            .unwrap(),
        collagene_core::material::lineage::workspace_fingerprint(&frame).unwrap()
    );
    let restarted = call(&client, "migrate_sequence_files", begin_args).await;
    let next = restarted["job"].clone();
    assert_ne!(next["id"], job["id"]);
    let mut stale_close = next.clone();
    stale_close["context_revision"] = json!("0".repeat(64));
    reject(
        &client,
        json!({"workspace":source,"action":{"Close":{"job":stale_close}}}),
    )
    .await;
    call(
        &client,
        "migrate_sequence_files",
        json!({"workspace":source,"action":{"Close":{"job":next}}}),
    )
    .await;
    reject(
        &client,
        json!({"workspace":source,"action":{"Inspect":{"job":next,"index":0}}}),
    )
    .await;
    client.cancel().await.unwrap();
    server.await.unwrap();
}

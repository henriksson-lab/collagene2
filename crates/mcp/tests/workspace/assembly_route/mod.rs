//! Actual in-memory SDK, retained multistage operands and bounded documentary output.
mod fixture;
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{documents::workspace, material::route as native};
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;

async fn setup() -> (Client, tokio::task::JoinHandle<()>) {
    let (a, b) = tokio::io::duplex(65536);
    let task = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    (().serve(b).await.unwrap(), task)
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
async fn reject(client: &Client, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new("inspect_assembly_route")
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    match result {
        Err(_) => {}
        Ok(result) => assert_eq!(result.is_error, Some(true), "{result:?}"),
    }
}
async fn report(client: &Client, id: &Value) -> native::Report {
    let mut text = String::new();
    let mut start = 0;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(page["text"].as_str().unwrap());
        if page["done"] == true {
            break;
        }
        start = page["next_start"].as_u64().unwrap();
    }
    serde_json::from_str(&text).unwrap()
}

#[tokio::test]
async fn retained_multistage_route_preserves_occurrences_pages_and_explicit_frontiers() {
    let (workspace, root, first_run, second_run) = fixture::two_stage();
    let (client, server) = setup().await;
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({
            "data_base64": STANDARD.encode(workspace::save_workspace(&workspace).unwrap())
        }),
    )
    .await;
    let reference =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let before = call(&client, "list_documents", json!({})).await;
    let request = native::Request {
        root,
        limits: Default::default(),
    };
    let args = json!({"workspace":reference,"request":request,"max_nodes":1,"max_edges":1});
    let summary = call(&client, "inspect_assembly_route", args.clone()).await;
    let full = report(&client, &summary["artifact_id"]).await;
    full.validate_binding(&native::revision(&workspace, &request).unwrap())
        .unwrap();
    full.validate_request(&workspace, &request).unwrap();
    assert!(full.complete);
    assert!(!full.fresh_assessment_performed);
    assert_eq!(summary["complete"], true);
    assert_eq!(summary["nodes_page_truncated"], true);
    assert_eq!(summary["edges_page_truncated"], true);
    assert_eq!(summary["nodes"].as_array().unwrap().len(), 1);
    let selected = full.nodes.iter().find(|node| matches!(
        &node.identity,
        native::Identity::SelectedMaterial { selection: collagene_core::material::run::MaterialSelection::Run(selection) }
            if selection.run_id == first_run
    )).unwrap();
    let occurrences = full
        .edges
        .iter()
        .filter(|edge| edge.parent == selected.id)
        .collect::<Vec<_>>();
    assert_eq!(occurrences.len(), 2);
    assert_ne!(occurrences[0].occurrence, occurrences[1].occurrence);
    assert_ne!(occurrences[0].child, occurrences[1].child);
    assert!(
        !full.nodes.iter().any(|node| matches!(
            &node.identity, native::Identity::RunStep { run_id, step_index: 2, .. }
                if *run_id == second_run
        )),
        "unrelated earlier PCR is not an incorporation ancestor"
    );
    let next = call(&client, "inspect_assembly_route", json!({
        "workspace":reference,"request":request,"node_start":1,"edge_start":1,"max_nodes":1,"max_edges":1
    })).await;
    assert_eq!(next["context_revision"], summary["context_revision"]);
    assert_eq!(next["nodes"][0]["id"], full.nodes[1].id);
    let mut capped = request.clone();
    capped.limits.max_nodes = 1;
    let summary = call(
        &client,
        "inspect_assembly_route",
        json!({"workspace":reference,"request":capped}),
    )
    .await;
    let partial = report(&client, &summary["artifact_id"]).await;
    partial.validate_request(&workspace, &capped).unwrap();
    assert!(!partial.complete);
    assert!(!partial.fresh_assessment_performed);
    assert!(!partial.boundaries.is_empty());
    assert!(
        partial
            .boundaries
            .iter()
            .any(|boundary| boundary.omitted_direct_occurrences > 0)
    );
    assert_eq!(summary["complete"], false);
    let mut stale = args.clone();
    stale["workspace"]["revision"] = json!("0".repeat(64));
    reject(&client, stale).await;
    let mut stale_event = request.clone();
    match &mut stale_event.root {
        collagene_core::material::run::MaterialSelection::Run(selection) => {
            selection.event.revision = "0".repeat(64)
        }
        _ => unreachable!(),
    }
    reject(
        &client,
        json!({"workspace":reference,"request":stale_event}),
    )
    .await;
    let mut oversized = request.clone();
    oversized.limits.max_nodes = usize::MAX;
    reject(&client, json!({"workspace":reference,"request":oversized})).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    drop(client);
    server.abort();
}

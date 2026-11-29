//! Actual SDK inspection and canonical proposal; independent target is noncausal.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    cloning::recombination::{self, physical, reference},
    documents::workspace::{self, Workspace},
    material::lineage::EventBinding,
    verification::{self, evidence::Status},
};
use collagene_mcp::server::CollageneServer;
use collagene_model::Topology;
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
async fn reject(c: &Client, args: Value) {
    let reply = c
        .call_tool(
            CallToolRequestParams::new("inspect_physical_recombination")
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(reply.is_err() || reply.unwrap().is_error == Some(true));
}
async fn artifact(c: &Client, id: &Value) -> Value {
    let (mut start, mut text) = (0, String::new());
    loop {
        let page = call(
            c,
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
fn fixture() -> (Workspace, physical::Exchange, Vec<physical::BoundSource>) {
    let molecules = collagene_core::formats::sequence::import_genbank(include_str!(
        "../../../../../fixtures/recombination-bp-demo.gb"
    ))
    .unwrap()
    .molecules;
    let workspace =
        Workspace::from_documents("SDK exact physical exchange owners", molecules, 0).unwrap();
    let sources = ["insert", "donor"]
        .into_iter()
        .enumerate()
        .map(|(index, id)| {
            let d = &workspace.documents[index];
            physical::BoundSource {
                input_id: id.into(),
                event: EventBinding {
                    document_id: d.id.clone(),
                    event_id: d.head_event.clone().unwrap(),
                    revision: d.head.clone(),
                },
                material: None,
                generation: None,
            }
        })
        .collect::<Vec<_>>();
    let exchange = physical::Exchange::TwoParent(recombination::Request::new(
        recombination::ProfileSnapshot::manufacturer_context().unwrap(),
        reference::Reaction::BP,
    ));
    (workspace, exchange, sources)
}
#[tokio::test]
async fn exact_workspace_inspection_is_documentary_and_generic_plan_verifies_an_independent_target()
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
    let tools = client.list_tools(Default::default()).await.unwrap().tools;
    assert_eq!(tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    assert!(
        tools
            .iter()
            .any(|t| t.name == "inspect_physical_recombination")
    );
    let (workspace, exchange, sources) = fixture();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&workspace).unwrap())}),
    )
    .await;
    let workspace_ref =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let before = call(&client, "list_documents", json!({})).await;
    let discovered = call(
        &client,
        "inspect_physical_recombination",
        json!({
            "workspace": workspace_ref, "sources": sources,
            "action": {"Discover": {"exchange": exchange}}
        }),
    )
    .await;
    assert_eq!(discovered["action"], "Discover");
    assert_eq!(discovered["verified"], false);
    let discovery: physical::Discovery =
        serde_json::from_value(artifact(&client, &discovered["artifact_id"]).await).unwrap();
    discovery
        .validate_request(&workspace, &sources, &exchange)
        .unwrap();
    let selected = discovered["components"]
        .as_array()
        .unwrap()
        .iter()
        .find(|row| row["length"] == 2553 && row["topology"] == json!(Topology::Circular))
        .expect("explicitly choose the returned circular reciprocal component");
    let selection: recombination::Selection =
        serde_json::from_value(selected["selection"].clone()).unwrap();
    let request = physical::Request {
        exchange,
        selection,
        hypothesis: physical::Hypothesis::completed(
            "Explicit completed exchange and activity hypothesis; unknown imported chemistry is not experimentally certified",
        ).unwrap(),
        capture_limits: Default::default(),
    };
    let query = json!({"workspace": workspace_ref, "sources": sources,
        "action": {"Inspect": {"request": request}}});
    let result = call(&client, "inspect_physical_recombination", query.clone()).await;
    assert_eq!(result["verified"], false);
    assert_eq!(result["complete"], true);
    assert_eq!(result["components"].as_array().unwrap().len(), 2);
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    let retained: physical::Inspection =
        serde_json::from_value(artifact(&client, &result["artifact_id"]).await).unwrap();
    retained
        .validate_request(&workspace, &sources, &request)
        .unwrap();
    assert_eq!(
        retained.report.sources[0].reference_revision,
        sources[0].event.revision
    );
    for defect in [
        "event",
        "workspace",
        "source-order",
        "selection",
        "profile",
        "hypothesis",
        "cap",
    ] {
        let mut bad = query.clone();
        match defect {
            "event" => bad["sources"][0]["event"]["revision"] = json!("0".repeat(64)),
            "workspace" => bad["workspace"]["revision"] = json!("0".repeat(64)),
            "source-order" => bad["sources"].as_array_mut().unwrap().swap(0, 1),
            "selection" => {
                bad["action"]["Inspect"]["request"]["selection"]["component_id"] = json!(99)
            }
            "profile" => {
                bad["action"]["Inspect"]["request"]["exchange"]["TwoParent"]["profile"]["revision"] =
                    json!("0".repeat(64))
            }
            "hypothesis" => {
                bad["action"]["Inspect"]["request"]["hypothesis"]["model_version"] =
                    json!("unadmitted-model")
            }
            _ => bad["action"]["Inspect"]["request"]["capture_limits"]["max_segments"] = json!(1),
        }
        reject(&client, bad).await;
        assert_eq!(call(&client, "list_documents", json!({})).await, before);
    }
    // Importing original sources and the independently authored fixture target
    // supplies immutable document handles, not physical state from the report.
    let imported = call(
        &client,
        "import_document",
        json!({"text":include_str!("../../../../../fixtures/recombination-bp-demo.gb")}),
    )
    .await;
    let documents = imported["documents"].as_array().unwrap();
    let doc = |name: &str, length: usize| {
        let document = documents
            .iter()
            .find(|document| {
                document["name"]
                    .as_str()
                    .is_some_and(|label| label.split_whitespace().next() == Some(name))
            })
            .expect("independently named fixture document");
        assert_eq!(document["length"], length);
        json!({"id":document["id"],"revision":document["revision"]})
    };
    let proposed = call(
        &client,
        "propose_plan",
        json!({
            "name": "Independent physical Gateway proposal",
            "standard": null,
            "target": doc("BP_target",2553),
            "inputs": [
                {"id": "insert", "document": doc("BP_insert",59)},
                {"id": "donor", "document": doc("BP_donor",4761)}
            ],
            "steps": [{"PhysicalRecombine": {
                "sources": [
                    {"role": "insert", "source": {"Input": "insert"}},
                    {"role": "donor", "source": {"Input": "donor"}}
                ],
                "request": request
            }}]
        }),
    )
    .await;
    let checked = call(
        &client,
        "verify_plan",
        json!({"plan_revision":proposed["plan_revision"]}),
    )
    .await;
    assert_eq!(checked["status"], "ConsistentUnderAssumptions", "{checked}");
    let evidence: verification::evidence::VerificationReport =
        serde_json::from_value(artifact(&client, &checked["artifact_id"]).await).unwrap();
    assert_eq!(evidence.status, Status::ConsistentUnderAssumptions);
    let actual_exchange = evidence
        .step_reports
        .iter()
        .find_map(|step| step.physical_recombination())
        .unwrap();
    assert_eq!(actual_exchange.sources.len(), retained.report.sources.len());
    for (actual, inspected) in actual_exchange.sources.iter().zip(&retained.report.sources) {
        assert_eq!(actual.role, inspected.role);
        assert_eq!(actual.reference_revision, inspected.reference_revision);
        assert_eq!(
            actual.state_revision, inspected.state_revision,
            "None generation must retain the same unknown state as the actual no-prefix plan"
        );
    }
    let actual = evidence.final_product().unwrap().sequence.as_str();
    assert!(
        format!("{actual}{actual}").contains(
            workspace.revisions[&workspace.documents[2].head]
                .sequence
                .as_str()
        )
    );
    assert_eq!(
        evidence
            .step_reports
            .iter()
            .filter(|s| s.physical_recombination().is_some())
            .count(),
        1
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

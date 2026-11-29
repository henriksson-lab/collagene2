//! Actual memory-only SDK graph-handle -> Derived -> PCR/digest flow.
#[path = "../../../../core/tests/common/topo_component.rs"]
mod literal;
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    cloning::{
        restriction::{catalog, inspection::InspectionOptions},
        topo::{self, graph_history as graph, physical as p},
    },
    documents::workspace,
    material::{derivation, run::MaterialSelection},
    sequence::analysis::Primer,
};
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn call(client: &Client, name: &str, arguments: Value) -> Value {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(arguments.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(result.is_error, Some(true), "{name}: {:?}", result.content);
    result.structured_content.unwrap()
}
async fn reject(client: &Client, arguments: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new("material_derivation")
                .with_arguments(arguments.as_object().unwrap().clone()),
        )
        .await;
    assert!(result.is_err() || result.unwrap().is_error == Some(true));
}
async fn artifact(client: &Client, id: &Value) -> (String, String) {
    let mut text = String::new();
    let mut start = 0u64;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(page["text"].as_str().unwrap());
        if page["done"] == true {
            return (text, page["encoding"].as_str().unwrap().into());
        }
        start = page["next_start"].as_u64().unwrap();
    }
}
fn reference(result: &Value) -> Value {
    json!({"id":result["workspace"]["id"],"revision":result["workspace"]["revision"]})
}
#[tokio::test]
async fn sdk_saved_graph_handle_creates_derived_source_without_report_hydration_or_source_retarget()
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
    let (original, graph, _) = literal::fixture();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&original).unwrap())}),
    )
    .await;
    let input = reference(&imported);
    let inspected = call(
        &client,
        "topo_graph",
        json!({"workspace":input,"task":{"Inspect":{"selection":graph}}}),
    )
    .await;
    let (text, encoding) = artifact(&client, &inspected["artifact_id"]).await;
    assert_eq!(encoding, "utf-8");
    let inspection: graph::Inspection = serde_json::from_str(&text).unwrap();
    let map = inspection.report.preparation.maps.iter().find(|map| matches!(&map.origin, topo::Origin::ReferenceCorrespondence(interval) if interval.source_role == "chosen-top")).unwrap();
    let seed = p::Call {
        strand: map.strand,
        index: map.strand_start,
    };
    let component = inspection
        .report
        .physical
        .product
        .components
        .iter()
        .position(|component| {
            component.chains.iter().any(|chain| {
                inspection.report.physical.product.chains[*chain]
                    .sources
                    .iter()
                    .any(|range| {
                        range.source_strand == seed.strand
                            && range.start <= seed.index
                            && seed.index < range.end
                    })
            })
        })
        .unwrap();
    let selection = p::projection::Selection {
        source_batch_revision: inspection.report.physical.batch_revision.clone(),
        component,
        reference_seed: seed,
    };
    let request = json!({"sources":[],"derivation":{"TopoGraphComponent":{"graph":graph,"selection":selection,"options":p::projection::Options::default()}},"name":"Explicit chosen graph source","save_primers":false});
    let mut stale = request.clone();
    stale["derivation"]["TopoGraphComponent"]["graph"]["state_revision"] = json!("0".repeat(64));
    reject(
        &client,
        json!({"workspace":input,"task":{"Install":{"request":stale}}}),
    )
    .await;
    let mut forged = request.clone();
    forged["derivation"]["TopoGraphComponent"]["graph"] =
        serde_json::to_value(&inspection.report).unwrap();
    reject(
        &client,
        json!({"workspace":input,"task":{"Install":{"request":forged}}}),
    )
    .await;
    let mut other_component = request.clone();
    let other = (0..inspection.report.physical.product.components.len())
        .find(|index| *index != component)
        .unwrap();
    other_component["derivation"]["TopoGraphComponent"]["selection"]["component"] = json!(other);
    reject(
        &client,
        json!({"workspace":input,"task":{"Install":{"request":other_component}}}),
    )
    .await;
    let installed = call(
        &client,
        "material_derivation",
        json!({"workspace":input,"task":{"Install":{"request":request}}}),
    )
    .await;
    assert_eq!(installed["source_workspace"], input);
    assert_eq!(installed["graph_component"]["graph"], json!(graph));
    let receipt: derivation::Receipt =
        serde_json::from_value(installed["receipt"].clone()).unwrap();
    assert!(
        receipt.sources.is_empty(),
        "the graph's own exact roots are not manufactured Template inputs"
    );
    let (archive, encoding) = artifact(&client, &installed["native_artifact_id"]).await;
    assert_eq!(encoding, "base64");
    let reopened = workspace::load_workspace(&STANDARD.decode(archive).unwrap()).unwrap();
    receipt.validate_archive(&reopened).unwrap();
    assert_eq!(reopened.documents.len(), original.documents.len() + 1);
    for old in &original.documents {
        assert!(reopened.documents.iter().any(|new| new.id == old.id
            && new.head == old.head
            && new.head_event == old.head_event));
    }
    let fresh = derivation::reconstruct(&reopened, &receipt.product).unwrap();
    assert_eq!(fresh.reference().sequence.as_str(), literal::DNA);
    assert!(
        fresh
            .reference()
            .features
            .iter()
            .any(|feature| feature.label() == "Selected annotation")
    );
    assert!(
        !fresh
            .reference()
            .features
            .iter()
            .any(|feature| feature.label() == "Unselected annotation")
    );
    let saved = reference(&installed);
    let origin = MaterialSelection::Derived(receipt.product.clone());
    let origin_inspection = call(
        &client,
        "inspect_material_origin",
        json!({"workspace":saved,"event":receipt.product,"selection":origin}),
    )
    .await;
    assert_eq!(origin_inspection["origin_available"], true);
    let pcr = call(&client, "material_derivation", json!({"workspace":saved,"task":{"PreviewPcr":{"template_strand":"Top","source":receipt.product,"origin":{"Saved":origin},"forward":Primer::new("F","ACGTTAGA","").unwrap(),"reverse":Primer::new("R","GCTAGCAT","").unwrap()}}})).await;
    assert_eq!(pcr["previews"].as_array().unwrap().len(), 1);
    assert_eq!(pcr["previews"][0]["reusable"], true);
    let catalog = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalog, &["ecorv".into()]).unwrap();
    let digest = call(&client, "material_derivation", json!({"workspace":saved,"task":{"PreviewDigest":{"source":receipt.product,"origin":{"Saved":origin},"selection":selection,"options":InspectionOptions::default()}}})).await;
    assert_eq!(digest["products_determined"], true);
    assert_eq!(digest["fragment_count"], 2);
    let unchanged = call(
        &client,
        "topo_graph",
        json!({"workspace":input,"task":{"List":{"offset":0,"limit":100}}}),
    )
    .await;
    assert_eq!(unchanged["total"], 1);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

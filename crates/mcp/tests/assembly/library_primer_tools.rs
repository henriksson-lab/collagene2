//! Real SDK lifecycle: owned native sessions, reviewed declarations, no release.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    cloning::overlap::extension::primers::Options,
    documents::workspace::{self, Workspace},
    material::lineage::EventBinding,
    planning::combinatorial::{self as design, batch, primer_proposals as native},
    verification::evidence::Status,
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Molecule, Topology};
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
async fn reject(client: &Client, name: &str, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(
        result.is_err() || result.unwrap().is_error == Some(true),
        "accepted invalid {name}"
    );
}
async fn evidence(client: &Client, id: &Value) -> Value {
    let (mut start, mut text) = (0, String::new());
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
fn fixture() -> (Workspace, Value) {
    let w = Workspace::from_documents(
        "SDK library proposal events",
        vec![
            Molecule::dna("SDK left", "CACGTTCGTAGGACCA", Topology::Linear).unwrap(),
            Molecule::dna(
                "SDK right",
                "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
                Topology::Linear,
            )
            .unwrap(),
        ],
        0,
    )
    .unwrap();
    let event = |i: usize| {
        let d = &w.documents[i];
        EventBinding {
            document_id: d.id.clone(),
            event_id: d.head_event.clone().unwrap(),
            revision: d.head.clone(),
        }
    };
    let bins=[("left-bin","left-choice",0,16),("right-bin","right-choice",1,40)].into_iter().map(|(bin,choice,i,end)|json!({
        "id":bin,"label":bin,"choices":[{"id":choice,"label":choice,"source":event(i),"anneal_bottom":null,
        "selector":{"ReferenceRange":{"start":0,"end":end,"reverse":false}},"preparation_reverse":false,"preparation":"WholeLinear","treatment":null,"generation":null}]
    })).collect::<Vec<_>>();
    let rows=[("row-a","CC"),("row-b","GG")].into_iter().map(|(id,insert)|json!({"Ready":{
        "id":id,"name":id,"standard":null,"choices":[{"bin_id":"left-bin","choice_id":"left-choice"},{"bin_id":"right-bin","choice_id":"right-choice"}],
        "target":{"OriginalRegions":{"junction_edits":[{"junction":0,"remove_left":0,"remove_right":0,"inserted":insert}],"substitutions":[],"edits":[]}},"overrides":null
    }})).collect::<Vec<_>>();
    let mut options = Options {
        homology_flank: 8,
        ..Default::default()
    };
    options.primer_options.min_length = 8;
    options.primer_options.max_length = 8;
    options.primer_options.criteria.min_gc_fraction = 0.;
    options.primer_options.criteria.max_gc_fraction = 1.;
    options.primer_options.criteria.max_tm_difference_c = 100.;
    options.primer_options.criteria.max_homopolymer = 200;
    options
        .primer_options
        .criteria
        .max_three_prime_complementarity = 200;
    let query = json!({"matrix":{"design":{"id":"sdk-library","name":"Independent SDK insertions","circular":false,"bins":bins,"material_bindings":[],"method":{"Overlap":{"overlaps":[8],"options":collagene_core::cloning::overlap::profiles::ProfileOptions::default(),"finishing":"ReferenceOnly"}}},"rows":rows},"options":options,"limits":native::Limits::default()});
    (w, query)
}

#[tokio::test]
async fn sdk_live_library_session_requires_complete_current_decisions_and_only_returns_matrix_edits()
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
    let tools = client.list_all_tools().await.unwrap();
    assert_eq!(tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    for name in [
        "begin_library_primer_proposals",
        "advance_library_primer_proposals",
        "inspect_library_primer_proposals",
        "apply_library_primer_proposals",
        "close_library_primer_proposals",
    ] {
        assert!(tools.iter().any(|tool| tool.name == name));
    }
    let (w, mut query) = fixture();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&w).unwrap())}),
    )
    .await;
    query["workspace"] =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let documents = call(&client, "list_documents", json!({})).await;
    let workspaces = call(&client, "list_workspaces", json!({})).await;
    let started = call(&client, "begin_library_primer_proposals", query.clone()).await;
    let session = started["session"].clone();
    assert_eq!(started["progress"]["next_index"], 0);
    reject(
        &client,
        "advance_library_primer_proposals",
        json!({"session":session,"index":1}),
    )
    .await;
    let mut decisions = vec![];
    let mut inspected = vec![];
    for index in 0..2 {
        let progress = call(
            &client,
            "advance_library_primer_proposals",
            json!({"session":session,"index":index}),
        )
        .await;
        assert_eq!(progress["progress"]["row"]["index"], index);
        let detail = call(
            &client,
            "inspect_library_primer_proposals",
            json!({"session":session,"index":index}),
        )
        .await;
        assert_eq!(detail["row"]["state"], "Proposed");
        decisions.push(json!({"construct_id":detail["row"]["construct_id"],"row_revision":detail["row"]["row_revision"],"action":if index==0 {json!({"Accept":{"acknowledge_incomplete":false}})}else{json!("Skip")}}));
        let full: native::Inspection =
            serde_json::from_value(evidence(&client, &detail["artifact_id"]).await).unwrap();
        full.validate_binding(session["context_revision"].as_str().unwrap())
            .unwrap();
        inspected.push(full);
    }
    assert_eq!(
        inspected[0].proposal.as_ref().unwrap().tails[0].outgoing_insert,
        "CC"
    );
    assert_eq!(
        inspected[1].proposal.as_ref().unwrap().tails[0].outgoing_insert,
        "GG"
    );
    reject(
        &client,
        "apply_library_primer_proposals",
        json!({"session":session,"current":query,"decisions":[decisions[0]]}),
    )
    .await;
    for changed in ["target", "order", "treatment", "source"] {
        let mut current = query.clone();
        match changed {
            "target" => {
                current["matrix"]["rows"][0]["Ready"]["target"]["OriginalRegions"]["junction_edits"]
                    [0]["inserted"] = json!("TT")
            }
            "order" => current["matrix"]["rows"].as_array_mut().unwrap().swap(0, 1),
            "source" => {
                current["matrix"]["design"]["bins"][0]["choices"][0]["source"]["revision"] =
                    json!("0".repeat(64))
            }
            _ => {
                current["matrix"]["design"]["bins"][0]["choices"][0]["treatment"] =
                    json!("Phosphorylate")
            }
        }
        reject(
            &client,
            "apply_library_primer_proposals",
            json!({"session":session,"current":current,"decisions":decisions}),
        )
        .await;
    }
    let applied = call(
        &client,
        "apply_library_primer_proposals",
        json!({"session":session,"current":query,"decisions":decisions}),
    )
    .await;
    assert_eq!(applied["verified"], false);
    assert_eq!(applied["matrix"]["rows"][1], query["matrix"]["rows"][1]);
    let artifact: native::Applied =
        serde_json::from_value(evidence(&client, &applied["artifact_id"]).await).unwrap();
    artifact
        .validate_binding(session["context_revision"].as_str().unwrap())
        .unwrap();
    let batch::RowRequest::Ready(first) = &artifact.matrix.rows[0] else {
        panic!()
    };
    let checked = design::evaluate(artifact.matrix.design.as_ref().unwrap(), first, &w).unwrap();
    assert_eq!(
        checked.verification().status,
        Status::ConsistentUnderAssumptions
    );
    assert_eq!(
        checked
            .verification()
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        "CACGTTCGTAGGACCA CC AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA".replace(' ', "")
    );
    assert_eq!(call(&client, "list_documents", json!({})).await, documents);
    assert_eq!(
        call(&client, "list_workspaces", json!({})).await,
        workspaces
    );
    call(
        &client,
        "close_library_primer_proposals",
        json!({"session":session}),
    )
    .await;
    reject(
        &client,
        "advance_library_primer_proposals",
        json!({"session":session,"index":0}),
    )
    .await;
    reject(
        &client,
        "inspect_library_primer_proposals",
        json!({"session":session,"index":0}),
    )
    .await;
    reject(
        &client,
        "apply_library_primer_proposals",
        json!({"session":session,"current":query,"decisions":decisions}),
    )
    .await;
    // Closing releases the default report reservation; another session can start
    // in the same bounded MCP store without publishing a replacement workspace.
    let next = call(&client, "begin_library_primer_proposals", query).await;
    assert_ne!(next["session"]["id"], session["id"]);
    call(
        &client,
        "close_library_primer_proposals",
        json!({"session":next["session"]}),
    )
    .await;
    drop(client);
    server.abort();
}

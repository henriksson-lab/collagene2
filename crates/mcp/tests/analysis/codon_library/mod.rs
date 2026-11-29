use collagene_core::{
    formats::oligos::{OligoImportOptions, OligoPurpose},
    sequence::codon_library as native,
};
use collagene_mcp::server::CollageneServer;
use collagene_model::Location;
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
fn request(revision: &str, scheme: native::Scheme, sites: usize) -> native::Request {
    native::Request {
        source_revision: revision.into(),
        genetic_code: 1,
        coding: Location::range(0, sites * 3),
        frame: 0,
        positions: (0..sites)
            .map(|codon_index| native::Position {
                codon_index,
                target_residues: "ACDEFGHIKLMNPQRSTVWY".into(),
                scheme: scheme.clone(),
            })
            .collect(),
        oligo_window: native::Window {
            start: 0,
            end: sites * 3,
            reverse: false,
        },
        limits: native::Limits::default(),
    }
}
fn query(document: Value, request: native::Request) -> Value {
    json!({"document":document,"request":request,"position_start":0,"max_positions":5,"alternative_start":0,"max_alternatives":3,"oligo_start":0,"max_oligos":10,"oligo_format":"Csv"})
}
#[tokio::test]
async fn codon_library_sdk_exports_real_mixtures_without_primer_or_material_promotion() {
    let (client, server) = setup().await;
    let imported = call(
        &client,
        "import_document",
        json!({"text":">explicit coding source\nGCT\n"}),
    )
    .await;
    let row = &imported["documents"][0];
    let document = json!({"id":row["id"],"revision":row["revision"]});
    let before = call(&client, "export_document", document.clone()).await;
    let args = query(
        document.clone(),
        request(
            row["revision"].as_str().unwrap(),
            native::Scheme::TwentyTwoC,
            1,
        ),
    );
    let result = call(&client, "design_codon_library", args.clone()).await;
    assert_eq!(result["totals"]["distinct_dna"], "22");
    assert_eq!(result["totals"]["selected_stop_containing_dna"], "0");
    assert_eq!(result["mutation"], "none");
    assert_eq!(result["oligo_purpose"], "SequenceDesign");
    let report: native::Report =
        serde_json::from_str(&text(&client, &result["artifact_id"]).await).unwrap();
    report
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(report.positions[0].patterns, vec!["NDT", "VHG", "TGG"]);
    assert_eq!(
        report.positions[0]
            .source_calls
            .iter()
            .map(|call| call.position)
            .collect::<Vec<_>>(),
        vec![0, 1, 2]
    );
    assert_eq!(report.positions[0].alternatives_examined, 3375);
    let csv = text(&client, &result["oligo_artifact_id"]).await;
    let options = OligoImportOptions {
        purpose: OligoPurpose::SequenceDesign,
        ..Default::default()
    };
    let collection = call(
        &client,
        "import_oligos",
        json!({"text":csv,"options":options,"selection":[]}),
    )
    .await;
    assert_eq!(collection["purpose"], "SequenceDesign");
    assert_eq!(collection["row_count"], 3);
    assert!(collection["documents"].as_array().unwrap().is_empty());
    assert!(
        collection["rows"]
            .as_array()
            .unwrap()
            .iter()
            .all(|row| row["primer_fields_available"] == false)
    );
    reject(
        &client,
        "import_oligos",
        json!({"text":csv,"options":options,"selection":[0]}),
    )
    .await;
    let mut stale = args.clone();
    stale["request"]["source_revision"] = json!("0".repeat(64));
    reject(&client, "design_codon_library", stale).await;
    let mut missed = args;
    missed["request"]["oligo_window"]["start"] = json!(1);
    reject(&client, "design_codon_library", missed).await;
    assert_eq!(call(&client, "export_document", document).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}
#[tokio::test]
async fn twenty_site_sdk_counts_are_exact_decimal_strings_and_pages_are_bounded() {
    let (client, server) = setup().await;
    let imported = call(
        &client,
        "import_document",
        json!({"text":format!(">twenty positions\n{}\n","GCT".repeat(20))}),
    )
    .await;
    let row = &imported["documents"][0];
    let document = json!({"id":row["id"],"revision":row["revision"]});
    let mut args = query(
        document,
        request(
            row["revision"].as_str().unwrap(),
            native::Scheme::Explicit {
                patterns: vec!["NNN".into()],
            },
            20,
        ),
    );
    args["max_positions"] = json!(2);
    args["max_alternatives"] = json!(1);
    let result = call(&client, "design_codon_library", args.clone()).await;
    assert_eq!(
        result["totals"]["distinct_dna"],
        "1329227995784915872903807060280344576"
    );
    assert_eq!(result["position_count"], 20);
    assert_eq!(result["positions"].as_array().unwrap().len(), 2);
    assert_eq!(
        result["positions"][0]["alternatives"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_eq!(result["positions_done"], false);
    args["max_positions"] = json!(11);
    reject(&client, "design_codon_library", args).await;
    client.cancel().await.unwrap();
    server.await.unwrap();
}

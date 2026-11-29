use collagene_core::{
    formats::oligos::{self, OligoImportOptions, OligoPurpose},
    sequence::{
        crispr::{self, arrays as native, design_export::ExportFormat},
        template::GuideBinding,
    },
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

async fn imported(client: &Client, name: &str, dna: &str) -> Value {
    let result = call(
        client,
        "import_document",
        json!({"text":format!(">{name}\n{dna}\n")}),
    )
    .await;
    json!({"id":result["documents"][0]["id"],"revision":result["documents"][0]["revision"]})
}
async fn selected(
    client: &Client,
    source: &Value,
    options: crispr::GuideOptions,
    first: usize,
) -> GuideBinding {
    let result = call(
        client,
        "design_crispr_guides",
        json!({"document":source,"options":options,"max_candidates":25}),
    )
    .await;
    let report: crispr::GuideReport =
        serde_json::from_str(&text(client, &result["artifact_id"]).await).unwrap();
    let candidate = report
        .candidates
        .into_iter()
        .find(|candidate| !candidate.reverse && candidate.guide_positions[0] == first)
        .unwrap();
    GuideBinding { options, candidate }
}
fn occurrence(
    id: &str,
    source_id: &str,
    source: &Value,
    guide: GuideBinding,
) -> native::BoundGuide {
    native::BoundGuide {
        occurrence_id: id.into(),
        source_id: source_id.into(),
        source_revision: source["revision"].as_str().unwrap().into(),
        guide,
    }
}
fn query(sources: Value, request: native::Request, format: ExportFormat) -> Value {
    json!({"sources":sources,"request":request,"row_start":0,"max_rows":1,"component_start":0,"max_components":1,"format":format})
}
#[tokio::test]
async fn array_sdk_preserves_ordered_duplicates_and_exports_rna_and_sequence_design_tables() {
    let (client, server) = setup().await;
    let source = imported(&client, "array source", "TTTAACGTACGTACGTACGTACGTACG").await;
    let before = call(&client, "export_document", source.clone()).await;
    let discovered = call(&client, "list_crispr_array_profiles", json!({})).await;
    let profile: native::Profile =
        serde_json::from_value(discovered["profiles"][0].clone()).unwrap();
    assert_eq!(profile.repeat_rna, "AAUUUCUACUCUUGUAGAU");
    assert_eq!(profile.spacer_length, 23);
    let guide = selected(
        &client,
        &source,
        crispr::GuideOptions {
            profile: crispr::cas12a(),
            ..Default::default()
        },
        4,
    )
    .await;
    let request = native::Request {
        profile: profile.pin,
        guides: vec![
            occurrence("first", "source", &source, guide.clone()),
            occurrence("same-again", "source", &source, guide),
        ],
        limits: native::Limits::default(),
    };
    let args = query(
        json!([{"id":"source","document":source}]),
        request,
        ExportFormat::RnaFasta,
    );
    let result = call(&client, "design_crispr_array", args.clone()).await;
    assert_eq!(result["total_rows"], 2);
    assert_eq!(result["next_row_start"], 1);
    assert_eq!(result["rows_done"], false);
    assert_eq!(result["total_components"], 4);
    assert_eq!(result["components_done"], false);
    assert_eq!(result["constructable_sequence"], true);
    assert_eq!(result["physical_product_created"], false);
    assert_eq!(result["mutation"], "none");
    let report: native::Report =
        serde_json::from_str(&text(&client, &result["artifact_id"]).await).unwrap();
    report
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    let expected = "AAUUUCUACUCUUGUAGAUACGUACGUACGUACGUACGUACG".repeat(2);
    assert_eq!(report.output.as_ref().unwrap().rna, expected);
    assert_eq!(report.rows[1].occurrence_id, "same-again");
    let fasta = String::from_utf8(bytes(&client, &result["export_artifact_id"]).await).unwrap();
    assert!(fasta.contains(&expected));
    assert!(
        !fasta
            .lines()
            .filter(|line| !line.starts_with('>'))
            .collect::<String>()
            .contains('T')
    );
    let mut table_args = args.clone();
    table_args["format"] = json!(ExportFormat::Csv);
    let table_result = call(&client, "design_crispr_array", table_args).await;
    let table_text =
        String::from_utf8(bytes(&client, &table_result["export_artifact_id"]).await).unwrap();
    let table = oligos::import_oligos(
        &table_text,
        &OligoImportOptions {
            purpose: OligoPurpose::SequenceDesign,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(table.options.purpose, OligoPurpose::SequenceDesign);
    assert!(table.records.iter().all(|row| row.primer.is_none()));
    let mut stale = args.clone();
    stale["sources"][0]["document"]["revision"] = json!("0".repeat(64));
    reject(&client, "design_crispr_array", stale).await;
    let mut duplicate = args;
    duplicate["request"]["guides"][1]["occurrence_id"] = json!("first");
    reject(&client, "design_crispr_array", duplicate).await;
    assert_eq!(call(&client, "export_document", source).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}
#[tokio::test]
async fn array_sdk_keeps_unsupported_row_and_refuses_partial_sequence_export() {
    let (client, server) = setup().await;
    let a = imported(&client, "array source", "TTTAACGTACGTACGTACGTACGTACG").await;
    let b = imported(
        &client,
        "unsupported source",
        "ACGTACGTACGTACGTACGTTGGAACCGGTTAACC",
    )
    .await;
    let good = selected(
        &client,
        &a,
        crispr::GuideOptions {
            profile: crispr::cas12a(),
            ..Default::default()
        },
        4,
    )
    .await;
    let other = selected(&client, &b, crispr::GuideOptions::default(), 0).await;
    let uncertain = imported(&client, "uncertain source", "TTTANNNNNNNNNNNNNNNNNNNNNNN").await;
    let uncertain_guide = selected(
        &client,
        &uncertain,
        crispr::GuideOptions {
            profile: crispr::cas12a(),
            ..Default::default()
        },
        4,
    )
    .await;
    let profile = call(&client, "list_crispr_array_profiles", json!({})).await;
    let request = native::Request {
        profile: serde_json::from_value(profile["profiles"][0]["pin"].clone()).unwrap(),
        guides: vec![
            occurrence("ready", "a", &a, good),
            occurrence("unsupported", "b", &b, other),
            occurrence("uncertain", "n", &uncertain, uncertain_guide),
        ],
        limits: native::Limits::default(),
    };
    let args = query(
        json!([{"id":"a","document":a},{"id":"b","document":b},{"id":"n","document":uncertain}]),
        request,
        ExportFormat::Json,
    );
    let result = call(&client, "design_crispr_array", args.clone()).await;
    assert_eq!(result["constructable_sequence"], false);
    assert_eq!(result["total_rows"], 3);
    assert_eq!(result["total_components"], 0);
    let report: native::Report =
        serde_json::from_str(&text(&client, &result["artifact_id"]).await).unwrap();
    assert!(report.output.is_none());
    assert_eq!(report.rows[1].index, 1);
    assert_eq!(report.rows[1].state, native::State::Unsupported);
    assert_eq!(report.rows[2].index, 2);
    assert_eq!(report.rows[2].state, native::State::Unresolved);
    let mut next = args.clone();
    next["row_start"] = json!(1);
    let second = call(&client, "design_crispr_array", next).await;
    assert_eq!(second["rows"][0]["occurrence_id"], "unsupported");
    let mut sequence = args;
    sequence["format"] = json!(ExportFormat::RnaFasta);
    reject(&client, "design_crispr_array", sequence).await;
    client.cancel().await.unwrap();
    server.await.unwrap();
}

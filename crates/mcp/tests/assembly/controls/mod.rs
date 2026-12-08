//! Real SDK Inspect → complete artifact → selected source GenBank export.
//! No browser, HTTP or scientific process; expected PCR calls are independently literal.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    chemistry::Strand,
    documents::transfer,
    formats::sequence,
    planning::{
        controls as native,
        plan::{Operation, Source},
    },
    sequence::analysis::Primer,
};
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
const TEMPLATE: &str = "ACGTTGCAAGTCGATCGTACCTGA";
const INTERMEDIATE: &str = "GGGACGTTGCAAGTCGATCGTACCTGA";
const INTENDED: &str = "CCCGGGACGTTGCAAGTCGATCGTACCTGA";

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
async fn artifact(client: &Client, id: &Value) -> (String, String) {
    let mut text = String::new();
    let mut start = 0;
    let mut encoding = None;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        let current = page["encoding"].as_str().unwrap().to_owned();
        if let Some(expected) = &encoding {
            assert_eq!(expected, &current);
        }
        encoding = Some(current);
        text.push_str(page["text"].as_str().unwrap());
        assert!(text.len() <= 16 * 1024 * 1024);
        if page["done"] == true {
            return (encoding.unwrap(), text);
        }
        let next = page["next_start"].as_u64().unwrap();
        assert!(next > start);
        start = next;
    }
}
async fn rejects(client: &Client, args: Value) {
    match client
        .call_tool(
            CallToolRequestParams::new("propose_control_constructs")
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
    {
        Ok(reply) => assert_eq!(reply.is_error, Some(true)),
        Err(rmcp::service::ServiceError::McpError(error)) => assert_eq!(error.code.0, -32602),
        Err(error) => panic!("unexpected transport failure: {error}"),
    }
}

#[tokio::test]
async fn requested_control_sdk_retains_actual_intermediate_and_exports_only_selected_source_without_mutation()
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
    let imported = call(
        &client,
        "import_document",
        json!({"text":format!(">template\n{TEMPLATE}\n>independent_target\n{INTENDED}\n")}),
    )
    .await;
    let document = |name: &str| {
        let row = imported["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|row| row["name"] == name)
            .unwrap();
        json!({"id":row["id"],"revision":row["revision"]})
    };
    let pcr = |template, annealing: &str, tail: &str| Operation::Pcr {
        binding: None,
        template,
        forward: Primer::new("forward", annealing, tail).unwrap(),
        reverse: Primer::new("reverse", "TCAGGTACGATC", "").unwrap(),
        template_strand: Strand::Top,
        parental_template_treatment: None,
    };
    let saved = call(&client, "propose_plan", json!({
        "name":"Two literal tailed PCR rounds", "standard":null,
        "target":document("independent_target"),
        "inputs":[{"id":"template","document":document("template")}],
        "steps":[pcr(Source::Input("template".into()),"ACGTTGCAAGTC","GGG"),pcr(Source::Step(0),"GGGACGTTGCAAGTC","CCC")]
    })).await;
    let plan_ref = json!({"plan_revision":saved["plan_revision"]});
    let documents_before = call(&client, "list_documents", json!({})).await;
    let candidate_before = call(&client, "export_candidate", plan_ref.clone()).await;
    let (encoding, candidate_bytes) = artifact(&client, &candidate_before["artifact_id"]).await;
    assert_eq!(encoding, "base64");
    let candidate = transfer::load_candidate(&STANDARD.decode(&candidate_bytes).unwrap()).unwrap();
    assert_eq!(candidate.plan_revision, saved["plan_revision"]);
    assert_eq!(candidate.plan.steps.len(), 2);
    let row = |id: &str, purpose| native::Comparison {
        id: id.into(),
        purpose,
    };
    let request = native::Request {
        expected_plan_revision: candidate.plan_revision.clone(),
        comparisons: vec![
            row(
                "original",
                native::Purpose::UnmodifiedPcrTemplate { step_index: 0 },
            ),
            row(
                "intermediate",
                native::Purpose::UnmodifiedPcrTemplate { step_index: 1 },
            ),
            row(
                "background-same-input",
                native::Purpose::AssemblyInputBackground {
                    input_id: "template".into(),
                },
            ),
            row(
                "same-reference",
                native::Purpose::DeclaredReference {
                    source: Source::Step(1),
                    rationale: "Explicit reference comparison; no phenotype claim".into(),
                },
            ),
            row(
                "unavailable-reference",
                native::Purpose::DeclaredReference {
                    source: Source::Step(99),
                    rationale: "Explicit absent product, not an invented comparator".into(),
                },
            ),
        ],
    };
    let summary = call(
        &client,
        "propose_control_constructs",
        json!({"plan":plan_ref,"action":{"Inspect":{"request":request}}}),
    )
    .await;
    let (encoding, report_text) = artifact(&client, &summary["artifact_id"]).await;
    assert_eq!(encoding, "utf-8");
    let report: native::Report = serde_json::from_str(&report_text).unwrap();
    report
        .validate_binding(summary["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(report.plan_revision, candidate.plan_revision);
    assert_eq!(report.request, request);
    assert_eq!(
        report.target_revision,
        document("independent_target")["revision"]
    );
    assert_eq!(report.controls.len(), 2);
    assert_eq!(report.controls[0].source, Source::Input("template".into()));
    assert_eq!(report.controls[0].molecule.sequence.as_str(), TEMPLATE);
    assert_eq!(
        report.controls[0].comparison_ids,
        ["original", "background-same-input"]
    );
    assert_eq!(report.controls[1].source, Source::Step(0));
    assert_eq!(report.controls[1].molecule.sequence.as_str(), INTERMEDIATE);
    assert!(matches!(
        &report.outcomes[3].outcome,
        native::Outcome::EquivalentReference {
            source: Source::Step(1)
        }
    ));
    assert!(matches!(
        &report.outcomes[4].outcome,
        native::Outcome::Unavailable { .. }
    ));
    let export_request = native::export::Request {
        expected_report_revision: report.report_revision.clone(),
        selection: native::export::Selection::ControlSequence {
            control_id: report.controls[1].id.clone(),
            format: native::export::SequenceFormat::Genbank,
        },
    };
    let exported = call(
        &client,
        "propose_control_constructs",
        json!({"plan":plan_ref,"action":{"Export":{"proposal":request,"request":export_request}}}),
    )
    .await;
    assert_eq!(exported["report_revision"], report.report_revision);
    assert_eq!(
        exported["context_revision"],
        export_request
            .revision(
                &candidate,
                &{
                    // Independent expected reference, imported by the SAME canonical file owner.
                    sequence::import_text(&format!(
                        ">template\n{TEMPLATE}\n>independent_target\n{INTENDED}\n"
                    ))
                    .unwrap()
                    .molecules
                    .remove(1)
                },
                &request
            )
            .unwrap()
    );
    let (encoding, genbank) = artifact(&client, &exported["artifact_id"]).await;
    assert_eq!(encoding, "base64");
    let bytes = STANDARD.decode(genbank).unwrap();
    let text = std::str::from_utf8(&bytes).unwrap();
    assert!(text.starts_with("LOCUS"));
    let decoded = sequence::import_text(text).unwrap();
    assert_eq!(decoded.molecules.len(), 1);
    assert_eq!(decoded.molecules[0].sequence.as_str(), INTERMEDIATE);
    assert_ne!(decoded.molecules[0].sequence.as_str(), TEMPLATE);
    assert_ne!(decoded.molecules[0].sequence.as_str(), INTENDED);
    let mut stale = request.clone();
    stale.expected_plan_revision = "0".repeat(64);
    rejects(
        &client,
        json!({"plan":plan_ref,"action":{"Inspect":{"request":stale}}}),
    )
    .await;
    let mut wrong_report = export_request;
    wrong_report.expected_report_revision = "0".repeat(64);
    rejects(
        &client,
        json!({"plan":plan_ref,"action":{"Export":{"proposal":request,"request":wrong_report}}}),
    )
    .await;
    assert_eq!(
        call(&client, "list_documents", json!({})).await,
        documents_before
    );
    let candidate_after = call(&client, "export_candidate", plan_ref).await;
    assert_eq!(
        candidate_before["artifact_id"],
        candidate_after["artifact_id"]
    );
    assert_eq!(
        artifact(&client, &candidate_after["artifact_id"]).await.1,
        candidate_bytes
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

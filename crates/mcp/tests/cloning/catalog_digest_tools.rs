//! Actual SDK lookup/evidence and complete catalog-bound inspection artifacts.
use collagene_core::{
    cloning::restriction::{catalog::*, inspection::InspectionOptions},
    formats::sequence as formats,
};
use collagene_mcp::server::CollageneServer;
use collagene_mcp::tools::cloning::RestrictionInspectionEvidence;
use rmcp::{
    RoleClient, ServiceExt,
    model::{CallToolRequestParams, ReadResourceRequestParams},
    service::RunningService,
};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn setup() -> (Client, tokio::task::JoinHandle<()>) {
    let (a, b) = tokio::io::duplex(65536);
    let s = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    (().serve(b).await.unwrap(), s)
}
async fn call(c: &Client, name: &str, args: Value) -> Value {
    let r = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(r.is_error, Some(true), "{name}: {:?}", r.content);
    r.structured_content.unwrap()
}
async fn reject(c: &Client, name: &str, args: Value) {
    let r = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(r.is_err() || r.unwrap().is_error == Some(true));
}
async fn artifact(c: &Client, id: &Value) -> Value {
    let mut text = String::new();
    let mut start = 0;
    loop {
        let p = call(
            c,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":1024}),
        )
        .await;
        text.push_str(p["text"].as_str().unwrap());
        if p["done"] == true {
            break;
        }
        start = p["next_start"].as_u64().unwrap();
    }
    serde_json::from_str(&text).unwrap()
}
async fn import(c: &Client, name: &str, dna: &str) -> Value {
    let r = call(
        c,
        "import_document",
        json!({"text":format!(">{name}\n{dna}\n")}),
    )
    .await;
    json!({"id":r["documents"][0]["id"],"revision":r["documents"][0]["revision"]})
}

#[tokio::test]
async fn reaction_conditions_preserve_formulation_differences_unknowns_and_exact_bindings() {
    use collagene_core::cloning::restriction::conditions::{ConditionsReport, ReactionConditions};
    let (client, service) = setup().await;
    let source = import(&client, "unchanged source", "AAGAATTCTT").await;
    let before = call(&client, "list_documents", json!({})).await;
    let catalog = builtin_catalog().unwrap();
    let selection = select(&catalog, &["ecori".into()]).unwrap();
    let options = json!({
        "schema_version":2,
        "setup":null,
        "formulations":[{"enzyme_id":"ecori","formulation_id":"neb-r0101"}],
        "buffer":"rCutSmart","temperature_milli_c":37000,
        "incubation_minutes":60,"minimum_activity_percent":75,
        "activity_context":"NEB unit-assay relative activity",
        "temperature_context":"vendor recommended incubation"
    });
    let arguments = json!({"selection":selection,"options":options});
    let ordinary = call(&client, "assess_restriction_conditions", arguments.clone()).await;
    assert_eq!(ordinary["sequence_assessed"], false);
    assert_eq!(ordinary["experimental_success_established"], false);
    let full = artifact(&client, &ordinary["artifact_id"]).await;
    assert_eq!(full["documentary_status"], "BelowThreshold");
    let report: ConditionsReport = serde_json::from_value(full.clone()).unwrap();
    let declared: ReactionConditions = serde_json::from_value(options.clone()).unwrap();
    report
        .validate_for(&catalog, &selection, &declared)
        .unwrap();
    report
        .validate_binding(ordinary["revision"].as_str().unwrap())
        .unwrap();
    assert!(
        full["sources"]
            .as_array()
            .unwrap()
            .iter()
            .any(|s| { s["url"].as_str().unwrap().starts_with("https://") })
    );
    assert!(full.to_string().contains("star activity"));
    let repeated = call(&client, "assess_restriction_conditions", arguments.clone()).await;
    assert_eq!(repeated["artifact_id"], ordinary["artifact_id"]);

    let mut high_fidelity = arguments.clone();
    high_fidelity["options"]["formulations"][0]["formulation_id"] = json!("neb-r3101");
    let hf = call(
        &client,
        "assess_restriction_conditions",
        high_fidelity.clone(),
    )
    .await;
    let hf_full = artifact(&client, &hf["artifact_id"]).await;
    assert_eq!(hf_full["documentary_status"], "Known");
    assert_ne!(hf["revision"], ordinary["revision"]);
    let hf_options: ReactionConditions =
        serde_json::from_value(high_fidelity["options"].clone()).unwrap();
    assert!(
        report
            .validate_for(&catalog, &selection, &hf_options)
            .is_err()
    );
    assert!(
        report
            .validate_binding(hf["revision"].as_str().unwrap())
            .is_err()
    );

    let mixed_selection = select(&catalog, &["ecori".into(), "bamhi".into()]).unwrap();
    let mut missing = high_fidelity.clone();
    missing["selection"] = json!(mixed_selection);
    missing["options"]["formulations"] = json!([
        {"enzyme_id":"ecori","formulation_id":"neb-r3101"},
        {"enzyme_id":"bamhi","formulation_id":null}
    ]);
    let mixed = call(&client, "assess_restriction_conditions", missing.clone()).await;
    let mixed_full = artifact(&client, &mixed["artifact_id"]).await;
    assert_eq!(mixed_full["documentary_status"], "Unknown");
    assert_eq!(mixed_full["formulations"][1]["formulation"], Value::Null);
    assert!(
        report
            .validate_for(&catalog, &mixed_selection, &declared)
            .is_err()
    );

    let mut context = arguments.clone();
    context["options"]["activity_context"] = json!("unrepresented assay");
    let changed_context = call(&client, "assess_restriction_conditions", context.clone()).await;
    assert_ne!(changed_context["revision"], ordinary["revision"]);
    let context_options: ReactionConditions =
        serde_json::from_value(context["options"].clone()).unwrap();
    assert!(
        report
            .validate_for(&catalog, &selection, &context_options)
            .is_err()
    );

    let mut stale = arguments.clone();
    stale["selection"]["catalog_content_hash"] = json!("0".repeat(64));
    reject(&client, "assess_restriction_conditions", stale).await;
    let mut forged_geometry = arguments.clone();
    forged_geometry["selection"]["enzymes"][0]["enzyme"]["mechanism"]["Deterministic"]["cuts"][0]
        ["Paired"]["top"] = json!(2);
    reject(&client, "assess_restriction_conditions", forged_geometry).await;
    let mut wrong_enzyme = arguments.clone();
    wrong_enzyme["options"]["formulations"][0]["formulation_id"] = json!("neb-r0141");
    reject(&client, "assess_restriction_conditions", wrong_enzyme).await;
    let mut unsupported = arguments.clone();
    unsupported["options"]["schema_version"] = json!(3);
    reject(&client, "assess_restriction_conditions", unsupported).await;
    let mut invented_field = arguments;
    invented_field["document"] = source;
    reject(&client, "assess_restriction_conditions", invented_field).await;

    let mut forged_report = full;
    forged_report["sources"][0]["url"] = json!("https://example.invalid/unreviewed");
    let forged: ConditionsReport = serde_json::from_value(forged_report).unwrap();
    assert!(
        forged
            .validate_for(&catalog, &selection, &declared)
            .is_err()
    );
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    service.await.unwrap();
}

#[tokio::test]
async fn catalog_discovery_is_versioned_and_assay_qualifiers_unknown_and_citations_are_preserved() {
    let (c, s) = setup().await;
    assert_eq!(
        c.list_tools(Default::default()).await.unwrap().tools.len(),
        collagene_mcp::CURRENT_TOOL_COUNT
    );
    let legacy = call(&c, "list_enzymes", json!({})).await;
    assert_eq!(legacy["enzymes"].as_array().unwrap().len(), 12);
    assert!(
        legacy["scope"]
            .as_str()
            .unwrap()
            .contains("nominal recognition and cleavage mechanisms only")
    );
    let first = call(&c, "lookup_enzyme_catalog", json!({"query":"","limit":1})).await;
    assert_eq!(first["enzymes"].as_array().unwrap().len(), 1);
    assert_eq!(first["done"], false);
    let next = call(
        &c,
        "lookup_enzyme_catalog",
        json!({"query":"","limit":1,"offset":1}),
    )
    .await;
    assert_ne!(first["enzymes"][0]["id"], next["enzymes"][0]["id"]);
    assert_eq!(first["catalog_content_hash"], next["catalog_content_hash"]);
    let enzyme = call(
        &c,
        "lookup_enzyme_catalog",
        json!({"query":"HaeIII","mode":"Enzyme"}),
    )
    .await;
    assert_eq!(enzyme["status"], "Unique");
    assert_eq!(enzyme["enzymes"][0]["id"], "haeiii");
    assert_eq!(enzyme["enzymes"][0]["recognition"], "GGCC");
    assert_eq!(
        enzyme["enzymes"][0]["mechanism"],
        json!({"Deterministic":{"cuts":[{"Paired":{"top":2,"bottom":2}}]}})
    );
    assert!(
        !enzyme["enzymes"][0]["citations"]
            .as_array()
            .unwrap()
            .is_empty()
    );
    let resources = c.list_all_resources().await.unwrap();
    let uri = first["catalog_resource_uri"].as_str().unwrap();
    let current = builtin_catalog().unwrap();
    assert_eq!(
        first["catalog_schema_version"],
        current.edition().schema_version
    );
    assert_eq!(
        uri,
        format!(
            "collagene://enzyme-catalog/v{}/{}/{}",
            current.edition().schema_version,
            current.edition().edition,
            current.content_hash()
        )
    );
    assert!(resources.iter().any(|r| r.uri == uri));
    let resource = c
        .read_resource(ReadResourceRequestParams::new(uri))
        .await
        .unwrap();
    let resource = serde_json::to_value(resource).unwrap();
    let payload: Value =
        serde_json::from_str(resource["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(
        payload["identity"]["catalog_content_hash"],
        first["catalog_content_hash"]
    );
    assert_eq!(
        payload["catalog"]["enzymes"].as_array().unwrap().len(),
        first["count"].as_u64().unwrap() as usize
    );
    assert!(
        c.read_resource(ReadResourceRequestParams::new(format!(
            "collagene://enzyme-catalog/v{}/latest",
            current.edition().schema_version
        )))
        .await
        .is_err()
    );
    let formulation = call(
        &c,
        "lookup_enzyme_catalog",
        json!({"query":"EcoRI-HF","mode":"Formulation"}),
    )
    .await;
    assert_eq!(formulation["formulations"][0]["enzyme"], "ecori");
    assert_eq!(formulation["formulations"][0]["id"], "neb-r3101");
    let known=call(&c,"resolve_enzyme_evidence",json!({"formulation":"neb-r3101","condition":{"kind":"buffer_activity","buffer":"NEBuffer r3.1","temperature_milli_c":37000}})).await;
    assert_eq!(known["formulation_id"], "neb-r3101");
    assert_eq!(known["enzyme_id"], "ecori");
    assert_eq!(known["resolution"]["status"], "Known");
    assert_eq!(
        known["resolution"]["value"],
        json!({"less_than_percent":10})
    );
    let evidence = &known["resolution"]["evidence"][0];
    assert_eq!(evidence["context"], "NEB unit-assay relative activity");
    assert!(
        evidence["qualifiers"][0]
            .as_str()
            .unwrap()
            .contains("not predicted digestion efficiency")
    );
    assert!(!evidence["citations"].as_array().unwrap().is_empty());
    assert!(
        known["sources"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v["url"].as_str().unwrap().starts_with("https://"))
    );
    let unknown=call(&c,"resolve_enzyme_evidence",json!({"formulation":"neb-r3101","condition":{"kind":"buffer_activity","buffer":"not-curated","temperature_milli_c":37000}})).await;
    assert_eq!(unknown["resolution"]["status"], "Unknown");
    assert!(unknown["resolution"].get("value").is_none());
    reject(&c,"lookup_enzyme_catalog",json!({"query":"EcoRI","catalog_pin":{"catalog_edition":first["catalog_edition"],"catalog_content_hash":"0".repeat(64)}})).await;
    reject(&c,"resolve_enzyme_evidence",json!({"formulation":"neb-r3101","condition":{"kind":"buffer_activity","buffer":"rCutSmart","temperature_milli_c":-1}})).await;
    c.cancel().await.unwrap();
    s.await.unwrap();
}
#[tokio::test]
async fn expanded_digest_publishes_one_exact_catalog_bound_artifact() {
    let (c, s) = setup().await;
    let d = import(&c, "source", "AAGGCCTT").await;
    let before = call(&c, "list_documents", json!({})).await;
    let args =
        json!({"document":d,"source_role":"source-event","enzymes":["HaeIII"],"max_fragments":1});
    let first = call(&c, "inspect_restriction", args.clone()).await;
    assert_eq!(first["scan_complete"], true);
    assert_eq!(first["products_determined"], true);
    assert_eq!(first["fragments"][0]["duplex"]["top_length"], 4);
    assert_eq!(first["site_count"], 1);
    assert_eq!(first["fragment_count"], 2);
    assert_eq!(first["catalog_pin"]["enzymes"][0]["id"], "haeiii");
    assert_ne!(first["catalog_batch_revision"], first["batch_revision"]);
    assert!(first.get("catalog_artifact_id").is_none());
    let full: RestrictionInspectionEvidence =
        serde_json::from_value(artifact(&c, &first["artifact_id"]).await).unwrap();
    let RestrictionInspectionEvidence::Original { inspection: pinned } = full else {
        panic!("ordinary inspection must retain its explicit source kind");
    };
    let (raw, bounded) = pinned.inspection.sites[0].cuts[0].require_pair().unwrap();
    assert_eq!((raw.top, raw.bottom), (4, 4));
    assert_eq!((bounded.top, bounded.bottom), (4, 4));
    assert_eq!(pinned.batch_revision, first["catalog_batch_revision"]);
    let catalog = builtin_catalog().unwrap();
    let selection = select(&catalog, &["haeiii".into()]).unwrap();
    let molecule = formats::import_text(">source\nAAGGCCTT\n")
        .unwrap()
        .molecules
        .remove(0);
    pinned
        .validate_bindings_for(
            &catalog,
            &selection,
            "source-event",
            &molecule,
            &InspectionOptions::default(),
        )
        .unwrap();
    let mut next = args.clone();
    next["fragment_start"] = json!(1);
    next["catalog_pin"] = first["catalog_pin"].clone();
    let next = call(&c, "inspect_restriction", next).await;
    assert_eq!(next["artifact_id"], first["artifact_id"]);
    assert_eq!(next["fragments"][0]["top_start"], 4);
    let mut stale = args.clone();
    stale["catalog_pin"] = first["catalog_pin"].clone();
    stale["catalog_pin"]["catalog_content_hash"] = json!("0".repeat(64));
    reject(&c, "inspect_restriction", stale).await;
    let mut forged = args.clone();
    forged["catalog_pin"] = first["catalog_pin"].clone();
    forged["catalog_pin"]["enzymes"][0]["enzyme"]["mechanism"]["Deterministic"]["cuts"][0]["Paired"]
        ["top"] = json!(1);
    reject(&c, "inspect_restriction", forged).await;
    reject(
        &c,
        "analyze_restriction",
        json!({"document":d,"enzyme":"HaeIII"}),
    )
    .await;
    assert_eq!(call(&c, "list_documents", json!({})).await, before);
    c.cancel().await.unwrap();
    s.await.unwrap();
}
#[tokio::test]
async fn single_catalog_artifact_refuses_full_session_without_partial_publication() {
    let (c, s) = setup().await;
    let d = import(&c, "capacity", "AAGGCCTT").await;
    let before = call(&c, "list_documents", json!({})).await;
    for work in 1..=128 {
        let mut o = collagene_core::chemistry::methylation::MethylationOptions::default();
        o.max_comparisons = work;
        call(&c, "assess_methylation", json!({"document":d,"options":o})).await;
    }
    let catalog = builtin_catalog().unwrap();
    let selection = select(&catalog, &["haeiii".into()]).unwrap();
    let molecule = formats::import_text(">capacity\nAAGGCCTT\n")
        .unwrap()
        .molecules
        .remove(0);
    let report = inspect(
        &catalog,
        &selection,
        "capacity-role",
        &molecule,
        &InspectionOptions::default(),
    )
    .unwrap();
    let evidence = RestrictionInspectionEvidence::Original { inspection: report };
    let artifact_id = blake3::hash(&serde_json::to_vec(&evidence).unwrap())
        .to_hex()
        .to_string();
    reject(
        &c,
        "inspect_restriction",
        json!({"document":d,"source_role":"capacity-role","enzymes":["haeiii"]}),
    )
    .await;
    reject(
        &c,
        "read_artifact",
        json!({"artifact_id":artifact_id,"start":0,"max_bytes":1024}),
    )
    .await;
    // Refusing one new item must not invalidate any already published item.
    let mut o = collagene_core::chemistry::methylation::MethylationOptions::default();
    o.max_comparisons = 128;
    call(&c, "assess_methylation", json!({"document":d,"options":o})).await;
    assert_eq!(call(&c, "list_documents", json!({})).await, before);
    c.cancel().await.unwrap();
    s.await.unwrap();
}

#[tokio::test]
async fn exact_setup_arithmetic_is_bound_to_formulation_and_never_summarized_as_star_safe() {
    use collagene_core::cloning::restriction::conditions::{self, setup};
    use collagene_core::output::quantities::units::{Mass, MassUnit, Rational, Volume, VolumeUnit};
    let (client, service) = setup().await;
    let catalogue = builtin_catalog().unwrap();
    let selection = select(&catalogue, &["sapi".into()]).unwrap();
    let volume = |n| Some(Volume::from_unit(Rational::integer(n), VolumeUnit::Microliter).unwrap());
    let options = conditions::ReactionConditions {
        schema_version: 2,
        formulations: vec![conditions::ChosenFormulation {
            enzyme_id: "sapi".into(),
            formulation_id: Some("neb-r0569".into()),
        }],
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37000,
        incubation_minutes: 120,
        minimum_activity_percent: 1,
        activity_context: Some("NEB unit-assay relative activity".into()),
        temperature_context: Some("vendor recommended incubation".into()),
        setup: Some(setup::Context {
            final_volume: volume(20),
            components_complete: true,
            substrate: Some(setup::Substrate {
                description: "Explicit lambda DNA aliquot".into(),
                mass: Some(Mass::from_unit(Rational::ONE, MassUnit::Microgram).unwrap()),
            }),
            components: vec![
                setup::Component {
                    id: "enzyme".into(),
                    label: "Explicit diluted enzyme stock".into(),
                    volume: volume(1),
                    glycerol_fraction: Some(Rational::new(1, 4).unwrap()),
                    enzyme: Some(setup::EnzymeStock {
                        enzyme_id: "sapi".into(),
                        formulation_id: "neb-r0569".into(),
                        units_per_microliter: Some(Rational::integer(10)),
                    }),
                },
                setup::Component {
                    id: "other".into(),
                    label: "All other declared mixture components".into(),
                    volume: volume(19),
                    glycerol_fraction: Some(Rational::ZERO),
                    enzyme: None,
                },
            ],
        }),
    };
    let response = call(
        &client,
        "assess_restriction_conditions",
        json!({"selection":selection,"options":options}),
    )
    .await;
    assert_eq!(response["sequence_assessed"], false);
    assert_eq!(response["experimental_success_established"], false);
    assert_eq!(response["setup"]["component_count"], 2);
    let full = artifact(&client, &response["artifact_id"]).await;
    let native: conditions::ConditionsReport = serde_json::from_value(full).unwrap();
    native
        .validate_for(&catalogue, &selection, &options)
        .unwrap();
    assert_eq!(
        native.setup.as_ref().unwrap().final_glycerol_fraction,
        Some(Rational::new(1, 80).unwrap())
    );
    assert_eq!(
        native.formulations[0].star_risk.status,
        conditions::EvidenceStatus::Unknown
    );
    assert_eq!(native.formulations[0].incubation_duration.warnings.len(), 1);
    assert_eq!(
        native.setup.as_ref().unwrap().enzymes[0].units_per_microgram,
        Some(Rational::integer(10))
    );
    let mut invalid = options;
    invalid.setup.as_mut().unwrap().components[0]
        .enzyme
        .as_mut()
        .unwrap()
        .formulation_id = "neb-r0101".into();
    reject(
        &client,
        "assess_restriction_conditions",
        json!({"selection":selection,"options":invalid}),
    )
    .await;
    client.cancel().await.unwrap();
    service.await.unwrap();
}

#[tokio::test]
async fn multi_enzyme_recommendations_publish_native_sequential_actions_without_mutating_sources() {
    use collagene_core::cloning::restriction::conditions::{self, ConditionsReport};
    let (client, service) = setup().await;
    let _ = import(&client, "retained reference", "AAGAATTCAACCCGGGTT").await;
    let before = call(&client, "list_documents", json!({})).await;
    let catalogue = builtin_catalog().unwrap();
    let selection = select(&catalogue, &["ecori".into(), "smai".into()]).unwrap();
    let options = conditions::ReactionConditions {
        schema_version: 2,
        formulations: vec![
            conditions::ChosenFormulation {
                enzyme_id: "ecori".into(),
                formulation_id: Some("neb-r0101".into()),
            },
            conditions::ChosenFormulation {
                enzyme_id: "smai".into(),
                formulation_id: Some("neb-r0141".into()),
            },
        ],
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37000,
        incubation_minutes: 60,
        minimum_activity_percent: 75,
        activity_context: Some("NEB unit-assay relative activity".into()),
        temperature_context: Some("vendor recommended incubation".into()),
        setup: None,
    };
    let result = call(
        &client,
        "assess_restriction_conditions",
        json!({"selection":selection,"options":options}),
    )
    .await;
    assert_eq!(result["simultaneous_option_count"], 0);
    assert!(result["sequential_alternative_count"].as_u64().unwrap() > 0);
    assert_eq!(result["sequential_search_exhaustive"], false);
    let full: ConditionsReport =
        serde_json::from_value(artifact(&client, &result["artifact_id"]).await).unwrap();
    full.validate_for(&catalogue, &selection, &options).unwrap();
    assert_eq!(
        result["recommendations"],
        serde_json::to_value(&full.recommendations).unwrap()
    );
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    service.abort();
}

#[tokio::test]
async fn staged_digest_sdk_reconstructs_simultaneous_and_carried_sequential_pools() {
    use collagene_core::cloning::restriction::stages;
    let (client, service) = setup().await;
    let source = import(
        &client,
        "independent two-site source",
        "AAAAGAATTCCCCCGGATCCAAAA",
    )
    .await;
    // Literal expected top interval [5,15) from independently specified EcoRI
    // and BamHI bonds. It is not copied from a reconstructed product.
    let target = import(&client, "required middle top strand", "AATTCCCCCG").await;
    let before = call(&client, "list_documents", json!({})).await;
    let catalog = builtin_catalog().unwrap();
    let ecori = select(&catalog, &["ecori".into()]).unwrap();
    let both = select(&catalog, &["ecori".into(), "bamhi".into()]).unwrap();
    let stage = |selection| stages::Stage {
        selection,
        conditions: None,
        after: Vec::new(),
    };
    let simultaneous = stages::Request {
        mode: stages::Mode::AssumedComplete,
        stages: vec![stage(both.clone())],
        selected_path: vec![1],
        limits: stages::Limits::default(),
    };
    let sequential = stages::Request {
        mode: stages::Mode::AssumedComplete,
        stages: vec![stage(ecori), stage(both)],
        selected_path: vec![1, 0],
        limits: stages::Limits::default(),
    };
    let proposal = |name: &str, request: &stages::Request| {
        json!({
            "name": name,
            "standard": null,
            "inputs": [{"id":"source","document":source}],
            "target": target,
            "steps": [{"StagedDigest":{"template":{"Input":"source"},"request":request}}]
        })
    };
    let tools = client.list_tools(Default::default()).await.unwrap().tools;
    let schema = serde_json::to_string(
        &tools
            .iter()
            .find(|tool| tool.name == "propose_plan")
            .unwrap()
            .input_schema,
    )
    .unwrap();
    assert!(schema.contains("\"StagedDigest\""));
    assert!(schema.contains("\"CleanupAndRebuffer\"") && schema.contains("\"HeatInactivate\""));
    for (name, request, expected_stages) in [
        ("one simultaneous stage", simultaneous, 1usize),
        ("sequential with carried EcoRI", sequential.clone(), 2usize),
    ] {
        let candidate = call(&client, "propose_plan", proposal(name, &request)).await;
        assert_eq!(candidate["verified"], false);
        let verified = call(
            &client,
            "verify_plan",
            json!({"plan_revision":candidate["plan_revision"]}),
        )
        .await;
        assert_eq!(verified["steps"][0]["product"]["length"], 10);
        assert_eq!(verified["staged_digest_count"], 1);
        let summary = &verified["staged_digests"][0];
        assert_eq!(summary["complete"], true);
        assert_eq!(summary["conditions_resolved"], false);
        assert_eq!(summary["final_fragment_count"], 3);
        assert_eq!(summary["assessed_stage_count"], expected_stages);
        assert_eq!(summary["selected_path"], json!(request.selected_path));
        let full = artifact(&client, &verified["artifact_id"]).await;
        let digest: stages::Report = serde_json::from_value(
            full["physical_processing_reports"][0]["evidence"]["StagedDigest"].clone(),
        )
        .unwrap();
        digest.validate_documentary().unwrap();
        let selected = digest.selected.unwrap();
        assert_eq!(
            digest.products[selected].state.duplex.top.as_str(),
            "AATTCCCCCG"
        );
        // Actual bottom interval [9,19), stored 5′→3′; the stagger means it
        // is deliberately not the reverse complement of the selected top.
        assert_eq!(
            digest.products[selected].state.duplex.bottom.as_str(),
            "GATCCGGGGG"
        );
        assert_eq!(
            digest
                .products
                .iter()
                .map(|product| product.state.duplex.top.len())
                .sum::<usize>(),
            24
        );
        assert_eq!(
            digest
                .products
                .iter()
                .map(|product| product.state.duplex.bottom.len())
                .sum::<usize>(),
            24
        );
        assert_eq!(
            digest.products[selected].fragment.path,
            request.selected_path
        );
        assert_eq!(
            digest.products.len(),
            3,
            "unselected DNA must remain in the pool"
        );
        if expected_stages == 2 {
            assert_eq!(summary["assessed_stages"][1]["incoming_fragment_count"], 2);
            assert_eq!(
                summary["assessed_stages"][1]["carried_enzyme_ids"],
                json!(["ecori"])
            );
            assert_eq!(
                summary["assessed_stages"][1]["added_enzyme_ids"],
                json!(["bamhi"])
            );
        }
    }
    let mut omitted = sequential;
    omitted.stages[1].selection = select(&catalog, &["bamhi".into()]).unwrap();
    let candidate = call(
        &client,
        "propose_plan",
        proposal("invalid carried-enzyme omission", &omitted),
    )
    .await;
    let verified = call(
        &client,
        "verify_plan",
        json!({"plan_revision":candidate["plan_revision"]}),
    )
    .await;
    // This program lacks an admitted enzyme-removal transition. The native
    // owner refuses unsupported processing; it does not assert a contradictory
    // physical result or infer that the carried enzyme disappeared.
    assert_eq!(verified["steps"][0]["product"], Value::Null);
    assert_eq!(verified["steps"][0]["state"], "Withheld");
    assert_eq!(verified["status"], "Incomplete");
    assert_eq!(verified["staged_digest_count"], 0);
    let withheld: collagene_core::verification::evidence::VerificationReport =
        serde_json::from_value(artifact(&client, &verified["artifact_id"]).await).unwrap();
    withheld.validate_documentary().unwrap();
    assert!(withheld.final_product().is_none());
    assert!(withheld.physical_processing_reports.is_empty());
    assert!(withheld.findings.iter().any(|finding| {
        finding.rule == collagene_core::verification::checks::RuleId::RestrictionProfile
            && finding.verdict == collagene_core::verification::checks::CheckVerdict::Indeterminate
            && finding.scope
                == collagene_core::verification::checks::CheckScope::Step { step_index: 0 }
    }));
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    service.await.unwrap();
}

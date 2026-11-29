//! Independent intended mutation targets precede all PCR/ligation reconstruction.
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
const SOURCE: &str = "AGTCCGATGCTACGTAGGACTTCAGACCTGTACGGATACCTTAGCGCA";
const REPLACED: &str = "AGTGGAGATGCTACGTAGGACTTCAGACCTGTACGGATACCTTAGCGCA";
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
    assert!(
        r.is_err() || r.unwrap().is_error == Some(true),
        "{name} unexpectedly accepted invalid input"
    );
}
async fn unverified(c: &Client, name: &str, args: Value) {
    if let Ok(r) = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
    {
        if r.is_error != Some(true) {
            let v = r.structured_content.unwrap();
            assert_ne!(
                v["computed_status"], "ConsistentUnderAssumptions",
                "reference-only intent became an original physical PCR substrate"
            );
        }
    }
}
async fn artifact(c: &Client, id: &Value) -> Value {
    let mut all = String::new();
    let mut start = 0;
    loop {
        let p = call(
            c,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        all.push_str(p["text"].as_str().unwrap());
        if p["done"] == true {
            break;
        }
        start = p["next_start"].as_u64().unwrap();
    }
    serde_json::from_str(&all).unwrap()
}
async fn source(c: &Client) -> Value {
    let gb = format!(
        "LOCUS       mutation_source           48 bp    DNA     circular\nDEFINITION  Immutable physical source.\nFEATURES             Location/Qualifiers\n     misc_feature    10..18\n                     /label=\"retained feature\"\nORIGIN\n        1 {SOURCE}\n//\n"
    );
    let imported = call(c, "import_document", json!({"text":gb})).await;
    let rows = imported["documents"].as_array().unwrap();
    assert_eq!(rows.len(), 1);
    json!({"id":rows[0]["id"],"revision":rows[0]["revision"]})
}
async fn sequence(c: &Client, document: &Value, end: usize) -> String {
    call(
        c,
        "read_sequence_region",
        json!({"document":document,"start":0,"end":end}),
    )
    .await["sequence"]
        .as_str()
        .unwrap()
        .into()
}
fn stale(r: &Value) -> Value {
    json!({"id":r["id"],"revision":"0".repeat(64)})
}
#[tokio::test]
async fn literal_replace_insert_delete_targets_are_source_bound_and_not_preparation_answers() {
    let (c, s) = setup().await;
    assert_eq!(
        c.list_tools(Default::default()).await.unwrap().tools.len(),
        collagene_mcp::CURRENT_TOOL_COUNT
    );
    let original = source(&c).await;
    let original_export = call(&c, "export_document", original.clone()).await;
    let cases = [
        (3, 5, "GGA", REPLACED, 2),
        (
            3,
            3,
            "GGA",
            "AGTGGACCGATGCTACGTAGGACTTCAGACCTGTACGGATACCTTAGCGCA",
            0,
        ),
        (
            3,
            5,
            "",
            "AGTGATGCTACGTAGGACTTCAGACCTGTACGGATACCTTAGCGCA",
            2,
        ),
    ];
    let mut first = None;
    for (start, end, inserted, literal, deleted) in cases {
        let request = json!({"name":"Explicit mutation intent","edit_start":start,"edit_end":end,"inserted":inserted});
        let args = json!({"document":original,"request":request});
        let built = call(&c, "build_mutation_intent", args.clone()).await;
        assert_eq!(built["state"], "intended-reference");
        assert_eq!(built["verified"], false);
        assert_eq!(built["preparation_simulated"], false);
        assert_eq!(built["document"], original);
        assert_eq!(built["request"], request);
        assert!(built.get("plan_revision").is_none());
        assert_eq!(built["deleted_length"], deleted);
        assert_eq!(built["source_origin_shift"], 0);
        assert_eq!(built["target"].as_object().unwrap().len(), 2);
        assert_eq!(sequence(&c, &built["target"], literal.len()).await, literal);
        let stored = artifact(&c, &built["artifact_id"]).await;
        assert_eq!(stored["document"], original);
        assert_eq!(stored["report"]["source_revision"], original["revision"]);
        assert_eq!(stored["report"]["request"], request);
        let again = call(&c, "build_mutation_intent", args).await;
        assert_eq!(again["target"], built["target"]);
        assert_eq!(again["artifact_id"], built["artifact_id"]);
        if first.is_none() {
            first = Some(built);
        }
    }
    assert_eq!(sequence(&c, &original, SOURCE.len()).await, SOURCE);
    assert_eq!(
        call(&c, "export_document", original.clone()).await,
        original_export
    );
    let first = first.unwrap();
    let renamed=call(&c,"build_mutation_intent",json!({"document":original,"request":{"name":"Another intent name","edit_start":3,"edit_end":5,"inserted":"GGA"}})).await;
    assert_ne!(first["context_revision"], renamed["context_revision"]);
    assert_eq!(
        sequence(&c, &renamed["target"], REPLACED.len()).await,
        REPLACED
    );
    for request in [
        json!({"name":"bad","edit_start":48,"edit_end":49,"inserted":"A"}),
        json!({"name":"bad","edit_start":5,"edit_end":3,"inserted":"A"}),
        json!({"name":"bad","edit_start":3,"edit_end":5,"inserted":"!"}),
    ] {
        reject(
            &c,
            "build_mutation_intent",
            json!({"document":original,"request":request}),
        )
        .await;
    }
    reject(&c,"build_mutation_intent",json!({"document":stale(&original),"request":{"name":"stale","edit_start":3,"edit_end":5,"inserted":"GGA"}})).await;
    c.cancel().await.unwrap();
    s.await.unwrap();
}
#[tokio::test]
async fn frozen_literal_intent_then_independent_inverse_pcr_and_wrong_target_check() {
    let (c, s) = setup().await;
    let original = source(&c).await;
    let request =
        json!({"name":"Reviewed substitution intent","edit_start":3,"edit_end":5,"inserted":"GGA"});
    let intent = call(
        &c,
        "build_mutation_intent",
        json!({"document":original,"request":request}),
    )
    .await;
    // Literal sequence asserted BEFORE invoking any preparation simulator.
    assert_eq!(
        sequence(&c, &intent["target"], REPLACED.len()).await,
        REPLACED
    );
    let options = json!({"edit_start":3,"edit_end":5,"inserted":"GGA","forward_length":8,"reverse_length":8,"reverse_tail_bases":0,"parental_template_treatment":null});
    let designed = call(
        &c,
        "design_inverse_pcr",
        json!({"document":original,"target":intent["target"],"origin":null,"origin_workspace":null,"options":options}),
    )
    .await;
    assert_eq!(designed["computed_status"], "ConsistentUnderAssumptions");
    assert_eq!(designed["source_revision"], original["revision"]);
    assert_eq!(designed["target_revision"], intent["target"]["revision"]);
    let checked = call(
        &c,
        "verify_plan",
        json!({"plan_revision":designed["plan_revision"]}),
    )
    .await;
    assert_eq!(checked["status"], "ConsistentUnderAssumptions");
    assert_eq!(checked["steps"].as_array().unwrap().len(), 3);
    let full = artifact(&c, &designed["artifact_id"]).await;
    assert_eq!(
        full["inverse_pcr"]["plan"]["steps"][1]["TreatEnds"]["treatment"],
        "Phosphorylate"
    );
    // A declared treatment is a separate assessment of the exact parent and
    // synthesized amplicon, not a fourth kind of purified product.
    // Exercise the same public discovery path available to an AI caller: no
    // Rust-only factory or reconstructed catalogue/schema pin in the fixture.
    let discovered = call(
        &c,
        "lookup_enzyme_catalog",
        json!({
            "query":"DpnI", "mode":"Enzyme", "catalog_pin":null
        }),
    )
    .await;
    let profiles = discovered["parental_template_treatment_profiles"]
        .as_array()
        .unwrap();
    assert_eq!(profiles.len(), 1);
    let profile = profiles[0].clone();
    assert_eq!(
        profile["selection"]["catalog_edition"],
        discovered["catalog_edition"]
    );
    assert_eq!(
        profile["selection"]["catalog_content_hash"],
        discovered["catalog_content_hash"]
    );
    assert_eq!(profile["selection"]["enzymes"][0]["requirement"], "DamN6A");
    assert_eq!(profile["formulation_id"], "neb-r0176");
    let formulation = call(
        &c,
        "lookup_enzyme_catalog",
        json!({
            "query":"neb-r0176", "mode":"Formulation", "catalog_pin":null
        }),
    )
    .await;
    assert_eq!(
        formulation["parental_template_treatment_profiles"],
        discovered["parental_template_treatment_profiles"]
    );
    let other = call(
        &c,
        "lookup_enzyme_catalog",
        json!({
            "query":"EcoRI", "mode":"Enzyme", "catalog_pin":null
        }),
    )
    .await;
    assert!(
        other["parental_template_treatment_profiles"]
            .as_array()
            .unwrap()
            .is_empty()
    );
    let mut treated_options = options.clone();
    treated_options["parental_template_treatment"] = json!({
        "treatment":{"profile":profile,"conditions":null},
        "original_generation":{"host":null,"dam":"FullyModified",
            "dcm":"Unmodified","cpg":"Unmodified"}
    });
    let treated = call(
        &c,
        "design_inverse_pcr",
        json!({
            "document":original,"target":intent["target"],"origin":null,
            "origin_workspace":null,"options":treated_options
        }),
    )
    .await;
    assert_ne!(treated["plan_revision"], designed["plan_revision"]);
    assert_eq!(
        treated["parental_template_reviews"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    let treated_full = artifact(&c, &treated["artifact_id"]).await;
    let plain_native: collagene_core::cloning::pcr::mutagenesis::InversePcrDesign =
        serde_json::from_value(full["inverse_pcr"].clone()).unwrap();
    let treated_native: collagene_core::cloning::pcr::mutagenesis::InversePcrDesign =
        serde_json::from_value(treated_full["inverse_pcr"].clone()).unwrap();
    treated_native
        .validate_binding(treated["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(treated_native.plan.steps.len(), 4);
    assert!(matches!(
        treated_native.plan.steps[0],
        collagene_core::planning::plan::Operation::DeclareSourceModifications { .. }
    ));
    let parent_review = treated_native
        .verification
        .step_reports
        .iter()
        .find_map(|step| step.parental_template_review())
        .unwrap();
    assert_eq!(
        parent_review.template_absence,
        collagene_core::cloning::pcr::template_carryover::TemplateAbsence::NotEstablished
    );
    assert_eq!(parent_review.binding.pcr_step, 1);
    assert_eq!(
        parent_review.binding.plan_revision,
        treated_native.plan.revision()
    );
    assert_eq!(
        parent_review.binding.parent,
        collagene_core::planning::plan::Source::Step(0)
    );
    let protocol = call(
        &c,
        "export_protocol",
        json!({"plan_revision":treated["plan_revision"]}),
    )
    .await;
    let mut html = String::new();
    let mut offset = 0u64;
    loop {
        let chunk = call(
            &c,
            "read_artifact",
            json!({"artifact_id":protocol["artifact_id"],
            "start":offset,"max_bytes":16384}),
        )
        .await;
        html.push_str(chunk["text"].as_str().unwrap());
        assert!(html.len() <= 1024 * 1024);
        if chunk["done"] == true {
            break;
        }
        let next = chunk["next_start"].as_u64().unwrap();
        assert!(next > offset);
        offset = next;
    }
    assert!(html.contains("Template absence: NotEstablished"));
    assert!(html.contains(&parent_review.binding.plan_revision));
    let pdf = call(
        &c,
        "export_protocol_pdf",
        json!({"plan_revision":treated["plan_revision"]}),
    )
    .await;
    assert_eq!(pdf["mime_type"], "application/pdf");
    assert_eq!(pdf["target_revision"], intent["target"]["revision"]);
    let plain_product = plain_native.verification.final_product().unwrap();
    let treated_product = treated_native.verification.final_product().unwrap();
    assert_eq!(
        (
            &treated_product.sequence,
            treated_product.topology,
            &treated_product.features
        ),
        (
            &plain_product.sequence,
            plain_product.topology,
            &plain_product.features
        )
    );
    // Forward tail GGA precedes retained source [5..end)+[0..3).
    // The closed product keeps that PCR origin; the independent target keeps
    // the original document origin. Compare directed circular DNA explicitly.
    const PHYSICAL_CIRCLE: &str = "GGAGATGCTACGTAGGACTTCAGACCTGTACGGATACCTTAGCGCAAGT";
    assert_eq!(treated_product.sequence.as_str(), PHYSICAL_CIRCLE);
    assert_eq!(PHYSICAL_CIRCLE.len(), REPLACED.len());
    assert!(REPLACED.repeat(2).contains(PHYSICAL_CIRCLE));
    assert_eq!(
        treated_product.metadata.get("duplex_model"),
        plain_product.metadata.get("duplex_model")
    );
    let mut missing_generation = treated_options.clone();
    missing_generation["parental_template_treatment"]["original_generation"] = Value::Null;
    reject(
        &c,
        "design_inverse_pcr",
        json!({"document":original,"target":intent["target"],
        "origin":null,"origin_workspace":null,"options":missing_generation}),
    )
    .await;
    let mut stale_profile = treated_options.clone();
    stale_profile["parental_template_treatment"]["treatment"]["profile"]["selection"]["catalog_content_hash"] =
        json!("0".repeat(64));
    reject(
        &c,
        "design_inverse_pcr",
        json!({"document":original,"target":intent["target"],
        "origin":null,"origin_workspace":null,"options":stale_profile}),
    )
    .await;
    assert_eq!(sequence(&c, &original, SOURCE.len()).await, SOURCE);
    let changed=call(&c,"build_mutation_intent",json!({"document":original,"request":{"name":"Different edit","edit_start":3,"edit_end":5,"inserted":"TTA"}})).await;
    assert_ne!(changed["context_revision"], intent["context_revision"]);
    let wrong = call(
        &c,
        "design_inverse_pcr",
        json!({"document":original,"target":changed["target"],"origin":null,"origin_workspace":null,"options":options}),
    )
    .await;
    assert_eq!(wrong["computed_status"], "Invalid");
    reject(
        &c,
        "design_inverse_pcr",
        json!({"document":original,"target":stale(&intent["target"]),"origin":null,"origin_workspace":null,"options":options}),
    )
    .await;
    unverified(
        &c,
        "design_inverse_pcr",
        json!({"document":intent["target"],"target":original,"origin":null,"origin_workspace":null,"options":options}),
    )
    .await;
    assert_eq!(sequence(&c, &original, SOURCE.len()).await, SOURCE);
    c.cancel().await.unwrap();
    s.await.unwrap();
}

#[tokio::test]
async fn qualifier_aware_mutation_intents_keep_source_immutable_and_reference_authority_explicit() {
    use collagene_model::{Feature, Location, Molecule};
    let (c, s) = setup().await;
    let gb = "LOCUS       qualifier_source          16 bp    DNA     circular\nDEFINITION  Literal source qualifier fixture.\nFEATURES             Location/Qualifiers\n     tRNA            9..11\n                     /anticodon=\"(pos:9..11,aa:Gly,seq:ccc)\"\nORIGIN\n        1 aaaaccccggggtttt\n//\n";
    let imported = call(&c, "import_document", json!({"text":gb})).await;
    let first = &imported["documents"][0];
    let original = json!({"id":first["id"],"revision":first["revision"]});
    let original_export = call(&c, "export_document", original.clone()).await;
    let original_feature = Feature {
        kind: "tRNA".into(),
        location: Location::range(8, 11),
        qualifiers: vec![(
            "anticodon".into(),
            Some("(pos:9..11,aa:Gly,seq:ccc)".into()),
        )],
        needs_review: false,
    };
    for (start, end, inserted, literal, location, active) in [
        (
            0,
            0,
            "TTT",
            "TTTAAAACCCCGGGGTTTT",
            Location::range(11, 14),
            Some("(pos:12..14,aa:Gly,seq:ccc)"),
        ),
        (9, 10, "A", "AAAACCCCGAGGTTTT", Location::range(8, 11), None),
        (
            14,
            18,
            "G",
            "GAACCCCGGGGTT",
            Location::range(7, 10),
            Some("(pos:8..10,aa:Gly,seq:ccc)"),
        ),
    ] {
        let built=call(&c,"build_mutation_intent",json!({"document":original,"request":{"name":"Qualifier-aware reference","edit_start":start,"edit_end":end,"inserted":inserted}})).await;
        assert_eq!(built["state"], "intended-reference");
        assert_eq!(built["verified"], false);
        assert_eq!(built["preparation_simulated"], false);
        assert_eq!(built["document"], original);
        assert!(built.get("plan_revision").is_none());
        assert_eq!(sequence(&c, &built["target"], literal.len()).await, literal);
        let stored = artifact(&c, &built["artifact_id"]).await;
        let target: Molecule = serde_json::from_value(stored["report"]["target"].clone()).unwrap();
        assert_eq!(
            target.revision(),
            built["target"]["revision"].as_str().unwrap()
        );
        assert_eq!(
            target.metadata["mutation_intent:engine"],
            "mutation-intent-4"
        );
        assert_eq!(target.metadata["mutation:intent:reference_only"], "true");
        assert_eq!(target.features.len(), 1);
        assert_eq!(target.features[0].location, location);
        assert_eq!(target.features[0].needs_review, active.is_none());
        let claims = target.features[0]
            .qualifiers
            .iter()
            .filter(|(key, _)| key == "anticodon")
            .filter_map(|(_, value)| value.as_deref())
            .collect::<Vec<_>>();
        assert_eq!(claims, active.into_iter().collect::<Vec<_>>());
        if active.is_none() {
            assert!(target.features[0].qualifiers.iter().any(|(key, value)| {
                key == "note"
                    && value
                        .as_deref()
                        .is_some_and(|value| value.contains("(pos:9..11,aa:Gly,seq:ccc)"))
            }));
        }
        let evidence: Vec<Feature> = serde_json::from_str(
            &target.metadata[&format!(
                "mutation_intent:source_features:{}",
                original["revision"].as_str().unwrap()
            )],
        )
        .unwrap();
        assert_eq!(evidence, vec![original_feature.clone()]);
        assert!(collagene_core::chemistry::Duplex::from_molecule(&target).is_err());
    }
    assert_eq!(sequence(&c, &original, 16).await, "AAAACCCCGGGGTTTT");
    assert_eq!(call(&c, "export_document", original).await, original_export);
    c.cancel().await.unwrap();
    s.await.unwrap();
}

use super::*;

#[test]
fn construct_edit_keeps_geometry_and_partial_feature_effects_explicit() {
    let card = finish(
        "plan_construct",
        &json!({"workflow_attached":true,"edit":{"source":"current","revision":"a".repeat(64),"start":320,"end":451,"removed_bases":131,"inserted_bases":0,"unassessed_features":0,"affected_features":[{"index":1,"label":"Reporter example","kind":"CDS","feature_bases":800,"removed_bases":1,"partly_removed":true,"inserted_inside":false}]}}),
        &json!({}),
    );
    assert_eq!(card["edit"]["removed_bases"], 131);
    assert_eq!(card["affected_feature_count"], 1);
    assert_eq!(card["affected_features"][0]["partly_removed"], true);
    assert_eq!(card["workflow_attached"], true);
}

#[test]
fn large_construct_diagnostic_preserves_native_unresolved_status() {
    let card = finish(
        "plan_construct",
        &json!({"assessment":{"status":"CannotCheck","detail":"\n".repeat(4096),"product":null},"verification":null}),
        &json!({}),
    );
    assert_eq!(card["assessment"]["status"], "CannotCheck");
    assert!(card["assessment"].get("detail").is_none());
    assert!(within_budget(&card));
}
fn document() -> Value {
    json!({"id":"current","revision":"a".repeat(64)})
}
fn finish(name: &str, result: &Value, arguments: &Value) -> Value {
    project(name, result, arguments)
        .finish(&document(), Some("b".repeat(64)), None)
        .unwrap()
}
#[test]
fn full_catalog_evidence_becomes_small_exact_identity_cards_with_continuation() {
    let rows = (0..10).map(|i|json!({"id":format!("enzyme-{i}"),"name":format!("Enzyme{i}"),"recognition":"GATC",
        "mechanism":{"Sites":{"cuts":[{"Paired":{"top":2,"bottom":2}}]}},"requirement":"DamN6A",
        "aliases":[{"name":"shared","citations":"citation".repeat(4096)}],"citations":"source".repeat(4096)})).collect::<Vec<_>>();
    let native = json!({"catalog_schema_version":1,"catalog_edition":"fixture","catalog_content_hash":"c".repeat(64),
        "count":650,"offset":0,"next_offset":10,"done":false,"enzymes":rows,"sources":[{"snapshot_note":"source".repeat(10000)}]});
    assert!(serde_json::to_vec(&native).unwrap().len() > MAX_TOOL_RESULT_BYTES);
    let card = finish("lookup_enzyme_catalog", &native, &json!({"query":""}));
    assert!(within_budget(&card));
    assert_eq!(card["count"], 650);
    assert_eq!(card["done"], false);
    assert_eq!(card["enzymes"].as_array().unwrap().len(), 10);
    assert_eq!(card["enzymes"][0]["recognition"], "GATC");
    assert_eq!(card["enzymes"][0]["requirement"], "DamN6A");
    assert_eq!(
        card["enzymes"][0]["mechanism"],
        native["enzymes"][0]["mechanism"]
    );
    assert_eq!(card["catalog_content_hash"], native["catalog_content_hash"]);
    assert_eq!(
        card["presentation"]["continue_with"]["enzymes"]["arguments"]["offset"],
        10
    );
    assert!(card["presentation"]["full_evidence_artifact_id"].is_string());
}
#[test]
fn restriction_cards_preserve_signed_cuts_chemistry_uncertainty_and_chat_page_offset() {
    let sites = (0..20).map(|index| json!({"index":index,"enzyme_index":0,"enzyme":"Example",
        "recognition_start":index,"recognition_length":6,"reverse":false,"certain":false,"spans":[{"start":index,"end":index+6}],
        "cuts":[{"cut_index":0,"raw":{"Paired":{"top":-2,"bottom":4}},"bounded":null}],"diagnostics":["PossibleRecognition"],
        "irrelevant_evidence":"x".repeat(3000)})).collect::<Vec<_>>();
    let native = json!({"document":document(),"source_revision":"a".repeat(64),"scan_complete":false,"recognition_coverage_complete":false,
        "products_determined":false,"site_count":80,"site_start":10,"next_site_start":30,"sites_done":false,"sites":sites,
        "fragment_count":1,"fragments_done":true,"fragment_start":0,"next_fragment_start":1,
        "fragments":[{"index":0,"top_start":3,"bottom_start":-2,"duplex":{"top_length":120,"bottom_length":120,"covalently_closed_in_model":false}}]});
    let card = finish(
        "inspect_restriction",
        &native,
        &json!({"enzymes":["Example"],"site_start":10}),
    );
    assert_eq!(card["scan_complete"], false);
    assert_eq!(card["products_determined"], false);
    assert_eq!(card["site_count"], 80);
    assert_eq!(card["sites"][0]["cuts"], native["sites"][0]["cuts"]);
    assert_eq!(card["sites"][0]["recognition_length"], 6);
    assert_eq!(card["sites"][0]["spans"], native["sites"][0]["spans"]);
    assert_eq!(
        card["fragments"][0]["duplex"],
        native["fragments"][0]["duplex"]
    );
    let shown = card["sites"].as_array().unwrap().len() as u64;
    assert_eq!(
        card["presentation"]["continue_with"]["sites"]["arguments"]["site_start"],
        10 + shown
    );
}
#[test]
fn oversized_fields_are_omitted_as_whole_values_without_clipping_sequence() {
    let sequence = "ACGT".repeat(2000);
    let native = json!({"document":document(),"complete":false,"count":1,"sequence":sequence,"warnings":["Incomplete search"]});
    let card = finish("other_native_summary", &native, &json!({}));
    assert!(card.get("sequence").is_none());
    assert_eq!(card["complete"], false);
    assert!(
        card["presentation"]["omitted_fields"]
            .as_array()
            .unwrap()
            .contains(&json!("sequence"))
    );
    assert!(within_budget(&card));
}
#[test]
fn primer_cards_keep_native_tm_applicability_and_binding_uncertainty() {
    let native = json!({"document":document(),"analysis":{"name":"p1","annealing":"ATGC","tail":"GG","ordered_sequence":"GGATGC",
        "tm":{"tm_c":53.5,"model":"native","applicability":{"Unsupported":"mixed-ion context"}},"tm_unavailable":null},
        "binding_count":30,"search_truncated":true,"display_truncated":false,
        "bindings":(0..30).map(|i|json!({"start":i,"length":4,"reverse":false,"certain":false,"mismatches":[1],"ambiguous_positions":[2],"three_prime_exact":1})).collect::<Vec<_>>()});
    let card = finish("analyze_primer", &native, &json!({}));
    assert_eq!(card["analysis"]["tm"], native["analysis"]["tm"]);
    assert_eq!(card["analysis"]["ordered_sequence"], "GGATGC");
    assert_eq!(card["binding_count"], 30);
    assert_eq!(card["search_truncated"], true);
    assert_eq!(card["bindings"].as_array().unwrap().len(), 10);
    assert_eq!(card["bindings"][0]["certain"], false);
    assert_eq!(
        card["presentation"]["collections"]["bindings"]["omitted"],
        20
    );
}

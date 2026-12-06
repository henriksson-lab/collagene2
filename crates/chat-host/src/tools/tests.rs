use super::*;
use collagene_mcp::tools::{analysis, catalog::catalog_tools, cloning, sequence};

fn document() -> Value {
    json!({"id":"a".repeat(64),"revision":"b".repeat(64)})
}
fn call(name: &str, args: Value) -> Value {
    prepare(name, args, &document(), 1000).unwrap()
}

#[test]
fn basic_requests_bind_the_current_document_and_supply_native_defaults() {
    let input = call("search_document", json!({"query":"lacZ"}));
    let parsed: sequence::SearchDocumentQuery = serde_json::from_value(input.clone()).unwrap();
    assert_eq!(input["document"], document());
    assert_eq!(parsed.options.max_hits, 40);
    assert!(parsed.options.both_strands);
    assert_eq!(parsed.options.mode, SearchMode::All);
    let input = prepare("view_tracks", json!({}), &document(), 9).unwrap();
    let parsed: sequence::ViewTracksQuery = serde_json::from_value(input).unwrap();
    assert_eq!((parsed.window.start, parsed.window.end), (0, 9));
    assert_eq!(parsed.options.max_items, 40);
    assert!(!parsed.options.enzyme_cuts);
    assert!(prepare("view_tracks", json!({"start":9}), &document(), 9).is_err());
    let parsed: sequence::ViewTracksQuery = serde_json::from_value(call(
        "view_tracks",
        json!({"start":20,"end":80,"frame":1,"reverse":true}),
    ))
    .unwrap();
    assert_eq!(
        parsed.options.selected_translation.unwrap(),
        SelectedTranslation {
            start: 20,
            end: 80,
            frame: 1,
            reverse: true
        }
    );
    let parsed: analysis::CdsQuery =
        serde_json::from_value(call("translate_cds", json!({"feature_index":3}))).unwrap();
    assert_eq!(parsed.feature_index, 3);
}

#[test]
fn catalog_and_restriction_mapping_preserve_identity_boundaries_and_paging() {
    let query: catalog_tools::LookupQuery = serde_json::from_value(call(
        "lookup_enzyme_catalog",
        json!({"query":"BsaI","mode":"Formulation","offset":10}),
    ))
    .unwrap();
    assert_eq!(query.limit, 10);
    assert_eq!(query.offset, 10);
    assert!(query.catalog_pin.is_none());
    let request: cloning::RestrictionInspectionQuery = serde_json::from_value(call(
        "inspect_restriction",
        json!({"enzymes":["asci","EcoRI"],"site_start":20,"fragment_start":40}),
    ))
    .unwrap();
    assert_eq!(request.enzymes, vec!["asci", "EcoRI"]);
    assert_eq!(request.source_role, "current");
    assert!(
        request.origin.is_none() && request.workspace.is_none() && request.catalog_pin.is_none()
    );
    assert_eq!(
        (
            request.site_start,
            request.fragment_start,
            request.max_sites,
            request.max_fragments
        ),
        (20, 40, 20, 20)
    );
    let request: catalog_tools::EvidenceQuery = serde_json::from_value(call(
        "resolve_enzyme_evidence",
        json!({"formulation":"neb-r0101","condition":"methylation","system":"cp_g"}),
    ))
    .unwrap();
    assert!(matches!(
        request.condition,
        catalog_tools::EvidenceCondition::Methylation {
            system: catalog_tools::MethylationSystem::CpG
        }
    ));
    let request:catalog_tools::EvidenceQuery=serde_json::from_value(call("resolve_enzyme_evidence",json!({"formulation":"explicit-formulation","condition":"buffer","buffer":"explicit-buffer","temperature_c":37.5}))).unwrap();
    assert!(matches!(
        request.condition,
        catalog_tools::EvidenceCondition::BufferActivity {
            temperature_milli_c: 37500,
            ..
        }
    ));
    assert!(
        prepare(
            "resolve_enzyme_evidence",
            json!({"formulation":"explicit","condition":"temperature","system":"dam"}),
            &document(),
            1000
        )
        .is_err()
    );
}

#[test]
fn sequence_and_artifact_reads_keep_exact_bounded_native_pages() {
    let request: sequence::Region =
        serde_json::from_value(call("read_sequence_region", json!({"start":3,"end":9}))).unwrap();
    assert_eq!((request.start, request.end), (3, 9));
    assert!(
        prepare(
            "read_sequence_region",
            json!({"start":0,"end":10}),
            &document(),
            9
        )
        .is_err()
    );
    assert!(
        prepare(
            "read_sequence_region",
            json!({"start":0,"end":4001}),
            &document(),
            8000
        )
        .is_err()
    );
    assert!(prepare("read_sequence_region", json!({}), &document(), 9).is_err());
    let request: sequence::ArtifactRegion =
        serde_json::from_value(call("read_artifact", json!({"artifact_id":"c".repeat(64)})))
            .unwrap();
    assert_eq!((request.start, request.max_bytes), (0, 2048));
    assert!(
        prepare(
            "read_artifact",
            json!({"artifact_id":"c".repeat(64),"max_bytes":2049}),
            &document(),
            9
        )
        .is_err()
    );
}

#[test]
fn practical_advanced_requests_decode_as_current_native_queries() {
    let request: analysis::TranslateQuery = serde_json::from_value(call(
        "translate_sequence",
        json!({"frame":2,"reverse":true}),
    ))
    .unwrap();
    assert_eq!(
        (request.options.frame, request.options.genetic_code),
        (2, 1)
    );
    assert!(request.options.reverse);
    let request: analysis::OrfQuery = serde_json::from_value(call("find_orfs", json!({}))).unwrap();
    assert_eq!(request.options.max_orfs, 40);
    let request: cloning::SavedPrimerQuery =
        serde_json::from_value(call("resolve_primer", json!({"feature_index":4}))).unwrap();
    assert_eq!(request.feature_index, 4);
    let request: cloning::PrimerQuery = serde_json::from_value(call(
        "analyze_primer",
        json!({"primer":{"annealing":"ACGTTGCA","tail":"GG"}}),
    ))
    .unwrap();
    assert_eq!(request.primer.ordered_sequence(), "GGACGTTGCA");
    assert!(request.partner.is_none());
    request.conditions.validate().unwrap();
    let request: cloning::Pcr = serde_json::from_value(call(
        "simulate_pcr",
        json!({"forward":{"annealing":"ACGTTGCA"},"reverse":{"annealing":"TGCATGCA"}}),
    ))
    .unwrap();
    assert!(request.forward.tail.is_empty());
    let request: cloning::PrimerDesignQuery = serde_json::from_value(call(
        "design_primers",
        json!({"start":20,"end":120,"forward_tail":"GGCC","target_tm_c":62}),
    ))
    .unwrap();
    assert_eq!(request.options.window.length, 100);
    assert_eq!(request.options.criteria.target_tm_c, 62.0);
    request.options.validate_shape().unwrap();
    let request: cloning::EndRepairQuery = serde_json::from_value(call(
        "simulate_end_repair",
        json!({"enzymes":["EcoRI"],"fragment_index":0,"method":"Blunt"}),
    ))
    .unwrap();
    assert_eq!(request.enzymes, vec!["EcoRI"]);
}

#[test]
fn model_arguments_cannot_override_bindings_or_internal_policy() {
    for (name, args) in [
        (
            "translate_cds",
            json!({"feature_index":0,"document":document()}),
        ),
        (
            "inspect_restriction",
            json!({"enzymes":["EcoRI"],"source_role":"forged"}),
        ),
        (
            "search_document",
            json!({"query":"lacZ","options":{"max_work":1000000000}}),
        ),
        ("search_document", json!({"query":"lacZ","task":"help"})),
        (
            "analyze_primer",
            json!({"primer":{"annealing":"ACGTTGCA","unknown":true}}),
        ),
        ("view_tracks", json!({"frame":9})),
        ("view_tracks", json!({"reverse":true})),
        ("simulate_golden_gate", json!({"documents":[document()]})),
    ] {
        assert!(prepare(name, args, &document(), 1000).is_err(), "{name}");
    }
    assert!(prepare("search_document", json!({"query":""}), &document(), 1000).is_err());
    assert!(
        prepare(
            "view_tracks",
            json!({"start":usize::MAX}),
            &document(),
            1000
        )
        .is_err()
    );
}

#[test]
fn model_definitions_are_small_and_do_not_leak_native_protocol_fields() {
    for name in BASIC_TOOLS.iter().copied().chain([
        "list_documents",
        "translate_sequence",
        "find_orfs",
        "resolve_primer",
        "analyze_primer",
        "simulate_pcr",
        "design_primers",
        "simulate_end_repair",
        "resolve_enzyme_evidence",
    ]) {
        let compact=definition(name,&json!({"name":name,"inputSchema":{"properties":{"document":{"$ref":"huge-native-definition"},"internal_budget":{}}}})).unwrap();
        assert_eq!(compact["name"], name);
        assert_eq!(compact["inputSchema"]["additionalProperties"], false);
        let schema = compact["inputSchema"].to_string();
        for forbidden in [
            "huge-native-definition",
            "internal_budget",
            "\"document\"",
            "\"source_role\"",
            "\"catalog_pin\"",
            "\"max_work\"",
        ] {
            assert!(!schema.contains(forbidden), "{name}: {forbidden}");
        }
    }
    assert!(definition("unknown", &json!({"name":"unknown"})).is_err());
    assert!(definition("translate_cds", &json!({"name":"other"})).is_err());
}

#[test]
fn construct_request_uses_the_native_owner_without_accepting_source_references() {
    let input = call(
        "plan_construct",
        json!({"name":"deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"range","start":40,"end":60},"insert":[]}}),
    );
    let request: collagene_core::planning::construct::Request =
        serde_json::from_value(input["request"].clone()).unwrap();
    assert!(matches!(
        request.product,
        collagene_core::planning::construct::Product::Edit { .. }
    ));
    assert!(input.get("inputs").is_none());
    assert!(prepare("plan_construct", json!({"name":"bad","inputs":[],"product":{"kind":"assemble","parts":[],"circular":true}}), &document(), 1000).is_err());
    let generated = definition("plan_construct", &json!({"name":"plan_construct"})).unwrap();
    let expected = serde_json::to_value(schemars::schema_for!(
        collagene_core::planning::construct::Request
    ))
    .unwrap();
    assert_eq!(generated["inputSchema"]["$defs"], expected["$defs"]);
    assert_eq!(
        generated["inputSchema"]["properties"],
        expected["properties"]
    );
    assert!(
        generated["inputSchema"]["properties"]
            .get("inputs")
            .is_none()
    );
    assert!(
        definition(
            "read_sequence_region",
            &json!({"name":"read_sequence_region"})
        )
        .unwrap()["inputSchema"]["properties"]["source"]
            .is_object()
    );
    assert!(
        definition(
            "lookup_enzyme_catalog",
            &json!({"name":"lookup_enzyme_catalog"})
        )
        .unwrap()["inputSchema"]["properties"]
            .get("source")
            .is_none()
    );
}

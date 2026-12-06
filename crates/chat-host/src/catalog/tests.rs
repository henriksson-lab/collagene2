use super::*;
fn native_definitions() -> Vec<Value> {
    BASIC_TOOLS.iter().copied().chain(CATEGORIES.iter().flat_map(|category|category.tools.iter().copied())).collect::<BTreeSet<_>>().into_iter().map(|name|json!({"name":name,"description":"Native implementation","inputSchema":{"type":"object","properties":{"document":{"type":"object"}}}})).collect()
}
#[test]
fn basic_tools_are_available_initially_and_survive_category_changes() {
    let mut catalog = Catalog::new(native_definitions()).unwrap();
    assert_eq!(catalog.active_tools().len(), BASIC_TOOLS.len() + 1);
    for name in BASIC_TOOLS {
        assert!(catalog.allows(name));
    }
    assert!(!catalog.allows("find_orfs"));
    catalog.activate("translation").unwrap();
    assert!(catalog.allows("find_orfs"));
    let result = catalog.activate("primers").unwrap();
    assert!(!catalog.allows("find_orfs"));
    assert!(catalog.allows("resolve_primer"));
    assert_eq!(result["basic_tools_remain_available"], true);
    for name in BASIC_TOOLS {
        assert!(catalog.allows(name));
    }
    let active = catalog.active_tools();
    let names = active
        .iter()
        .map(|tool| tool["name"].as_str().unwrap())
        .collect::<BTreeSet<_>>();
    assert_eq!(names.len(), active.len());
    assert!(
        catalog
            .activate_arguments(&json!({"category":"primers","task":"extra"}))
            .is_err()
    );
}
#[test]
fn first_request_definitions_fit_the_compact_context_budget() {
    let catalog = Catalog::new(native_definitions()).unwrap();
    let bytes = serde_json::to_vec(&catalog.active_tools()).unwrap().len();
    assert!(
        bytes <= 10 << 10,
        "Initial tool definitions occupy {bytes} bytes"
    );
    assert!(
        catalog
            .active_tools()
            .iter()
            .all(|tool| tool["inputSchema"]["properties"].get("document").is_none())
    );
}

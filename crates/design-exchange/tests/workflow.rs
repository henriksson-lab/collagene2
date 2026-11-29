use collagene_design_exchange::{workflow::*, *};
use serde_json::{Value, json};
const NS: &str = "https://example.org/workflow/";
fn node(id: &str, class: &str) -> Value {
    json!({"@id":format!("{NS}{id}"),"@type":[format!("{SBOL}{class}")]})
}
fn reference(id: &str) -> Value {
    json!({"@id":format!("{NS}{id}")})
}
fn graph() -> Value {
    let mut template = node("template", "Component");
    template[format!("{SBOL}hasNamespace")] = json!([reference("")]);
    template[format!("{SBOL}type")] = json!([{"@id":DNA}]);
    template[format!("{SBOL}hasFeature")] = json!([reference("slot")]);
    let mut part = node("part", "Component");
    part[format!("{SBOL}hasNamespace")] = json!([reference("")]);
    part[format!("{SBOL}type")] = json!([{"@id":DNA}]);
    let mut slot = node("slot", "SubComponent");
    slot[format!("{SBOL}instanceOf")] = json!([reference("part")]);
    let mut variable = node("variable", "VariableFeature");
    variable[format!("{SBOL}variable")] = json!([reference("slot")]);
    variable[format!("{SBOL}cardinality")] = json!([{"@id":format!("{SBOL}one")}]);
    variable[format!("{SBOL}variant")] = json!([reference("part")]);
    let mut derivation = node("derivation", "CombinatorialDerivation");
    derivation[format!("{SBOL}hasNamespace")] = json!([reference("")]);
    derivation[format!("{SBOL}template")] = json!([reference("template")]);
    derivation[format!("{SBOL}hasVariableFeature")] = json!([reference("variable")]);
    derivation[format!("{SBOL}strategy")] = json!([{"@id":format!("{SBOL}enumerate")}]);
    let mut implementation = node("sample", "Implementation");
    implementation[format!("{SBOL}hasNamespace")] = json!([reference("")]);
    implementation[format!("{SBOL}built")] = json!([reference("part")]);
    implementation[format!("{PROV}wasDerivedFrom")] = json!([reference("derivation")]);
    implementation[format!("{PROV}wasGeneratedBy")] = json!([reference("activity")]);
    let activity = json!({"@id":format!("{NS}activity"),"@type":[format!("{PROV}Activity")],format!("{PROV}qualifiedUsage"):[reference("usage")],format!("{PROV}qualifiedAssociation"):[reference("association")]});
    let usage = json!({"@id":format!("{NS}usage"),"@type":[format!("{PROV}Usage")],format!("{PROV}entity"):[reference("part")],format!("{PROV}hadRole"):[{"@id":"https://example.org/roles/input"}]});
    let association = json!({"@id":format!("{NS}association"),"@type":[format!("{PROV}Association")],format!("{PROV}agent"):[reference("agent")],format!("{PROV}hadPlan"):[reference("plan")]});
    let agent = json!({"@id":format!("{NS}agent"),"@type":[format!("{PROV}Agent")]});
    let plan =
        json!({"@id":format!("{NS}plan"),"@type":[format!("{PROV}Plan"),format!("{PROV}Entity")]});
    json!({"@graph":[template,part,slot,variable,derivation,implementation,activity,usage,association,agent,plan]})
}
fn object<'a>(graph: &'a mut Value, id: &str) -> &'a mut Value {
    graph["@graph"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|v| v["@id"] == format!("{NS}{id}"))
        .unwrap()
}
fn imported(graph: &Value) -> Result<Document> {
    import(&serde_json::to_vec(graph).unwrap())
}
#[test]
fn typed_derivation_implementation_and_qualified_provenance_round_trip_exactly() {
    let document = imported(&graph()).unwrap();
    assert!(matches!(
        document.objects()[&format!("{NS}derivation")].kind,
        Kind::CombinatorialDerivation(_)
    ));
    let implementation = &document.objects()[&format!("{NS}sample")];
    assert!(matches!(implementation.kind, Kind::Implementation(_)));
    assert_eq!(
        implementation.provenance.generated_by,
        vec![format!("{NS}activity")]
    );
    let export = graph::export(&document.objects().values().cloned().collect::<Vec<_>>()).unwrap();
    assert_eq!(import(&export.bytes).unwrap().objects(), document.objects());
    assert_eq!(
        document.original_bytes(),
        serde_json::to_vec(&graph()).unwrap()
    );
}
#[test]
fn variable_must_be_owned_unique_and_inside_its_actual_template() {
    let mut g = graph();
    object(&mut g, "variable")[format!("{SBOL}variable")] = json!([reference("part")]);
    assert!(imported(&g).is_err());
    let mut g = graph();
    let mut second = object(&mut g, "variable").clone();
    second["@id"] = json!(format!("{NS}second"));
    g["@graph"].as_array_mut().unwrap().push(second);
    object(&mut g, "derivation")[format!("{SBOL}hasVariableFeature")] =
        json!([reference("variable"), reference("second")]);
    assert!(imported(&g).is_err());
    let mut g = graph();
    object(&mut g, "derivation")[format!("{SBOL}hasVariableFeature")] = json!([]);
    assert!(imported(&g).is_err());
}
#[test]
fn wrong_reference_types_and_unsupported_unbounded_enumeration_refuse() {
    let mut g = graph();
    object(&mut g, "sample")[format!("{SBOL}built")] = json!([reference("variable")]);
    assert!(imported(&g).is_err());
    let mut g = graph();
    object(&mut g, "usage")[format!("{PROV}entity")] = json!([reference("agent")]);
    assert!(imported(&g).is_err());
    let mut g = graph();
    object(&mut g, "variable")[format!("{SBOL}cardinality")] =
        json!([{"@id":format!("{SBOL}oneOrMore")}]);
    assert!(imported(&g).is_err());
    object(&mut g, "derivation")[format!("{SBOL}strategy")] =
        json!([{"@id":format!("{SBOL}sample")}]);
    assert!(imported(&g).is_ok());
}
#[test]
fn nested_derivation_cycles_and_wrong_collection_members_are_rejected() {
    let mut g = graph();
    object(&mut g, "variable")[format!("{SBOL}variantDerivation")] =
        json!([reference("derivation")]);
    assert!(imported(&g).is_err());
    let mut g = graph();
    let mut collection = node("collection", "Collection");
    collection[format!("{SBOL}hasNamespace")] = json!([reference("")]);
    collection[format!("{SBOL}member")] = json!([reference("agent")]);
    g["@graph"].as_array_mut().unwrap().push(collection);
    object(&mut g, "variable")[format!("{SBOL}variantCollection")] =
        json!([reference("collection")]);
    assert!(imported(&g).is_err());
}
#[test]
fn optional_built_is_not_fabricated_and_provenance_cannot_be_dropped_by_subset() {
    let mut g = graph();
    object(&mut g, "sample")
        .as_object_mut()
        .unwrap()
        .remove(&format!("{SBOL}built"));
    let d = imported(&g).unwrap();
    let Kind::Implementation(i) = &d.objects()[&format!("{NS}sample")].kind else {
        panic!()
    };
    assert!(i.built.is_none());
    let mut objects = d.objects().values().cloned().collect::<Vec<_>>();
    let part = objects
        .iter_mut()
        .find(|o| o.identity.iri == format!("{NS}part"))
        .unwrap();
    part.provenance.derived_from.push(format!("{NS}derivation"));
    let e = graph::export(&objects).unwrap();
    let d = import(&e.bytes).unwrap();
    assert!(!d.objects()[&format!("{NS}part")].provenance.is_empty());
}
#[test]
fn typed_export_rejects_class_payload_mismatch_and_preflights_large_input() {
    let d = imported(&graph()).unwrap();
    let mut objects = d.objects().values().cloned().collect::<Vec<_>>();
    let sample = objects
        .iter_mut()
        .find(|o| matches!(o.kind, Kind::Implementation(_)))
        .unwrap();
    sample.classes = vec![format!("{PROV}Entity")];
    assert!(graph::export(&objects).is_err());
    assert!(graph::preflight(&"a".repeat(MAX_BYTES + 1)).is_err());
    let mut g = graph();
    object(&mut g, "sample")[format!("{SBOL}built")] =
        json!([reference("part"), reference("template")]);
    assert!(imported(&g).is_err());
}

#[test]
fn borrowed_deep_retained_values_refuse_before_recursive_serialization_or_clone() {
    let document = imported(&graph()).unwrap();
    let mut objects = document.objects().values().cloned().collect::<Vec<_>>();
    let mut value = Value::Null;
    for _ in 0..512 {
        value = Value::Array(vec![value]);
    }
    objects[0]
        .retained_properties
        .insert("https://example.org/deep".into(), value);
    let refusal = graph::export(&objects);
    std::mem::forget(objects);
    assert!(matches!(refusal, Err(Error::Limit)));
}

#[test]
fn external_provenance_references_stay_unverified_without_network_or_authority() {
    let mut g = graph();
    object(&mut g, "sample")[format!("{PROV}wasGeneratedBy")] =
        json!([{"@id":"https://outside.invalid/missing-activity"}]);
    let document = imported(&g).unwrap();
    assert!(
        document
            .issues()
            .iter()
            .any(|i| i.code == "unresolved-workflow-reference")
    );
    let export = graph::export(&document.objects().values().cloned().collect::<Vec<_>>()).unwrap();
    let reopened = import(&export.bytes).unwrap();
    assert_eq!(reopened.objects(), document.objects());
}

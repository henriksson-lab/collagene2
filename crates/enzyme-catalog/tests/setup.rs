use collagene_enzyme_catalog::{
    Catalog, Condition, FactValue, Formulation, Lookup, Resolution, seal,
    setup::{DurationGuidance, Evidence, MAX_DURATION_GUIDANCE},
};

fn formulation(catalog: &Catalog, id: &str) -> Formulation {
    match catalog.lookup_formulation(id) {
        Lookup::Unique(record) => record.clone(),
        other => panic!("expected exact formulation {id}: {other:?}"),
    }
}

#[test]
fn literal_unit_assays_keep_product_substrates_buffers_and_storage_separate() {
    let catalog = Catalog::builtin().unwrap();
    assert_eq!(catalog.edition().formulations.len(), 287);
    for (id, substrate, buffer) in [
        ("R0104", "lambda DNA", "NEBuffer r2.1"),
        ("R3104", "lambda DNA", "rCutSmart"),
        (
            "R0145",
            "dam-negative lambda DNA pre-digested with HindIII",
            "rCutSmart",
        ),
        ("R0146", "lambda DNA pre-digested with HindIII", "rCutSmart"),
        ("R3189", "pBC4 DNA", "rCutSmart"),
        ("R3539", "lambda DNA", "rCutSmart"),
        ("R0734", "lambda DNA", "rCutSmart"),
        ("R0569", "lambda DNA", "rCutSmart"),
    ] {
        let record = formulation(&catalog, id);
        let setup = record.setup.as_ref().unwrap();
        setup.validate().unwrap();
        assert_eq!(setup.storage_glycerol_percent, Some(50));
        let assay = setup.unit_assay.as_ref().unwrap();
        assert_eq!(assay.substrate, substrate);
        assert_eq!(assay.buffer, buffer);
        assert_eq!(assay.substrate_mass_ng, 1000);
        assert_eq!(assay.enzyme_units, 1);
        assert_eq!(assay.volume_nanoliters, 50_000);
        assert_eq!(assay.temperature_milli_c, 37_000);
        assert_eq!(assay.duration_minutes, 60);
        assert!(!setup.citations.is_empty());
    }
    assert!(formulation(&catalog, "R0101").setup.is_none());
    assert!(formulation(&catalog, "R3733").setup.is_none());
    assert!(
        formulation(&catalog, "R0734")
            .formulation_scope
            .contains("BSA")
    );
    assert!(
        !formulation(&catalog, "R0734")
            .formulation_scope
            .contains("10161947")
    );
}

#[test]
fn sapi_duration_is_narrow_activity_guidance_not_a_star_safe_time() {
    let catalog = Catalog::builtin().unwrap();
    let setup = formulation(&catalog, "R0569").setup.unwrap();
    assert_eq!(
        setup.duration,
        vec![DurationGuidance::NoAdditionalBenefitBeyond {
            minutes: 60,
            buffer: "rCutSmart".into(),
            temperature_milli_c: 37_000,
        }]
    );
    assert!(setup.citations.iter().any(|c| c.source == "neb-sapi"));
    for id in [
        "R0104", "R3104", "R0145", "R0146", "R3189", "R3539", "R0734",
    ] {
        assert!(formulation(&catalog, id).setup.unwrap().duration.is_empty());
    }
}

#[test]
fn setup_fact_changes_and_foreign_citations_cannot_bypass_source_seals() {
    let catalog = Catalog::builtin().unwrap();
    let mut edition = catalog.edition().clone();
    let source_before = edition
        .sources
        .iter()
        .find(|s| s.id == "neb-sapi")
        .unwrap()
        .facts_blake3
        .clone();
    let setup = edition
        .formulations
        .iter_mut()
        .find(|f| f.id == "neb-r0569")
        .unwrap()
        .setup
        .as_mut()
        .unwrap();
    setup.storage_glycerol_percent = Some(49);
    assert!(Catalog::from_edition(edition.clone()).is_err());
    let resealed = seal(edition).unwrap();
    let source_after = &resealed
        .sources
        .iter()
        .find(|s| s.id == "neb-sapi")
        .unwrap()
        .facts_blake3;
    assert_ne!(&source_before, source_after);
    assert_ne!(
        Catalog::from_edition(resealed).unwrap().content_hash(),
        catalog.content_hash()
    );
    let mut foreign = catalog.edition().clone();
    foreign
        .formulations
        .iter_mut()
        .find(|f| f.id == "neb-r0569")
        .unwrap()
        .setup
        .as_mut()
        .unwrap()
        .citations[0]
        .source = "uninstalled".into();
    assert!(seal(foreign).is_err());
}

#[test]
fn current_nullable_fields_are_required_and_unknown_setup_versions_are_not_decoded() {
    let catalog = Catalog::builtin().unwrap();
    for id in ["R0101", "R0569"] {
        let record = formulation(&catalog, id);
        let mut value = serde_json::to_value(&record).unwrap();
        value.as_object_mut().unwrap().remove("setup");
        assert!(serde_json::from_value::<Formulation>(value).is_err());
        let bytes = postcard::to_allocvec(&record).unwrap();
        assert_eq!(postcard::from_bytes::<Formulation>(&bytes).unwrap(), record);
    }
    let setup = formulation(&catalog, "R0569").setup.unwrap();
    for field in [
        "storage_glycerol_percent",
        "unit_assay",
        "heat_inactivation",
    ] {
        let mut value = serde_json::to_value(&setup).unwrap();
        value.as_object_mut().unwrap().remove(field);
        assert!(serde_json::from_value::<Evidence>(value).is_err());
    }
    let mut value = serde_json::to_value(&setup).unwrap();
    value["duration"] = serde_json::json!([{"StarSafeUntil":{"minutes":60}}]);
    assert!(serde_json::from_value::<Evidence>(value).is_err());
    let mut value = serde_json::to_value(&setup).unwrap();
    value["star_safe"] = true.into();
    assert!(serde_json::from_value::<Evidence>(value).is_err());
}

#[test]
fn duration_decode_and_native_quantity_bounds_refuse_amplification_and_invalid_units() {
    let catalog = Catalog::builtin().unwrap();
    let setup = formulation(&catalog, "R0569").setup.unwrap();
    let mut value = serde_json::to_value(&setup).unwrap();
    value["duration"] =
        serde_json::json!(vec![setup.duration[0].clone(); MAX_DURATION_GUIDANCE + 1]);
    assert!(serde_json::from_value::<Evidence>(value).is_err());
    let mut invalid = setup.clone();
    invalid.duration.push(invalid.duration[0].clone());
    assert!(invalid.validate().is_err());
    let mut invalid = setup.clone();
    invalid.storage_glycerol_percent = Some(101);
    assert!(invalid.validate().is_err());
    let mut invalid = setup.clone();
    invalid.unit_assay.as_mut().unwrap().volume_nanoliters = 0;
    assert!(invalid.validate().is_err());
    let mut invalid = setup.clone();
    invalid.unit_assay.as_mut().unwrap().substrate_mass_ng = u64::MAX;
    assert!(invalid.validate().is_err());
    let mut invalid = setup;
    invalid.unit_assay.as_mut().unwrap().substrate = "x".repeat(257);
    assert!(invalid.validate().is_err());
}

#[test]
fn literal_new_activity_matrices_preserve_censored_values_and_product_specific_buffers() {
    let catalog = Catalog::builtin().unwrap();
    for (id, expected) in [
        ("R0104", [25, 100, 50, 50]),
        ("R3104", [10, 100, 10, 100]),
        ("R0145", [-10, 100, 75, 100]),
        ("R0146", [75, 100, 100, 100]),
        ("R3189", [25, 100, 25, 100]),
        ("R3539", [10, 10, 10, 100]),
        ("R0734", [100, 100, -10, 100]),
        ("R0569", [75, 50, -10, 100]),
    ] {
        for (buffer, value) in [
            "NEBuffer r1.1",
            "NEBuffer r2.1",
            "NEBuffer r3.1",
            "rCutSmart",
        ]
        .into_iter()
        .zip(expected)
        {
            let expected = if value < 0 {
                FactValue::LessThanPercent((-value) as u8)
            } else {
                FactValue::Percent(value as u8)
            };
            let result = catalog
                .resolve(
                    id,
                    &Condition::BufferActivity {
                        buffer: buffer.into(),
                        temperature_milli_c: 37_000,
                    },
                    None,
                )
                .unwrap();
            assert!(matches!(result, Resolution::Known {value, ..} if *value == expected));
        }
        let other_temperature = Condition::BufferActivity {
            buffer: "rCutSmart".into(),
            temperature_milli_c: 55_000,
        };
        assert!(
            matches!(catalog.resolve(id, &other_temperature, None).unwrap(), Resolution::Unknown(facts) if facts.is_empty())
        );
    }
    assert_eq!(formulation(&catalog, "R0734").enzyme, "bsmbi");
    assert!(
        formulation(&catalog, "R0739")
            .setup
            .unwrap()
            .unit_assay
            .is_none()
    );
}

#[test]
fn exact_product_heat_instructions_and_sequential_guidance_are_separate_facts() {
    let catalog = Catalog::builtin().unwrap();
    for (product, temperature) in [
        ("R3101", 65000),
        ("R0195", 80000),
        ("R0141", 65000),
        ("R0739", 80000),
    ] {
        let form = formulation(&catalog, product);
        let setup = form.setup.unwrap();
        assert_eq!(setup.heat_inactivation.len(), 1);
        assert_eq!(setup.heat_inactivation[0].temperature_milli_c, temperature);
        assert_eq!(setup.heat_inactivation[0].minutes, 20);
        assert!(!setup.heat_inactivation[0].citations.is_empty());
    }
    assert_eq!(catalog.edition().sequential_guidance.len(), 1);
    assert_eq!(
        catalog.edition().sequential_guidance[0].vendor,
        "New England Biolabs"
    );
    let mut stale = catalog.edition().clone();
    stale.sequential_guidance[0].vendor = "other vendor".into();
    assert!(Catalog::from_edition(stale).is_err());
}

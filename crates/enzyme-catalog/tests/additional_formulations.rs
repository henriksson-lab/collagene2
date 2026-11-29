use collagene_enzyme_catalog::{
    Catalog, Condition, FactValue, Formulation, Lookup, MethylationSystem, Resolution, Sensitivity,
    seal,
};

fn formulation<'a>(catalog: &'a Catalog, code: &str) -> &'a Formulation {
    let Lookup::Unique(record) = catalog.lookup_formulation(code) else {
        panic!("missing exact product {code}");
    };
    record
}
fn value<'a>(catalog: &'a Catalog, code: &str, condition: &Condition) -> &'a FactValue {
    let Resolution::Known { value, .. } = catalog.resolve(code, condition, None).unwrap() else {
        panic!("missing product-specific observation for {code}");
    };
    value
}
fn buffer(name: &str, temperature_milli_c: i32) -> Condition {
    Condition::BufferActivity {
        buffer: name.into(),
        temperature_milli_c,
    }
}

#[test]
fn twelve_product_matrices_preserve_literal_values_and_censored_activity() {
    use FactValue::{LessThanPercent, Percent};
    let catalog = Catalog::builtin().unwrap();
    assert_eq!(catalog.edition().enzymes.len(), 250);
    assert_eq!(catalog.edition().formulations.len(), 267);
    assert_eq!(catalog.edition().sources.len(), 286);
    assert_eq!(
        catalog.content_hash(),
        "e81ffc5c088b61d6f3b24ca4f50e6acc1ae620ff9280d81c7e9d9b643023d874"
    );
    for (code, expected) in [
        (
            "R3131",
            [Percent(100), Percent(25), Percent(10), Percent(100)],
        ),
        (
            "R3133",
            [Percent(25), Percent(50), Percent(10), Percent(100)],
        ),
        (
            "R3140",
            [Percent(10), Percent(75), Percent(50), Percent(100)],
        ),
        (
            "R0142",
            [Percent(100), Percent(75), LessThanPercent(10), Percent(50)],
        ),
        (
            "R3142",
            [Percent(100), Percent(25), LessThanPercent(10), Percent(100)],
        ),
        (
            "R3156",
            [Percent(10), Percent(50), LessThanPercent(10), Percent(100)],
        ),
        (
            "R3138",
            [Percent(10), Percent(100), Percent(100), Percent(100)],
        ),
        (
            "R0195",
            [Percent(10), Percent(50), Percent(100), Percent(10)],
        ),
        (
            "R3195",
            [Percent(25), Percent(100), Percent(100), Percent(100)],
        ),
        (
            "R3193",
            [Percent(50), Percent(100), Percent(10), Percent(100)],
        ),
        (
            "R0111",
            [Percent(75), Percent(100), Percent(100), Percent(100)],
        ),
        (
            "R0144",
            [Percent(10), Percent(10), Percent(100), LessThanPercent(10)],
        ),
    ] {
        assert_eq!(
            value(&catalog, code, &Condition::IncubationTemperature),
            &FactValue::TemperatureMilliC(37_000)
        );
        for (name, expected) in [
            "NEBuffer r1.1",
            "NEBuffer r2.1",
            "NEBuffer r3.1",
            "rCutSmart",
        ]
        .into_iter()
        .zip(expected)
        {
            assert_eq!(
                value(&catalog, code, &buffer(name, 37_000)),
                &expected,
                "{code}/{name}"
            );
        }
    }
}

#[test]
fn independent_unit_assays_keep_substrates_and_buffers_product_specific() {
    let catalog = Catalog::builtin().unwrap();
    for (code, substrate, buffer) in [
        ("R3131", "lambda DNA (HindIII digest)", "rCutSmart"),
        ("R3133", "pXba-XbaI DNA", "rCutSmart"),
        ("R3140", "lambda DNA", "rCutSmart"),
        ("R0142", "pXba DNA", "NEBuffer r1.1"),
        ("R3142", "pXba DNA", "rCutSmart"),
        ("R3156", "lambda DNA (HindIII digest)", "rCutSmart"),
        ("R3138", "lambda DNA (HindIII digest)", "rCutSmart"),
        ("R0195", "lambda DNA", "NEBuffer r3.1"),
        ("R3195", "lambda DNA", "rCutSmart"),
        ("R3193", "lambda DNA", "rCutSmart"),
        ("R0111", "lambda DNA", "rCutSmart"),
        ("R0144", "lambda DNA", "NEBuffer r3.1"),
    ] {
        let setup = formulation(&catalog, code).setup.as_ref().unwrap();
        assert_eq!(setup.storage_glycerol_percent, Some(50));
        let assay = setup.unit_assay.as_ref().unwrap();
        assert_eq!(assay.substrate, substrate);
        assert_eq!(assay.buffer, buffer);
        assert_eq!(
            (
                assay.substrate_mass_ng,
                assay.enzyme_units,
                assay.volume_nanoliters
            ),
            (1000, 1, 50_000)
        );
        assert_eq!(
            (assay.temperature_milli_c, assay.duration_minutes),
            (37_000, 60)
        );
        assert!(
            setup.duration.is_empty(),
            "unit-assay time must not become a duration cutoff"
        );
        assert!(!setup.citations.is_empty());
    }
}

#[test]
fn ordinary_hf_and_archived_records_are_not_implicit_substitutes() {
    let catalog = Catalog::builtin().unwrap();
    assert_eq!(
        value(&catalog, "R0195", &buffer("rCutSmart", 37_000)),
        &FactValue::Percent(10)
    );
    assert_eq!(
        value(&catalog, "R3195", &buffer("rCutSmart", 37_000)),
        &FactValue::Percent(100)
    );
    for (code, heat) in [("R0195", "80 C for 20 min"), ("R3195", "65 C for 20 min")] {
        let record = formulation(&catalog, code);
        assert!(
            record
                .evidence
                .iter()
                .flat_map(|e| &e.qualifiers)
                .any(|q| q.contains(heat))
        );
    }
    let archived = formulation(&catalog, "R0142");
    assert!(archived.formulation_scope.contains("Archived"));
    assert!(
        archived
            .formulation_scope
            .contains("discontinued 2021-12-15")
    );
    assert!(archived.formulation_scope.contains("BSA"));
    assert_ne!(archived.id, formulation(&catalog, "R3142").id);
    assert_eq!(
        value(&catalog, "R0142", &buffer("rCutSmart", 37_000)),
        &FactValue::Percent(50)
    );
    assert_eq!(
        value(&catalog, "R3142", &buffer("rCutSmart", 37_000)),
        &FactValue::Percent(100)
    );
    for code in ["R0142", "R3142", "R3140", "R0144"] {
        assert!(
            formulation(&catalog, code)
                .evidence
                .iter()
                .flat_map(|e| &e.qualifiers)
                .any(|q| q.contains("heat inactivation as unavailable"))
        );
    }
    assert!(matches!(
        catalog.lookup_formulation("NheI"),
        Lookup::Missing
    ));
    assert!(matches!(
        catalog.lookup_formulation("NheI-HF"),
        Lookup::Unique(_)
    ));
    assert!(matches!(catalog.lookup_enzyme("NheI"), Lookup::Unique(_)));
}

#[test]
fn methylation_documentation_and_unreviewed_conditions_remain_distinct() {
    let catalog = Catalog::builtin().unwrap();
    let cpg = Condition::Methylation {
        system: MethylationSystem::CpG,
    };
    for (code, expected) in [
        ("R3131", Sensitivity::BlockedSomeOverlappingCombinations),
        ("R3156", Sensitivity::BlockedSomeOverlappingCombinations),
        ("R3138", Sensitivity::Blocked),
        ("R0195", Sensitivity::ImpairedSomeOverlappingCombinations),
        ("R3195", Sensitivity::ImpairedSomeOverlappingCombinations),
        ("R3133", Sensitivity::NotSensitive),
        ("R3140", Sensitivity::NotSensitive),
        ("R0142", Sensitivity::NotSensitive),
        ("R3142", Sensitivity::NotSensitive),
        ("R3193", Sensitivity::NotSensitive),
        ("R0111", Sensitivity::NotSensitive),
        ("R0144", Sensitivity::NotSensitive),
    ] {
        assert_eq!(
            value(&catalog, code, &cpg),
            &FactValue::Methylation(expected)
        );
        assert!(matches!(
            catalog
                .resolve(code, &buffer("rCutSmart", 55_000), None)
                .unwrap(),
            Resolution::Unknown(_)
        ));
        assert!(matches!(
            catalog
                .resolve(code, &buffer("unreviewed mixed buffer", 37_000), None)
                .unwrap(),
            Resolution::Unknown(_)
        ));
    }
}

#[test]
fn new_source_assertions_are_sealed_without_minting_publisher_authentication() {
    let catalog = Catalog::builtin().unwrap();
    let mut changed = catalog.edition().clone();
    let target = changed
        .formulations
        .iter_mut()
        .find(|f| f.id == "neb-r3131")
        .unwrap();
    target.setup.as_mut().unwrap().storage_glycerol_percent = Some(51);
    assert!(Catalog::from_edition(changed.clone()).is_err());
    let newly_authored = Catalog::from_edition(seal(changed).unwrap()).unwrap();
    assert_ne!(newly_authored.content_hash(), catalog.content_hash());
    for code in [
        "R3131", "R3133", "R3140", "R0142", "R3142", "R3156", "R3138", "R0195", "R3195", "R3193",
        "R0111", "R0144",
    ] {
        let record = formulation(&catalog, code);
        let source_id = &record.citations[0].source;
        let source = catalog
            .edition()
            .sources
            .iter()
            .find(|s| &s.id == source_id)
            .unwrap();
        assert_eq!(source.retrieved_on, "2026-11-29");
        assert!(source.url.starts_with("https://www.neb.com/"));
        assert!(source.snapshot.is_none());
        assert_eq!(source.facts_blake3.len(), 64);
        assert_ne!(source.facts_blake3, "0".repeat(64));
    }
}

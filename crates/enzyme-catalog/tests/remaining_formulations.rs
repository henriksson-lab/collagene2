use collagene_enzyme_catalog::{
    Catalog, Condition, FactValue, Formulation, Lookup, MethylationSystem, Resolution, Sensitivity,
    seal, setup::DurationGuidance,
};

fn product<'a>(catalog: &'a Catalog, code: &str) -> &'a Formulation {
    let Lookup::Unique(value) = catalog.lookup_formulation(code) else {
        panic!("exact product {code} is not installed");
    };
    value
}
fn buffer(name: &str, temperature_milli_c: i32) -> Condition {
    Condition::BufferActivity {
        buffer: name.into(),
        temperature_milli_c,
    }
}
fn known<'a>(catalog: &'a Catalog, code: &str, condition: &Condition) -> &'a FactValue {
    let Resolution::Known { value, .. } = catalog.resolve(code, condition, None).unwrap() else {
        panic!("missing source-scoped condition for {code}");
    };
    value
}
#[test]
fn all_known_identities_have_a_product_without_merging_ordinary_and_hf_forms() {
    let catalog = Catalog::builtin().unwrap();
    assert_eq!(catalog.edition().edition, "2026-11-29.5");
    assert_eq!(catalog.edition().enzymes.len(), 250);
    assert_eq!(catalog.edition().formulations.len(), 267);
    assert_eq!(catalog.edition().sources.len(), 286);
    assert_eq!(catalog.edition().hosts.len(), 8);
    assert_eq!(
        catalog.content_hash(),
        "e81ffc5c088b61d6f3b24ca4f50e6acc1ae620ff9280d81c7e9d9b643023d874"
    );
    for enzyme in &catalog.edition().enzymes {
        assert!(
            catalog
                .edition()
                .formulations
                .iter()
                .any(|f| f.enzyme == enzyme.id)
        );
    }
    for (hf, enzyme) in [
        ("R3162", "bsteii"),
        ("R3150", "pvui"),
        ("R3151", "pvuii"),
        ("R3122", "scai"),
        ("R3182", "sphi"),
        ("R3132", "sspi"),
    ] {
        assert_eq!(product(&catalog, hf).enzyme, enzyme);
    }
    // These ordinary products now have independently captured current source facts.
    // Shared nominal cutting identity does not merge exact supplier formulations.
    for (ordinary, hf, enzyme) in [("R0151", "R3151", "pvuii"), ("R0182", "R3182", "sphi")] {
        let ordinary = product(&catalog, ordinary);
        let hf = product(&catalog, hf);
        assert_eq!(ordinary.enzyme, enzyme);
        assert_eq!(ordinary.enzyme, hf.enzyme);
        assert_ne!(ordinary.id, hf.id);
        assert_ne!(ordinary.product_code, hf.product_code);
        for form in [ordinary, hf] {
            assert!(form.citations.iter().any(|citation| {
                catalog.edition().sources.iter().any(|source| {
                    source.id == citation.source
                        && source.url.contains(&form.product_code.to_ascii_lowercase())
                })
            }));
        }
    }
    // These four ordinary products still have no separately curated catalogue record.
    for ordinary in ["R0162", "R0150", "R0122", "R0132"] {
        assert!(matches!(
            catalog.lookup_formulation(ordinary),
            Lookup::Missing
        ));
    }
}
#[test]
fn eighteen_literal_buffer_rows_keep_censored_values_and_product_specific_assays() {
    use FactValue::{LessThanPercent as Less, Percent as P};
    let catalog = Catalog::builtin().unwrap();
    for (code, expected) in [
        ("R0117", [Less(10), P(50), P(50), P(100)]),
        ("R0599", [P(10), P(75), P(100), P(25)]),
        ("R0137", [P(25), P(100), P(50), P(100)]),
        ("R0152", [Less(10), P(100), P(25), P(100)]),
        ("R3162", [Less(10), P(10), Less(10), P(100)]),
        ("R0197", [P(10), P(50), P(50), P(100)]),
        ("R0108", [P(50), P(100), P(25), P(100)]),
        ("R0155", [P(50), P(100), P(100), P(100)]),
        ("R0105", [Less(10), P(75), P(25), P(100)]),
        ("R0171", [P(100), P(50), Less(10), P(100)]),
        ("R0106", [P(75), P(100), P(50), P(100)]),
        ("R3150", [P(25), P(100), P(100), P(100)]),
        ("R3151", [Less(10), Less(10), Less(10), P(100)]),
        ("R0167", [P(25), P(50), Less(10), P(100)]),
        ("R0157", [P(10), P(100), P(10), P(100)]),
        ("R3122", [P(100), P(100), P(10), P(100)]),
        ("R3182", [P(50), P(25), P(10), P(100)]),
        ("R3132", [P(25), P(100), Less(10), P(100)]),
    ] {
        for (name, value) in [
            "NEBuffer r1.1",
            "NEBuffer r2.1",
            "NEBuffer r3.1",
            "rCutSmart",
        ]
        .into_iter()
        .zip(expected)
        {
            assert_eq!(
                known(&catalog, code, &buffer(name, 37_000)),
                &value,
                "{code} {name}"
            );
        }
        let setup = product(&catalog, code).setup.as_ref().unwrap();
        assert_eq!(setup.storage_glycerol_percent, Some(50));
        let assay = setup.unit_assay.as_ref().unwrap();
        assert_eq!(
            (
                assay.enzyme_units,
                assay.substrate_mass_ng,
                assay.volume_nanoliters,
                assay.temperature_milli_c,
                assay.duration_minutes
            ),
            (1, 1000, 50_000, 37_000, 60)
        );
    }
    for (code, substrate, buffer_name) in [
        ("R0599", "pBC4 DNA", "NEBuffer r3.1"),
        ("R0197", "lambda DNA (dam-negative)", "rCutSmart"),
        ("R3150", "pXba DNA", "rCutSmart"),
        ("R0157", "pXba DNA", "rCutSmart"),
    ] {
        let assay = product(&catalog, code)
            .setup
            .as_ref()
            .unwrap()
            .unit_assay
            .as_ref()
            .unwrap();
        assert_eq!(
            (&*assay.substrate, &*assay.buffer),
            (substrate, buffer_name)
        );
    }
}
#[test]
fn identical_hpa_msp_geometry_does_not_erase_source_specific_methylation_qualifications() {
    let catalog = Catalog::builtin().unwrap();
    let cp_g = Condition::Methylation {
        system: MethylationSystem::CpG,
    };
    assert_eq!(
        known(&catalog, "R0171", &cp_g),
        &FactValue::Methylation(Sensitivity::BlockedOverlapping)
    );
    assert_eq!(
        known(&catalog, "R0106", &cp_g),
        &FactValue::Methylation(Sensitivity::NotSensitive)
    );
    assert_eq!(
        known(
            &catalog,
            "R0197",
            &Condition::Methylation {
                system: MethylationSystem::Dam
            }
        ),
        &FactValue::Methylation(Sensitivity::BlockedOverlapping)
    );
    assert!(
        product(&catalog, "R0106")
            .evidence
            .iter()
            .flat_map(|e| &e.qualifiers)
            .any(|q| q.contains("outer-C"))
    );
    assert!(
        product(&catalog, "R0157")
            .evidence
            .iter()
            .flat_map(|e| &e.qualifiers)
            .any(|q| q.contains("two recognition sites"))
    );
    assert!(
        product(&catalog, "R0105")
            .evidence
            .iter()
            .flat_map(|e| &e.qualifiers)
            .any(|q| q.contains("above 5%"))
    );
}
#[test]
fn exact_duration_notes_remain_separate_from_heat_star_and_unknown_contexts() {
    let catalog = Catalog::builtin().unwrap();
    for code in ["R3151", "R3182"] {
        let setup = product(&catalog, code).setup.as_ref().unwrap();
        assert_eq!(
            setup.duration,
            [DurationGuidance::NoAdditionalBenefitBeyond {
                minutes: 60,
                buffer: "rCutSmart".into(),
                temperature_milli_c: 37_000
            }]
        );
        assert!(
            setup
                .citations
                .iter()
                .any(|c| c.locator.contains("no additional enzyme"))
        );
    }
    for code in [
        "R0117", "R0599", "R0137", "R0152", "R3162", "R0197", "R0108", "R0155", "R0105", "R0171",
        "R0106", "R3150", "R0167", "R0157", "R3122", "R3132",
    ] {
        assert!(
            product(&catalog, code)
                .setup
                .as_ref()
                .unwrap()
                .duration
                .is_empty()
        );
    }
    assert!(
        product(&catalog, "R3162")
            .formulation_scope
            .contains("no lot-transition statement")
    );
    for condition in [
        buffer("rCutSmart", 60_000),
        buffer("unreviewed buffer", 37_000),
    ] {
        assert!(matches!(
            catalog.resolve("R3162", &condition, None).unwrap(),
            Resolution::Unknown(_)
        ));
    }
}
#[test]
fn new_product_quantity_or_duration_tampering_requires_a_new_assertion_integrity_seal() {
    let catalog = Catalog::builtin().unwrap();
    let mut changed = catalog.edition().clone();
    let source_before = changed
        .sources
        .iter()
        .find(|s| s.id == "neb-pvuii-hf")
        .unwrap()
        .facts_blake3
        .clone();
    let unrelated_before = changed
        .sources
        .iter()
        .find(|s| s.id == "neb-nhei-hf")
        .unwrap()
        .facts_blake3
        .clone();
    changed
        .formulations
        .iter_mut()
        .find(|f| f.product_code == "R3151")
        .unwrap()
        .setup
        .as_mut()
        .unwrap()
        .unit_assay
        .as_mut()
        .unwrap()
        .volume_nanoliters = 49_000;
    assert!(Catalog::from_edition(changed.clone()).is_err());
    let sealed = seal(changed).unwrap();
    assert_ne!(
        sealed
            .sources
            .iter()
            .find(|s| s.id == "neb-pvuii-hf")
            .unwrap()
            .facts_blake3,
        source_before
    );
    assert_eq!(
        sealed
            .sources
            .iter()
            .find(|s| s.id == "neb-nhei-hf")
            .unwrap()
            .facts_blake3,
        unrelated_before
    );
    assert!(
        sealed
            .sources
            .iter()
            .all(|s| s.facts_blake3.len() == 64 && s.facts_blake3.bytes().any(|b| b != b'0'))
    );
}

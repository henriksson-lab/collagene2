use collagene_enzyme_catalog::{
    Catalog, Condition, FactValue, Formulation, Lookup, MethylationSystem, Resolution, Sensitivity,
};

fn formulation<'a>(catalog: &'a Catalog, code: &str) -> &'a Formulation {
    let Lookup::Unique(formulation) = catalog.lookup_formulation(code) else {
        panic!("missing exact formulation {code}");
    };
    formulation
}

#[test]
fn fastdigest_buffers_and_units_remain_vendor_specific() {
    let catalog = Catalog::builtin().unwrap();
    let forms: Vec<_> = catalog
        .edition()
        .formulations
        .iter()
        .filter(|f| f.vendor == "Thermo Fisher Scientific")
        .collect();
    assert_eq!(forms.len(), 20);
    for form in forms {
        for buffer in ["FastDigest Buffer", "FastDigest Green Buffer"] {
            let condition = Condition::BufferActivity {
                buffer: buffer.into(),
                temperature_milli_c: 37_000,
            };
            assert!(matches!(
                catalog.resolve(&form.id, &condition, None).unwrap(),
                Resolution::Known {
                    value: FactValue::Percent(100),
                    ..
                }
            ));
        }
        assert!(matches!(
            catalog
                .resolve(
                    &form.id,
                    &Condition::BufferActivity {
                        buffer: "rCutSmart".into(),
                        temperature_milli_c: 37_000,
                    },
                    None
                )
                .unwrap(),
            Resolution::Unknown(_)
        ));
        // Proprietary FastDigest units must not become conventional restriction units.
        assert!(
            form.setup
                .as_ref()
                .is_none_or(|setup| setup.unit_assay.is_none())
        );
    }
}

#[test]
fn heat_inactivation_and_methylation_use_exact_product_facts() {
    let catalog = Catalog::builtin().unwrap();
    for (code, temperature, minutes) in [
        ("FD0974", 65_000, 5),
        ("FD0274", 80_000, 5),
        ("FD0504", 80_000, 10),
    ] {
        let setup = formulation(&catalog, code).setup.as_ref().unwrap();
        assert_eq!(setup.heat_inactivation.len(), 1);
        assert_eq!(setup.heat_inactivation[0].temperature_milli_c, temperature);
        assert_eq!(setup.heat_inactivation[0].minutes, minutes);
    }
    for code in ["FD0084", "FD0304", "FD0614", "FD1254"] {
        assert!(formulation(&catalog, code).setup.is_none());
        assert!(
            formulation(&catalog, code)
                .formulation_scope
                .contains("purify")
        );
    }
    for (code, system, expected) in [
        (
            "FD0684",
            MethylationSystem::Dam,
            Sensitivity::BlockedOverlapping,
        ),
        (
            "FD0274",
            MethylationSystem::CpG,
            Sensitivity::ImpairedOverlapping,
        ),
        ("FD0594", MethylationSystem::CpG, Sensitivity::Blocked),
        ("FD0564", MethylationSystem::CpG, Sensitivity::Blocked),
    ] {
        let Resolution::Known { value, .. } = catalog
            .resolve(code, &Condition::Methylation { system }, None)
            .unwrap()
        else {
            panic!("missing methylation fact");
        };
        assert_eq!(value, &FactValue::Methylation(expected));
    }
}

#[test]
fn mlui_hf_and_fastdigest_share_cut_identity_but_not_formulation() {
    let catalog = Catalog::builtin().unwrap();
    let Lookup::Unique(ordinary) = catalog.lookup_enzyme("MluI") else {
        panic!("missing MluI");
    };
    let Lookup::Unique(hf) = catalog.lookup_enzyme("MluI-HF") else {
        panic!("missing external HF name");
    };
    assert_eq!(ordinary.id, "mlui");
    assert_eq!(ordinary, hf);
    assert_eq!(formulation(&catalog, "FD0564").enzyme, ordinary.id);
    assert_eq!(formulation(&catalog, "R3198").enzyme, ordinary.id);
    assert_ne!(
        formulation(&catalog, "FD0564").id,
        formulation(&catalog, "R3198").id
    );
    assert!(matches!(catalog.lookup_enzyme("mluihf"), Lookup::Missing));
}

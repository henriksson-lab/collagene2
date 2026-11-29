//! Positive substrate requirements cannot be erased by recognition geometry.
use collagene_enzyme_catalog::{Catalog, CleavageRequirement, Lookup, seal};
use collagene_model::restriction::{Mechanism, PairedBreak};

#[test]
fn dpni_has_the_literal_positive_requirement_and_neb_scoped_formulation() {
    let catalogue = Catalog::builtin().unwrap();
    let Lookup::Unique(dpni) = catalogue.lookup_enzyme("DpnI") else {
        panic!("canonical DpnI absent")
    };
    assert_eq!(dpni.id, "dpni");
    assert_eq!(dpni.recognition, "GATC");
    assert_eq!(
        dpni.mechanism.require_single_pair().unwrap(),
        PairedBreak { top: 2, bottom: 2 }
    );
    assert_eq!(dpni.requirement, CleavageRequirement::DamN6A);
    let Lookup::Unique(formulation) = catalogue.lookup_formulation("R0176") else {
        panic!("exact NEB formulation absent")
    };
    assert_eq!(formulation.enzyme, "dpni");
    assert!(formulation.formulation_scope.contains("10196884"));
    let setup = formulation.setup.as_ref().unwrap();
    let assay = setup.unit_assay.as_ref().unwrap();
    assert_eq!(assay.substrate, "Dam-methylated pBR322 DNA");
    assert_eq!(assay.enzyme_units, 1);
    assert_eq!(assay.substrate_mass_ng, 1000);
    assert_eq!(assay.volume_nanoliters, 50_000);
    assert_eq!(assay.duration_minutes, 60);
    assert_eq!(setup.storage_glycerol_percent, Some(50));
    assert!(
        setup.duration.is_empty(),
        "no hemi completion time is invented"
    );
    assert!(
        formulation
            .evidence
            .iter()
            .flat_map(|e| &e.citations)
            .any(|c| c.source == "neb-dpni-hemi-faq")
    );
    assert!(
        catalogue
            .edition()
            .enzymes
            .iter()
            .filter(|e| e.id != "dpni")
            .all(|e| e.requirement != CleavageRequirement::DamN6A)
    );
}

#[test]
fn sealing_cannot_disable_positive_activation_or_assign_it_to_another_geometry() {
    let catalogue = Catalog::builtin().unwrap();
    let mut disabled = catalogue.edition().clone();
    disabled
        .enzymes
        .iter_mut()
        .find(|e| e.id == "dpni")
        .unwrap()
        .requirement = CleavageRequirement::None;
    assert!(
        seal(disabled).is_err(),
        "recomputing hashes cannot disable the rule"
    );
    let mut wrong = catalogue.edition().clone();
    wrong
        .enzymes
        .iter_mut()
        .find(|e| e.id == "dpni")
        .unwrap()
        .mechanism = Mechanism::paired(0, 2);
    assert!(seal(wrong).is_err());
    let mut wrong = catalogue.edition().clone();
    wrong
        .enzymes
        .iter_mut()
        .find(|e| e.id == "ecori")
        .unwrap()
        .requirement = CleavageRequirement::DamN6A;
    assert!(seal(wrong).is_err());
    let mut renamed = catalogue.edition().clone();
    let enzyme = renamed.enzymes.iter_mut().find(|e| e.id == "dpni").unwrap();
    enzyme.id = "claimed-dpni".into();
    enzyme.requirement = CleavageRequirement::None;
    assert!(
        seal(renamed).is_err(),
        "reserved DpnI name cannot evade the requirement"
    );
}

#[test]
fn current_requirement_field_is_required_binary_current_and_source_sealed() {
    let catalogue = Catalog::builtin().unwrap();
    let mut missing = serde_json::to_value(catalogue.edition()).unwrap();
    missing["enzymes"][0]
        .as_object_mut()
        .unwrap()
        .remove("requirement");
    assert!(Catalog::from_json(&serde_json::to_vec(&missing).unwrap()).is_err());
    let mut tampered = serde_json::to_value(catalogue.edition()).unwrap();
    tampered["enzymes"][0]["requirement"] = serde_json::json!({"UnknownAssumeCleaved":{}});
    assert!(Catalog::from_json(&serde_json::to_vec(&tampered).unwrap()).is_err());
    for enzyme in &catalogue.edition().enzymes {
        let encoded = postcard::to_allocvec(enzyme).unwrap();
        let decoded: collagene_enzyme_catalog::Enzyme = postcard::from_bytes(&encoded).unwrap();
        assert_eq!(&decoded, enzyme);
    }
    let mut changed = catalogue.edition().clone();
    changed
        .enzymes
        .iter_mut()
        .find(|e| e.id == "dpni")
        .unwrap()
        .citations[0]
        .locator
        .push_str(" changed");
    assert!(Catalog::from_edition(changed).is_err());
}

use collagene_core::cloning::restriction::{catalog, inspection};
use collagene_model::{Error, Molecule, Topology};

#[test]
fn dpni_recognition_is_available_but_cannot_enter_assumed_complete_product_paths() {
    let installed = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&installed, &["dpni".into()]).unwrap();
    assert_eq!(
        selection.enzymes[0].requirement,
        catalog::catalog::CleavageRequirement::DamN6A
    );
    let enzymes = selection.recognition_enzymes(&installed).unwrap();
    let source =
        Molecule::dna("Independent canonical motif", "AAGATCTT", Topology::Linear).unwrap();
    let options = inspection::InspectionOptions::default();
    let scan = inspection::scan("template", &source, &enzymes, &options).unwrap();
    assert!(scan.scan_complete);
    assert_eq!(scan.sites.len(), 1);
    assert_eq!(scan.sites[0].recognition_start, 2);
    assert_eq!(
        (
            scan.sites[0].cuts[0]
                .bounded
                .map(|cut| cut.require_pair().unwrap().top as usize),
            scan.sites[0].cuts[0]
                .bounded
                .map(|cut| cut.require_pair().unwrap().bottom as usize)
        ),
        (Some(4), Some(4))
    );
    assert!(!scan.products_determined);
    assert!(scan.fragments.is_empty());
    assert!(matches!(
        selection.assumed_cleavage_enzymes(&installed),
        Err(Error::Unsupported(_))
    ));
    assert!(
        catalog::source_preflight(&installed, &selection, "template", &source, &options).is_err()
    );
    assert!(
        catalog::batch_revision(&installed, &selection, "template", &source, &options).is_err()
    );
    assert!(
        catalog::product_revision(&installed, &selection, "template", &source, &options, 0)
            .is_err()
    );
    assert!(catalog::inspect(&installed, &selection, "template", &source, &options).is_err());
    let ordinary = catalog::select(&installed, &["ecori".into()]).unwrap();
    assert!(ordinary.assumed_cleavage_enzymes(&installed).is_ok());
}

#[test]
fn profile_and_selection_preserve_exact_positive_requirement_and_current_formulation_pins() {
    let installed = catalog::builtin_catalog().unwrap();
    let profile = catalog::ProfileRef::dpni_current().unwrap();
    profile.validate_for(&installed).unwrap();
    assert_eq!(profile.formulation(&installed).unwrap().id, "neb-r0176");
    let encoded = postcard::to_allocvec(&profile).unwrap();
    let decoded: catalog::ProfileRef = postcard::from_bytes(&encoded).unwrap();
    assert_eq!(profile, decoded);
    let mut disabled = profile.clone();
    disabled.selection.enzymes[0].requirement = catalog::catalog::CleavageRequirement::None;
    assert!(disabled.validate_for(&installed).is_err());
    let mut wrong = profile.clone();
    wrong.formulation_id = "neb-r0101".into();
    assert!(wrong.validate_for(&installed).is_err());
    let mut stale = profile.clone();
    stale.selection.catalog_content_hash = "0".repeat(64);
    assert!(
        stale.validate().is_ok(),
        "documentary shape never asserts installed membership"
    );
    assert!(matches!(
        stale.validate_for(&installed),
        Err(Error::Format(_))
    ));
    let mut missing = serde_json::to_value(&profile).unwrap();
    missing["selection"]["enzymes"][0]
        .as_object_mut()
        .unwrap()
        .remove("requirement");
    assert!(serde_json::from_value::<catalog::ProfileRef>(missing).is_err());
}

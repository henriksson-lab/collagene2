use super::*;
fn volume(numerator: u64, denominator: u64) -> Volume {
    Volume::from_unit(
        Rational::new(numerator, denominator).unwrap(),
        VolumeUnit::Microliter,
    )
    .unwrap()
}
fn choices() -> Vec<ChosenFormulation> {
    vec![ChosenFormulation {
        enzyme_id: "explicit-enzyme".into(),
        formulation_id: Some("explicit-formulation".into()),
    }]
}
fn stock(id: &str) -> Component {
    Component {
        id: id.into(),
        label: "Caller-declared enzyme stock".into(),
        volume: Some(volume(1, 2)),
        glycerol_fraction: Some(Rational::new(1, 2).unwrap()),
        enzyme: Some(EnzymeStock {
            enzyme_id: "explicit-enzyme".into(),
            formulation_id: "explicit-formulation".into(),
            units_per_microliter: Some(Rational::integer(20)),
        }),
    }
}
fn fixture() -> Context {
    Context {
        final_volume: Some(volume(20, 1)),
        components_complete: true,
        components: vec![
            stock("stock-a"),
            stock("stock-b"),
            Component {
                id: "water".into(),
                label: "Explicit glycerol-free water".into(),
                volume: Some(volume(19, 1)),
                glycerol_fraction: Some(Rational::ZERO),
                enzyme: None,
            },
        ],
        substrate: Some(Substrate {
            description: "Caller-declared DNA".into(),
            mass: Some(Mass::from_unit(Rational::integer(500), MassUnit::Nanogram).unwrap()),
        }),
    }
}
#[test]
fn literal_two_stocks_sum_exact_units_glycerol_and_units_per_positive_microgram() {
    let report = Report::assess(&fixture(), &choices()).unwrap();
    assert_eq!(report.component_volume.known, volume(20, 1));
    assert_eq!(report.glycerol_volume.known, volume(1, 2));
    assert!(report.component_volume.complete && report.glycerol_volume.complete);
    assert_eq!(
        report.final_glycerol_fraction,
        Some(Rational::new(1, 40).unwrap())
    );
    assert_eq!(report.enzymes[0].known_units, Rational::integer(20));
    assert_eq!(
        report.enzymes[0].units_per_microgram,
        Some(Rational::integer(40))
    );
    assert!(report.enzymes[0].complete);
    assert_eq!(
        report.components[0].enzyme_units,
        Some(Rational::integer(10))
    );
    report.validate_for(&fixture(), &choices()).unwrap();
    assert!(
        report
            .protocol_lines(&[])
            .unwrap()
            .iter()
            .any(|line| line.contains("1/40"))
    );
}
#[test]
fn missing_operands_and_incomplete_contributors_remain_unknown_with_known_partial_sums() {
    let mut context = fixture();
    context.components[2].glycerol_fraction = None;
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(
        report.known_glycerol_fraction,
        Some(Rational::new(1, 40).unwrap())
    );
    assert_eq!(report.final_glycerol_fraction, None);
    assert!(!report.glycerol_volume.complete);
    assert_eq!(report.glycerol_volume.missing_components, ["water"]);
    // Glycerol uncertainty is independent of the fully declared enzyme amounts.
    assert!(report.enzymes[0].complete);
    context.components[0].volume = None;
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(report.enzymes[0].known_units, Rational::integer(10));
    assert!(!report.enzymes[0].complete);
    assert_eq!(report.enzymes[0].units_per_microgram, None);
    context.components[0].volume = Some(volume(1, 2));
    context.components[2].glycerol_fraction = Some(Rational::ZERO);
    context.components_complete = false;
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(report.final_glycerol_fraction, None);
    assert!(!report.enzymes[0].complete);
    assert_eq!(report.enzymes[0].known_units, Rational::integer(20));
}
#[test]
fn zero_volume_does_not_invent_a_missing_fraction_and_underfill_does_not_invent_water() {
    let mut context = fixture();
    context.components[2].volume = Some(Volume::ZERO);
    context.components[2].glycerol_fraction = None;
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(report.final_glycerol_fraction, None);
    assert_eq!(report.glycerol_volume.missing_components, ["water"]);
    assert!(!report.component_volume.complete);
    assert!(
        report
            .unknowns
            .iter()
            .any(|message| message.contains("unaccounted volume"))
    );
}
#[test]
fn final_volume_and_substrate_mass_are_required_for_their_respective_ratios() {
    let mut context = fixture();
    context.final_volume = None;
    context.substrate.as_mut().unwrap().mass = None;
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(report.known_glycerol_fraction, None);
    assert_eq!(report.final_glycerol_fraction, None);
    assert_eq!(report.enzymes[0].units_per_microgram, None);
    assert!(report.enzymes[0].complete);
}
#[test]
fn absent_stock_is_unknown_and_stock_formulations_are_never_guessed_from_a_choice() {
    let mut context = fixture();
    context
        .components
        .iter_mut()
        .for_each(|component| component.enzyme = None);
    let report = Report::assess(&context, &choices()).unwrap();
    assert_eq!(report.enzymes[0].known_units, Rational::ZERO);
    assert!(!report.enzymes[0].complete);
    let mut mismatched = choices();
    mismatched[0].formulation_id = None;
    assert!(Report::assess(&fixture(), &mismatched).is_err());
    let mut wrong = fixture();
    wrong.components[0].enzyme.as_mut().unwrap().formulation_id = "another-formulation".into();
    assert!(Report::assess(&wrong, &choices()).is_err());
}
#[test]
fn structural_duplicates_overfill_invalid_fractions_and_zero_denominators_refuse() {
    let mut context = fixture();
    context.components[1].id = context.components[0].id.clone();
    assert!(context.validate().is_err());
    let mut context = fixture();
    context.final_volume = Some(volume(1, 1));
    context.components_complete = false;
    assert!(context.validate().is_err());
    context.final_volume = Some(volume(20, 1));
    context.components[0].glycerol_fraction = Some(Rational::integer(2));
    assert!(context.validate().is_err());
    context.components[0].glycerol_fraction = Some(Rational::ZERO);
    context.final_volume = Some(Volume::ZERO);
    assert!(context.validate().is_err());
    context.final_volume = Some(volume(20, 1));
    context.substrate.as_mut().unwrap().mass = Some(Mass::ZERO);
    assert!(context.validate().is_err());
    assert!(Rational::new(1, 0).is_err());
    assert!(Rational::parse_decimal("-0.1").is_err());
}
#[test]
fn actual_checked_arithmetic_and_component_admission_refuse_excess_before_returning_a_report() {
    let mut context = fixture();
    context.components[0].volume = Some(volume(2, 1));
    context.components[2].volume = Some(volume(17, 1));
    context.components[0]
        .enzyme
        .as_mut()
        .unwrap()
        .units_per_microliter = Some(Rational::integer(u64::MAX));
    assert!(Report::assess(&context, &choices()).is_err());
    let mut context = fixture();
    context.components = (0..129)
        .map(|index| stock(&format!("component-{index}")))
        .collect();
    assert!(matches!(context.validate(), Err(Error::TooLarge)));
}
#[test]
fn report_tampering_and_missing_nullable_fields_do_not_restore_arithmetic_authority() {
    let context = fixture();
    let mut report = Report::assess(&context, &choices()).unwrap();
    report.enzymes[0].known_units = Rational::integer(7);
    report.report_revision = report.identity().unwrap();
    assert!(report.validate().is_err());
    let mut report = Report::assess(&context, &choices()).unwrap();
    report.enzymes[0].units_per_microgram = Some(Rational::integer(7));
    report.report_revision = report.identity().unwrap();
    assert!(report.validate_for(&context, &choices()).is_err());
    let mut value = serde_json::to_value(&context).unwrap();
    value.as_object_mut().unwrap().remove("final_volume");
    assert!(serde_json::from_value::<Context>(value).is_err());
    let mut value = serde_json::to_value(&context).unwrap();
    value["components"][0]
        .as_object_mut()
        .unwrap()
        .remove("glycerol_fraction");
    assert!(serde_json::from_value::<Context>(value).is_err());
    let mut value = serde_json::to_value(&context).unwrap();
    value["components"][0]["glycerol_fraction"]["numerator"] = serde_json::json!("-1");
    assert!(serde_json::from_value::<Context>(value).is_err());
}

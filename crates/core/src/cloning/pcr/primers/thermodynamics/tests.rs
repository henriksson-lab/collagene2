//! Independent scalar observations/derivations, not fitted-to-implementation targets.
use super::*;
use crate::cloning::pcr::primers::ThermoConditions;
fn free(m: f64, z: f64) -> SaltModel {
    SaltModel::Owczarzy2008 {
        sodium_molar: z,
        potassium_molar: 0.0,
        protonated_tris_molar: 0.0,
        magnesium: Magnesium::Free { molar: m },
    }
}
fn near(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() < tolerance,
        "{actual} != {expected}"
    );
}
#[test]
fn published_worked_and_held_out_buffer_examples_reproduce_scalar_predictions() {
    // 2008 worked example; SI TableS2 pS7 (14mer); pS6 (9mer).
    // Reference Tm is measured, deliberately independent of our NN baseline.
    for (n, gc, tref, m, z, expected, branch) in [
        (
            20,
            0.6,
            76.3,
            0.0015,
            0.005,
            67.89355674485142,
            Branch::MagnesiumDominant,
        ),
        (
            14,
            0.5,
            60.8,
            0.020,
            0.055,
            57.271796168431365,
            Branch::CompetingIons,
        ),
    ] {
        let (evidence, _, temperature) =
            reciprocal_correction(&free(m, z), n, gc, tref + 273.15, false).unwrap();
        near(temperature - 273.15, expected, 1e-9);
        assert!(matches!(evidence,Correction::ReciprocalTemperature{branch:b,..} if b==branch));
    }
    let (_, _, source_as_1m) =
        reciprocal_correction(&free(0.0, 0.417), 9, 4.0 / 9.0, 36.8 + 273.15, false).unwrap();
    // Recover the 1M reference by subtracting the independently tabulated source correction.
    let source_correction = 2.5063836421962958e-5;
    let reference = 1.0 / (1.0 / (36.8 + 273.15) - source_correction);
    let (_, scope, target) =
        reciprocal_correction(&free(0.001, 0.110), 9, 4.0 / 9.0, reference, false).unwrap();
    near(target - 273.15, 32.518080096910296, 1e-9);
    assert_eq!(scope, Applicability::Extrapolated);
    assert!(source_as_1m < 36.8 + 273.15);
}
#[test]
fn chelation_positive_root_agrees_with_independent_bound_complex_bisection() {
    for (m, d, expected) in [
        (0.0015, 0.0008, 0.000734719819293077),
        (0.001, 0.001, 1.0 / 6000.0),
        (0.001, 0.002, 0.0000313094074257865),
        (0.0015, 0.0, 0.0015),
    ] {
        let mg = Magnesium::EstimatedDntp2008 {
            total_magnesium_molar: m,
            total_dntp_molar: d,
        };
        let actual = mg.free_molar();
        near(actual, expected, 1e-15);
        let (mut lower, mut upper) = (0.0_f64, m.min(d));
        for _ in 0..100 {
            let bound = (lower + upper) / 2.0;
            if bound < 30000.0 * (m - bound) * (d - bound) {
                lower = bound;
            } else {
                upper = bound;
            }
        }
        near(actual, m - (lower + upper) / 2.0, 1e-15);
    }
    // Equal totals do not mean zero free Mg: the resulting salt branch is mixed.
    let model = SaltModel::Owczarzy2008 {
        sodium_molar: 0.0,
        potassium_molar: 0.05,
        protonated_tris_molar: 0.005,
        magnesium: Magnesium::EstimatedDntp2008 {
            total_magnesium_molar: 0.001,
            total_dntp_molar: 0.001,
        },
    };
    let (evidence, _, _) = reciprocal_correction(&model, 20, 0.5, 340.0, false).unwrap();
    assert!(matches!(
        evidence,
        Correction::ReciprocalTemperature {
            branch: Branch::CompetingIons,
            ..
        }
    ));
}
#[test]
fn explicit_current_conditions_reject_missing_old_unknown_and_outside_chemistry() {
    assert!(
        serde_json::from_str::<ThermoConditions>(
            r#"{"sodium_molar":0.05,"total_strand_molar":5e-7}"#
        )
        .is_err()
    );
    assert!(serde_json::from_str::<ThermoConditions>(r#"{"model":{"Owczarzy2008":{"sodium_molar":0.05,"potassium_molar":0.0,"protonated_tris_molar":0.0}},"total_strand_molar":5e-7}"#).is_err());
    for invalid in [-0.001, 0.601, f64::NAN, f64::INFINITY] {
        assert!(free(invalid, 0.05).validate().is_err());
    }
    let unrelated_buffer = SaltModel::Owczarzy2008 {
        sodium_molar: 0.05,
        potassium_molar: 0.0,
        protonated_tris_molar: 0.005,
        magnesium: Magnesium::EstimatedDntp2008 {
            total_magnesium_molar: 0.0015,
            total_dntp_molar: 0.0008,
        },
    };
    assert!(unrelated_buffer.validate().is_err());
    assert!(free(0.0015, 0.0).validate().is_err());
    assert!(free(0.0015, 0.05).sodium_for_mismatch().is_err());
}
#[test]
fn mixed_report_preserves_reference_totals_and_refuses_tampered_correction_pin_or_scope() {
    let sodium = ThermoConditions {
        model: SaltModel::SodiumEntropy1998 { sodium_molar: 1.0 },
        total_strand_molar: 2e-6,
    };
    let mixed = ThermoConditions {
        model: free(0.0015, 0.005),
        total_strand_molar: 2e-6,
    };
    let sequence = "AAGGCGAGTCAGGCTCAGTG";
    let baseline = sodium.perfect_duplex_tm(sequence).unwrap();
    let report = mixed.perfect_duplex_tm(sequence).unwrap();
    assert_eq!(baseline.delta_h_kcal_per_mol, report.delta_h_kcal_per_mol);
    assert_eq!(
        baseline.delta_s_cal_per_mol_kelvin_at_1m,
        report.delta_s_cal_per_mol_kelvin_at_1m
    );
    let Correction::ReciprocalTemperature {
        reference_tm_kelvin_at_1m,
        correction_per_kelvin,
        ..
    } = report.correction
    else {
        panic!("wrong correction")
    };
    near(reference_tm_kelvin_at_1m, baseline.tm_c + 273.15, 1e-12);
    near(correction_per_kelvin, 7.05370661412384e-5, 1e-15);
    report.validate_for_conditions(&mixed).unwrap();
    let mut forged = report.clone();
    forged.parameter_revision = "0".repeat(64);
    assert!(forged.validate_for_conditions(&mixed).is_err());
    let mut forged = report.clone();
    forged.applicability = Applicability::Extrapolated;
    assert!(forged.validate_for_conditions(&mixed).is_err());
    let mut forged = report.clone();
    forged.tm_c += 1.0;
    assert!(forged.validate_for_conditions(&mixed).is_err());
    assert!(report.validate_for_conditions(&sodium).is_err());
    assert!(mixed.perfect_duplex_tm("ACGTACGTACGT").is_err());
    assert!(mixed.perfect_duplex_tm("AAAAAAAAAAAA").is_err());
    assert!(mixed.perfect_duplex_tm("AAGGCGAGTCAGGCTCAGTN").is_err());
    let reverse = collagene_model::Sequence::dna(sequence)
        .unwrap()
        .reverse_complement()
        .unwrap();
    near(
        mixed.perfect_duplex_tm(reverse.as_str()).unwrap().tm_c,
        report.tm_c,
        1e-10,
    );
}
#[test]
fn branch_and_primary_ranges_are_explicit_instead_of_silent_extrapolation() {
    let cases = [
        (0.0, 0.1, Branch::MonovalentDominant),
        (1e-6, 0.1, Branch::MonovalentDominant),
        (0.0015, 0.055, Branch::CompetingIons),
        (0.0015, 0.005, Branch::MagnesiumDominant),
    ];
    for (m, z, expected) in cases {
        let (evidence, _, _) = reciprocal_correction(&free(m, z), 20, 0.6, 349.45, false).unwrap();
        assert!(
            matches!(evidence,Correction::ReciprocalTemperature{branch,..} if branch==expected)
        );
    }
    let (_, scope, _) = reciprocal_correction(&free(0.0, 0.001), 20, 0.6, 349.45, false).unwrap();
    assert_eq!(scope, Applicability::Extrapolated);
    let (_, scope, _) =
        reciprocal_correction(&free(0.0015, 0.005), 40, 0.6, 349.45, false).unwrap();
    assert_eq!(scope, Applicability::Extrapolated);
    assert!(reciprocal_correction(&free(0.0015, 0.005), 61, 0.6, 349.45, false).is_err());
}

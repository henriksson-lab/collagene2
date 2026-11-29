//! Independently encoded equation facts, not upstream software or configuration.
//! Owczarzy et al. 2008, DOI 10.1021/bi702363u, Eqs 3/4/16–20 and Table 2.
//! No paper/SI assets or full experimental tables are redistributed here.
pub mod canonical;
pub mod structure;
use collagene_model::Error;
use serde::{Deserialize, Serialize};

pub const MIXED_MODEL: &str =
    "Owczarzy2008 perfect DNA duplex; reciprocal-temperature salt correction";
pub const PARAMETER_EDITION: &str = "primer-salt-parameters-1";
const PARAMETER_FACTS: &str = "primer-salt-parameters-1;SantaLucia1998:0.368;Owczarzy2008:eq4:4.29,-3.95,9.40e-6;eq16:3.92e-5,-9.11e-6,6.26e-5,1.42e-5,-4.82e-4,5.25e-4,8.31e-5;eq18:0.843,-0.352;eq19:1.279,-4.03e-3,-8.03e-3;eq20:0.486,-0.258,5.25e-3;Ka30000;R<0.22,0.22<=R<6,R>=6;DNA9..60,GC0.2..0.8,nonself";

pub fn parameter_revision() -> String {
    blake3::hash(PARAMETER_FACTS.as_bytes())
        .to_hex()
        .to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum SaltModel {
    SodiumEntropy1998 {
        sodium_molar: f64,
    },
    Owczarzy2008 {
        sodium_molar: f64,
        potassium_molar: f64,
        /// Protonated concentration, not total analytical Tris.
        protonated_tris_molar: f64,
        magnesium: Magnesium,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Magnesium {
    Free {
        molar: f64,
    },
    /// Conditional Eq17 approximation, Ka=30000 M^-1, only for the declared
    /// 50mM KCl / 10mM total Tris (5mM protonated convention) source buffer.
    EstimatedDntp2008 {
        total_magnesium_molar: f64,
        /// Sum of all four dNTPs, never the concentration of each component.
        total_dntp_molar: f64,
    },
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Branch {
    MonovalentDominant,
    CompetingIons,
    MagnesiumDominant,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Correction {
    SodiumEntropy {
        corrected_delta_s_cal_per_mol_kelvin: f64,
    },
    ReciprocalTemperature {
        reference_tm_kelvin_at_1m: f64,
        correction_per_kelvin: f64,
        free_magnesium_molar: f64,
        monovalent_molar: f64,
        ratio_sqrt_mg_over_mon: f64,
        branch: Branch,
    },
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Applicability {
    /// Existing sodium model's declared computational admission.
    SodiumModel,
    /// Inside published length/GC/ion ranges, not universal validation of all
    /// sequences or a claim that the full Cartesian rectangle was measured.
    WithinPrimaryRanges,
    /// Outside a fitted length/GC/ion range; retained as an explicit estimate.
    Extrapolated,
}
impl Applicability {
    pub fn label(self) -> &'static str {
        match self {
            Self::SodiumModel => "Declared sodium model",
            Self::WithinPrimaryRanges => "Within primary experimental ranges; conditional estimate",
            Self::Extrapolated => "Outside fitted experimental ranges; extrapolated estimate",
        }
    }
}
fn concentration(value: f64, maximum: f64) -> bool {
    value.is_finite() && (0.0..=maximum).contains(&value)
}
fn bad(text: &str) -> Error {
    Error::Unsupported(format!("primer thermodynamics: {text}"))
}
impl SaltModel {
    pub fn validate(&self) -> Result<(), Error> {
        match self {
            Self::SodiumEntropy1998 { sodium_molar } => {
                if !sodium_molar.is_finite() || !(0.01..=1.0).contains(sodium_molar) {
                    return Err(bad("sodium model requires 0.01–1 M sodium"));
                }
            }
            Self::Owczarzy2008 {
                sodium_molar,
                potassium_molar,
                protonated_tris_molar,
                magnesium,
            } => {
                let monovalent = sodium_molar + potassium_molar + protonated_tris_molar;
                if !concentration(*sodium_molar, 1.0)
                    || !concentration(*potassium_molar, 1.0)
                    || !concentration(*protonated_tris_molar, 0.1)
                    || !(0.001..=1.0).contains(&monovalent)
                {
                    return Err(bad(
                        "mixed model requires known Na/K/protonated Tris, total monovalent 1 mM–1 M; protonated Tris at most 100 mM",
                    ));
                }
                match magnesium {
                    Magnesium::Free { molar } if concentration(*molar, 0.6) => (),
                    Magnesium::EstimatedDntp2008 {
                        total_magnesium_molar,
                        total_dntp_molar,
                    } if concentration(*total_magnesium_molar, 0.02)
                        && concentration(*total_dntp_molar, 0.02)
                        && *sodium_molar == 0.0
                        && (*potassium_molar - 0.05).abs() <= 1e-12
                        && (*protonated_tris_molar - 0.005).abs() <= 1e-12 =>
                    {
                        ()
                    }
                    _ => {
                        return Err(bad(
                            "declare free Mg (0–0.6 M), or bounded total Mg/dNTP in the explicit 50 mM KCl / 5 mM protonated-Tris Ka approximation",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
    pub fn description(&self) -> String {
        match self {
            Self::SodiumEntropy1998 { sodium_molar } => {
                format!("Sodium {} mM", sodium_molar * 1000.0)
            }
            Self::Owczarzy2008 {
                sodium_molar,
                potassium_molar,
                protonated_tris_molar,
                magnesium,
            } => {
                let magnesium = match magnesium {
                    Magnesium::Free { molar } => format!("declared free Mg {} mM", molar * 1000.0),
                    Magnesium::EstimatedDntp2008 {
                        total_magnesium_molar,
                        total_dntp_molar,
                    } => format!(
                        "total Mg {} mM; total dNTP {} mM; conditional Ka estimate",
                        total_magnesium_molar * 1000.0,
                        total_dntp_molar * 1000.0
                    ),
                };
                format!(
                    "Na {} mM; K {} mM; protonated Tris {} mM; {magnesium}",
                    sodium_molar * 1000.0,
                    potassium_molar * 1000.0,
                    protonated_tris_molar * 1000.0
                )
            }
        }
    }
    pub fn label(&self) -> &'static str {
        match self {
            Self::SodiumEntropy1998 { .. } => super::TM_MODEL,
            Self::Owczarzy2008 { .. } => MIXED_MODEL,
        }
    }
    pub fn sodium_for_mismatch(&self) -> Result<f64, Error> {
        self.validate()?;
        match self {
            Self::SodiumEntropy1998 { sodium_molar } => Ok(*sodium_molar),
            _ => Err(bad(
                "single-mismatch parameters support only the explicit sodium model; mixed-ion mismatch Tm is unavailable",
            )),
        }
    }
}
impl Magnesium {
    /// Stable positive root of the declared 1:1 mass-balance approximation.
    fn free_molar(&self) -> f64 {
        match *self {
            Self::Free { molar } => molar,
            Self::EstimatedDntp2008 {
                total_magnesium_molar: m,
                total_dntp_molar: d,
            } => {
                if m == 0.0 || d == 0.0 {
                    return m;
                }
                let kd = 1.0 / 30000.0;
                let b = d - m + kd;
                let root = (b * b + 4.0 * kd * m).sqrt();
                if b >= 0.0 {
                    2.0 * kd * m / (root + b)
                } else {
                    (root - b) / 2.0
                }
            }
        }
    }
}

/// Scalar correction only: no NN summation, folding search or hidden ion defaults.
pub(super) fn reciprocal_correction(
    model: &SaltModel,
    length: usize,
    gc: f64,
    reference_tm_kelvin: f64,
    self_complementary: bool,
) -> Result<(Correction, Applicability, f64), Error> {
    model.validate()?;
    let SaltModel::Owczarzy2008 {
        sodium_molar,
        potassium_molar,
        protonated_tris_molar,
        magnesium,
    } = model
    else {
        return Err(bad(
            "reciprocal correction requires explicit mixed-ion model",
        ));
    };
    if !(9..=60).contains(&length)
        || !gc.is_finite()
        || !(0.2..=0.8).contains(&gc)
        || self_complementary
    {
        return Err(bad(
            "mixed-ion scope requires non-self-complementary perfect DNA, 9–60 paired bases and 20–80% GC; longer than 30 bases is extrapolation",
        ));
    }
    let z = sodium_molar + potassium_molar + protonated_tris_molar;
    let m = magnesium.free_molar();
    let ratio = m.sqrt() / z;
    let (branch, correction) = if ratio < 0.22 {
        let l = z.ln();
        (
            Branch::MonovalentDominant,
            (4.29 * gc - 3.95) * 1e-5 * l + 9.40e-6 * l * l,
        )
    } else {
        let (mut a, b, c, mut d, e, f, mut g) = (
            3.92e-5, -9.11e-6, 6.26e-5, 1.42e-5, -4.82e-4, 5.25e-4, 8.31e-5,
        );
        let branch = if ratio < 6.0 {
            let l = z.ln();
            a *= 0.843 - 0.352 * z.sqrt() * l;
            d *= 1.279 - 4.03e-3 * l - 8.03e-3 * l * l;
            g *= 0.486 - 0.258 * l + 5.25e-3 * l * l * l;
            Branch::CompetingIons
        } else {
            Branch::MagnesiumDominant
        };
        let l = m.ln();
        (
            branch,
            a + b * l + gc * (c + d * l) + (e + f * l + g * l * l) / (2.0 * (length - 1) as f64),
        )
    };
    let applicability = if length >= 10
        && length <= 30
        && (if branch == Branch::MonovalentDominant {
            (0.069..=1.0).contains(&z)
        } else {
            (0.0005..=0.6).contains(&m)
        })
        && (branch != Branch::CompetingIons || (length >= 15 && (0.3..=0.73).contains(&gc)))
    {
        Applicability::WithinPrimaryRanges
    } else {
        Applicability::Extrapolated
    };
    let tm = 1.0 / (1.0 / reference_tm_kelvin + correction);
    if !tm.is_finite() || tm <= 0.0 || !correction.is_finite() {
        return Err(bad("undefined positive absolute temperature"));
    }
    Ok((
        Correction::ReciprocalTemperature {
            reference_tm_kelvin_at_1m: reference_tm_kelvin,
            correction_per_kelvin: correction,
            free_magnesium_molar: m,
            monovalent_molar: z,
            ratio_sqrt_mg_over_mon: ratio,
            branch,
        },
        applicability,
        tm,
    ))
}

#[cfg(test)]
mod tests;

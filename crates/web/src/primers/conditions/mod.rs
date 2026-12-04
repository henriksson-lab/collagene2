//! One typed conditions draft shared by single-primer and collection review.
#[cfg(target_arch = "wasm32")]
pub mod view;
use collagene_core::cloning::pcr::primers::{
    ThermoConditions,
    thermodynamics::{Magnesium, SaltModel},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Sodium,
    MixedFree,
    MixedEstimated,
}
#[derive(Debug, Clone, Copy)]
pub enum Field {
    Sodium,
    Potassium,
    Tris,
    Magnesium,
    Dntp,
    Strands,
}
impl Field {
    pub fn label(self) -> &'static str {
        match self {
            Self::Sodium => "Sodium (mM)",
            Self::Potassium => "Potassium (mM)",
            Self::Tris => "Protonated Tris (mM)",
            Self::Magnesium => "Magnesium (mM)",
            Self::Dntp => "Total dNTP, all four combined (mM)",
            Self::Strands => "Total equal strands (nM)",
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Draft {
    pub mode: Mode,
    pub sodium: String,
    pub potassium: String,
    pub tris: String,
    pub magnesium: String,
    pub dntp: String,
    pub strands: String,
}
impl Default for Draft {
    fn default() -> Self {
        Self {
            mode: Mode::Sodium,
            sodium: "50".into(),
            potassium: "50".into(),
            tris: "5".into(),
            magnesium: "1.5".into(),
            dntp: "0.8".into(),
            strands: "500".into(),
        }
    }
}
impl Draft {
    pub fn from_conditions(conditions: &ThermoConditions) -> Self {
        let text = |value: f64| {
            let rounded = value.round();
            if (value - rounded).abs() <= f64::EPSILON * value.abs().max(1.0) * 8.0 {
                rounded.to_string()
            } else {
                value.to_string()
            }
        };
        let mut draft = Self::default();
        draft.strands = text(conditions.total_strand_molar * 1e9);
        match &conditions.model {
            SaltModel::SodiumEntropy1998 { sodium_molar } => {
                draft.mode = Mode::Sodium;
                draft.sodium = text(sodium_molar * 1000.0);
            }
            SaltModel::Owczarzy2008 {
                sodium_molar,
                potassium_molar,
                protonated_tris_molar,
                magnesium,
            } => {
                draft.sodium = text(sodium_molar * 1000.0);
                draft.potassium = text(potassium_molar * 1000.0);
                draft.tris = text(protonated_tris_molar * 1000.0);
                match magnesium {
                    Magnesium::Free { molar } => {
                        draft.mode = Mode::MixedFree;
                        draft.magnesium = text(molar * 1000.0);
                    }
                    Magnesium::EstimatedDntp2008 {
                        total_magnesium_molar,
                        total_dntp_molar,
                    } => {
                        draft.mode = Mode::MixedEstimated;
                        draft.magnesium = text(total_magnesium_molar * 1000.0);
                        draft.dntp = text(total_dntp_molar * 1000.0);
                    }
                }
            }
        }
        draft
    }
    pub fn value(&self, field: Field) -> &str {
        match field {
            Field::Sodium => &self.sodium,
            Field::Potassium => &self.potassium,
            Field::Tris => &self.tris,
            Field::Magnesium => &self.magnesium,
            Field::Dntp => &self.dntp,
            Field::Strands => &self.strands,
        }
    }
    pub fn set(&mut self, field: Field, value: String) {
        *match field {
            Field::Sodium => &mut self.sodium,
            Field::Potassium => &mut self.potassium,
            Field::Tris => &mut self.tris,
            Field::Magnesium => &mut self.magnesium,
            Field::Dntp => &mut self.dntp,
            Field::Strands => &mut self.strands,
        } = value;
    }
    pub fn identity_fields(&self) -> Vec<String> {
        let mut values = vec![format!("{:?}", self.mode)];
        values.extend(
            [
                Field::Sodium,
                Field::Potassium,
                Field::Tris,
                Field::Magnesium,
                Field::Dntp,
                Field::Strands,
            ]
            .map(|f| self.value(f).to_string()),
        );
        values
    }
    fn number(&self, field: Field, factor: f64) -> Result<f64, String> {
        let text = self.value(field);
        if text.len() > 64 {
            return Err("Condition value is too long.".into());
        }
        text.trim()
            .parse::<f64>()
            .map(|v| v * factor)
            .map_err(|_| format!("Enter {}.", field.label()))
    }
    pub fn prepare(&self) -> Result<ThermoConditions, String> {
        let sodium_molar = self.number(Field::Sodium, 0.001)?;
        let model = match self.mode {
            Mode::Sodium => SaltModel::SodiumEntropy1998 { sodium_molar },
            Mode::MixedFree | Mode::MixedEstimated => SaltModel::Owczarzy2008 {
                sodium_molar,
                potassium_molar: self.number(Field::Potassium, 0.001)?,
                protonated_tris_molar: self.number(Field::Tris, 0.001)?,
                magnesium: if self.mode == Mode::MixedFree {
                    Magnesium::Free {
                        molar: self.number(Field::Magnesium, 0.001)?,
                    }
                } else {
                    Magnesium::EstimatedDntp2008 {
                        total_magnesium_molar: self.number(Field::Magnesium, 0.001)?,
                        total_dntp_molar: self.number(Field::Dntp, 0.001)?,
                    }
                },
            },
        };
        let conditions = ThermoConditions {
            model,
            total_strand_molar: self.number(Field::Strands, 1e-9)?,
        };
        conditions.validate().map_err(|e| e.to_string())?;
        Ok(conditions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn typed_draft_retains_explicit_mode_units_and_all_action_guard_fields() {
        let mut draft = Draft::default();
        assert!(matches!(
            draft.prepare().unwrap().model,
            SaltModel::SodiumEntropy1998 { sodium_molar } if (sodium_molar - 0.05).abs() < 1e-12
        ));
        let original = draft.identity_fields();
        draft.mode = Mode::MixedEstimated;
        // Sodium50 cannot masquerade as the source-specific KCl buffer.
        assert!(draft.prepare().is_err());
        draft.sodium = "0".into();
        let conditions = draft.prepare().unwrap();
        assert!(
            matches!(conditions.model,SaltModel::Owczarzy2008 { magnesium:Magnesium::EstimatedDntp2008 { total_dntp_molar,.. },.. } if (total_dntp_molar-0.0008).abs()<1e-12)
        );
        assert_ne!(draft.identity_fields(), original);
        let before = draft.identity_fields();
        draft.dntp = "0.4".into();
        assert_ne!(before, draft.identity_fields());
        draft.magnesium = "unknown".into();
        assert!(draft.prepare().is_err());
    }
}

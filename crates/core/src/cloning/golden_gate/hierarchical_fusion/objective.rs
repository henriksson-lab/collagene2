//! One explicit cross-reaction engineering policy; no cross-stage probability.
use super::{MAX_REACTIONS, ReactionScore};
use crate::cloning::golden_gate::fusion_rank::ScoreClass;
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PositiveWeight {
    pub numerator: u32,
    pub denominator: u32,
}
impl Default for PositiveWeight {
    fn default() -> Self {
        Self {
            numerator: 1,
            denominator: 1,
        }
    }
}
impl PositiveWeight {
    pub fn new(numerator: u32, denominator: u32) -> Result<Self, Error> {
        if numerator == 0 || denominator == 0 || numerator > 1000 || denominator > 1000 {
            return Err(Error::Format(
                "joint fusion weights must be positive and <=1000".into(),
            ));
        }
        let mut a = numerator;
        let mut b = denominator;
        while b != 0 {
            (a, b) = (b, a % b);
        }
        Ok(Self {
            numerator: numerator / a,
            denominator: denominator / a,
        })
    }
    pub fn validate(&self) -> Result<(), Error> {
        if Self::new(self.numerator, self.denominator)? != *self {
            return Err(Error::Format(
                "joint fusion weight is not a canonical rational".into(),
            ));
        }
        Ok(())
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Deficit {
    /// Finite w*(-log F); numerical underflow of displayed F does not make zero.
    Positive {
        weighted_negative_log: f64,
    },
    /// Measured zero is separate from missing evidence; no serialized infinity.
    MeasuredZero,
    Unknown,
}
impl Deficit {
    fn compare(&self, other: &Self) -> Ordering {
        match (self, other) {
            (
                Self::Positive {
                    weighted_negative_log: a,
                },
                Self::Positive {
                    weighted_negative_log: b,
                },
            ) => a.total_cmp(b),
            (Self::Positive { .. }, _) => Ordering::Less,
            (_, Self::Positive { .. }) => Ordering::Greater,
            (Self::MeasuredZero, Self::Unknown) => Ordering::Less,
            (Self::Unknown, Self::MeasuredZero) => Ordering::Greater,
            _ => Ordering::Equal,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Objective {
    /// Worst-first sorted vector. Smaller is better; unresolved is diagnostic.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Deficit, 8>")]
    pub worst_first: Vec<Deficit>,
    pub fully_known: bool,
}
impl Objective {
    pub(crate) fn for_scores(scores: &[ReactionScore]) -> Result<Self, Error> {
        if scores.is_empty() || scores.len() > MAX_REACTIONS {
            return Err(Error::TooLarge);
        }
        let mut deficits = Vec::with_capacity(scores.len());
        for reaction in scores {
            reaction.weight.validate()?;
            let Some(score) = &reaction.score else {
                deficits.push(Deficit::Unknown);
                continue;
            };
            let deficit = match score.class {
                ScoreClass::Unknown => Deficit::Unknown,
                ScoreClass::Zero => Deficit::MeasuredZero,
                ScoreClass::Positive => {
                    let log = score
                        .log_overall_fidelity
                        .filter(|v| v.is_finite() && *v <= 0.0)
                        .ok_or_else(|| {
                            Error::Format("positive conditional score lacks a valid log".into())
                        })?;
                    let weighted = -log * f64::from(reaction.weight.numerator)
                        / f64::from(reaction.weight.denominator);
                    if !weighted.is_finite() {
                        return Err(Error::TooLarge);
                    }
                    Deficit::Positive {
                        weighted_negative_log: if weighted == 0.0 { 0.0 } else { weighted },
                    }
                }
            };
            deficits.push(deficit);
        }
        deficits.sort_by(|a, b| b.compare(a));
        Ok(Self {
            fully_known: deficits.iter().all(|v| !matches!(v, Deficit::Unknown)),
            worst_first: deficits,
        })
    }
    pub(crate) fn compare(&self, other: &Self) -> Ordering {
        // Unresolved candidates remain diagnostic after all comparable ones.
        other.fully_known.cmp(&self.fully_known).then_with(|| {
            self.worst_first
                .iter()
                .zip(&other.worst_first)
                .map(|(a, b)| a.compare(b))
                .find(|v| *v != Ordering::Equal)
                .unwrap_or_else(|| self.worst_first.len().cmp(&other.worst_first.len()))
        })
    }
}

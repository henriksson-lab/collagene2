//! Restriction bond geometry. Relative cuts use recognition-top coordinates;
//! placement preserves signed boundaries until a substrate explicitly normalizes them.
use crate::{Error, Topology};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const MAX_CUTS: usize = 8;
pub const MAX_RELATIVE_BOUNDARY: i32 = 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum CutStrand {
    Top,
    Bottom,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PairedBreak {
    pub top: i32,
    pub bottom: i32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Cleavage {
    Paired(PairedBreak),
    Nick { strand: CutStrand, boundary: i32 },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct CutPlacement {
    pub cut_index: usize,
    pub raw: Cleavage,
    #[serde(deserialize_with = "required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub bounded: Option<Cleavage>,
}

fn required_option<'de, D, T>(d: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    Option::deserialize(d)
}

impl CutPlacement {
    /// Documentary shape/bounds only; actual topology and mechanism association
    /// still require the source-bound report owner.
    pub fn validate_shape(&self, source_length: usize) -> Result<(), Error> {
        let n = i64::try_from(source_length).map_err(|_| Error::TooLarge)?;
        if n == 0 || self.cut_index >= MAX_CUTS {
            return Err(Error::Coordinates(
                "invalid restriction placement roster".into(),
            ));
        }
        let upper = n
            .checked_add(i64::from(MAX_RELATIVE_BOUNDARY))
            .ok_or(Error::TooLarge)?;
        for (_, at) in self.raw.bonds() {
            if i64::from(at) < -i64::from(MAX_RELATIVE_BOUNDARY) || i64::from(at) > upper {
                return Err(Error::Coordinates(
                    "raw restriction boundary exceeds its source halo".into(),
                ));
            }
        }
        if let Some(bounded) = self.bounded {
            let raw = self.raw.bonds();
            let bounded = bounded.bonds();
            if raw.len() != bounded.len() {
                return Err(Error::Format(
                    "restriction placement changes the cut mechanism".into(),
                ));
            }
            for ((raw_strand, raw), (strand, at)) in raw.into_iter().zip(bounded) {
                if raw_strand != strand
                    || at < 0
                    || i64::from(at) > n
                    || raw != at && (i64::from(raw) - i64::from(at)).rem_euclid(n) != 0
                {
                    return Err(Error::Coordinates(
                        "bounded restriction strand/boundary disagrees with its raw cut".into(),
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn require_pair(&self) -> Result<(PairedBreak, PairedBreak), Error> {
        let bounded = self
            .bounded
            .ok_or_else(|| Error::Coordinates("restriction cut is outside its substrate".into()))?;
        Ok((self.raw.require_pair()?, bounded.require_pair()?))
    }
}

impl Cleavage {
    pub fn reversed(self, recognition_length: usize) -> Result<Self, Error> {
        let n = i32::try_from(recognition_length).map_err(|_| Error::TooLarge)?;
        let flip = |at: i32| n.checked_sub(at).ok_or(Error::TooLarge);
        Ok(match self {
            Self::Paired(pair) => Self::Paired(PairedBreak {
                top: flip(pair.bottom)?,
                bottom: flip(pair.top)?,
            }),
            Self::Nick { strand, boundary } => Self::Nick {
                strand: match strand {
                    CutStrand::Top => CutStrand::Bottom,
                    CutStrand::Bottom => CutStrand::Top,
                },
                boundary: flip(boundary)?,
            },
        })
    }

    pub fn translated(self, start: usize) -> Result<Self, Error> {
        let start = i32::try_from(start).map_err(|_| Error::TooLarge)?;
        let shift = |at: i32| start.checked_add(at).ok_or(Error::TooLarge);
        Ok(match self {
            Self::Paired(pair) => Self::Paired(PairedBreak {
                top: shift(pair.top)?,
                bottom: shift(pair.bottom)?,
            }),
            Self::Nick { strand, boundary } => Self::Nick {
                strand,
                boundary: shift(boundary)?,
            },
        })
    }

    /// None means that at least one required bond is outside a linear substrate.
    /// It never means that a nick has acquired a second strand cut.
    pub fn bounded(self, length: usize, topology: Topology) -> Option<Self> {
        let n = i32::try_from(length).ok().filter(|n| *n > 0)?;
        let boundary = |at: i32| match topology {
            Topology::Circular => Some(at.rem_euclid(n)),
            Topology::Linear => (0..=n).contains(&at).then_some(at),
        };
        Some(match self {
            Self::Paired(pair) => Self::Paired(PairedBreak {
                top: boundary(pair.top)?,
                bottom: boundary(pair.bottom)?,
            }),
            Self::Nick {
                strand,
                boundary: at,
            } => Self::Nick {
                strand,
                boundary: boundary(at)?,
            },
        })
    }

    pub fn require_pair(self) -> Result<PairedBreak, Error> {
        match self {
            Self::Paired(pair) => Ok(pair),
            Self::Nick { .. } => Err(Error::Unsupported(
                "this operation requires a paired strand break, not a nick".into(),
            )),
        }
    }

    pub fn bonds(self) -> Vec<(CutStrand, i32)> {
        match self {
            Self::Paired(pair) => {
                vec![(CutStrand::Top, pair.top), (CutStrand::Bottom, pair.bottom)]
            }
            Self::Nick { strand, boundary } => vec![(strand, boundary)],
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum UnsupportedMechanism {
    Variable { source_reason: String },
    Coupled { source_reason: String },
    ContextDependent { source_reason: String },
    RecognitionExample { source_reason: String },
    GeometryNotEstablished { source_reason: String },
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Mechanism {
    /// Exact bond locations under the explicitly assumed cleavage model.
    /// This does not establish cofactor availability, paired substrate or success.
    Deterministic {
        #[serde(deserialize_with = "crate::decode::bounded_vec::<_, Cleavage, MAX_CUTS>")]
        cuts: Vec<Cleavage>,
    },
    Unsupported(UnsupportedMechanism),
}

impl Mechanism {
    /// Whether the literal IUPAC footprint specifies the complete nominal
    /// recognition domain. This does not assess star activity or reaction yield.
    pub fn has_complete_recognition_definition(&self) -> bool {
        !matches!(
            self,
            Self::Unsupported(UnsupportedMechanism::RecognitionExample { .. })
        )
    }

    pub fn paired(top: i32, bottom: i32) -> Self {
        Self::Deterministic {
            cuts: vec![Cleavage::Paired(PairedBreak { top, bottom })],
        }
    }

    pub fn validate(&self) -> Result<(), Error> {
        match self {
            Self::Deterministic { cuts } => {
                if cuts.is_empty() || cuts.len() > MAX_CUTS {
                    return Err(Error::TooLarge);
                }
                let mut bonds = BTreeSet::new();
                for &cut in cuts {
                    for (strand, at) in cut.bonds() {
                        if !(-MAX_RELATIVE_BOUNDARY..=MAX_RELATIVE_BOUNDARY).contains(&at) {
                            return Err(Error::Coordinates(
                                "restriction cut exceeds supported offset".into(),
                            ));
                        }
                        if !bonds.insert((strand, at)) {
                            return Err(Error::Format(
                                "restriction mechanism duplicates a strand bond".into(),
                            ));
                        }
                    }
                }
                let pairs: Vec<_> = cuts
                    .iter()
                    .filter_map(|cut| match cut {
                        Cleavage::Paired(pair) => Some(*pair),
                        _ => None,
                    })
                    .collect();
                for a in &pairs {
                    for b in &pairs {
                        if a.top < b.top && a.bottom >= b.bottom {
                            return Err(Error::Unsupported("crossed restriction-pair ordering is not a determinate duplex fragmentation".into()));
                        }
                    }
                }
            }
            Self::Unsupported(reason) => {
                let text = match reason {
                    UnsupportedMechanism::Variable { source_reason }
                    | UnsupportedMechanism::Coupled { source_reason }
                    | UnsupportedMechanism::ContextDependent { source_reason }
                    | UnsupportedMechanism::RecognitionExample { source_reason }
                    | UnsupportedMechanism::GeometryNotEstablished { source_reason } => {
                        source_reason
                    }
                };
                if text.is_empty() || text.len() > 1024 || text.chars().any(char::is_control) {
                    return Err(Error::Format(
                        "unsupported restriction mechanism needs a bounded source reason".into(),
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn require_cuts(&self) -> Result<&[Cleavage], Error> {
        self.validate()?;
        match self {
            Self::Deterministic { cuts } => Ok(cuts),
            Self::Unsupported(reason) => Err(Error::Unsupported(format!(
                "restriction mechanism is not physically resolved: {reason:?}"
            ))),
        }
    }

    /// A capability check, never the first pair from a multiple-break mechanism.
    pub fn require_single_pair(&self) -> Result<PairedBreak, Error> {
        match self.require_cuts()? {
            [Cleavage::Paired(pair)] => Ok(*pair),
            _ => Err(Error::Unsupported(
                "this operation requires exactly one paired restriction break".into(),
            )),
        }
    }

    pub fn placed(
        &self,
        recognition_length: usize,
        start: usize,
        reverse: bool,
    ) -> Result<Vec<Cleavage>, Error> {
        self.require_cuts()?
            .iter()
            .map(|&cut| {
                let oriented = if reverse {
                    cut.reversed(recognition_length)?
                } else {
                    cut
                };
                oriented.translated(start)
            })
            .collect()
    }

    pub fn reversed(&self, recognition_length: usize) -> Result<Self, Error> {
        self.validate()?;
        Ok(match self {
            Self::Deterministic { cuts } => Self::Deterministic {
                cuts: cuts
                    .iter()
                    .map(|&cut| cut.reversed(recognition_length))
                    .collect::<Result<_, _>>()?,
            },
            Self::Unsupported(reason) => Self::Unsupported(reason.clone()),
        })
    }

    /// A palindromic recognition footprint cannot select an asymmetric orientation.
    /// Compare the whole event roster, including strand identity and both-sided cuts.
    pub fn orientation_invariant(&self, recognition_length: usize) -> Result<bool, Error> {
        let mut forward = self.require_cuts()?.to_vec();
        let reverse = self.reversed(recognition_length)?;
        let mut reverse = reverse.require_cuts()?.to_vec();
        forward.sort();
        reverse.sort();
        Ok(forward == reverse)
    }
}

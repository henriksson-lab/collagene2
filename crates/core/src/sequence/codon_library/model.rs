use super::*;
use crate::construct_qc::CodePin;
use collagene_model::Location;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

/// Exact bounded integer, serialized as decimal text to preserve every bit in JS.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[cfg_attr(feature = "json-schema", schemars(with = "String"))]
pub struct Count(pub u128);
impl Serialize for Count {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.0.to_string())
    }
}
impl<'de> Deserialize<'de> for Count {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Decimal;
        impl serde::de::Visitor<'_> for Decimal {
            type Value = Count;
            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("canonical u128 decimal text")
            }
            fn visit_str<E: serde::de::Error>(self, text: &str) -> Result<Count, E> {
                if text.is_empty()
                    || text.len() > 39
                    || (text.len() > 1 && text.starts_with('0'))
                    || !text.bytes().all(|byte| byte.is_ascii_digit())
                {
                    return Err(E::custom("canonical u128 decimal text required"));
                }
                text.parse().map(Count).map_err(E::custom)
            }
        }
        deserializer.deserialize_str(Decimal)
    }
}
impl std::fmt::Display for Count {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}
macro_rules! data {
    ($($item:tt)*) => {
        #[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $($item)*
    };
}
data! {
    pub enum Scheme {
        Nnk,
        Nns,
        TwentyTwoC,
        Explicit {
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 4>")]
            patterns: Vec<String>,
        },
    }
}
impl Scheme {
    pub fn patterns(&self) -> Result<Vec<String>, Error> {
        let patterns: &[&str] = match self {
            Self::Nnk => &["NNK"],
            Self::Nns => &["NNS"],
            Self::TwentyTwoC => &["NDT", "VHG", "TGG"],
            Self::Explicit { patterns } => {
                if patterns.is_empty() || patterns.len() > 4 {
                    return Err(bad("choose1..4 explicit pool patterns"));
                }
                for pattern in patterns {
                    coverage::pattern_mask(pattern)?;
                }
                return Ok(patterns.clone());
            }
        };
        Ok(patterns.iter().map(|pattern| (*pattern).into()).collect())
    }
}
data! {
    pub struct Position {
        pub codon_index: usize,
        pub target_residues: String,
        pub scheme: Scheme,
    }
}
data! {
    pub struct Window {
        pub start: usize,
        pub end: usize,
        pub reverse: bool,
    }
}
data! {
    pub struct Limits {
        pub max_work: usize,
        pub max_oligos: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: 20_000_000,
            max_oligos: MAX_OLIGOS,
            max_report_bytes: MAX_REPORT_BYTES,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_work == 0
            || self.max_work > 20_000_000
            || self.max_oligos == 0
            || self.max_oligos > MAX_OLIGOS
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
data! {
    pub struct Request {
        pub source_revision: String,
        pub genetic_code: u8,
        pub coding: Location,
        pub frame: u8,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Position, 20>")]
        pub positions: Vec<Position>,
        pub oligo_window: Window,
        pub limits: Limits,
    }
}
data! {
    pub struct Call {
        pub position: usize,
        pub reverse: bool,
    }
}
data! {
    pub struct ResidueCount {
        pub residue: String,
        pub concrete_codons: usize,
    }
}
data! {
    pub struct Coverage {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
        pub codons: Vec<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ResidueCount, 21>")]
        pub residues: Vec<ResidueCount>,
        pub covered_targets: String,
        pub missing_targets: String,
        pub extra_residues: String,
        pub stop_codons: usize,
        pub requested_codons: usize,
        pub summed_pool_memberships: usize,
        pub duplicate_pool_memberships: usize,
    }
}
data! {
    pub struct Alternative {
        pub pattern: String,
        pub coverage: Coverage,
    }
}
data! {
    pub struct PositionReport {
        pub intent: Position,
        pub original_codon: String,
        pub original_residue: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Call, 3>")]
        pub source_calls: Vec<Call>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 4>")]
        pub patterns: Vec<String>,
        pub coverage: Coverage,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Alternative, 16>")]
        pub alternatives: Vec<Alternative>,
        pub alternatives_examined: usize,
        pub alternatives_complete: bool,
    }
}
data! {
    pub struct Totals {
        pub distinct_dna: Count,
        pub selected_residue_signatures: Count,
        pub requested_residue_signatures: Count,
        pub covered_target_signatures: Count,
        pub selected_target_dna: Count,
        pub selected_off_target_dna: Count,
        pub selected_stop_containing_dna: Count,
        pub requested_expansion_memberships: Count,
        pub duplicate_requested_expansion_memberships: Count,
        pub requested_template_occurrences: Count,
        pub distinct_oligo_templates: Count,
        pub duplicate_template_occurrences: Count,
    }
}
data! {
    pub struct PoolMembership {
        pub position_index: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 4>")]
        pub pattern_indices: Vec<usize>,
    }
}
data! {
    pub struct Oligo {
        pub name: String,
        pub ordered_sequence: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PoolMembership, 20>")]
        pub pools: Vec<PoolMembership>,
    }
}
data! {
    pub enum OligoOutput {
        Available {
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Oligo, 512>")]
            oligos: Vec<Oligo>,
        },
        Refused {
            required: Count,
            limit: usize,
        },
    }
}
data! {
    pub struct Citation {
        pub id: String,
        pub url: String,
        pub locator: String,
        pub rights: String,
    }
}
data! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub request: Request,
        pub code: CodePin,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Citation, 4>")]
        pub sources: Vec<Citation>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Call, 512>")]
        pub output_calls: Vec<Call>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PositionReport, 20>")]
        pub positions: Vec<PositionReport>,
        pub totals: Totals,
        pub output: OligoOutput,
        pub work_used: usize,
        pub alternatives_complete: bool,
        pub statement: String,
        pub report_revision: String,
    }
}

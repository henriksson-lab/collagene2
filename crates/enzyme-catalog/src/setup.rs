//! Formulation-specific setup documentation, not reaction or star-risk prediction.
//! Quantities describe the supplier's unit assay; they do not prescribe a dose
//! for arbitrary DNA. Missing facts remain absent, never standard-stock defaults.
use crate::{Citation, Error, bounded, fail};
use serde::{Deserialize, Serialize};

pub const MAX_DURATION_GUIDANCE: usize = 8;
pub const MAX_EVIDENCE_BYTES: usize = 16 * 1024;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Evidence {
    #[serde(deserialize_with = "required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub storage_glycerol_percent: Option<u8>,
    #[serde(deserialize_with = "required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub unit_assay: Option<UnitAssay>,
    #[serde(deserialize_with = "bounded_vec::<_, DurationGuidance, MAX_DURATION_GUIDANCE>")]
    pub duration: Vec<DurationGuidance>,
    #[serde(deserialize_with = "bounded_vec::<_, Citation, 16>")]
    pub citations: Vec<Citation>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct UnitAssay {
    pub substrate: String,
    pub substrate_mass_ng: u64,
    pub enzyme_units: u32,
    pub volume_nanoliters: u64,
    pub temperature_milli_c: i32,
    pub duration_minutes: u32,
    pub buffer: String,
}
/// A narrow supplier observation, never a universal useful-life cutoff or an
/// assertion that additional incubation is safe from star activity.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum DurationGuidance {
    NoAdditionalBenefitBeyond {
        minutes: u32,
        buffer: String,
        temperature_milli_c: i32,
    },
}
impl UnitAssay {
    pub fn validate(&self) -> Result<(), Error> {
        if !bounded(&self.substrate, 256)
            || !bounded(&self.buffer, 128)
            || !(1..=1_000_000_000_000).contains(&self.substrate_mass_ng)
            || !(1..=1_000_000_000).contains(&self.enzyme_units)
            || !(1..=1_000_000_000_000).contains(&self.volume_nanoliters)
            || !(0..=100_000).contains(&self.temperature_milli_c)
            || !(1..=100_800).contains(&self.duration_minutes)
        {
            return fail("invalid formulation unit-assay documentation");
        }
        Ok(())
    }
}
impl DurationGuidance {
    pub fn validate(&self) -> Result<(), Error> {
        match self {
            Self::NoAdditionalBenefitBeyond {
                minutes,
                buffer,
                temperature_milli_c,
            } => {
                if !(1..=100_800).contains(minutes)
                    || !bounded(buffer, 128)
                    || !(0..=100_000).contains(temperature_milli_c)
                {
                    return fail("invalid formulation duration guidance");
                }
            }
        }
        Ok(())
    }
}
impl Evidence {
    /// Structural admission only. The enclosing catalogue binds cited sources
    /// and exact current formulation membership; a caller-created record is not
    /// authenticated supplier evidence merely because it passes these bounds.
    pub fn validate(&self) -> Result<(), Error> {
        if self.storage_glycerol_percent.is_some_and(|p| p > 100)
            || self.duration.len() > MAX_DURATION_GUIDANCE
            || self.citations.is_empty()
            || self.citations.len() > 16
            || (self.storage_glycerol_percent.is_none()
                && self.unit_assay.is_none()
                && self.duration.is_empty())
        {
            return fail("invalid formulation setup evidence");
        }
        if let Some(assay) = &self.unit_assay {
            assay.validate()?;
        }
        for (index, guidance) in self.duration.iter().enumerate() {
            guidance.validate()?;
            if self.duration[..index].contains(guidance) {
                return fail("duplicate formulation duration guidance");
            }
        }
        for (index, citation) in self.citations.iter().enumerate() {
            if !bounded(&citation.source, 96)
                || !bounded(&citation.locator, 512)
                || self.citations[..index].contains(citation)
            {
                return fail("invalid formulation setup citation");
            }
        }
        serde_json::to_writer(crate::ByteBudget(MAX_EVIDENCE_BYTES), self)
            .map_err(|_| Error("formulation setup exceeds byte limit".into()))
    }
    pub(crate) fn canonicalize(&mut self) {
        self.citations
            .sort_by_key(|c| (c.source.clone(), c.locator.clone()));
        self.duration
            .sort_by_key(|d| serde_json::to_string(d).unwrap_or_default());
    }
}
pub(crate) fn required_option<'de, D, T>(d: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    Option::<T>::deserialize(d)
}
fn bounded_vec<'de, D, T, const MAX: usize>(d: D) -> Result<Vec<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    struct Rows<T, const MAX: usize>(std::marker::PhantomData<T>);
    impl<'de, T: Deserialize<'de>, const MAX: usize> serde::de::Visitor<'de> for Rows<T, MAX> {
        type Value = Vec<T>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(f, "at most {MAX} formulation setup records")
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(
            self,
            mut seq: A,
        ) -> Result<Self::Value, A::Error> {
            use serde::de::Error;
            if seq.size_hint().is_some_and(|n| n > MAX) {
                return Err(A::Error::custom("too many formulation setup records"));
            }
            let mut rows = Vec::with_capacity(seq.size_hint().unwrap_or(0).min(MAX));
            for _ in 0..MAX {
                match seq.next_element()? {
                    Some(row) => rows.push(row),
                    None => return Ok(rows),
                }
            }
            if seq.next_element::<serde::de::IgnoredAny>()?.is_some() {
                return Err(A::Error::custom("too many formulation setup records"));
            }
            Ok(rows)
        }
    }
    d.deserialize_seq(Rows::<T, MAX>(std::marker::PhantomData))
}

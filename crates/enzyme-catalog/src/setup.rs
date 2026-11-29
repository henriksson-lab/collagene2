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
    #[serde(deserialize_with = "bounded_vec::<_, HeatInactivation, 8>")]
    pub heat_inactivation: Vec<HeatInactivation>,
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
/// Exact supplier instruction, not proof of removal in an arbitrary mixture.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct HeatInactivation {
    pub temperature_milli_c: i32,
    pub minutes: u32,
    pub citations: Vec<Citation>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SequentialGuidance {
    pub vendor: String,
    pub action: SequentialAction,
    pub citations: Vec<Citation>,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum SequentialAction {
    CleanupAndRebuffer,
}
impl HeatInactivation {
    pub fn validate(&self) -> Result<(), Error> {
        if !(0..=100_000).contains(&self.temperature_milli_c)
            || !(1..=100_800).contains(&self.minutes)
        {
            return fail("invalid heat-inactivation instruction");
        }
        valid_citations(&self.citations)
    }
}
impl SequentialGuidance {
    pub fn validate(&self) -> Result<(), Error> {
        if !bounded(&self.vendor, 128) {
            return fail("invalid sequential guidance vendor");
        }
        valid_citations(&self.citations)
    }
}
fn valid_citations(citations: &[Citation]) -> Result<(), Error> {
    if citations.is_empty() || citations.len() > 16 {
        return fail("invalid setup citations");
    }
    for (index, citation) in citations.iter().enumerate() {
        if !bounded(&citation.source, 96)
            || !bounded(&citation.locator, 512)
            || citations[..index].contains(citation)
        {
            return fail("invalid setup citation");
        }
    }
    Ok(())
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
            || self.heat_inactivation.len() > 8
            || self.citations.is_empty()
            || self.citations.len() > 16
            || (self.storage_glycerol_percent.is_none()
                && self.unit_assay.is_none()
                && self.duration.is_empty()
                && self.heat_inactivation.is_empty())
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
        for (index, heat) in self.heat_inactivation.iter().enumerate() {
            heat.validate()?;
            if self.heat_inactivation[..index].contains(heat) {
                return fail("duplicate heat-inactivation instruction");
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
        for heat in &mut self.heat_inactivation {
            heat.citations
                .sort_by_key(|c| (c.source.clone(), c.locator.clone()));
        }
        self.heat_inactivation
            .sort_by_key(|heat| (heat.temperature_milli_c, heat.minutes));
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

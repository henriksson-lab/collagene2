//! Compact documentary projection of an already computed native reaction pool.
//! It contains no product DNA and cannot restore physical material.
use super::GoldenGateOptions;
use crate::{
    chemistry::End,
    encoding::bounded_json,
    planning::plan::{Operation, Source},
};
use collagene_model::{Error, Topology};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

mod capture;
pub(crate) use capture::{Pending, capture_final};
#[cfg(test)]
mod tests;

pub const ENGINE_VERSION: &str = "golden-gate-protocol-1";
pub const MAX_STEP_BYTES: usize = 256 * 1024;
pub const MAX_TOTAL_BYTES: usize = 1024 * 1024;
pub const MAX_FLOOR_BYTES: usize = 128;
const STATEMENT: &str = "Documentary summary of the same native one-copy Golden Gate pool. Candidate DNA is not duplicated here; exact source/fragment/orientation paths and keys identify retained native alternatives. Enumeration completeness and documentary retention completeness are distinct. Accepted records only the native selection under the declared operation index/keys and recut guards. It does not infer human intent or final-target acceptance; step outcome and independent-target verification remain separate. No reaction probability, yield, concentration, isolation or experimental winner is established.";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum LimitReason {
    NoPool,
    Budget,
    CaptureWork,
    Nested,
    Probe,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Evidence {
    Detailed(Details),
    Limited {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        candidates: Option<usize>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        accepted: Option<usize>,
        reason: LimitReason,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceBinding {
    pub source: Source,
    pub reference_revision: String,
    pub state_revision: String,
    pub recognition_sites: usize,
    pub cleavage_complete: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Fragment {
    pub source_index: usize,
    pub source_fragment_index: usize,
    pub top_start: usize,
    pub bottom_start: i64,
    pub top_length: usize,
    pub bottom_length: usize,
    pub topology: Topology,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub left: Option<End>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub right: Option<End>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Candidate {
    pub index: usize,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, super::OrientedFragment, 32>"
    )]
    pub path: Vec<super::OrientedFragment>,
    pub directed_sequence_key: String,
    pub physical_sequence_key: String,
    pub length: usize,
    pub topology: Topology,
    pub recut_sites: usize,
    pub recut_complete: bool,
    pub restriction_site_free: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Details {
    pub engine_version: String,
    pub pool_model: String,
    pub profile_revision: String,
    pub options: GoldenGateOptions,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceBinding, 32>")]
    pub sources: Vec<SourceBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Fragment, 128>")]
    pub fragments: Vec<Fragment>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Candidate, 1000>")]
    pub candidates: Vec<Candidate>,
    pub candidate_count: usize,
    pub candidates_omitted: usize,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub accepted: Option<usize>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 32>")]
    pub carryover_sources: Vec<usize>,
    pub products_determined: bool,
    pub enumeration_complete: bool,
    pub capture_complete: bool,
    pub states_examined: usize,
    pub cleavage_comparisons: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
    pub warnings: Vec<String>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
    pub truncation_reasons: Vec<String>,
    pub statement: String,
    pub revision: String,
}
fn bad(message: &str) -> Error {
    Error::Format(format!("Golden Gate protocol evidence: {message}"))
}
fn hex(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
impl Details {
    pub(crate) fn identity(&self) -> Result<String, Error> {
        // No clone of the owned record, source model or native pool.
        bounded_json::hash(&(
            (
                &self.engine_version,
                &self.pool_model,
                &self.profile_revision,
                &self.options,
                &self.sources,
                &self.fragments,
                &self.candidates,
                self.candidate_count,
                self.candidates_omitted,
                self.accepted,
            ),
            (
                &self.carryover_sources,
                self.products_determined,
                self.enumeration_complete,
                self.capture_complete,
                self.states_examined,
                self.cleavage_comparisons,
                &self.warnings,
                &self.truncation_reasons,
                &self.statement,
            ),
        ))
    }

    pub fn validate_documentary(&self) -> Result<(), Error> {
        self.options.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.pool_model != super::MODEL
            || !hex(&self.profile_revision)
            || !hex(&self.revision)
            || self.statement != STATEMENT
            || self.sources.is_empty()
            || self.sources.len() > 32
            || self.fragments.len() > 128
            || self.candidates.len() > 1000
            || self.candidate_count > self.options.max_products
            || self.candidates.len().checked_add(self.candidates_omitted)
                != Some(self.candidate_count)
            || self.capture_complete != (self.candidates_omitted == 0)
            || self
                .accepted
                .is_some_and(|index| index >= self.candidate_count)
            || self.carryover_sources.len() > self.sources.len()
            || self.states_examined > self.options.max_states
            || self.cleavage_comparisons > 100_000_000
            || self.warnings.len() > 64
            || self.truncation_reasons.len() > 64
            || self
                .warnings
                .iter()
                .chain(&self.truncation_reasons)
                .any(|text| text.len() > 1024)
            || self.enumeration_complete != self.truncation_reasons.is_empty()
            || (!self.products_determined
                && (!self.fragments.is_empty() || self.candidate_count != 0))
        {
            return Err(bad("invalid bounded pool/retention shape"));
        }
        for source in &self.sources {
            if !hex(&source.reference_revision)
                || !hex(&source.state_revision)
                || source.recognition_sites > 1_000_000
                || matches!(&source.source,Source::Input(id) if id.is_empty() || id.len()>128 || id.chars().any(char::is_control))
                || matches!(source.source,Source::Step(index) if index >= 1000)
            {
                return Err(bad("invalid ordered native source binding"));
            }
        }
        let mut source_fragments = BTreeSet::new();
        for fragment in &self.fragments {
            if fragment.source_index >= self.sources.len()
                || fragment.source_fragment_index >= 128
                || !source_fragments.insert((fragment.source_index, fragment.source_fragment_index))
                || fragment.top_start > collagene_model::MAX_SEQUENCE_LEN
                || fragment.top_length > collagene_model::MAX_SEQUENCE_LEN
                || fragment.bottom_length > collagene_model::MAX_SEQUENCE_LEN
                || fragment.bottom_start.unsigned_abs() > collagene_model::MAX_SEQUENCE_LEN as u64
                || (fragment.topology == Topology::Linear)
                    != (fragment.left.is_some() && fragment.right.is_some())
                || (fragment.topology == Topology::Circular
                    && (fragment.left.is_some() || fragment.right.is_some()))
                || fragment.left.iter().chain(&fragment.right).any(|end| {
                    end.overhang.len() > MAX_STEP_BYTES
                        || !end
                            .overhang
                            .bytes()
                            .all(|b| b"ACGTRYSWKMBDHVN".contains(&b))
                })
            {
                return Err(bad("invalid native fragment geometry"));
            }
        }
        let mut seen = BTreeSet::new();
        for candidate in &self.candidates {
            if candidate.index >= self.candidate_count
                || !seen.insert(candidate.index)
                || candidate.path.len() < self.options.min_fragments
                || candidate.path.len() > self.options.max_fragments
                || !hex(&candidate.directed_sequence_key)
                || !hex(&candidate.physical_sequence_key)
                || candidate.length == 0
                || candidate.length > collagene_model::MAX_SEQUENCE_LEN
                || candidate.topology
                    != if self.options.circular {
                        Topology::Circular
                    } else {
                        Topology::Linear
                    }
                || candidate.recut_sites > 4096
                || candidate.restriction_site_free
                    != (candidate.recut_complete && candidate.recut_sites == 0)
            {
                return Err(bad("invalid retained native candidate summary"));
            }
            let mut used = BTreeSet::new();
            let mut length = 0usize;
            for part in &candidate.path {
                let fragment = self
                    .fragments
                    .get(part.fragment)
                    .ok_or_else(|| bad("candidate fragment missing"))?;
                if !used.insert(part.fragment)
                    || part.reverse && !self.options.both_orientations
                    || fragment.topology != Topology::Linear
                {
                    return Err(bad("candidate violates one-copy orientation scope"));
                }
                length = length
                    .checked_add(if part.reverse {
                        fragment.bottom_length
                    } else {
                        fragment.top_length
                    })
                    .ok_or(Error::TooLarge)?;
            }
            if length != candidate.length {
                return Err(bad("candidate path and native stored length disagree"));
            }
        }
        if let Some(accepted) = self.accepted {
            let selected = self
                .candidates
                .iter()
                .find(|candidate| candidate.index == accepted)
                .ok_or_else(|| bad("accepted path was omitted"))?;
            if !selected.recut_complete || !selected.restriction_site_free {
                return Err(bad(
                    "accepted path has unresolved or retained recognition sites",
                ));
            }
        }
        let mut carry = BTreeSet::new();
        if self
            .carryover_sources
            .iter()
            .any(|source| *source >= self.sources.len() || !carry.insert(*source))
        {
            return Err(bad("invalid carryover source roster"));
        }
        bounded_json::preflight(self, MAX_STEP_BYTES)?;
        if self.revision != self.identity()? {
            return Err(bad("documentary projection pin changed"));
        }
        Ok(())
    }
}
impl Evidence {
    pub(crate) fn no_pool() -> Self {
        Self::Limited {
            candidates: None,
            accepted: None,
            reason: LimitReason::NoPool,
        }
    }
    pub(crate) fn with_reason(&self, reason: LimitReason) -> Self {
        match self.floor() {
            Self::Limited {
                candidates: Some(candidates),
                accepted,
                ..
            } => Self::Limited {
                candidates: Some(candidates),
                accepted,
                reason,
            },
            floor => floor,
        }
    }
    pub(crate) fn floor(&self) -> Self {
        match self {
            Self::Detailed(details) => Self::Limited {
                candidates: Some(details.candidate_count),
                accepted: details.accepted,
                reason: LimitReason::Budget,
            },
            Self::Limited {
                candidates,
                accepted,
                reason,
            } => Self::Limited {
                candidates: *candidates,
                accepted: *accepted,
                reason: *reason,
            },
        }
    }
    pub fn accepted(&self) -> Option<usize> {
        match self {
            Self::Detailed(details) => details.accepted,
            Self::Limited { accepted, .. } => *accepted,
        }
    }
    pub fn validate_documentary(&self) -> Result<(), Error> {
        match self {
            Self::Detailed(details) => details.validate_documentary(),
            Self::Limited {
                candidates,
                accepted,
                reason,
            } => {
                if candidates.is_some_and(|count| count > 1000)
                    || accepted.is_some_and(|index| candidates.is_none_or(|count| index >= count))
                    || (*reason == LimitReason::NoPool) != candidates.is_none()
                {
                    return Err(bad("invalid limited/unavailable summary"));
                }
                // Complete outer StepReport is separately bounded by the native floor check.
                bounded_json::preflight(self, MAX_FLOOR_BYTES)
            }
        }
    }
    pub fn validate_for_operation(&self, operation: &Operation) -> Result<(), Error> {
        self.validate_documentary()?;
        let (templates, options, index, keys) = match operation {
            Operation::GoldenGate {
                templates,
                options,
                candidate_index,
            } => (templates, options, *candidate_index, None),
            Operation::SelectedGoldenGate {
                templates,
                options,
                candidate_index,
                directed_sequence_key,
                physical_sequence_key,
            } => (
                templates,
                options,
                *candidate_index,
                Some((directed_sequence_key, physical_sequence_key)),
            ),
            _ => return Err(bad("not a Golden Gate declaration")),
        };
        if self.accepted().is_some_and(|accepted| accepted != index) {
            return Err(bad("accepted path differs from declared selection"));
        }
        if let Self::Detailed(details) = self {
            if &details.options != options
                || details.sources.len() != templates.len()
                || details
                    .sources
                    .iter()
                    .zip(templates)
                    .any(|(binding, source)| &binding.source != source)
            {
                return Err(bad("reaction source/options changed"));
            }
            if let Some(accepted) = details.accepted {
                let candidate = details
                    .candidates
                    .iter()
                    .find(|candidate| candidate.index == accepted)
                    .ok_or_else(|| bad("accepted path missing"))?;
                if keys.is_some_and(|(directed, physical)| {
                    directed != &candidate.directed_sequence_key
                        || physical != &candidate.physical_sequence_key
                }) {
                    return Err(bad("accepted native keys differ from explicit selection"));
                }
            }
        }
        Ok(())
    }
    pub fn json(&self) -> Result<String, Error> {
        self.validate_documentary()?;
        serde_json::to_string(self).map_err(|_| Error::TooLarge)
    }
    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_documentary()?;
        let ordinal = |index: usize| {
            index
                .checked_add(1)
                .map_or_else(|| "out of range".into(), |value| value.to_string())
        };
        let mut lines = vec!["Products use one copy of each selected fragment.".into()];
        match self {
            Self::Limited {
                candidates,
                accepted,
                reason,
            } => {
                if let Some(count) = candidates {
                    lines.push(format!("Golden Gate: {count} calculated products."));
                }
                if let Some(selected) = accepted {
                    lines.push(format!("Intended product {}.", ordinal(*selected)));
                }
                lines.push(
                    match reason {
                        LimitReason::NoPool => "Golden Gate products could not be calculated.",
                        LimitReason::Budget => "Alternative-product search is incomplete.",
                        LimitReason::CaptureWork => {
                            "Some calculated products are omitted from this protocol."
                        }
                        LimitReason::Nested => {
                            "Product details are retained in the earlier workflow."
                        }
                        LimitReason::Probe => "Product selection remains unresolved.",
                    }
                    .into(),
                );
            }
            Self::Detailed(details) => {
                lines.push(format!(
                    "Golden Gate: {} calculated products, {} listed.",
                    details.candidate_count,
                    details.candidates.len()
                ));
                if details.accepted.is_none() {
                    lines.push("Choose the intended product.".into());
                }
                if !details.products_determined {
                    lines.push("Some cleavage products could not be resolved.".into());
                }
                for (index, source) in details.sources.iter().enumerate() {
                    if !source.cleavage_complete {
                        lines.push(format!(
                            "Source {}: cleavage is incomplete.",
                            ordinal(index)
                        ));
                    }
                }
                if !details.carryover_sources.is_empty() {
                    lines.push(format!(
                        "Uncut circular carryover: {}.",
                        details
                            .carryover_sources
                            .iter()
                            .map(|index| format!("source {}", ordinal(*index)))
                            .collect::<Vec<_>>()
                            .join(", ")
                    ));
                }
                let mut alternative = 0;
                for candidate in &details.candidates {
                    let label = if details.accepted == Some(candidate.index) {
                        "Intended product".to_string()
                    } else {
                        alternative += 1;
                        format!("Alternative {alternative}")
                    };
                    let path = candidate
                        .path
                        .iter()
                        .map(|part| {
                            let fragment = &details.fragments[part.fragment];
                            format!(
                                "source {}, fragment {}{}",
                                ordinal(fragment.source_index),
                                ordinal(fragment.source_fragment_index),
                                if part.reverse { " (reverse)" } else { "" }
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(" → ");
                    lines.push(format!(
                        "{label}: {path}; {} bp, {}.",
                        candidate.length,
                        if candidate.topology == Topology::Circular {
                            "circular"
                        } else {
                            "linear"
                        }
                    ));
                    if candidate.recut_sites > 0 {
                        lines.push(format!(
                            "{label} retains {} {:?} recognition sites.",
                            candidate.recut_sites, details.options.enzyme
                        ));
                    }
                    if !candidate.recut_complete {
                        lines.push(format!("{label}: restriction-site scan is incomplete."));
                    }
                }
                if details.candidates_omitted > 0 {
                    lines.push(format!(
                        "{} additional calculated products are omitted.",
                        details.candidates_omitted
                    ));
                }
                if !details.enumeration_complete
                    || !details.capture_complete
                    || !details.truncation_reasons.is_empty()
                {
                    lines.push("Alternative-product listing is incomplete.".into());
                }
            }
        }
        Ok(lines)
    }
}

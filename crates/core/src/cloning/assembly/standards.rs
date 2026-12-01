//! Exact original-source axes and current phase/context format assessments.
//! Native prepared views use the same input/assessment owner with private pins.
#[cfg(not(target_arch = "wasm32"))]
use crate::cloning::restriction::catalog::builtin_catalog;
use crate::{cloning::restriction::catalog::browsing_catalog, encoding::bounded_json};
use collagene_assembly_standards::{
    assessment::{Assessment, FindingKind, Limits, Side},
    grammar::{BodyRule, Successors},
    input::{Axis, Context, Input, Item, Span},
    profile::{BUILTIN_IDS, CatalogPin, Definition, Profile},
    rules::{Predicate, RuleIssue, Subject},
};
use collagene_model::{Alphabet, Error, Molecule, Topology};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const ENGINE_VERSION: &str = "assembly-standard-review-3";
pub const MAX_REPORT_BYTES: usize = 2 * 1024 * 1024;
pub const MAX_CATALOGUE_PROFILES: usize = 128;
const MAX_REQUEST_BYTES: usize = 16 * 1024 * 1024;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceAxis {
    pub id: String,
    pub molecule: Molecule,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub profile_id: String,
    pub profile_identity: String,
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceAxis, 128>")]
    pub axes: Vec<SourceAxis>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Item, 128>")]
    pub items: Vec<Item>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Context, 16>")]
    pub contexts: Vec<Context>,
    pub limits: Limits,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ProfileSummary {
    pub profile_id: String,
    pub profile_identity: String,
    pub name: String,
    pub scope: String,
    pub definition: Definition,
    pub catalog_pin: CatalogPin,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceBinding {
    pub id: String,
    pub revision: String,
    pub source_length: usize,
    pub topology: Topology,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct MappedSourceInterval {
    pub axis_id: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub profile: ProfileSummary,
    pub evaluation: AssessmentPayload,
}
mod payload;
pub use payload::AssessmentPayload;

fn bad(message: &str) -> Error {
    Error::Unsupported(format!("assembly standards: {message}"))
}
fn text(value: &str, maximum: usize) -> bool {
    !value.trim().is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
}
fn lib_error(error: collagene_assembly_standards::Error) -> Error {
    match error {
        collagene_assembly_standards::Error::Limit(_) => Error::TooLarge,
        other => bad(&other.to_string()),
    }
}
fn summary(profile: &Profile) -> ProfileSummary {
    ProfileSummary {
        profile_id: profile.definition().id.clone(),
        profile_identity: profile.identity().into(),
        name: profile.definition().name.clone(),
        scope: profile.definition().scope.clone(),
        definition: profile.definition().clone(),
        catalog_pin: profile.catalog_pin().clone(),
    }
}
fn summary_bytes(profile: &Profile) -> Result<usize, Error> {
    #[derive(Serialize)]
    struct BorrowedSummary<'a> {
        profile_id: &'a str,
        profile_identity: &'a str,
        name: &'a str,
        scope: &'a str,
        definition: &'a Definition,
        catalog_pin: &'a CatalogPin,
    }
    let definition = profile.definition();
    declaration::measured(
        &BorrowedSummary {
            profile_id: &definition.id,
            profile_identity: profile.identity(),
            name: &definition.name,
            scope: &definition.scope,
            definition,
            catalog_pin: profile.catalog_pin(),
        },
        MAX_REPORT_BYTES,
    )
}
pub fn catalogue() -> Result<Vec<ProfileSummary>, Error> {
    if BUILTIN_IDS.len() > MAX_CATALOGUE_PROFILES {
        return Err(Error::TooLarge);
    }
    let catalog = browsing_catalog()?;
    BUILTIN_IDS
        .iter()
        .map(|id| {
            Profile::builtin(id, &catalog)
                .map(|profile| summary(&profile))
                .map_err(lib_error)
        })
        .collect()
}
impl SourceBinding {
    pub fn validate(&self) -> Result<(), Error> {
        if !text(&self.id, 96)
            || !digest(&self.revision)
            || self.source_length == 0
            || self.source_length > collagene_model::MAX_SEQUENCE_LEN
        {
            return Err(bad("invalid source-axis binding"));
        }
        Ok(())
    }
    fn validate_span(&self, span: Span) -> Result<(), Error> {
        self.validate()?;
        if span.length == 0
            || span.start >= self.source_length
            || span.length > self.source_length
            || (self.topology == Topology::Linear && span.length > self.source_length - span.start)
        {
            return Err(bad("selected interval is outside the actual source axis"));
        }
        Ok(())
    }
    /// Ascending actual-axis spans. Only a complete actual circular context can
    /// map a recognition interval crossing its selected origin, at most once.
    fn project(
        &self,
        span: Span,
        reverse: bool,
        start: usize,
        end: usize,
        circle: bool,
    ) -> Result<Vec<(usize, usize)>, Error> {
        self.validate_span(span)?;
        let length = end
            .checked_sub(start)
            .filter(|length| *length > 0 && *length <= span.length)
            .ok_or_else(|| bad("finding exceeds one selected turn"))?;
        if start >= span.length
            || (!circle && end > span.length)
            || (circle
                && (self.topology != Topology::Circular || span.length != self.source_length))
        {
            return Err(bad("finding is outside its selected subject"));
        }
        let offset = if reverse {
            if circle {
                (span.length - end % span.length) % span.length
            } else {
                span.length - end
            }
        } else {
            start
        };
        let at = span.start.checked_add(offset).ok_or(Error::TooLarge)? % self.source_length;
        let remaining = self.source_length - at;
        Ok(if length <= remaining {
            vec![(at, at + length)]
        } else {
            vec![(at, self.source_length), (0, length - remaining)]
        })
    }
}
impl Request {
    fn resolve(&self) -> Result<(Profile, Input, Vec<SourceBinding>), Error> {
        if self.axes.is_empty()
            || self.axes.len() > 128
            || self.items.is_empty()
            || self.items.len() > 128
            || self.contexts.len() > 16
            || !text(&self.profile_id, 128)
            || !digest(&self.profile_identity)
            || !text(&self.phase_id, 96)
        {
            return Err(bad("invalid profile, phase or input roster"));
        }
        self.limits.validate().map_err(lib_error)?;
        let mut ids = BTreeSet::new();
        let mut bases = 0usize;
        for axis in &self.axes {
            if !text(&axis.id, 96)
                || !ids.insert(axis.id.as_str())
                || axis.molecule.sequence.alphabet() != Alphabet::Dna
            {
                return Err(bad("duplicate/invalid source axis or non-DNA source"));
            }
            bases = bases
                .checked_add(axis.molecule.sequence.len())
                .ok_or(Error::TooLarge)?;
            if bases > self.limits.max_bases {
                return Err(Error::TooLarge);
            }
        }
        let models = self
            .axes
            .iter()
            .map(|axis| &axis.molecule)
            .collect::<Vec<_>>();
        collagene_model::bounds::model_preflight(&models)?;
        bounded_json::preflight(self, MAX_REQUEST_BYTES)?;
        for molecule in models {
            molecule.validate()?;
        }
        let profile =
            Profile::builtin(&self.profile_id, &browsing_catalog()?).map_err(lib_error)?;
        if profile.identity() != self.profile_identity {
            return Err(bad("current profile identity changed"));
        }
        profile.phase(&self.phase_id).map_err(lib_error)?;
        // Aggregate borrowed bounds precede the sole per-axis sequence copy.
        let input = Input {
            phase_id: self.phase_id.clone(),
            axes: self
                .axes
                .iter()
                .map(|axis| Axis {
                    id: axis.id.clone(),
                    sequence: axis.molecule.sequence.clone(),
                    topology: axis.molecule.topology,
                })
                .collect(),
            items: self.items.clone(),
            contexts: self.contexts.clone(),
        };
        input.validate(&self.limits).map_err(lib_error)?;
        let sources = self
            .axes
            .iter()
            .map(|axis| SourceBinding {
                id: axis.id.clone(),
                revision: axis.molecule.revision(),
                source_length: axis.molecule.sequence.len(),
                topology: axis.molecule.topology,
            })
            .collect();
        Ok((profile, input, sources))
    }
    pub fn validate(&self) -> Result<(), Error> {
        self.resolve().map(|_| ())
    }
}
pub fn revision(request: &Request) -> Result<String, Error> {
    request.validate()?;
    bounded_json::hash(&(ENGINE_VERSION, request))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn assess(request: &Request) -> Result<Report, Error> {
    let (profile, input, sources) = request.resolve()?;
    profile.validate(&builtin_catalog()?).map_err(lib_error)?;
    let context = bounded_json::hash(&(ENGINE_VERSION, request))?;
    let evaluation = assess_resolved(&profile, input, sources, &request.limits, context)?;
    let report = Report {
        profile: summary(&profile),
        evaluation,
    };
    report.validate_binding(&report.evaluation.context_revision)?;
    Ok(report)
}
/// One canonical assessment owner for original documents and actual private
/// native strand views. Source bindings here are documentary, never stock.
pub(crate) fn assess_resolved(
    profile: &Profile,
    input: Input,
    sources: Vec<SourceBinding>,
    limits: &Limits,
    context_revision: String,
) -> Result<AssessmentPayload, Error> {
    input.validate(limits).map_err(lib_error)?;
    if sources.len() != input.axes.len() || !digest(&context_revision) {
        return Err(bad("resolved axis context differs"));
    }
    for (source, axis) in sources.iter().zip(&input.axes) {
        source.validate()?;
        if source.id != axis.id
            || source.source_length != axis.sequence.len()
            || source.topology != axis.topology
        {
            return Err(bad("resolved axis binding differs"));
        }
    }
    let assessment = profile.assess(&input, limits).map_err(lib_error)?;
    let successors = profile
        .legal_successors(
            &input.phase_id,
            &input
                .items
                .iter()
                .map(|item| item.slot.clone())
                .collect::<Vec<_>>(),
        )
        .map_err(lib_error)?;
    let mut report = AssessmentPayload {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        sources,
        assessment,
        successors,
        report_revision: String::new(),
    };
    report.report_revision = report.content_revision()?;
    // The actual Profile already passed canonical construction. Validate the
    // payload against its borrowed facts without cloning a full summary here.
    report.validate_profile(&report.context_revision, profile)?;
    Ok(report)
}

pub mod declaration;
#[cfg(test)]
mod declared_tests;
#[cfg(test)]
mod phyto_tests;
#[cfg(test)]
mod prepared_tests;

#[cfg(test)]
mod mapping_tests;

impl ProfileSummary {
    pub(crate) fn resolve(&self) -> Result<Profile, Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        let profile = Profile::new(
            self.definition.clone(),
            self.catalog_pin.clone(),
            &browsing_catalog()?,
        )
        .map_err(lib_error)?;
        if profile.identity() != self.profile_identity
            || bounded_json::hash(self)? != bounded_json::hash(&summary(&profile))?
        {
            return Err(bad(
                "report profile differs from its exact definition and catalogue",
            ));
        }
        Ok(profile)
    }
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        self.evaluation.validate_binding(expected, &self.profile)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_for(&self, request: &Request) -> Result<(), Error> {
        let fresh = assess(request)?;
        self.validate_binding(&fresh.evaluation.context_revision)?;
        if bounded_json::hash(self)? != bounded_json::hash(&fresh)? {
            return Err(bad("fresh assessment differs"));
        }
        Ok(())
    }
    pub fn map_interval(
        &self,
        item_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<(usize, usize)>, Error> {
        self.evaluation.map_interval(item_index, start, end)
    }
    pub fn map_context_interval(
        &self,
        context_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<(usize, usize)>, Error> {
        self.evaluation
            .map_context_interval(context_index, start, end)
    }
    pub fn map_finding(&self, index: usize) -> Result<Vec<MappedSourceInterval>, Error> {
        self.evaluation.map_finding(&self.profile, index)
    }
}

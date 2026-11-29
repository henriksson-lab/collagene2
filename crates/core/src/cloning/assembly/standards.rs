//! Exact original-source axes and current phase/context format assessments.
//! Native prepared views use the same input/assessment owner with private pins.
use crate::{cloning::restriction::catalog::builtin_catalog, encoding::bounded_json};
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

pub const ENGINE_VERSION: &str = "assembly-standard-review-2";
pub const MAX_REPORT_BYTES: usize = 2 * 1024 * 1024;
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
    pub engine_version: String,
    pub context_revision: String,
    pub profile: ProfileSummary,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceBinding, 128>")]
    pub sources: Vec<SourceBinding>,
    pub assessment: Assessment,
    pub successors: Successors,
    pub report_revision: String,
}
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
pub fn catalogue() -> Result<Vec<ProfileSummary>, Error> {
    let catalog = builtin_catalog()?;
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
        let profile = Profile::builtin(&self.profile_id, &builtin_catalog()?).map_err(lib_error)?;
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
pub fn assess(request: &Request) -> Result<Report, Error> {
    let (profile, input, sources) = request.resolve()?;
    let context = bounded_json::hash(&(ENGINE_VERSION, request))?;
    assess_resolved(&profile, input, sources, &request.limits, context)
}
/// One canonical assessment owner for original documents and actual private
/// native strand views. Source bindings here are documentary, never stock.
pub(crate) fn assess_resolved(
    profile: &Profile,
    input: Input,
    sources: Vec<SourceBinding>,
    limits: &Limits,
    context_revision: String,
) -> Result<Report, Error> {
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
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        profile: summary(profile),
        sources,
        assessment,
        successors,
        report_revision: String::new(),
    };
    report.report_revision = report.content_revision()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}
impl Report {
    fn content_revision(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.profile,
            &self.sources,
            &self.assessment,
            &self.successors,
        ))
    }
    /// Current transport integrity, not authentication or physical authority.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || self.assessment.engine != collagene_assembly_standards::ENGINE_VERSION
            || self.report_revision != self.content_revision()?
            || self.sources.len() > 128
            || self.sources.len() != self.assessment.input.axes.len()
            || self.profile.profile_identity != self.assessment.profile_identity
            || self.profile.profile_id != self.assessment.profile_id
            || self.assessment.phase_id != self.assessment.input.phase_id
        {
            return Err(bad("report context or identity differs"));
        }
        let profile = Profile::new(
            self.profile.definition.clone(),
            self.profile.catalog_pin.clone(),
            &builtin_catalog()?,
        )
        .map_err(lib_error)?;
        profile
            .phase(&self.assessment.phase_id)
            .map_err(lib_error)?;
        if profile.identity() != self.profile.profile_identity
            || profile.kind() != self.assessment.profile_kind
            || bounded_json::hash(&self.profile)? != bounded_json::hash(&summary(&profile))?
        {
            return Err(bad(
                "report profile differs from its current definition and catalogue",
            ));
        }
        self.assessment.limits.validate().map_err(lib_error)?;
        let mut ids = BTreeSet::new();
        let mut bases = 0usize;
        for (source, axis) in self.sources.iter().zip(&self.assessment.input.axes) {
            source.validate()?;
            if !ids.insert(source.id.as_str())
                || source.id != axis.id
                || source.source_length != axis.sequence_length
                || source.topology != axis.topology
                || !digest(&axis.sequence_blake3)
            {
                return Err(bad("report source-axis correspondence differs"));
            }
            bases = bases
                .checked_add(source.source_length)
                .ok_or(Error::TooLarge)?;
        }
        if bases > self.assessment.limits.max_bases
            || self.assessment.input.items.len() > self.assessment.limits.max_parts
            || self.assessment.input.contexts.len() > 16
        {
            return Err(Error::TooLarge);
        }
        ids.clear();
        for item in &self.assessment.input.items {
            if !text(&item.id, 96)
                || !text(&item.slot, 96)
                || !ids.insert(item.id.as_str())
                || item.body_start >= item.body_end
                || item.body_end > item.interval.length
            {
                return Err(bad("report item identity or body differs"));
            }
            self.axis(&item.axis_id)?.validate_span(item.interval)?;
        }
        let mut classes = BTreeSet::new();
        for context in &self.assessment.input.contexts {
            if !text(&context.class_id, 96)
                || !classes.insert(context.class_id.as_str())
                || context.members.len() > 128
            {
                return Err(bad("report context identity differs"));
            }
            self.axis(&context.axis_id)?
                .validate_span(context.interval)?;
            let mut members = BTreeSet::new();
            for member in &context.members {
                if !ids.contains(member.as_str()) || !members.insert(member.as_str()) {
                    return Err(bad("report context members differ"));
                }
            }
        }
        Ok(())
    }
    pub fn validate_for(&self, request: &Request) -> Result<(), Error> {
        let fresh = assess(request)?;
        self.validate_binding(&fresh.context_revision)?;
        if bounded_json::hash(self)? != bounded_json::hash(&fresh)? {
            return Err(bad("fresh assessment differs"));
        }
        Ok(())
    }
    fn axis(&self, id: &str) -> Result<&SourceBinding, Error> {
        self.sources
            .iter()
            .find(|axis| axis.id == id)
            .ok_or_else(|| bad("finding source axis is unavailable"))
    }
    pub fn map_interval(
        &self,
        item_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<(usize, usize)>, Error> {
        let item = self
            .assessment
            .input
            .items
            .get(item_index)
            .ok_or_else(|| bad("finding item is unavailable"))?;
        self.axis(&item.axis_id)?
            .project(item.interval, item.reverse, start, end, false)
    }
    pub fn map_context_interval(
        &self,
        context_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<(usize, usize)>, Error> {
        let context = self
            .assessment
            .input
            .contexts
            .get(context_index)
            .ok_or_else(|| bad("finding context is unavailable"))?;
        let axis = self.axis(&context.axis_id)?;
        let circle =
            axis.topology == Topology::Circular && context.interval.length == axis.source_length;
        axis.project(context.interval, context.reverse, start, end, circle)
    }
    fn map_rule_subject(
        &self,
        rule_id: &str,
        part_index: Option<usize>,
        range: Option<(usize, usize, bool, bool)>,
    ) -> Result<Vec<MappedSourceInterval>, Error> {
        let phase = self
            .profile
            .definition
            .phases
            .iter()
            .find(|phase| phase.id == self.assessment.phase_id)
            .ok_or_else(|| bad("finding phase is unavailable"))?;
        let rule = phase
            .rules
            .iter()
            .find(|rule| rule.id == rule_id)
            .ok_or_else(|| bad("finding rule is unavailable"))?;
        let subject = match &rule.predicate {
            Predicate::Sites { subject, .. } | Predicate::ExactSequence { subject, .. } => subject,
            _ => return Err(bad("finding names a rule without a sequence subject")),
        };
        let (axis_id, span, reverse, offset, length, circle) = match subject {
            Subject::AllSlotBodies | Subject::SlotBody { .. } | Subject::SlotWhole { .. } => {
                let index = part_index.ok_or_else(|| bad("item rule has no actual item"))?;
                let item = self
                    .assessment
                    .input
                    .items
                    .get(index)
                    .ok_or_else(|| bad("rule item is unavailable"))?;
                if matches!(subject, Subject::SlotBody { slot_id } | Subject::SlotWhole { slot_id } if slot_id != &item.slot)
                {
                    return Err(bad("rule item belongs to another declared slot"));
                }
                let body = !matches!(subject, Subject::SlotWhole { .. });
                let length = if body {
                    item.body_end
                        .checked_sub(item.body_start)
                        .filter(|length| *length > 0)
                        .ok_or_else(|| bad("invalid finding body interval"))?
                } else {
                    item.interval.length
                };
                (
                    &item.axis_id,
                    item.interval,
                    item.reverse,
                    if body { item.body_start } else { 0 },
                    length,
                    false,
                )
            }
            Subject::Context { context_id } => {
                let context = self
                    .assessment
                    .input
                    .contexts
                    .iter()
                    .find(|context| context.class_id == *context_id)
                    .ok_or_else(|| bad("finding context is unavailable"))?;
                let axis = self.axis(&context.axis_id)?;
                let circle = axis.topology == Topology::Circular
                    && context.interval.length == axis.source_length;
                (
                    &context.axis_id,
                    context.interval,
                    context.reverse,
                    0,
                    context.interval.length,
                    circle,
                )
            }
        };
        let (start, end, hit_reverse, wraps) = range.unwrap_or((0, length, false, false));
        if wraps != (end > length) || (!circle && wraps) || start >= length {
            return Err(bad("finding wrap differs from its actual subject"));
        }
        let start = offset.checked_add(start).ok_or(Error::TooLarge)?;
        let end = offset.checked_add(end).ok_or(Error::TooLarge)?;
        Ok(self
            .axis(axis_id)?
            .project(span, reverse, start, end, circle)?
            .into_iter()
            .map(|(start, end)| MappedSourceInterval {
                axis_id: axis_id.clone(),
                start,
                end,
                reverse: reverse ^ hit_reverse,
            })
            .collect())
    }
    /// Resolve a finding's actual subject once in the native coordinate owner.
    /// The enclosing report must first pass validate_binding/validate_for.
    pub fn map_finding(&self, index: usize) -> Result<Vec<MappedSourceInterval>, Error> {
        let finding = self
            .assessment
            .findings
            .get(index)
            .ok_or_else(|| bad("finding index is unavailable"))?;
        let item = finding
            .part_index
            .map(|i| {
                self.assessment
                    .input
                    .items
                    .get(i)
                    .ok_or_else(|| bad("finding item is unavailable"))
            })
            .transpose()?;
        let (axis_id, spans, reverse) = match &finding.kind {
            FindingKind::Rule { rule_id, issue } => {
                return match issue {
                    RuleIssue::Site {
                        start,
                        end,
                        reverse,
                        wraps,
                        ..
                    } => self.map_rule_subject(
                        rule_id,
                        finding.part_index,
                        Some((*start, *end, *reverse, *wraps)),
                    ),
                    RuleIssue::SequenceLength { .. } | RuleIssue::SequenceDigest { .. } => {
                        self.map_rule_subject(rule_id, finding.part_index, None)
                    }
                    _ => Ok(vec![]),
                };
            }
            FindingKind::Addition { side, expected, .. } => {
                let Some(item) = item else {
                    return Ok(vec![]);
                };
                if expected.is_empty() || expected.len() > item.interval.length {
                    return Ok(vec![]);
                }
                let a = if *side == Side::Left {
                    0
                } else {
                    item.interval.length - expected.len()
                };
                (
                    item.axis_id.clone(),
                    self.axis(&item.axis_id)?.project(
                        item.interval,
                        item.reverse,
                        a,
                        a + expected.len(),
                        false,
                    )?,
                    item.reverse,
                )
            }
            FindingKind::BodyRule { rule, .. } => {
                let Some(item) = item else {
                    return Ok(vec![]);
                };
                let (length, suffix) = match rule {
                    BodyRule::RequiredPrefix(value) => (value.len(), false),
                    BodyRule::PreferredInFrameSuffix(value) => (value.len(), true),
                };
                let body_length = item
                    .body_end
                    .checked_sub(item.body_start)
                    .filter(|length| *length > 0)
                    .ok_or_else(|| bad("invalid finding body interval"))?;
                if length == 0 || length > body_length {
                    return Ok(vec![]);
                }
                let a = if suffix {
                    item.body_end - length
                } else {
                    item.body_start
                };
                (
                    item.axis_id.clone(),
                    self.axis(&item.axis_id)?.project(
                        item.interval,
                        item.reverse,
                        a,
                        a + length,
                        false,
                    )?,
                    item.reverse,
                )
            }
            _ => return Ok(vec![]),
        };
        Ok(spans
            .into_iter()
            .map(|(start, end)| MappedSourceInterval {
                axis_id: axis_id.clone(),
                start,
                end,
                reverse,
            })
            .collect())
    }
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

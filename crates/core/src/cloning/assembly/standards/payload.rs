//! One current source-bound assessment payload, shared by standalone and native envelopes.
use super::*;
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct AssessmentPayload {
    pub engine_version: String,
    pub context_revision: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceBinding, 128>")]
    pub sources: Vec<SourceBinding>,
    pub assessment: Assessment,
    pub successors: Successors,
    pub report_revision: String,
}
impl AssessmentPayload {
    pub(super) fn content_revision(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.sources,
            &self.assessment,
            &self.successors,
        ))
    }
    /// Current transport integrity, not authentication or physical authority.
    pub fn validate_binding(&self, expected: &str, summary: &ProfileSummary) -> Result<(), Error> {
        let profile = summary.resolve()?;
        self.validate_resolved(expected, summary, &profile)
    }
    pub(crate) fn validate_resolved(
        &self,
        expected: &str,
        summary: &ProfileSummary,
        profile: &Profile,
    ) -> Result<(), Error> {
        if summary.profile_id != self.assessment.profile_id
            || summary.profile_identity != self.assessment.profile_identity
        {
            return Err(bad("assessment profile association differs"));
        }
        self.validate_profile(expected, profile)
    }
    pub(crate) fn validate_profile(&self, expected: &str, profile: &Profile) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || self.assessment.engine != collagene_assembly_standards::ENGINE_VERSION
            || self.report_revision != self.content_revision()?
            || self.sources.len() > 128
            || self.sources.len() != self.assessment.input.axes.len()
            || profile.identity() != self.assessment.profile_identity
            || profile.definition().id != self.assessment.profile_id
            || self.assessment.phase_id != self.assessment.input.phase_id
        {
            return Err(bad("report context or identity differs"));
        }
        self.assessment
            .validate_profile_metadata(profile)
            .map_err(lib_error)?;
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
        profile: &ProfileSummary,
        rule_id: &str,
        part_index: Option<usize>,
        range: Option<(usize, usize, bool, bool)>,
    ) -> Result<Vec<MappedSourceInterval>, Error> {
        let phase = profile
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
            Predicate::Sites { subject, .. }
            | Predicate::ExactSequence { subject, .. }
            | Predicate::SequenceAt { subject, .. } => subject,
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
    pub fn map_finding(
        &self,
        profile: &ProfileSummary,
        index: usize,
    ) -> Result<Vec<MappedSourceInterval>, Error> {
        if self.assessment.profile_id != profile.profile_id
            || self.assessment.profile_identity != profile.profile_identity
        {
            return Err(bad("finding profile association differs"));
        }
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
                        profile,
                        rule_id,
                        finding.part_index,
                        Some((*start, *end, *reverse, *wraps)),
                    ),
                    RuleIssue::SequenceAt {
                        start, end, wraps, ..
                    } => self.map_rule_subject(
                        profile,
                        rule_id,
                        finding.part_index,
                        Some((*start, *end, false, *wraps)),
                    ),
                    RuleIssue::ContextBounds {
                        context_id,
                        actual,
                        actual_reverse,
                        ..
                    } => {
                        let (index, context) = self
                            .assessment
                            .input
                            .contexts
                            .iter()
                            .enumerate()
                            .find(|(_, context)| context.class_id == *context_id)
                            .ok_or_else(|| bad("context-bound finding has no actual context"))?;
                        if context.interval != *actual || context.reverse != *actual_reverse {
                            return Err(bad(
                                "context-bound finding differs from actual context geometry",
                            ));
                        }
                        Ok(self
                            .map_context_interval(index, 0, context.interval.length)?
                            .into_iter()
                            .map(|(start, end)| MappedSourceInterval {
                                axis_id: context.axis_id.clone(),
                                start,
                                end,
                                reverse: context.reverse,
                            })
                            .collect())
                    }
                    RuleIssue::MemberOrientation {
                        item_id,
                        actual_reverse,
                        ..
                    } => {
                        let (index, item) = self
                            .assessment
                            .input
                            .items
                            .iter()
                            .enumerate()
                            .find(|(_, item)| item.id == *item_id)
                            .ok_or_else(|| bad("member orientation item identity differs"))?;
                        if finding.part_index.is_some_and(|actual| actual != index)
                            || item.reverse != *actual_reverse
                        {
                            return Err(bad(
                                "member orientation differs from actual item geometry",
                            ));
                        }
                        Ok(self
                            .map_interval(index, 0, item.interval.length)?
                            .into_iter()
                            .map(|(start, end)| MappedSourceInterval {
                                axis_id: item.axis_id.clone(),
                                start,
                                end,
                                reverse: item.reverse,
                            })
                            .collect())
                    }
                    RuleIssue::SequenceLength { .. } | RuleIssue::SequenceDigest { .. } => {
                        self.map_rule_subject(profile, rule_id, finding.part_index, None)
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

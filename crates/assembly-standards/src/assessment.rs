//! One source-bound phase assessment with shared work and retained-output budgets.
use crate::{Error, MAX_REPORT_BYTES, Result, bounded_json, mask, require};
use crate::{
    grammar::{BodyRule, GrammarIssue, Order},
    input::{Context, Input, Item, View},
    profile::{Profile, ProfileKind, Requirement, Source},
    rules::*,
};
use collagene_model::{Alphabet, Topology, complement};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Limits {
    pub max_parts: usize,
    pub max_bases: usize,
    pub max_comparisons: usize,
    pub max_findings: usize,
    pub max_report_bytes: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_parts: 64,
            max_bases: 1_000_000,
            max_comparisons: 8_000_000,
            max_findings: 1024,
            max_report_bytes: 512 * 1024,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<()> {
        require(
            (1..=128).contains(&self.max_parts)
                && (1..=2_000_000).contains(&self.max_bases)
                && (1..=64_000_000).contains(&self.max_comparisons)
                && (1..=4096).contains(&self.max_findings)
                && (4096..=MAX_REPORT_BYTES).contains(&self.max_report_bytes),
            "assessment limits",
        )
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Severity {
    Violation,
    Indeterminate,
    Advisory,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Certainty {
    Certain,
    Possible,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Side {
    Left,
    Right,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum FindingKind {
    Grammar(GrammarIssue),
    Addition {
        side: Side,
        expected: String,
        #[serde(deserialize_with = "crate::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        certainty: Option<Certainty>,
    },
    BodyRule {
        rule: BodyRule,
        #[serde(deserialize_with = "crate::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        certainty: Option<Certainty>,
    },
    Rule {
        rule_id: String,
        issue: RuleIssue,
    },
    Context {
        class_id: String,
        issue: ContextIssue,
    },
    UnresolvedFact {
        index: usize,
        message: String,
    },
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Finding {
    #[serde(deserialize_with = "crate::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub part_index: Option<usize>,
    pub severity: Severity,
    pub kind: FindingKind,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum BudgetHit {
    Comparisons,
    Findings,
    ReportBytes,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Outcome {
    Conforms,
    Violations,
    Indeterminate,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct AxisBinding {
    pub id: String,
    pub sequence_blake3: String,
    pub sequence_length: usize,
    pub topology: Topology,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct InputBinding {
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, AxisBinding, 128>")]
    pub axes: Vec<AxisBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Item, 128>")]
    pub items: Vec<Item>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Context, 16>")]
    pub contexts: Vec<Context>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Assessment {
    pub engine: String,
    pub profile_identity: String,
    pub profile_id: String,
    pub profile_revision: String,
    pub profile_kind: ProfileKind,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 16>")]
    pub source_evidence: Vec<Source>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 32>")]
    pub limitations: Vec<String>,
    pub catalog_edition: String,
    pub catalog_content_hash: String,
    pub scope: String,
    pub authority: String,
    pub request_revision: String,
    pub phase_id: String,
    pub input: InputBinding,
    pub limits: Limits,
    pub outcome: Outcome,
    pub complete: bool,
    pub comparisons: usize,
    pub violations_observed: usize,
    pub indeterminate_observed: usize,
    pub advisories_observed: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Finding, 4096>")]
    pub findings: Vec<Finding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, BudgetHit, 3>")]
    pub budgets_hit: Vec<BudgetHit>,
}
impl Assessment {
    /// Validate retained profile facts without asserting fresh sequence or native evidence.
    pub fn validate_profile_metadata(&self, profile: &Profile) -> Result<()> {
        let phase = profile.phase(&self.phase_id)?;
        require(
            self.engine == crate::ENGINE_VERSION
                && self.profile_identity == profile.identity()
                && self.profile_id == profile.definition().id
                && self.profile_revision == profile.definition().revision
                && self.profile_kind == profile.kind()
                && self.source_evidence == profile.definition().sources
                && self.limitations == profile.definition().limitations
                && self.catalog_edition == profile.catalog_pin().edition
                && self.catalog_content_hash == profile.catalog_pin().content_hash
                && self.scope == phase.scope
                && self.authority == crate::assessment_seed::AUTHORITY,
            "assessment profile metadata differs",
        )
    }
    /// Documentary content digest only; it does not authenticate a native source.
    pub fn identity(&self) -> Result<String> {
        Ok(blake3::hash(&bounded_json(
            self,
            self.limits.max_report_bytes.min(MAX_REPORT_BYTES),
        )?)
        .to_hex()
        .to_string())
    }
    pub fn validate_for(&self, profile: &Profile, input: &Input, limits: &Limits) -> Result<()> {
        if profile.assess(input, limits)? != *self {
            return Err(Error::Invalid("assessment source/profile/options changed"));
        }
        Ok(())
    }
}
pub(crate) struct Examiner {
    report: Assessment,
    retained: usize,
}
impl Examiner {
    pub(crate) fn assess(profile: &Profile, input: &Input, limits: &Limits) -> Result<Assessment> {
        input.validate(limits)?;
        let phase = profile.phase(&input.phase_id)?;
        require(
            input
                .contexts
                .iter()
                .all(|c| phase.contexts.iter().any(|class| class.id == c.class_id)),
            "unknown context class",
        )?;
        bounded_json(&(&input.items, &input.contexts), 128 * 1024)?;
        let (report, retained) = crate::assessment_seed::create(profile, input, limits)?;
        let mut this = Self { report, retained };
        let slots = input
            .items
            .iter()
            .map(|item| item.slot.clone())
            .collect::<Vec<_>>();
        for issue in phase.grammar.violations(&slots)? {
            this.add(None, Severity::Violation, FindingKind::Grammar(issue));
        }
        for (index, item) in input.items.iter().enumerate() {
            if !this.report.complete {
                break;
            }
            if let Some(slot) = phase.grammar.slot(&item.slot) {
                let view = input.item_view(item);
                this.addition(
                    index,
                    Side::Left,
                    view.sub(0, item.body_start),
                    &slot.left_addition,
                );
                this.addition(
                    index,
                    Side::Right,
                    view.sub(item.body_end, view.length),
                    &slot.right_addition,
                );
                for rule in &slot.body_rules {
                    this.body_rule(index, view.sub(item.body_start, item.body_end), rule);
                }
            }
        }
        this.contexts(input, phase);
        if matches!(phase.grammar.order, Order::Circular) {
            let bound = phase.contexts.iter().any(|class| {
                class.topology == Topology::Circular
                    && class.coverage == Coverage::FullAxis
                    && input.context(&class.id).is_some_and(|context| {
                        let view = input.context_view(context);
                        view.circular
                            && context.members.len() == input.items.len()
                            && input.items.iter().all(|item| {
                                context.members.contains(&item.id)
                                    && input.placed(context, item, false).is_some()
                            })
                    })
            });
            if !bound {
                this.add(
                    None,
                    Severity::Indeterminate,
                    FindingKind::Context {
                        class_id: String::new(),
                        issue: ContextIssue::CircularGrammarUnbound,
                    },
                );
            }
        }
        for rule in &phase.rules {
            if !this.report.complete {
                break;
            }
            this.rule(input, rule, profile);
        }
        for (index, message) in phase.unresolved_facts.iter().enumerate() {
            this.add(
                None,
                Severity::Indeterminate,
                FindingKind::UnresolvedFact {
                    index,
                    message: message.clone(),
                },
            );
        }
        for prior in &phase.prior_requirements {
            if !this.charge(input.items.len()) {
                break;
            }
            if !input
                .items
                .iter()
                .any(|item| item.slot == prior.consumer_slot)
            {
                continue;
            }
            this.issue(
                None,
                Severity::Indeterminate,
                &prior.id,
                RuleIssue::PriorUnassessed {
                    requirement_id: prior.id.clone(),
                },
            );
        }
        this.finish()
    }
    fn charge(&mut self, count: usize) -> bool {
        if !self.report.complete {
            return false;
        }
        if count
            > self
                .report
                .limits
                .max_comparisons
                .saturating_sub(self.report.comparisons)
        {
            self.limit(BudgetHit::Comparisons);
            return false;
        }
        self.report.comparisons += count;
        true
    }
    fn limit(&mut self, hit: BudgetHit) {
        self.report.complete = false;
        if !self.report.budgets_hit.contains(&hit) {
            self.report.budgets_hit.push(hit);
        }
    }
    fn add(&mut self, part_index: Option<usize>, severity: Severity, kind: FindingKind) {
        if !self.report.complete {
            return;
        }
        match severity {
            Severity::Violation => self.report.violations_observed += 1,
            Severity::Indeterminate => self.report.indeterminate_observed += 1,
            Severity::Advisory => self.report.advisories_observed += 1,
        }
        if self.report.findings.len() >= self.report.limits.max_findings {
            self.limit(BudgetHit::Findings);
            return;
        }
        let finding = Finding {
            part_index,
            severity,
            kind,
        };
        match bounded_json(
            &finding,
            self.report
                .limits
                .max_report_bytes
                .saturating_sub(self.retained + 256),
        ) {
            Ok(bytes) => {
                self.retained += bytes.len() + 1;
                self.report.findings.push(finding);
            }
            Err(_) => self.limit(BudgetHit::ReportBytes),
        }
    }
    fn issue(&mut self, index: Option<usize>, severity: Severity, id: &str, issue: RuleIssue) {
        self.add(
            index,
            severity,
            FindingKind::Rule {
                rule_id: id.into(),
                issue,
            },
        );
    }
    fn matched(
        &mut self,
        view: View<'_>,
        start: usize,
        motif: &[u8],
        reversed: bool,
    ) -> Option<Certainty> {
        let mut certainty = Certainty::Certain;
        for i in 0..motif.len() {
            if !self.charge(1) {
                return None;
            }
            let source = mask(view.at(start + i));
            let expected = mask(if reversed {
                complement(motif[motif.len() - 1 - i], Alphabet::Dna)
            } else {
                motif[i]
            });
            if source & expected == 0 {
                return None;
            }
            if source & !expected != 0 {
                certainty = Certainty::Possible;
            }
        }
        Some(certainty)
    }
    fn addition(&mut self, index: usize, side: Side, view: View<'_>, expected: &str) {
        let certainty = if view.length != expected.len() {
            None
        } else if expected.is_empty() {
            return;
        } else {
            self.matched(view, 0, expected.as_bytes(), false)
        };
        if !self.report.complete {
            return;
        }
        if certainty != Some(Certainty::Certain) {
            self.add(
                Some(index),
                if certainty.is_some() {
                    Severity::Indeterminate
                } else {
                    Severity::Violation
                },
                FindingKind::Addition {
                    side,
                    expected: expected.into(),
                    certainty,
                },
            );
        }
    }
    fn body_rule(&mut self, index: usize, view: View<'_>, rule: &BodyRule) {
        let (dna, start, preferred) = match rule {
            BodyRule::RequiredPrefix(dna) => (dna, 0, false),
            BodyRule::PreferredInFrameSuffix(dna) => {
                (dna, view.length.saturating_sub(dna.len()), true)
            }
        };
        let certainty = if view.length < dna.len() || (preferred && view.length % 3 != 0) {
            None
        } else {
            self.matched(view, start, dna.as_bytes(), false)
        };
        if !self.report.complete || certainty == Some(Certainty::Certain) {
            return;
        }
        let severity = if preferred {
            Severity::Advisory
        } else if certainty.is_some() {
            Severity::Indeterminate
        } else {
            Severity::Violation
        };
        self.add(
            Some(index),
            severity,
            FindingKind::BodyRule {
                rule: rule.clone(),
                certainty,
            },
        );
    }
    fn contexts(&mut self, input: &Input, phase: &crate::profile::Phase) {
        for class in &phase.contexts {
            let mut emit = |issue| {
                self.add(
                    None,
                    Severity::Violation,
                    FindingKind::Context {
                        class_id: class.id.clone(),
                        issue,
                    },
                )
            };
            let Some(context) = input.context(&class.id) else {
                self.add(
                    None,
                    Severity::Indeterminate,
                    FindingKind::Context {
                        class_id: class.id.clone(),
                        issue: ContextIssue::Missing,
                    },
                );
                continue;
            };
            let view = input.context_view(context);
            if view.axis.topology != class.topology {
                emit(ContextIssue::Topology);
            }
            if class.coverage == Coverage::FullAxis && view.length != view.axis.sequence.len() {
                emit(ContextIssue::IncompleteCoverage);
            }
            for id in &context.members {
                let item = input.item(id).unwrap();
                if item.axis_id != context.axis_id {
                    emit(ContextIssue::MemberAxisMismatch {
                        item_id: id.clone(),
                    });
                } else if input.placed(context, item, false).is_none() {
                    emit(ContextIssue::MemberOutside {
                        item_id: id.clone(),
                    });
                }
            }
        }
    }
    fn severity(requirement: Requirement, possible: bool) -> Severity {
        match (requirement, possible) {
            (Requirement::Advisory, _) => Severity::Advisory,
            (_, true) => Severity::Indeterminate,
            (_, false) => Severity::Violation,
        }
    }
    fn finish(mut self) -> Result<Assessment> {
        loop {
            self.report.outcome = if self.report.violations_observed > 0 {
                Outcome::Violations
            } else if !self.report.complete || self.report.indeterminate_observed > 0 {
                Outcome::Indeterminate
            } else {
                Outcome::Conforms
            };
            if bounded_json(&self.report, self.report.limits.max_report_bytes).is_ok() {
                return Ok(self.report);
            }
            self.limit(BudgetHit::ReportBytes);
            if self.report.findings.pop().is_none() {
                return Err(Error::Limit("report metadata exceeds byte budget"));
            }
        }
    }
}

impl Examiner {
    fn position(
        &mut self,
        input: &Input,
        context: Option<&Context>,
        view: View<'_>,
        position: &Position,
        keep_terminal_boundary: bool,
    ) -> std::result::Result<Option<usize>, ()> {
        let base = match &position.landmark {
            Landmark::SubjectStart => 0,
            Landmark::SubjectEnd => view.length,
            Landmark::MemberBoundary { slot_id, side } => {
                let Some(context) = context else {
                    return Ok(None);
                };
                let mut found = None;
                for id in &context.members {
                    if !self.charge(1) {
                        return Ok(None);
                    }
                    let item = input.item(id).unwrap();
                    if item.slot != *slot_id {
                        continue;
                    }
                    if found.is_some() {
                        return Ok(None);
                    }
                    let Some((start, length)) = input.placed(context, item, false) else {
                        return Ok(None);
                    };
                    found = Some(match side {
                        crate::rules::Side::Left => start,
                        crate::rules::Side::Right => start + length,
                    });
                }
                let Some(found) = found else {
                    return Ok(None);
                };
                found
            }
        };
        let at = i64::try_from(base)
            .map_err(|_| ())?
            .checked_add(i64::from(position.offset))
            .ok_or(())?;
        if view.circular {
            if keep_terminal_boundary && at == view.length as i64 {
                Ok(Some(view.length))
            } else {
                Ok(Some(at.rem_euclid(view.length as i64) as usize))
            }
        } else if at < 0 || at > view.length as i64 {
            Err(())
        } else {
            Ok(Some(at as usize))
        }
    }
    fn rule(&mut self, input: &Input, rule: &Rule, profile: &Profile) {
        match &rule.predicate {
            Predicate::MemberOrientation {
                context_id,
                slot_id,
                reverse,
            } => {
                let Some(context) = input.context(context_id) else {
                    return;
                };
                for item in &input.items {
                    if !self.charge(1) {
                        return;
                    }
                    if item.slot != *slot_id {
                        continue;
                    }
                    let severity = Self::severity(rule.requirement, false);
                    let mut included = false;
                    for id in &context.members {
                        if !self.charge(1) {
                            return;
                        }
                        if id == &item.id {
                            included = true;
                            break;
                        }
                    }
                    if !included || input.placed(context, item, false).is_none() {
                        self.issue(
                            None,
                            severity,
                            &rule.id,
                            RuleIssue::MemberNotPlaced {
                                context_id: context_id.clone(),
                                item_id: item.id.clone(),
                            },
                        );
                    } else {
                        let expected_reverse = context.reverse ^ *reverse;
                        if item.reverse != expected_reverse {
                            self.issue(
                                None,
                                severity,
                                &rule.id,
                                RuleIssue::MemberOrientation {
                                    context_id: context_id.clone(),
                                    item_id: item.id.clone(),
                                    actual_reverse: item.reverse,
                                    expected_reverse,
                                },
                            );
                        }
                    }
                }
            }
            Predicate::SequenceAt {
                subject,
                position,
                sequence,
            } => {
                self.subjects(input, subject, |this, view, index, context| {
                    this.sequence_at(input, context, view, index, rule, position, sequence);
                });
            }
            Predicate::ContextBounds {
                context_id,
                relative_to_context_id,
                start,
                end,
                direction,
            } => self.context_bounds(
                input,
                rule,
                context_id,
                relative_to_context_id,
                start,
                end,
                direction,
            ),
            Predicate::ExactSequence {
                subject,
                length,
                blake3,
            } => {
                self.subjects(input, subject, |this, view, index, _| {
                    this.exact_sequence(view, index, rule, *length, blake3);
                });
            }
            Predicate::Sites {
                subject,
                motif_id,
                occurrences,
            } => {
                let motif = profile
                    .definition()
                    .motifs
                    .iter()
                    .find(|motif| motif.id == *motif_id)
                    .unwrap();
                self.subjects(input, subject, |this, view, index, context| {
                    this.sites(input, context, view, index, rule, motif, occurrences);
                });
            }
            Predicate::Spacing {
                context_id,
                from,
                to,
                direction,
                minimum,
                maximum,
            } => {
                let Some(context) = input.context(context_id) else {
                    return;
                };
                let view = input.context_view(context);
                let start = self.position(input, Some(context), view, from, true);
                let end = self.position(input, Some(context), view, to, true);
                let severity = Self::severity(rule.requirement, false);
                match (start, end) {
                    (Ok(Some(a)), Ok(Some(b))) => {
                        let (a, b) = if *direction == Direction::Forward {
                            (a, b)
                        } else {
                            (b, a)
                        };
                        let distance = if view.circular {
                            Some(if b >= a { b - a } else { view.length - a + b })
                        } else {
                            b.checked_sub(a)
                        };
                        if let Some(actual) = distance {
                            if actual < *minimum || actual > *maximum {
                                self.issue(
                                    None,
                                    severity,
                                    &rule.id,
                                    RuleIssue::Spacing {
                                        actual,
                                        minimum: *minimum,
                                        maximum: *maximum,
                                    },
                                );
                            }
                        } else {
                            self.issue(None, severity, &rule.id, RuleIssue::LandmarkOutOfBounds);
                        }
                    }
                    (Err(_), _) | (_, Err(_)) => {
                        self.issue(None, severity, &rule.id, RuleIssue::LandmarkOutOfBounds)
                    }
                    _ => self.issue(
                        None,
                        Severity::Indeterminate,
                        &rule.id,
                        RuleIssue::LandmarkUnavailable,
                    ),
                }
            }
            Predicate::Layout {
                context_id,
                require_disjoint_bodies,
                coverage,
            } => {
                if let Some(context) = input.context(context_id) {
                    self.layout(input, context, rule, *require_disjoint_bodies, coverage);
                }
            }
        }
    }
    fn sequence_at(
        &mut self,
        input: &Input,
        context: Option<&Context>,
        view: View<'_>,
        index: Option<usize>,
        rule: &Rule,
        position: &Position,
        expected: &str,
    ) {
        if !self.charge(1) {
            return;
        }
        let start = match self.position(input, context, view, position, false) {
            Ok(Some(start)) => start,
            Ok(None) => {
                self.issue(
                    index,
                    Severity::Indeterminate,
                    &rule.id,
                    RuleIssue::LandmarkUnavailable,
                );
                return;
            }
            Err(()) => {
                self.issue(
                    index,
                    Self::severity(rule.requirement, false),
                    &rule.id,
                    RuleIssue::LandmarkOutOfBounds,
                );
                return;
            }
        };
        let Some(end) = start.checked_add(expected.len()) else {
            self.issue(
                index,
                Self::severity(rule.requirement, false),
                &rule.id,
                RuleIssue::LandmarkOutOfBounds,
            );
            return;
        };
        // A full-circle view may wrap once. A tiny circle never supplies a base twice.
        if expected.len() > view.length || (!view.circular && end > view.length) {
            self.issue(
                index,
                Self::severity(rule.requirement, false),
                &rule.id,
                RuleIssue::LandmarkOutOfBounds,
            );
            return;
        }
        let certainty = self.matched(view, start, expected.as_bytes(), false);
        if self.report.complete && certainty != Some(Certainty::Certain) {
            self.issue(
                index,
                Self::severity(rule.requirement, certainty.is_some()),
                &rule.id,
                RuleIssue::SequenceAt {
                    start,
                    end,
                    expected: expected.into(),
                    certainty,
                    wraps: end > view.length,
                },
            );
        }
    }
    fn context_bounds(
        &mut self,
        input: &Input,
        rule: &Rule,
        context_id: &str,
        relative_to_context_id: &str,
        start: &Position,
        end: &Position,
        direction: &Direction,
    ) {
        if !self.charge(1) {
            return;
        }
        let (Some(context), Some(parent)) = (
            input.context(context_id),
            input.context(relative_to_context_id),
        ) else {
            // Context admission already retains each missing class. No relation is inferred.
            return;
        };
        let severity = Self::severity(rule.requirement, false);
        if context.axis_id != parent.axis_id {
            self.issue(
                None,
                severity,
                &rule.id,
                RuleIssue::ContextAxisMismatch {
                    context_id: context_id.into(),
                    relative_to_context_id: relative_to_context_id.into(),
                },
            );
            return;
        }
        let view = input.context_view(parent);
        let anchors = (
            self.position(input, Some(parent), view, start, true),
            self.position(input, Some(parent), view, end, true),
        );
        let (a, b) = match anchors {
            (Ok(Some(a)), Ok(Some(b))) => (a, b),
            (Err(()), _) | (_, Err(())) => {
                self.issue(None, severity, &rule.id, RuleIssue::LandmarkOutOfBounds);
                return;
            }
            _ => {
                self.issue(
                    None,
                    Severity::Indeterminate,
                    &rule.id,
                    RuleIssue::LandmarkUnavailable,
                );
                return;
            }
        };
        let (low, high) = if *direction == Direction::Forward {
            (a, b)
        } else {
            (b, a)
        };
        let length = if high >= low {
            high - low
        } else if view.circular {
            view.length - low + high
        } else {
            0
        };
        // Equal source boundaries mean an empty interval, not an inferred full turn.
        // An explicit 0 -> N (or N -> 0 reverse) retains its admitted terminal boundary.
        if length == 0 || length > view.length {
            self.issue(None, severity, &rule.id, RuleIssue::LandmarkOutOfBounds);
            return;
        }
        let n = view.axis.sequence.len();
        let local = if parent.reverse {
            (view.length - (low + length) % view.length) % view.length
        } else {
            low % view.length
        };
        let expected = crate::input::Span {
            start: (parent.interval.start + local) % n,
            length,
        };
        let expected_reverse = parent.reverse ^ (*direction == Direction::Reverse);
        if context.interval != expected || context.reverse != expected_reverse {
            self.issue(
                None,
                severity,
                &rule.id,
                RuleIssue::ContextBounds {
                    context_id: context_id.into(),
                    actual: context.interval,
                    actual_reverse: context.reverse,
                    expected,
                    expected_reverse,
                },
            );
        }
    }
    fn subjects<'a>(
        &mut self,
        input: &'a Input,
        subject: &Subject,
        mut apply: impl FnMut(&mut Self, View<'a>, Option<usize>, Option<&'a Context>),
    ) {
        match subject {
            Subject::AllSlotBodies => {
                for (index, item) in input.items.iter().enumerate() {
                    if !self.report.complete {
                        break;
                    }
                    apply(
                        self,
                        input.item_view(item).sub(item.body_start, item.body_end),
                        Some(index),
                        None,
                    );
                }
            }
            Subject::SlotBody { slot_id } | Subject::SlotWhole { slot_id } => {
                for (index, item) in input
                    .items
                    .iter()
                    .enumerate()
                    .filter(|(_, item)| item.slot == *slot_id)
                {
                    if !self.report.complete {
                        break;
                    }
                    let view = input.item_view(item);
                    let view = if matches!(subject, Subject::SlotBody { .. }) {
                        view.sub(item.body_start, item.body_end)
                    } else {
                        view
                    };
                    apply(self, view, Some(index), None);
                }
            }
            Subject::Context { context_id } => {
                if let Some(context) = input.context(context_id) {
                    apply(self, input.context_view(context), None, Some(context));
                }
            }
        }
    }
    fn exact_sequence(
        &mut self,
        view: View<'_>,
        index: Option<usize>,
        rule: &Rule,
        expected_length: usize,
        expected: &str,
    ) {
        if view.length != expected_length {
            self.issue(
                index,
                Self::severity(rule.requirement, false),
                &rule.id,
                RuleIssue::SequenceLength {
                    actual: view.length,
                    expected: expected_length,
                },
            );
            return;
        }
        // This deterministic hash consumes every selected call exactly once.
        // Admit the actual byte work before hashing or retaining a digest.
        if !self.charge(view.length) {
            return;
        }
        let mut hash = blake3::Hasher::new();
        let mut ambiguous = false;
        let mut buffer = [0u8; 4096];
        let mut offset = 0;
        while offset < view.length {
            let length = (view.length - offset).min(buffer.len());
            for (index, byte) in buffer[..length].iter_mut().enumerate() {
                *byte = view.at(offset + index);
                ambiguous |= mask(*byte).count_ones() != 1;
            }
            hash.update(&buffer[..length]);
            offset += length;
        }
        let actual = hash.finalize().to_hex();
        if ambiguous || actual.as_str() != expected {
            self.issue(
                index,
                Self::severity(rule.requirement, ambiguous),
                &rule.id,
                RuleIssue::SequenceDigest {
                    actual: actual.to_string(),
                    expected: expected.into(),
                    ambiguous,
                },
            );
        }
    }
    fn sites(
        &mut self,
        input: &Input,
        context: Option<&Context>,
        view: View<'_>,
        index: Option<usize>,
        rule: &Rule,
        motif: &Motif,
        policy: &Occurrences,
    ) {
        let dna = motif.recognition.as_bytes();
        let palindrome = dna
            .iter()
            .copied()
            .eq(dna.iter().rev().map(|&b| complement(b, Alphabet::Dna)));
        let mut positions = Vec::new();
        if let Occurrences::ExactlyAt { reserved } = policy {
            for site in reserved {
                match self.position(input, context, view, &site.position, false) {
                    Ok(Some(at))
                        if dna.len() <= view.length
                            && (view.circular
                                || at
                                    .checked_add(dna.len())
                                    .is_some_and(|end| end <= view.length)) =>
                    {
                        positions.push(at)
                    }
                    Ok(None) => {
                        self.issue(
                            index,
                            Severity::Indeterminate,
                            &rule.id,
                            RuleIssue::LandmarkUnavailable,
                        );
                        return;
                    }
                    _ => {
                        self.issue(
                            index,
                            Self::severity(rule.requirement, false),
                            &rule.id,
                            RuleIssue::LandmarkOutOfBounds,
                        );
                        return;
                    }
                }
            }
        }
        let mut certain = 0usize;
        let mut possible = 0usize;
        let mut eligible = Vec::<(usize, bool, u16)>::new();
        let mut possible_reserved = 0u16;
        let maximum_start = if dna.len() > view.length {
            0
        } else if view.circular {
            view.length
        } else {
            view.length - dna.len() + 1
        };
        for reverse in [false, true] {
            if reverse && palindrome {
                continue;
            }
            for start in 0..maximum_start {
                let Some(certainty) = self.matched(view, start, dna, reverse) else {
                    if !self.report.complete {
                        return;
                    }
                    continue;
                };
                if certainty == Certainty::Certain {
                    certain += 1;
                } else {
                    possible += 1;
                }
                let mut unexpected = matches!(policy, Occurrences::Absent);
                match policy {
                    Occurrences::Absent => {}
                    Occurrences::Count { .. } => continue,
                    Occurrences::ExactlyAt { reserved } => {
                        let bits = reserved.iter().zip(&positions).enumerate().fold(
                            0u16,
                            |bits, (r, (site, at))| {
                                let orientation = site.orientation == MotifOrientation::Either
                                    || (reverse && site.orientation == MotifOrientation::Reverse)
                                    || (!reverse && site.orientation == MotifOrientation::Forward);
                                if *at == start && orientation {
                                    bits | (1u16 << r)
                                } else {
                                    bits
                                }
                            },
                        );
                        if certainty == Certainty::Possible {
                            possible_reserved |= bits;
                        }
                        if certainty == Certainty::Certain && bits != 0 && eligible.len() < 16 {
                            eligible.push((start, reverse, bits));
                            continue;
                        }
                        unexpected = bits == 0 || certainty == Certainty::Certain;
                    }
                }
                self.issue(
                    index,
                    Self::severity(rule.requirement, certainty == Certainty::Possible),
                    &rule.id,
                    RuleIssue::Site {
                        start,
                        end: start + dna.len(),
                        reverse,
                        certainty,
                        wraps: start + dna.len() > view.length,
                        unexpected,
                    },
                );
                if !self.report.complete {
                    return;
                }
            }
        }
        match policy {
            Occurrences::Absent => {}
            Occurrences::Count { minimum, maximum } => {
                if certain > *maximum || certain + possible < *minimum || possible > 0 {
                    self.issue(
                        index,
                        Self::severity(
                            rule.requirement,
                            !(certain > *maximum || certain + possible < *minimum),
                        ),
                        &rule.id,
                        RuleIssue::Count {
                            certain,
                            possible,
                            minimum: *minimum,
                            maximum: *maximum,
                        },
                    );
                }
            }
            Occurrences::ExactlyAt { reserved } => {
                let mut owners = [None; 16];
                let mut assigned = [None; 16];
                for hit in 0..eligible.len() {
                    let mut queue = vec![hit];
                    let mut head = 0;
                    let mut seen = [false; 16];
                    let mut parent = [None; 16];
                    let mut free = None;
                    while head < queue.len() && free.is_none() {
                        let current = queue[head];
                        head += 1;
                        for slot in 0..reserved.len() {
                            if !self.charge(1) {
                                return;
                            }
                            if seen[slot] || eligible[current].2 & (1u16 << slot) == 0 {
                                continue;
                            }
                            seen[slot] = true;
                            parent[slot] = Some(current);
                            if let Some(owner) = owners[slot] {
                                queue.push(owner);
                            } else {
                                free = Some(slot);
                                break;
                            }
                        }
                    }
                    if let Some(mut slot) = free {
                        loop {
                            let current = parent[slot].unwrap();
                            let previous = assigned[current];
                            owners[slot] = Some(current);
                            assigned[current] = Some(slot);
                            if let Some(previous) = previous {
                                slot = previous;
                            } else {
                                break;
                            }
                        }
                    } else {
                        let (start, reverse, _) = eligible[hit];
                        self.issue(
                            index,
                            Self::severity(rule.requirement, false),
                            &rule.id,
                            RuleIssue::Site {
                                start,
                                end: start + dna.len(),
                                reverse,
                                certainty: Certainty::Certain,
                                wraps: start + dna.len() > view.length,
                                unexpected: true,
                            },
                        );
                    }
                }
                for slot in 0..reserved.len() {
                    if owners[slot].is_none() {
                        self.issue(
                            index,
                            Self::severity(
                                rule.requirement,
                                possible_reserved & (1u16 << slot) != 0,
                            ),
                            &rule.id,
                            RuleIssue::MissingReserved { index: slot },
                        );
                    }
                }
            }
        }
    }
    fn layout(
        &mut self,
        input: &Input,
        context: &Context,
        rule: &Rule,
        disjoint: bool,
        coverage: &LayoutCoverage,
    ) {
        let view = input.context_view(context);
        let severity = Self::severity(rule.requirement, false);
        let mut spans = Vec::new();
        let mut bodies = Vec::new();
        for item in &input.items {
            if !context.members.contains(&item.id) {
                continue;
            }
            if !self.charge(1) {
                return;
            }
            let Some((start, length)) = input.placed(context, item, false) else {
                continue;
            };
            spans.push((start, length, item.id.as_str()));
            let (start, length) = input.placed(context, item, true).unwrap();
            bodies.push((start, length, item.id.as_str()));
        }
        // Compare sequence positions, not names or DNA; the first listed member
        // fixes only a display anchor on a circular axis.
        let mut previous = 0usize;
        if let Some(&(anchor, _, _)) = spans.first() {
            for (position, &(start, _, _)) in spans.iter().enumerate() {
                let distance = if view.circular {
                    (start + view.length - anchor) % view.length
                } else {
                    start
                };
                if position > 0 && distance <= previous {
                    self.issue(None, severity, &rule.id, RuleIssue::LandmarkOutOfBounds);
                }
                previous = distance;
            }
        }
        let check = if *coverage == LayoutCoverage::CompletePartition {
            &spans
        } else {
            &bodies
        };
        if disjoint || *coverage == LayoutCoverage::CompletePartition {
            for left in 0..check.len() {
                for right in left + 1..check.len() {
                    if !self.charge(1) {
                        return;
                    }
                    let (a, al, aid) = check[left];
                    let (b, bl, bid) = check[right];
                    let overlap = if view.circular {
                        (b + view.length - a) % view.length < al
                            || (a + view.length - b) % view.length < bl
                    } else {
                        a < b + bl && b < a + al
                    };
                    if overlap {
                        self.issue(
                            None,
                            severity,
                            &rule.id,
                            RuleIssue::OverlappingBodies {
                                left: aid.into(),
                                right: bid.into(),
                            },
                        );
                    }
                }
            }
        }
        if *coverage == LayoutCoverage::CompletePartition {
            let covered = spans.iter().map(|(_, length, _)| *length).sum::<usize>();
            if covered != view.length {
                self.issue(
                    None,
                    severity,
                    &rule.id,
                    RuleIssue::Partition {
                        covered,
                        expected: view.length,
                    },
                );
            }
        }
    }
}

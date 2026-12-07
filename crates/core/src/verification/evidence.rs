//! Verification report and evidence owners with their validation behavior.
use super::checks::{
    CheckFinding, CheckScope, CheckVerdict, MAX_FINDING_BYTES, MAX_FINDINGS, RuleId,
};
use crate::{
    chemistry::{self, tracked_duplex as modified_duplex},
    planning::plan::{OrientedSource, Source},
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Status {
    Invalid,
    ConsistentUnderAssumptions,
    Incomplete,
}
impl Status {
    pub fn label(self) -> &'static str {
        match self {
            Self::Invalid => "Invalid",
            Self::ConsistentUnderAssumptions => "Consistent with declared assumptions",
            Self::Incomplete => "Incomplete",
        }
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct VerificationReport {
    /// Advisory source-format evidence; never a product or global status gate.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub standard_review: Option<crate::cloning::assembly::standards::declaration::DeclaredReview>,
    pub plan_revision: String,
    /// Empty when no independent comparison was requested, or admission failed.
    pub target_revision: String,
    pub engine_version: String,
    pub status: Status,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, CheckFinding, MAX_FINDINGS>"
    )]
    pub findings: Vec<CheckFinding>,
    pub assumptions: Vec<String>,
    pub planned_steps: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, StepOutcome, 1000>")]
    pub steps: Vec<StepOutcome>,
    pub exhaustive_alternative_search: bool,
    /// Full per-step scientific evidence, including withheld TOPO contours.
    pub step_reports: Vec<StepReport>,
    /// Full processed graph evidence, including withheld material.
    pub physical_processing_reports: Vec<PhysicalProcessingStepReport>,
    /// Typed reference-design evidence, distinct from actual material state.
    pub reference_step_reports: Vec<ReferenceStepReport>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum StepState {
    Reconstructed,
    Rejected,
    Withheld,
    Blocked,
    NotEvaluated,
}
impl StepState {
    pub fn label(self) -> &'static str {
        match self {
            Self::Reconstructed => "Reconstructed",
            Self::Rejected => "Rejected",
            Self::Withheld => "Not reconstructed",
            Self::Blocked => "Blocked by an earlier step",
            Self::NotEvaluated => "Not evaluated",
        }
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct StepOutcome {
    pub step_index: usize,
    pub state: StepState,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub product: Option<Molecule>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 1000>")]
    pub blocked_by: Vec<Source>,
}
impl VerificationReport {
    /// Aggregate serialized verification evidence, including optional advice.
    pub const MAX_BYTES: usize = 64 * 1024 * 1024;

    pub fn product(&self, step_index: usize) -> Option<&Molecule> {
        self.steps
            .get(step_index)
            .filter(|step| step.step_index == step_index)?
            .product
            .as_ref()
    }
    /// The designated last step, never the last successful independent branch.
    pub fn final_product(&self) -> Option<&Molecule> {
        self.planned_steps
            .checked_sub(1)
            .and_then(|index| self.product(index))
    }
    pub fn reconstructed_count(&self) -> usize {
        self.steps
            .iter()
            .filter(|step| step.state == StepState::Reconstructed && step.product.is_some())
            .count()
    }
    /// Bind advisory evidence to the actual current plan without running the
    /// advisory engines or reconstructing products. Standalone report decoding
    /// cannot establish whether a declaration was present in an external plan.
    pub fn validate_for_plan(&self, plan: &crate::planning::plan::DesignPlan) -> Result<(), Error> {
        self.validate_documentary()?;
        // A global resource refusal publishes no bound assessment of the plan.
        // Retain that negative artifact without trying again or treating missing
        // advice as evidence of conformity. The refusal may occur at initial
        // admission or when the complete output cannot be represented.
        if self.status == Status::Invalid
            && self.planned_steps == 0
            && self.steps.is_empty()
            && self.plan_revision.is_empty()
            && self.target_revision.is_empty()
            && self.standard_review.is_none()
            && self.findings.iter().any(|finding| {
                finding.rule == RuleId::Admission
                    && finding.verdict == CheckVerdict::Fail
                    && finding.scope == CheckScope::Plan
            })
        {
            return Ok(());
        }
        crate::material::capsule::plan_resource_preflight(plan)?;
        if self.plan_revision != plan.revision() {
            return Err(Error::Format(
                "advisory verification plan binding changed".into(),
            ));
        }
        if self.target_revision.is_empty() && !plan.target_revision.is_empty() {
            return Err(Error::Format(
                "comparison-free reconstruction retains a target-bound plan".into(),
            ));
        }
        let mut gg_sources = std::collections::BTreeMap::<String, String>::new();
        for (index, operation) in plan.steps.iter().enumerate() {
            let evidence = self
                .step_reports
                .iter()
                .find(|entry| entry.step_index == index)
                .and_then(StepReport::golden_gate_protocol);
            if let Some(evidence) = evidence {
                evidence.validate_for_operation(operation)?;
                if let crate::cloning::golden_gate::protocol::Evidence::Detailed(details) = evidence
                {
                    for binding in &details.sources {
                        let key = match &binding.source {
                            Source::Input(id) => format!("input:{id}"),
                            Source::Step(step) => format!("step:{step}"),
                        };
                        if !gg_sources.contains_key(&key) {
                            let source = match &binding.source {
                                Source::Input(id) => plan
                                    .inputs
                                    .iter()
                                    .find(|input| &input.id == id)
                                    .map(|input| &input.molecule),
                                Source::Step(step) => self.product(*step),
                            }
                            .ok_or_else(|| {
                                Error::Format("GG protocol source is unavailable".into())
                            })?;
                            gg_sources.insert(key.clone(), source.revision());
                        }
                        if gg_sources.get(&key) != Some(&binding.reference_revision) {
                            return Err(Error::Format(
                                "GG protocol actual source reference pin changed".into(),
                            ));
                        }
                    }
                }
            }
            if matches!(
                operation,
                crate::planning::plan::Operation::GoldenGate { .. }
                    | crate::planning::plan::Operation::SelectedGoldenGate { .. }
            ) && self.product(index).is_some()
                && evidence.and_then(|evidence| evidence.accepted()).is_none()
            {
                return Err(Error::Format(
                    "reconstructed Golden Gate lacks its actual accepted path evidence".into(),
                ));
            }
        }
        for entry in &self.physical_processing_reports {
            if let PhysicalProcessingEvidence::StagedDigest(report) = &entry.evidence {
                let Some(crate::planning::plan::Operation::StagedDigest { template, request }) =
                    plan.steps.get(entry.step_index)
                else {
                    return Err(Error::Format(
                        "staged digest evidence names another operation".into(),
                    ));
                };
                let source = match template {
                    Source::Input(id) => plan
                        .inputs
                        .iter()
                        .find(|input| &input.id == id)
                        .map(|input| &input.molecule),
                    Source::Step(index) => self.product(*index),
                }
                .ok_or_else(|| Error::Format("staged digest source is unavailable".into()))?;
                report.validate_request(&source.revision(), request)?;
                if let Some(actual) = self.product(entry.step_index) {
                    let selected = report
                        .selected
                        .and_then(|index| report.products.get(index))
                        .ok_or_else(|| {
                            Error::Format(
                                "staged digest product lacks selected pool evidence".into(),
                            )
                        })?;
                    if actual.sequence != selected.state.duplex.top
                        || actual.topology != selected.fragment.duplex.topology
                    {
                        return Err(Error::Format(
                            "staged digest selected product differs".into(),
                        ));
                    }
                }
            }
        }
        match (&plan.standard, &self.standard_review) {
            (Some(declaration), Some(review)) => {
                review.validate_binding(&self.plan_revision, declaration)?;
            }
            (None, None) => {}
            _ => {
                return Err(Error::Format(
                    "declared standard and verification advice presence differ".into(),
                ));
            }
        }
        for entry in &self.step_reports {
            if let Some(report) = entry.physical_recombination() {
                let Some(crate::planning::plan::Operation::PhysicalRecombine { sources, request }) =
                    plan.steps.get(entry.step_index)
                else {
                    return Err(Error::Format(
                        "Physical exchange evidence names another operation".into(),
                    ));
                };
                report.validate_for_operation(sources, request)?;
                if let Some(actual) = self.product(entry.step_index) {
                    let expected = report.reference.selected_document(&request.selection)?;
                    if actual.sequence != expected.sequence
                        || actual.topology != expected.topology
                        || actual.features != expected.features
                    {
                        return Err(Error::Format("Physical exchange product differs from its retained selected component".into()));
                    }
                }
                for (source, binding) in sources.iter().zip(&report.sources) {
                    let actual = match &source.source {
                        Source::Input(id) => plan
                            .inputs
                            .iter()
                            .find(|input| &input.id == id)
                            .map(|input| &input.molecule),
                        Source::Step(index) => self.product(*index),
                    }
                    .ok_or_else(|| {
                        Error::Format("Physical exchange evidence lacks its actual source".into())
                    })?;
                    if binding.reference_revision != actual.revision()
                        || binding.length != actual.sequence.len()
                        || binding.topology != actual.topology
                    {
                        return Err(Error::Format(
                            "Physical exchange source evidence changed".into(),
                        ));
                    }
                }
            }
            if let Some(review) = entry.parental_template_review() {
                let Some(crate::planning::plan::Operation::Pcr {
                    template,
                    parental_template_treatment: Some(treatment),
                    ..
                }) = plan.steps.get(entry.step_index)
                else {
                    return Err(Error::Format(
                        "parental review does not name a declared PCR treatment".into(),
                    ));
                };
                review.validate_for_operation(
                    &self.plan_revision,
                    entry.step_index,
                    template,
                    treatment,
                )?;
            }
        }
        for (index, operation) in plan.steps.iter().enumerate() {
            if matches!(
                operation,
                crate::planning::plan::Operation::PhysicalRecombine { .. }
            ) && self
                .steps
                .get(index)
                .is_some_and(|step| step.state == StepState::Reconstructed)
                && !self.step_reports.iter().any(|entry| {
                    entry.step_index == index && entry.physical_recombination().is_some()
                })
            {
                return Err(Error::Format(
                    "Reconstructed physical exchange lacks reciprocal strand evidence".into(),
                ));
            }
            if matches!(
                operation,
                crate::planning::plan::Operation::Pcr {
                    parental_template_treatment: Some(_),
                    ..
                }
            ) && self
                .steps
                .get(index)
                .is_some_and(|step| step.state == StepState::Reconstructed)
                && !self.step_reports.iter().any(|entry| {
                    entry.step_index == index && entry.parental_template_review().is_some()
                })
            {
                return Err(Error::Format(
                    "reconstructed PCR lacks its declared parental treatment evidence".into(),
                ));
            }
        }
        Ok(())
    }
    /// Current documentary shape and integrity only. This neither replays the
    /// plan nor grants private chemical/source authority to imported reports.
    pub fn validate_documentary(&self) -> Result<(), Error> {
        use std::collections::BTreeSet;
        if self.planned_steps > 1000
            || self.steps.len() != self.planned_steps
            || self.findings.len() > MAX_FINDINGS
            || self.assumptions.len() > 64
            || self.assumptions.iter().any(|text| text.len() > 8192)
            || self.step_reports.len() > 1000
            || self.physical_processing_reports.len() > 64
            || self.reference_step_reports.len() > 64
        {
            return Err(Error::TooLarge);
        }
        if let Some(review) = &self.standard_review {
            review.validate_documentary()?;
            if review.plan_revision != self.plan_revision {
                return Err(Error::Format(
                    "advisory standard review names another plan".into(),
                ));
            }
        }
        // Native owned callers can bypass serde's location-depth admission.
        // Walk borrowed trees before recursive JSON counting or molecule checks,
        // preserving native-frame per-product and aggregate annotation limits.
        collagene_model::bounds::native_frame_preflight(
            self.steps.iter().filter_map(|step| step.product.as_ref()),
            64 * 1024 * 1024,
        )?;
        for finding in &self.findings {
            finding.validate()?;
        }
        evidence_bytes(self, Self::MAX_BYTES)?;
        evidence_bytes(&self.findings, MAX_FINDING_BYTES)?;
        let hex = |text: &str| {
            text.len() == 64
                && text
                    .bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        };
        let rejected_admission = self.planned_steps == 0
            && self.status != Status::ConsistentUnderAssumptions
            && self.findings.iter().any(|finding| {
                finding.rule == RuleId::Admission && finding.scope == CheckScope::Plan
            });
        let comparison_free = self.target_revision.is_empty()
            && self.status != Status::ConsistentUnderAssumptions
            && !self.findings.iter().any(|finding| {
                matches!(
                    finding.rule,
                    RuleId::TargetAgreement | RuleId::TargetBinding
                ) || matches!(finding.scope, CheckScope::Target { .. })
            });
        if self.engine_version != super::ENGINE_VERSION
            || (!rejected_admission
                && (!hex(&self.plan_revision) || !(hex(&self.target_revision) || comparison_free)))
        {
            return Err(Error::Format(
                "verification report engine/binding shape changed".into(),
            ));
        }
        let mut bases = 0usize;
        for (index, step) in self.steps.iter().enumerate() {
            if step.step_index != index
                || (step.state == StepState::Reconstructed) != step.product.is_some()
                || (step.state == StepState::Blocked) != !step.blocked_by.is_empty()
            {
                return Err(Error::Format(
                    "verification outcome index/state/product contradiction".into(),
                ));
            }
            let mut blockers = BTreeSet::new();
            for source in &step.blocked_by {
                let key = match source {
                    Source::Input(id) if id.len() <= 128 && !id.chars().any(char::is_control) => {
                        format!("input:{id}")
                    }
                    Source::Step(producer)
                        if *producer < index
                            && self.steps[*producer].state != StepState::Reconstructed =>
                    {
                        format!("step:{producer}")
                    }
                    _ => return Err(Error::Format("invalid direct verification blocker".into())),
                };
                if !blockers.insert(key) {
                    return Err(Error::Format(
                        "duplicate direct verification blocker".into(),
                    ));
                }
            }
            if let Some(product) = &step.product {
                product.validate()?;
                bases = bases
                    .checked_add(product.sequence.len())
                    .ok_or(Error::TooLarge)?;
                if bases > 32_000_000 {
                    return Err(Error::TooLarge);
                }
            }
        }
        let mut state_checks = vec![[false; 4]; self.planned_steps];
        for finding in &self.findings {
            if let CheckScope::Step { step_index } = finding.scope {
                if let Some(checks) = state_checks.get_mut(step_index) {
                    checks[0] |= finding.rule == RuleId::StepCompletion
                        && finding.verdict == CheckVerdict::Pass;
                    checks[1] |= finding.verdict == CheckVerdict::Fail;
                    checks[2] |= finding.verdict == CheckVerdict::Indeterminate;
                    checks[3] |= finding.rule == RuleId::DependencyBlocked
                        && finding.verdict == CheckVerdict::Blocked;
                }
            }
            if matches!(finding.scope, CheckScope::Step{step_index}|CheckScope::Target{step_index} if step_index>=self.planned_steps)
            {
                return Err(Error::Format(
                    "verification check names an absent step".into(),
                ));
            }
        }
        for (step, checks) in self.steps.iter().zip(&state_checks) {
            let supported = match step.state {
                StepState::Reconstructed => checks[0],
                StepState::Rejected => checks[1],
                StepState::Withheld | StepState::NotEvaluated => checks[2],
                StepState::Blocked => checks[3],
            };
            if !supported {
                return Err(Error::Format(
                    "verification outcome lacks its named state predicate".into(),
                ));
            }
        }
        if self
            .findings
            .iter()
            .any(|f| f.verdict == CheckVerdict::Fail)
            && self.status != Status::Invalid
        {
            return Err(Error::Format(
                "failed verification predicate cannot claim non-invalid status".into(),
            ));
        }
        if self.status == Status::ConsistentUnderAssumptions
            && (self.planned_steps == 0
                || self.reconstructed_count() != self.planned_steps
                || self.findings.iter().any(|f| {
                    matches!(
                        f.verdict,
                        CheckVerdict::Fail | CheckVerdict::Blocked | CheckVerdict::Indeterminate
                    )
                })
                || !self
                    .findings
                    .iter()
                    .any(|f| f.rule == RuleId::TargetAgreement && f.verdict == CheckVerdict::Pass))
        {
            return Err(Error::Format(
                "positive verification status lacks complete outcomes/checks".into(),
            ));
        }
        let mut gg_bytes = 0usize;
        let mut seen = BTreeSet::new();
        for step in &self.step_reports {
            if step.step_index >= self.planned_steps || !seen.insert(step.step_index) {
                return Err(Error::Format("invalid retained step evidence index".into()));
            }
            step.validate_documentary()?;
            if let Some(evidence) = step.golden_gate_protocol() {
                match evidence {
                    crate::cloning::golden_gate::protocol::Evidence::Detailed(details) => {
                        gg_bytes = gg_bytes
                            .checked_add(evidence_bytes(
                                details,
                                crate::cloning::golden_gate::protocol::MAX_STEP_BYTES,
                            )?)
                            .filter(|n| {
                                *n <= crate::cloning::golden_gate::protocol::MAX_TOTAL_BYTES
                            })
                            .ok_or(Error::TooLarge)?;
                    }
                    _ => {
                        evidence_bytes(
                            step,
                            crate::cloning::golden_gate::protocol::MAX_FLOOR_BYTES,
                        )?;
                    }
                }
            }
            if let Some(review) = step.parental_template_review() {
                if review.binding.plan_revision != self.plan_revision
                    || review.binding.pcr_step != step.step_index
                {
                    return Err(Error::Format(
                        "parental review plan/step binding changed".into(),
                    ));
                }
            }
        }
        if !self.reference_step_reports.is_empty() {
            if self.reference_step_reports.len() > 64 {
                return Err(Error::TooLarge);
            }
            let mut seen = std::collections::BTreeSet::new();
            for step in &self.reference_step_reports {
                if step.step_index >= self.planned_steps || !seen.insert(step.step_index) {
                    return Err(Error::Format("Invalid reference step index".into()));
                }
                match &step.evidence {
                crate::verification::evidence::ReferenceStepEvidence::MultiSiteRecombination {
                    selection,
                    batch,
                } => {
                    batch.validate_binding(&selection.batch_revision)?;
                    if !batch.documents.iter().any(|p| p.selection == *selection) {
                        return Err(Error::Format(
                            "Reference selection is missing from its batch".into(),
                        ));
                    }
                }
            }
            }
        }
        if !self.physical_processing_reports.is_empty() {
            if self.physical_processing_reports.len() > 64 {
                return Err(Error::TooLarge);
            }
            let mut seen = std::collections::BTreeSet::new();
            for step in &self.physical_processing_reports {
                if step.step_index >= self.planned_steps || !seen.insert(step.step_index) {
                    return Err(Error::Format(
                        "Invalid physical processing step index".into(),
                    ));
                }
                match &step.evidence {
                crate::verification::evidence::PhysicalProcessingEvidence::StagedDigest(report) => { report.validate_documentary()?; }
                crate::verification::evidence::PhysicalProcessingEvidence::LigationOutcomes(r) => {
                    r.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::DerivedOrigin(r) => {
                    r.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::RunProduct(r) => {
                    r.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::TopoActions(r) => {
                    r.validate_binding(&r.context_revision)?
                }
                crate::verification::evidence::PhysicalProcessingEvidence::OverlapExtension(r) => {
                    r.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::ThreePrimeResection(
                    report,
                ) => {
                    report.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::HomologyAnnealing(
                    report,
                ) => {
                    report.validate_documentary()?;
                }
                crate::verification::evidence::PhysicalProcessingEvidence::HomologyAssembly(
                    report,
                ) => {
                    report.validate_documentary()?;
                }
            }
            }
        }

        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct StepReport {
    pub step_index: usize,
    pub evidence: StepEvidence,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum StepEvidence {
    Topo(crate::cloning::topo::Product),
    ReactionConditions(crate::cloning::restriction::conditions::source::SourceReport),
    ParentalTemplate(crate::cloning::pcr::template_carryover::Review),
    PhysicalRecombination(crate::cloning::recombination::physical::Report),
    GoldenGateProtocol(crate::cloning::golden_gate::protocol::Evidence),
}

impl StepReport {
    pub fn golden_gate_protocol(&self) -> Option<&crate::cloning::golden_gate::protocol::Evidence> {
        match &self.evidence {
            StepEvidence::GoldenGateProtocol(evidence) => Some(evidence),
            _ => None,
        }
    }

    pub fn physical_recombination(
        &self,
    ) -> Option<&crate::cloning::recombination::physical::Report> {
        match &self.evidence {
            StepEvidence::PhysicalRecombination(report) => Some(report),
            _ => None,
        }
    }
    pub fn topo(&self) -> Option<&crate::cloning::topo::Product> {
        match &self.evidence {
            StepEvidence::Topo(product) => Some(product),
            _ => None,
        }
    }
    pub fn reaction_conditions(
        &self,
    ) -> Option<&crate::cloning::restriction::conditions::source::SourceReport> {
        match &self.evidence {
            StepEvidence::ReactionConditions(report) => Some(report),
            _ => None,
        }
    }
    pub fn parental_template_review(
        &self,
    ) -> Option<&crate::cloning::pcr::template_carryover::Review> {
        match &self.evidence {
            StepEvidence::ParentalTemplate(review) => Some(review),
            _ => None,
        }
    }
    /// Retained evidence integrity only. Fresh plan reconstruction remains required.
    pub fn validate_documentary(&self) -> Result<(), Error> {
        if self.step_index >= 1000 {
            return Err(Error::Format("invalid step evidence index".into()));
        }
        match &self.evidence {
            StepEvidence::Topo(product) => {
                crate::cloning::topo::worker::validate_projection(product, &product.batch_revision)
            }
            StepEvidence::ReactionConditions(conditions) => conditions.validate_historical(),
            StepEvidence::ParentalTemplate(review) => {
                review.validate_binding(&review.context_revision)
            }
            StepEvidence::PhysicalRecombination(report) => report.validate_documentary(),
            StepEvidence::GoldenGateProtocol(evidence) => evidence.validate_documentary(),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum PhysicalProcessingEvidence {
    StagedDigest(crate::cloning::restriction::stages::Report),
    TopoActions(crate::cloning::topo::actions::Report),
    RunProduct(crate::material::capsule::ReplayEvidence),
    OverlapExtension(crate::cloning::overlap::extension::Geometry),
    HomologyAssembly(crate::cloning::overlap::assembly::Report),
    ThreePrimeResection(crate::cloning::overlap::resection::Report),
    HomologyAnnealing(crate::cloning::overlap::annealing::Report),
    DerivedOrigin(DerivedOriginEvidence),
    LigationOutcomes(LigationOutcomeEvidence),
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct LigationOutcomeBinding {
    pub key: String,
    pub source: Source,
    pub source_revision: String,
    pub material_revision: String,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct LigationOutcomeEvidence {
    pub bindings: Vec<LigationOutcomeBinding>,
    pub report: crate::cloning::ligation::outcomes::Report,
}
impl LigationOutcomeEvidence {
    pub fn validate_documentary(&self) -> Result<(), Error> {
        self.report
            .validate_binding(&self.report.context_revision)?;
        if self.bindings.len() != self.report.sources.len() {
            return Err(Error::Format(
                "Ligation outcome source count changed".into(),
            ));
        }
        for (i, binding) in self.bindings.iter().enumerate() {
            if binding.key != format!("fragment-{}", i + 1)
                || !self
                    .report
                    .sources
                    .iter()
                    .any(|s| s.key == binding.key && s.state_revision == binding.material_revision)
                || [&binding.source_revision, &binding.material_revision]
                    .iter()
                    .any(|s| s.len() != 64 || !s.bytes().all(|b| b.is_ascii_hexdigit()))
                || matches!(&binding.source,Source::Input(id) if id.is_empty() || id.len()>128 || id.chars().any(char::is_control))
            {
                return Err(Error::Format(
                    "Ligation outcome exact source/material binding changed".into(),
                ));
            }
        }
        evidence_bytes(self, 32 * 1024 * 1024)?;
        Ok(())
    }
    pub fn validate_for_operation(
        &self,
        fragments: &[OrientedSource],
        circular: bool,
        allow_nicked: bool,
        options: &crate::cloning::ligation::outcomes::Options,
    ) -> Result<(), Error> {
        self.validate_documentary()?;
        if fragments.len() != self.bindings.len()
            || self.report.request.circular != circular
            || self.report.request.allow_nicked != allow_nicked
            || crate::encoding::bounded_json::hash(options)?
                != crate::encoding::bounded_json::hash(&self.report.request.options)?
        {
            return Err(Error::Format(
                "Ligation outcomes declaration changed".into(),
            ));
        }
        for ((fragment, binding), placement) in fragments
            .iter()
            .zip(&self.bindings)
            .zip(&self.report.request.intended)
        {
            if crate::encoding::bounded_json::hash(&fragment.source)?
                != crate::encoding::bounded_json::hash(&binding.source)?
                || placement.key != binding.key
                || placement.reverse != fragment.reverse
            {
                return Err(Error::Format(
                    "Ligation intended path/source correspondence changed".into(),
                ));
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct MaterialStateEvidence {
    pub material_revision: String,
    pub duplex: chemistry::DuplexSummary,
    pub modifications: modified_duplex::ModificationSummary,
    pub origin_incomplete: bool,
    pub origin_findings: Vec<String>,
    pub origin_findings_total: usize,
    pub origin_findings_truncated: bool,
}
impl MaterialStateEvidence {
    /// Documentary shape and exact recipe binding, never imported material authority.
    pub fn validate_against(
        &self,
        expected_state: &str,
        expected_incomplete: bool,
    ) -> Result<(), Error> {
        let hex = |value: &str| {
            value.len() == 64
                && value
                    .bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        };
        let count = self
            .modifications
            .known_modified
            .checked_add(self.modifications.unknown_eligible)
            .and_then(|n| n.checked_add(self.modifications.known_unmodified))
            .ok_or(Error::TooLarge)?;
        let total = self
            .duplex
            .top_length
            .checked_add(self.duplex.bottom_length)
            .ok_or(Error::TooLarge)?;
        if !hex(&self.material_revision)
            || self.material_revision != self.modifications.state_revision
            || self.material_revision != expected_state
            || self.origin_incomplete != expected_incomplete
            || self.modifications.engine_version != modified_duplex::ENGINE_VERSION
            || self.duplex.top_length == 0
            || self.duplex.bottom_length == 0
            || self.duplex.top_length > collagene_model::MAX_SEQUENCE_LEN
            || self.duplex.bottom_length > collagene_model::MAX_SEQUENCE_LEN
            || self.modifications.top_length != self.duplex.top_length
            || self.modifications.bottom_length != self.duplex.bottom_length
            || count > total
            || self.origin_findings.len() > 128
            || self
                .origin_findings
                .iter()
                .any(|s| s.len() > 8192 || s.chars().count() > 2048)
            || self.origin_findings_total < self.origin_findings.len()
            || (!self.origin_findings_truncated
                && self.origin_findings_total > self.origin_findings.len())
        {
            return Err(Error::Format(
                "Derived material evidence changed its bounded source/material binding".into(),
            ));
        }
        evidence_bytes(self, 32 * 1024 * 1024)?;
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct DerivedOriginEvidence {
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::cloning::restriction::conditions::source::SourceReport, 32>"
    )]
    pub reaction_conditions: Vec<crate::cloning::restriction::conditions::source::SourceReport>,
    pub origin: crate::material::derivation::Capsule,
    pub material: MaterialStateEvidence,
}
impl DerivedOriginEvidence {
    pub fn validate_documentary(&self) -> Result<(), Error> {
        crate::material::derivation::reaction_conditions::validate(&self.reaction_conditions)?;
        self.origin.validate_documentary()?;
        let record = crate::material::derivation::load_record_shallow(&self.origin.record_bytes)?;
        self.material
            .validate_against(&record.product_state_revision, record.incomplete)?;
        evidence_bytes(self, 32 * 1024 * 1024)?;
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PhysicalProcessingStepReport {
    pub step_index: usize,
    pub evidence: PhysicalProcessingEvidence,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum ReferenceStepEvidence {
    MultiSiteRecombination {
        selection: crate::cloning::recombination::Selection,
        batch: crate::cloning::recombination::multisite::Batch,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ReferenceStepReport {
    pub step_index: usize,
    pub evidence: ReferenceStepEvidence,
}

struct EvidenceCounter {
    bytes: usize,
    max: usize,
}
impl std::io::Write for EvidenceCounter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.bytes = self
            .bytes
            .checked_add(bytes.len())
            .filter(|&n| n <= self.max)
            .ok_or_else(|| std::io::Error::other("bounded plan step evidence"))?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
pub(crate) fn evidence_bytes(value: &impl Serialize, max: usize) -> Result<usize, Error> {
    let mut counter = EvidenceCounter { bytes: 0, max };
    serde_json::to_writer(&mut counter, value).map_err(|_| Error::TooLarge)?;
    Ok(counter.bytes)
}

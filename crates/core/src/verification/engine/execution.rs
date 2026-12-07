//! Bound current-plan admission, independent branch scheduling and atomic commits.
use super::super::checks::{MAX_FINDING_BYTES, MAX_FINDINGS};
use super::operation::{MaterialBudget, StepAttempt, operation_rule};
use super::*;
use std::cell::Cell;

/// Resource admission deliberately does not validate current input identity or
/// operation semantics: those checks are accumulated in their own scopes below.
pub(super) struct Admission {
    finding_bytes: usize,
}
pub(super) fn admit(plan: &DesignPlan, target: Option<&Molecule>) -> Result<Admission, Error> {
    if target.is_none() && !plan.target_revision.is_empty() {
        return Err(Error::Format(
            "Reconstruction without comparison cannot retain an independent target binding.".into(),
        ));
    }
    if plan.steps.len() > 1000 || plan.inputs.len() > 1000 || plan.name.len() > 1024 {
        return Err(Error::TooLarge);
    }
    let mut references = 0usize;
    for step in &plan.steps {
        let count = crate::planning::editing::reference_count(step);
        if count > 1000 {
            return Err(Error::TooLarge);
        }
        references = references
            .checked_add(count)
            .filter(|n| *n <= 100_000)
            .ok_or(Error::TooLarge)?;
        if step.sources().iter().any(|source| {
            matches!(source,
            Source::Input(id) if id.len() > 128 || id.chars().any(char::is_control))
        }) {
            return Err(Error::TooLarge);
        }
    }
    if plan
        .inputs
        .iter()
        .any(|input| input.id.len() > 128 || input.id.chars().any(char::is_control))
    {
        return Err(Error::TooLarge);
    }
    let mut models = plan
        .inputs
        .iter()
        .map(|input| &input.molecule)
        .collect::<Vec<_>>();
    models.extend(target);
    collagene_model::bounds::model_preflight(&models)?;
    if let Some(target) = target {
        evidence_bytes(target, 32 * 1024 * 1024)?;
    }
    crate::material::capsule::plan_resource_preflight(plan)?;
    ReferenceChecks::current(plan)?;
    for operation in &plan.steps {
        match operation {
            Operation::PhysicalRecombine { request, .. } => request.validate()?,
            Operation::RecombineReference { request, .. } => {
                request.profile.profile.resource_preflight()?;
                crate::cloning::recombination::reference::limits_preflight(&request.limits)?;
                request.annotation_limits.validate()?;
            }
            Operation::MultiSiteRecombineReference { request, .. } => {
                request.reaction.resource_preflight()?;
                request.annotation_limits.validate()?;
            }
            Operation::TopoActions { request, .. } => {
                crate::cloning::topo::actions::resource_preflight(request)?;
            }
            Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                crate::cloning::topo::physical::steps_resource_preflight(
                    &request.steps,
                    &request.engine_limits,
                )
                .map_err(|error| {
                    Error::Unsupported(format!("TOPO transcript resources: {error}"))
                })?;
            }
            _ => (),
        }
    }
    let standard_reserve = match &plan.standard {
        Some(declaration) => {
            crate::cloning::assembly::standards::declaration::minimum_review_bytes(declaration)?
        }
        None => 0,
    };
    let parental_reserve = if plan.steps.iter().any(|operation| {
        matches!(
            operation,
            Operation::Pcr {
                parental_template_treatment: Some(_),
                ..
            }
        )
    }) {
        super::parental_template::MAX_ADVICE_BYTES
    } else {
        0
    };
    let reserved = standard_reserve
        .checked_add(parental_reserve)
        .ok_or(Error::TooLarge)?;
    let finding_bytes = MAX_FINDING_BYTES
        .checked_sub(reserved)
        .ok_or(Error::TooLarge)?;
    let mandatory_bytes = plan
        .steps
        .len()
        .checked_add(4)
        .and_then(|n| n.checked_mul(1024))
        .ok_or(Error::TooLarge)?;
    if finding_bytes < mandatory_bytes {
        return Err(Error::TooLarge);
    }
    Ok(Admission { finding_bytes })
}

/// Optional detail cannot consume the reserved per-step outcome/limit evidence.
/// Refusal is explicit; no overlong message is silently clipped into a verdict.
struct FindingBudget {
    bytes: usize,
    maximum_bytes: usize,
    reserved_count: usize,
    reserved_bytes: usize,
    exhausted: bool,
}
impl FindingBudget {
    fn new(steps: usize, maximum_bytes: usize) -> Self {
        Self {
            bytes: 2,
            maximum_bytes,
            reserved_count: steps + 4,
            reserved_bytes: (steps + 4) * 1024,
            exhausted: false,
        }
    }
    fn append(
        &mut self,
        report: &mut VerificationReport,
        finding: CheckFinding,
        mandatory: bool,
    ) -> bool {
        let count_limit = if mandatory {
            MAX_FINDINGS
        } else {
            MAX_FINDINGS - self.reserved_count
        };
        let bytes_limit = if mandatory {
            self.maximum_bytes
        } else {
            self.maximum_bytes - self.reserved_bytes
        };
        let size = finding
            .validate()
            .and_then(|()| evidence_bytes(&finding, bytes_limit));
        let Ok(size) = size else {
            self.exhausted = true;
            return false;
        };
        if report.findings.len() >= count_limit || self.bytes.saturating_add(size + 1) > bytes_limit
        {
            self.exhausted = true;
            return false;
        }
        self.bytes += size + 1;
        report.findings.push(finding);
        true
    }
}

pub(super) struct Execution<'a, 'scope> {
    report: VerificationReport,
    ancestry: Option<super::super::ancestry::TraceBuilder>,
    ancestry_error: Option<Error>,
    physical: Vec<Option<TrackedDuplex>>,
    digest_bands: Vec<Option<DigestBands>>,
    reference_only: Vec<bool>,
    final_golden_gate: Option<crate::cloning::golden_gate::GoldenGateReport>,
    golden_gate_protocol: Vec<(usize, crate::cloning::golden_gate::protocol::Pending)>,
    scientific: &'a mut ReplayBudget<'scope>,
    finding_budget: FindingBudget,
    material_budget: MaterialBudget,
    limited: bool,
    retained_bytes: usize,
}
impl<'a, 'scope> Execution<'a, 'scope> {
    pub fn new(
        report: VerificationReport,
        admission: Admission,
        scientific: &'a mut ReplayBudget<'scope>,
        ancestry: Option<super::super::ancestry::TraceBuilder>,
        ancestry_error: Option<Error>,
    ) -> Self {
        let count = report.planned_steps;
        // Admission reserved measured all-phase refusal evidence, and any
        // parental-template allowance, inside the 4 MiB diagnostic/advice slice.
        let finding_bytes = admission.finding_bytes;
        let retained_bytes = evidence_bytes(&report, 60 * 1024 * 1024).unwrap_or(60 * 1024 * 1024);
        Self {
            report,
            ancestry,
            ancestry_error,
            physical: vec![None; count],
            digest_bands: (0..count).map(|_| None).collect(),
            reference_only: vec![false; count],
            final_golden_gate: None,
            golden_gate_protocol: Vec::new(),
            scientific,
            finding_budget: FindingBudget::new(count, finding_bytes),
            material_budget: MaterialBudget::new(),
            limited: false,
            retained_bytes,
        }
    }
    fn finding(&mut self, finding: CheckFinding) {
        if !self.finding_budget.append(&mut self.report, finding, false) {
            self.limited = true;
        }
    }
    fn mandatory(&mut self, finding: CheckFinding) {
        // These fixed small messages fit the admission-time reserved headroom.
        let accepted = self.finding_budget.append(&mut self.report, finding, true);
        debug_assert!(accepted, "reserved mandatory verification evidence");
        self.limited |= !accepted;
    }
    fn step_finding(
        &mut self,
        index: usize,
        rule: RuleId,
        verdict: CheckVerdict,
        message: impl Into<String>,
    ) {
        self.finding(CheckFinding::new(
            rule,
            verdict,
            CheckScope::Step { step_index: index },
            message,
        ));
    }
    fn not_evaluated(&mut self, index: usize, reason: &str) {
        self.report.steps[index].state = StepState::NotEvaluated;
        self.mandatory(CheckFinding::new(
            RuleId::StepCompletion,
            CheckVerdict::Indeterminate,
            CheckScope::Step { step_index: index },
            reason,
        ));
    }
    pub fn reconstruct(&mut self, plan: &DesignPlan, target: Option<&Molecule>) {
        if plan.steps.is_empty() {
            self.finding(CheckFinding::new(
                RuleId::PlanShape,
                CheckVerdict::Fail,
                CheckScope::Plan,
                "A scientific cloning plan requires at least one operation.",
            ));
            return;
        }
        let target_bound = target.is_some_and(|target| {
            target.validate().is_ok() && plan.target_revision == target.revision()
        });
        if target.is_some() && !target_bound {
            self.finding(CheckFinding::new(RuleId::TargetBinding, CheckVerdict::Fail, CheckScope::Plan,
                "The independent target is invalid or its exact revision differs from the plan binding. Independent source and operation checks continue; target-dependent acceptance is unavailable."));
        }
        let mut counts = BTreeMap::<&str, usize>::new();
        for input in &plan.inputs {
            *counts.entry(&input.id).or_default() += 1;
        }
        let mut inputs = BTreeMap::new();
        let mut invalid_inputs = BTreeSet::new();
        for input in &plan.inputs {
            let scope = CheckScope::Input {
                input_id: input.id.clone(),
            };
            let mut valid = true;
            if input.id.trim().is_empty() || counts[input.id.as_str()] != 1 {
                valid = false;
                if invalid_inputs.insert(input.id.clone()) {
                    self.finding(CheckFinding::new(RuleId::InputIdentity, CheckVerdict::Fail, scope.clone(),
                        "Original input identity is empty or duplicated; no ambiguous entry is selected."));
                }
            }
            if let Err(error) = input.molecule.validate() {
                valid = false;
                self.finding(CheckFinding::new(
                    RuleId::InputShape,
                    CheckVerdict::Fail,
                    scope.clone(),
                    format!("Original input molecule is invalid: {error}"),
                ));
            }
            if input.revision != input.molecule.revision() {
                valid = false;
                self.finding(CheckFinding::new(
                    RuleId::InputRevision,
                    CheckVerdict::Fail,
                    scope,
                    "Original input revision differs from the current immutable molecule.",
                ));
            }
            if valid {
                inputs.insert(input.id.clone(), &input.molecule);
            } else {
                invalid_inputs.insert(input.id.clone());
            }
        }
        if let Some(trace) = &mut self.ancestry {
            for (id, molecule) in &inputs {
                if let Err(error) = trace.register_input(id, molecule) {
                    self.ancestry_error = Some(error);
                    break;
                }
            }
        }
        if self.ancestry_error.is_some() {
            self.ancestry = None;
        }
        let checks = match ReferenceChecks::current(plan) {
            Ok(checks) => checks,
            Err(_) => {
                self.limited = true;
                self.mandatory(CheckFinding::new(
                    RuleId::Admission,
                    CheckVerdict::Indeterminate,
                    CheckScope::Plan,
                    "The admitted reference catalogue/resource context could not be established.",
                ));
                for index in 0..plan.steps.len() {
                    self.not_evaluated(index, "The current reference/resource context is unavailable; no operation was evaluated.");
                }
                return;
            }
        };
        let producer_revisions = match plan.producer_revisions() {
            Ok(revisions) => revisions,
            Err(_) => {
                self.mandatory(CheckFinding::new(RuleId::Admission,CheckVerdict::Indeterminate,CheckScope::Plan,"Producer identity declarations exceeded native resource or serialization limits; no product was reconstructed."));
                for index in 0..plan.steps.len() {
                    self.not_evaluated(index,"Native producer identity could not be established within the admitted limits.");
                }
                return;
            }
        };
        let plan_hash = self.report.plan_revision.clone();
        for (index, operation) in plan.steps.iter().enumerate() {
            if self.limited {
                self.not_evaluated(index, "Shared job admission, work or evidence budget was exhausted; this operation was not evaluated.");
                continue;
            }
            let finding_start = self.report.findings.len();
            if !target_bound && matches!(operation, Operation::CheckedTopo { .. }) {
                self.step_finding(
                    index,
                    RuleId::TopoTargetPolicy,
                    CheckVerdict::Fail,
                    "CheckedTopo requires the separately bound valid target; its target-dependent acceptance cannot run against an invalid or changed target.",
                );
            }
            // Check independent primer declarations even when a dependency/profile
            // fails. Do not simulate annealing or invent a usable substrate here.
            self.primer_admission(index, operation);
            let preflight_rule = Cell::new(operation_rule(operation));
            if let Err(error) = checks.validate_step(operation, &preflight_rule) {
                self.step_finding(
                    index,
                    preflight_rule.get(),
                    error_verdict(&error),
                    format!("Operation declaration was refused: {error}"),
                );
            }
            let mut blockers = Vec::new();
            let mut seen_sources = BTreeSet::new();
            for source in operation.sources() {
                let key = match source {
                    Source::Input(id) => (0u8, id.as_str(), 0usize),
                    Source::Step(producer) => (1u8, "", *producer),
                };
                if !seen_sources.insert(key) {
                    continue;
                }
                match source {
                    Source::Input(id) if invalid_inputs.contains(id) => {
                        blockers.push(source.clone());
                    }
                    Source::Input(id) if !inputs.contains_key(id) => {
                        self.finding(
                            CheckFinding::new(
                                RuleId::SourceDependency,
                                CheckVerdict::Fail,
                                CheckScope::Step { step_index: index },
                                "Operation references an unknown original input.",
                            )
                            .with_subjects(vec![source.clone()]),
                        );
                    }
                    Source::Step(producer) if *producer >= index => {
                        self.finding(CheckFinding::new(RuleId::SourceDependency, CheckVerdict::Fail,
                            CheckScope::Step { step_index: index }, "Step dependencies must refer strictly to earlier original plan indices.")
                            .with_subjects(vec![source.clone()]));
                    }
                    Source::Step(producer) if self.report.product(*producer).is_none() => {
                        blockers.push(source.clone());
                    }
                    _ => (),
                }
            }
            let failed = self.report.findings[finding_start..]
                .iter()
                .any(|f| f.verdict == CheckVerdict::Fail);
            let withheld = self.report.findings[finding_start..]
                .iter()
                .any(|f| f.verdict == CheckVerdict::Indeterminate);
            if self.limited {
                self.not_evaluated(index, "The shared check-evidence budget cannot retain this operation's complete findings; no product is committed.");
                continue;
            }
            if failed || withheld {
                self.report.steps[index].state = if failed {
                    StepState::Rejected
                } else {
                    StepState::Withheld
                };
                if !blockers.is_empty() {
                    self.finding(CheckFinding::new(RuleId::DependencyBlocked, CheckVerdict::Blocked,
                        CheckScope::Step { step_index: index }, "Independent declaration errors were reported; these unavailable source dependencies also prevent reconstruction.")
                        .with_subjects(blockers));
                    if self.limited {
                        self.not_evaluated(index, "The shared evidence budget cannot retain all direct dependency details alongside the independent errors; no product is asserted.");
                    }
                }
                continue;
            }
            if !blockers.is_empty() {
                let blocker_bytes =
                    evidence_bytes(&blockers, 60 * 1024 * 1024).unwrap_or(60 * 1024 * 1024);
                if self.retained_bytes.saturating_add(blocker_bytes) > 60 * 1024 * 1024 {
                    self.limited = true;
                    self.not_evaluated(index, "Direct blocker evidence exceeds the enclosing report budget; no complete blocking list or product is asserted.");
                    continue;
                }
                self.retained_bytes += blocker_bytes;
                self.report.steps[index].state = StepState::Blocked;
                self.report.steps[index].blocked_by = blockers;
                self.mandatory(CheckFinding::new(RuleId::DependencyBlocked, CheckVerdict::Blocked,
                    CheckScope::Step { step_index: index }, "Reconstruction is blocked by the explicit unavailable original input or earlier producing step(s) retained on this outcome."));
                continue;
            }
            if matches!(operation, Operation::Pcr { .. }) && self.scientific.pcr.remaining() == 0 {
                self.not_evaluated(index, "The shared native exact-PCR work budget is exhausted; no fresh binding search or product was evaluated.");
                continue;
            }
            let Some(producer_revision) = producer_revisions[index].as_deref() else {
                self.not_evaluated(
                    index,
                    "The producing operation has an invalid or unavailable source identity.",
                );
                continue;
            };
            let attempt = StepAttempt::run(
                plan,
                target,
                index,
                &plan_hash,
                producer_revision,
                &inputs,
                &self.report.steps,
                &self.physical,
                &self.reference_only,
                &mut self.material_budget,
                self.report.physical_processing_reports.len(),
                self.scientific,
                self.ancestry.as_mut(),
            );
            self.commit(index, operation, attempt);
            if self.report.steps[index].state != StepState::Reconstructed {
                if let Some(trace) = &mut self.ancestry {
                    if let Err(error) = trace.discard_step(index) {
                        self.ancestry_error = Some(error);
                    }
                }
            }
        }
        if self.finding_budget.exhausted {
            self.mandatory(CheckFinding::new(RuleId::CheckBudget, CheckVerdict::Indeterminate, CheckScope::Plan,
                "The shared named-check count, field or byte budget was reached. Detail was refused explicitly; remaining operations were not evaluated and no incomplete finding list establishes consistency."));
        }
        if let Some(target) = target {
            self.compare_target(plan, target, target_bound);
        }
    }
    fn primer_admission(&mut self, index: usize, operation: &Operation) {
        let (forward, reverse, exact) = match operation {
            Operation::Pcr {
                forward, reverse, ..
            } => (forward, reverse, true),
            Operation::PcrWithMismatches {
                forward, reverse, ..
            } => (forward, reverse, false),
            _ => return,
        };
        for (role, primer) in [("Forward", forward), ("Reverse", reverse)] {
            let error: Option<(CheckVerdict, String)> = if primer.name.len() > 1024
                || primer.annealing.len() > 4096
                || primer.tail.len() > 4096
            {
                Some((
                    CheckVerdict::Indeterminate,
                    "primer exceeds the bounded 4096-base annealing/tail or 1024-byte name profile"
                        .into(),
                ))
            } else if primer.annealing.alphabet() != Alphabet::Dna {
                Some((
                    CheckVerdict::Fail,
                    "annealing sequence must use DNA alphabet".into(),
                ))
            } else if let Err(error) =
                analysis::Primer::new(&primer.name, primer.annealing.as_str(), &primer.tail)
            {
                Some((
                    CheckVerdict::Fail,
                    format!("primer declaration is invalid: {error}"),
                ))
            } else if exact
                && primer
                    .annealing
                    .as_str()
                    .bytes()
                    .any(|b| !analysis::base_mask(b).is_power_of_two())
            {
                Some((
                    CheckVerdict::Indeterminate,
                    "degenerate annealing is outside the exact-PCR profile".into(),
                ))
            } else {
                None
            };
            if let Some((verdict, message)) = error {
                self.step_finding(
                    index,
                    RuleId::PcrPrimer,
                    verdict,
                    format!("{role} {message}"),
                );
            }
        }
    }
    fn commit(&mut self, index: usize, operation: &Operation, attempt: StepAttempt) {
        let StepAttempt {
            result,
            rule,
            notes,
            incomplete,
            mut step_reports,
            physical_processing_reports,
            reference_step_reports,
            golden_gate,
            golden_gate_protocol,
            ancestry_error,
            digest_bands,
        } = attempt;
        if let Some(error) = ancestry_error {
            self.ancestry_error = Some(error);
            self.ancestry = None;
        }
        // The fresh final enumeration is a separate diagnostic receipt. A
        // truncated pool or unavailable selected candidate must remain visible
        // even when no product/private material can be committed. Consumers
        // inspect its own completeness flags; this receipt grants no chemistry.
        if index + 1 == self.report.planned_steps
            && matches!(
                operation,
                Operation::GoldenGate { .. } | Operation::SelectedGoldenGate { .. }
            )
        {
            self.final_golden_gate = golden_gate;
        }
        // The measured <=128-byte floor is unconditional attempted-step
        // evidence, including native failure or an unavailable pool. It shares
        // the existing stage framing / mandatory completion reserve; optional
        // detail never enters physical material admission.
        if let Some(position) = step_reports
            .iter()
            .position(|entry| entry.golden_gate_protocol().is_some())
        {
            let floor = step_reports.remove(position);
            debug_assert!(
                evidence_bytes(
                    &floor,
                    crate::cloning::golden_gate::protocol::MAX_FLOOR_BYTES
                )
                .is_ok()
            );
            self.report.step_reports.push(floor);
        }
        let domain_rule = operation_rule(operation);
        for message in notes {
            self.step_finding(index, domain_rule, CheckVerdict::Informational, message);
            if self.limited {
                break;
            }
        }
        for message in incomplete {
            self.step_finding(index, domain_rule, CheckVerdict::Indeterminate, message);
            if self.limited {
                break;
            }
        }
        // Useful failed/withheld native evidence remains explicitly step-scoped;
        // only successful material is committed to private slots below.
        // Parental advice has its own bounded 2 MiB reserve. Optional evidence
        // must not displace an otherwise admissible physical product.
        let material_reports = step_reports
            .iter()
            .filter(|report| report.parental_template_review().is_none())
            .collect::<Vec<_>>();
        let staged_bytes = evidence_bytes(
            &(
                &material_reports,
                &physical_processing_reports,
                &reference_step_reports,
            ),
            60 * 1024 * 1024,
        )
        .and_then(|bytes| {
            let product_bytes = match &result {
                Ok((product, _, _)) => evidence_bytes(product, 60 * 1024 * 1024)?,
                Err(_) => 0,
            };
            bytes
                .checked_add(product_bytes)
                .and_then(|bytes| bytes.checked_add(128))
                .ok_or(Error::TooLarge)
        });
        let stage_fits = staged_bytes
            .as_ref()
            .is_ok_and(|bytes| self.retained_bytes.saturating_add(*bytes) <= 60 * 1024 * 1024)
            && self.report.physical_processing_reports.len() + physical_processing_reports.len()
                <= 64
            && self.report.reference_step_reports.len() + reference_step_reports.len() <= 64
            && self.report.step_reports.len() + step_reports.len() <= 1000;
        if !stage_fits {
            self.limited = true;
            self.report.steps[index].state = StepState::Withheld;
            self.mandatory(CheckFinding::new(RuleId::EvidenceBudget, CheckVerdict::Indeterminate,
                CheckScope::Step { step_index: index }, "Complete staged product/evidence cannot fit the enclosing report bounds. No product, tracked state or partial scientific evidence was committed; remaining expensive work is not evaluated."));
            return;
        }
        self.retained_bytes += staged_bytes.unwrap_or(0);
        if let Some(pending) = golden_gate_protocol {
            self.golden_gate_protocol.push((index, pending));
        }
        self.report.step_reports.extend(step_reports);
        self.report
            .physical_processing_reports
            .extend(physical_processing_reports);
        self.report
            .reference_step_reports
            .extend(reference_step_reports);
        if self.limited {
            self.not_evaluated(index, "The shared check-evidence budget cannot retain this operation's full result; product and physical state are withheld.");
            return;
        }
        match result {
            Ok((product, tracked, reference_only)) => {
                self.report.steps[index].state = StepState::Reconstructed;
                self.report.steps[index].product = Some(product);
                self.physical[index] = tracked;
                self.digest_bands[index] = digest_bands;
                self.reference_only[index] = reference_only;
                self.mandatory(CheckFinding::new(RuleId::StepCompletion, CheckVerdict::Pass,
                    CheckScope::Step { step_index: index }, "This operation's product was freshly reconstructed at its original step index; physical/reference-only limitations remain separate findings."));
            }
            Err(error) => {
                let verdict = error_verdict(&error);
                self.report.steps[index].state = if verdict == CheckVerdict::Fail {
                    StepState::Rejected
                } else {
                    StepState::Withheld
                };
                if matches!(rule, RuleId::ProductBudget | RuleId::EvidenceBudget) {
                    self.limited = true;
                }
                self.step_finding(
                    index,
                    rule,
                    verdict,
                    format!("Operation reconstruction was refused: {error}"),
                );
                if self.finding_budget.exhausted {
                    self.not_evaluated(index, "The operation error exceeded the shared named-check evidence bound; no product was committed.");
                }
            }
        }
    }
    fn compare_target(&mut self, plan: &DesignPlan, target: &Molecule, target_bound: bool) {
        let index = plan.steps.len() - 1;
        if !target_bound {
            self.mandatory(CheckFinding::new(
                RuleId::TargetAgreement,
                CheckVerdict::Blocked,
                CheckScope::Target { step_index: index },
                "The independent target binding failed. No product was compared against that target and no matching target or alternative target is inferred.",
            ));
            return;
        }
        if let Some(product) = self.report.final_product() {
            let matches = plan_target_matches(plan, product, target);
            self.mandatory(CheckFinding::new(RuleId::TargetAgreement,
                if matches { CheckVerdict::Pass } else { CheckVerdict::Fail },
                CheckScope::Target { step_index: index },
                if matches { "The designated final product matches the separately bound target under the current orientation/topology comparison policy. Independent branch errors and physical limitations remain separate checks." }
                else { "The designated final product differs from the independently bound target under the current sequence/orientation/topology policy." }));
        } else {
            self.mandatory(CheckFinding::new(RuleId::TargetAgreement, CheckVerdict::Blocked,
                CheckScope::Target { step_index: index }, "Target comparison is blocked because the designated final step has no established product; another successful branch is not substituted."));
        }
    }
    /// Optional format advice consumes the same committed native material slots
    /// after reconstruction. It never performs a second preparation or restores
    /// private state from a retained report or molecule metadata.
    pub fn assess_standard(&mut self, plan: &DesignPlan) -> Result<(), Error> {
        if plan.standard.is_none() {
            return Ok(());
        }
        let used = evidence_bytes(&self.report, VerificationReport::MAX_BYTES)?;
        // finish only changes the short status value. Preserve its JSON framing
        // headroom without charging optional advice to the material budget.
        let available = VerificationReport::MAX_BYTES
            .saturating_sub(used)
            .saturating_sub(64);
        let assessment = {
            let trace = self
                .ancestry
                .as_ref()
                .filter(|_| self.ancestry_error.is_none());
            let budget = trace.map(|trace| trace.budget());
            let resolver = trace.map(|trace| {
                super::standard_prior::PriorResolver::new(
                    trace.borrowed_trace(),
                    &self.report.steps,
                    &self.physical,
                )
            });
            let context = crate::cloning::assembly::standards::declaration::NativeContext::new(
                &self.report.steps,
                &self.physical,
                available,
                resolver.as_ref().map(|r| {
                    r as &dyn crate::cloning::assembly::standards::declaration::NativePriorResolver
                }),
                trace
                    .map(|trace| trace.borrowed_trace().phase_witnesses())
                    .unwrap_or(&[]),
                budget.as_ref(),
            );
            crate::cloning::assembly::standards::declaration::assess_declared(
                plan,
                &mut self.scientific.standards,
                &context,
            )?
        };
        self.report.standard_review = assessment.review;
        if self.ancestry_error.is_none() {
            if let Some(trace) = &mut self.ancestry {
                trace.append_phase_witnesses(assessment.witnesses);
            }
        }
        Ok(())
    }

    /// Atomic output admission failure, not a source-format or chemistry verdict.
    /// Normal limited/failed advice is a typed Unavailable review; this branch is
    /// reserved for an unrepresentable enclosing evidence envelope.
    pub fn refuse_evidence(self) -> Evaluation {
        let ancestry_requested = self.ancestry.is_some() || self.ancestry_error.is_some();
        let report = VerificationReport {
            standard_review: None,
            plan_revision: String::new(),
            target_revision: String::new(),
            engine_version: ENGINE_VERSION.into(),
            status: Status::Invalid,
            findings: vec![CheckFinding::new(
                RuleId::Admission,
                CheckVerdict::Fail,
                CheckScope::Plan,
                "The complete verification evidence could not be published within its resource bound. No reconstructed product or source-format verdict is published.",
            )],
            assumptions: vec![
                "This is an output resource refusal, not a biological assessment.".into(),
            ],
            planned_steps: 0,
            steps: Vec::new(),
            exhaustive_alternative_search: false,
            step_reports: Vec::new(),
            physical_processing_reports: Vec::new(),
            reference_step_reports: Vec::new(),
        };
        Evaluation {
            report,
            tracked: Vec::new(),
            digest_bands: Vec::new(),
            trace: ancestry_requested.then_some(Err(Error::TooLarge)),
            golden_gate: None,
        }
    }

    /// Optional details use only genuinely unused final envelope space, after
    /// all native status and phase decisions. Nested replay must not consume
    /// shared copy work before the enclosing invocation's receipt imports.
    fn finish_golden_gate_protocol(&mut self, plan: &DesignPlan) {
        use crate::cloning::golden_gate::protocol::{self, Evidence, LimitReason};
        let nested = !self.scientific.is_outermost_native_evaluation();
        let probe = self
            .scientific
            .fusion_scopes
            .as_ref()
            .is_some_and(|capture| capture.resolving_paths());
        if nested || probe {
            for entry in &mut self.report.step_reports {
                if let Some(evidence) = entry.golden_gate_protocol() {
                    entry.evidence = super::super::evidence::StepEvidence::GoldenGateProtocol(
                        evidence.with_reason(if nested {
                            LimitReason::Nested
                        } else {
                            LimitReason::Probe
                        }),
                    );
                }
            }
            self.golden_gate_protocol.clear();
            return;
        }
        let Ok(mut used) = evidence_bytes(&self.report, VerificationReport::MAX_BYTES) else {
            return;
        };
        for (index, pending) in std::mem::take(&mut self.golden_gate_protocol) {
            let templates = match plan.steps.get(index) {
                Some(
                    Operation::GoldenGate { templates, .. }
                    | Operation::SelectedGoldenGate { templates, .. },
                ) => templates.as_slice(),
                _ => continue,
            };
            let available = VerificationReport::MAX_BYTES
                .saturating_sub(used)
                .saturating_sub(protocol::MAX_FLOOR_BYTES);
            let result = pending.finish(templates, available, self.scientific);
            self.promote_golden_gate_detail(index, result, &mut used);
        }
        let Some(index) = plan.steps.len().checked_sub(1) else {
            return;
        };
        let templates = match plan.steps.get(index) {
            Some(
                Operation::GoldenGate { templates, .. }
                | Operation::SelectedGoldenGate { templates, .. },
            ) => templates.as_slice(),
            _ => return,
        };
        let accepted = self
            .report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .and_then(StepReport::golden_gate_protocol)
            .and_then(Evidence::accepted);
        let Some(pool) = self.final_golden_gate.as_ref() else {
            return;
        };
        let remaining = protocol::MAX_TOTAL_BYTES
            .saturating_sub(self.material_budget.golden_gate_protocol_bytes)
            .min(
                VerificationReport::MAX_BYTES
                    .saturating_sub(used)
                    .saturating_sub(protocol::MAX_FLOOR_BYTES),
            );
        let result = protocol::capture_final(pool, templates, accepted, remaining, self.scientific)
            .map(|(detail, _)| detail);
        self.promote_golden_gate_detail(index, result, &mut used);
    }
    fn promote_golden_gate_detail(
        &mut self,
        index: usize,
        result: Result<
            crate::cloning::golden_gate::protocol::Details,
            crate::cloning::golden_gate::protocol::LimitReason,
        >,
        used: &mut usize,
    ) {
        use crate::cloning::golden_gate::protocol::{self, Evidence};
        let Some(position) =
            self.report.step_reports.iter().position(|entry| {
                entry.step_index == index && entry.golden_gate_protocol().is_some()
            })
        else {
            return;
        };
        let Ok(previous) = evidence_bytes(
            &self.report.step_reports[position],
            protocol::MAX_FLOOR_BYTES,
        ) else {
            return;
        };
        match result {
            Ok(details) => {
                let replacement = StepReport {
                    step_index: index,
                    evidence: super::super::evidence::StepEvidence::GoldenGateProtocol(
                        Evidence::Detailed(details),
                    ),
                };
                let Ok(bytes) = evidence_bytes(
                    &replacement,
                    protocol::MAX_STEP_BYTES + protocol::MAX_FLOOR_BYTES,
                ) else {
                    return;
                };
                let Some(next) = used
                    .checked_sub(previous)
                    .and_then(|n| n.checked_add(bytes))
                    .filter(|n| *n <= VerificationReport::MAX_BYTES)
                else {
                    return;
                };
                self.report.step_reports[position] = replacement;
                *used = next;
            }
            Err(reason) => {
                let floor = self.report.step_reports[position]
                    .golden_gate_protocol()
                    .expect("selected floor")
                    .with_reason(reason);
                let replacement = StepReport {
                    step_index: index,
                    evidence: super::super::evidence::StepEvidence::GoldenGateProtocol(floor),
                };
                if let Ok(bytes) = evidence_bytes(&replacement, protocol::MAX_FLOOR_BYTES) {
                    if let Some(next) = used
                        .checked_sub(previous)
                        .and_then(|n| n.checked_add(bytes))
                        .filter(|n| *n <= VerificationReport::MAX_BYTES)
                    {
                        self.report.step_reports[position] = replacement;
                        *used = next;
                    }
                }
            }
        }
    }
    pub fn finish(mut self, plan: &DesignPlan) -> Evaluation {
        self.report.status = if self
            .report
            .findings
            .iter()
            .any(|f| f.verdict == CheckVerdict::Fail)
        {
            Status::Invalid
        } else if self.report.planned_steps > 0
            && self.report.reconstructed_count() == self.report.planned_steps
            && !self.report.findings.iter().any(|f| {
                matches!(
                    f.verdict,
                    CheckVerdict::Indeterminate | CheckVerdict::Blocked
                )
            })
            && self
                .report
                .findings
                .iter()
                .any(|f| f.rule == RuleId::TargetAgreement && f.verdict == CheckVerdict::Pass)
        {
            Status::ConsistentUnderAssumptions
        } else {
            Status::Incomplete
        };
        self.finish_golden_gate_protocol(plan);
        let trace = match (self.ancestry_error, self.ancestry) {
            (Some(error), _) => Some(Err(error)),
            (None, Some(trace)) => Some(Ok(trace.finish())),
            (None, None) => None,
        };
        Evaluation {
            report: self.report,
            tracked: self.physical,
            digest_bands: self.digest_bands,
            trace,
            golden_gate: self.final_golden_gate,
        }
    }
}
fn error_verdict(error: &Error) -> CheckVerdict {
    match error {
        Error::Unsupported(_) | Error::TooLarge => CheckVerdict::Indeterminate,
        _ => CheckVerdict::Fail,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finding_capacity_reserves_mandatory_messages_inside_the_selected_envelope() {
        let target = Molecule::dna("literal", "ACGT", Topology::Linear).unwrap();
        let plan = DesignPlan {
            standard: None,
            name: "budget only".into(),
            target_revision: target.revision(),
            inputs: vec![],
            steps: vec![],
        };
        let empty = crate::verification::engine::verify(&plan, &target);
        let mut counts = Vec::new();
        for maximum in [
            MAX_FINDING_BYTES - super::super::parental_template::MAX_ADVICE_BYTES,
            MAX_FINDING_BYTES,
        ] {
            let mut report = empty.clone();
            report.findings.clear();
            let mut budget = FindingBudget::new(1000, maximum);
            let mut accepted = 0;
            while budget.append(
                &mut report,
                CheckFinding::new(
                    RuleId::ProductIntegrity,
                    CheckVerdict::Informational,
                    CheckScope::Plan,
                    "x".repeat(2048),
                ),
                false,
            ) {
                accepted += 1;
            }
            assert!(accepted > 0);
            assert!(budget.append(&mut report, CheckFinding::new(
                RuleId::EvidenceBudget, CheckVerdict::Indeterminate, CheckScope::Plan,
                "Explicit resource refusal remains representable after optional details fill their allowance.",
            ), true));
            assert!(serde_json::to_vec(&report.findings).unwrap().len() <= maximum);
            counts.push(accepted);
        }
        assert!(
            counts[0] < counts[1],
            "Advice reserves bytes inside the existing report envelope"
        );
    }
}

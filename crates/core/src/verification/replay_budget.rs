//! Actual scientific work owned by one plan or one causal-QC replay job.
//! This state is borrowed in process, never deserialized from an assessment.
use crate::{chemistry::tracked_duplex::CleavageBudget, sequence::analysis::ExactSearchBudget};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ReplayScope {
    /// Existing verification behavior: nested retained producers keep their own
    /// original native scientific scopes.
    PlanLocal,
    /// A causal-QC request shares actual exact-PCR and cleavage charges across every
    /// retained producer it replays, including nested saved material.
    SharedJob,
}

pub(crate) struct ReplayBudget<'a> {
    pub(crate) fusion_scopes: Option<crate::cloning::golden_gate::pool_scope::Capture>,
    pub(crate) advice_trace: super::ancestry::TraceBudget,
    pub(crate) standards: crate::cloning::assembly::standards::declaration::DeclarationBudget,
    pub(crate) pcr: ExactSearchBudget,
    /// Shared optional advice cannot consume work reserved for physical operations.
    pub(crate) parental_template: CleavageBudget,
    pub(crate) cleavage: &'a mut CleavageBudget,
    pub(crate) physical: crate::cloning::recombination::physical::Budget,
    scope: ReplayScope,
    counterfactual: Option<Counterfactual>,
    native_evaluation_depth: usize,
}
struct Counterfactual {
    maximum: usize,
    admitted: usize,
    work: super::ancestry::CaptureWork,
}
impl<'a> ReplayBudget<'a> {
    pub fn plan_local(cleavage: &'a mut CleavageBudget) -> Self {
        Self {
            fusion_scopes: None,
            advice_trace: super::ancestry::TraceBudget::new(super::ancestry::Limits::default())
                .expect("fixed native advice trace bound"),
            standards: crate::cloning::assembly::standards::declaration::DeclarationBudget::new(
                64_000_000,
            )
            .expect("fixed advisory comparison bound"),
            pcr: ExactSearchBudget::default(),
            parental_template: CleavageBudget::new(4_000_000).expect("fixed parental advice bound"),
            cleavage,
            physical: Default::default(),
            scope: ReplayScope::PlanLocal,
            counterfactual: None,
            native_evaluation_depth: 0,
        }
    }
    pub fn shared_job(cleavage: &'a mut CleavageBudget) -> Self {
        Self {
            fusion_scopes: None,
            advice_trace: super::ancestry::TraceBudget::new(super::ancestry::Limits::default())
                .expect("fixed native advice trace bound"),
            standards: crate::cloning::assembly::standards::declaration::DeclarationBudget::new(
                64_000_000,
            )
            .expect("fixed advisory comparison bound"),
            pcr: ExactSearchBudget::default(),
            parental_template: CleavageBudget::new(4_000_000).expect("fixed parental advice bound"),
            cleavage,
            physical: Default::default(),
            scope: ReplayScope::SharedJob,
            counterfactual: None,
            native_evaluation_depth: 0,
        }
    }
    /// Independent in-process hypotheses have distinct local trace identities,
    /// while actual chemistry, declaration comparison work and capture copying
    /// remain monotonic for this whole analysis. Nested replay shares the new
    /// invocation's exact advice_trace; no decoded capability can enter it.
    pub(crate) fn counterfactuals(
        &mut self,
        maximum: usize,
        capture_bytes: usize,
    ) -> Result<(), collagene_model::Error> {
        if self.counterfactual.is_some() || maximum == 0 || maximum > 64 {
            return Err(collagene_model::Error::TooLarge);
        }
        self.counterfactual = Some(Counterfactual {
            maximum,
            admitted: 0,
            work: super::ancestry::CaptureWork::new(capture_bytes)?,
        });
        Ok(())
    }
    pub(crate) fn begin_counterfactual(
        &mut self,
    ) -> Result<super::ancestry::TraceBudget, collagene_model::Error> {
        let scope = self.counterfactual.as_mut().ok_or_else(|| {
            collagene_model::Error::Unsupported("counterfactual scope not installed".into())
        })?;
        if scope.admitted == scope.maximum || scope.work.limited() {
            return Err(collagene_model::Error::TooLarge);
        }
        scope.admitted += 1;
        let budget = super::ancestry::TraceBudget::for_counterfactual(
            super::ancestry::Limits::default(),
            scope.work.clone(),
        )?;
        self.advice_trace = budget.clone();
        Ok(budget)
    }
    pub(crate) fn counterfactual_evaluations(&self) -> usize {
        self.counterfactual
            .as_ref()
            .map(|scope| scope.admitted)
            .unwrap_or(0)
    }
    pub(crate) fn counterfactual_remaining(&self) -> usize {
        self.counterfactual
            .as_ref()
            .map(|scope| scope.maximum - scope.admitted)
            .unwrap_or(0)
    }
    pub(crate) fn counterfactual_capture_usage(
        &self,
    ) -> Result<super::ancestry::CaptureUsage, collagene_model::Error> {
        self.counterfactual
            .as_ref()
            .map(|scope| scope.work.usage())
            .transpose()
            .map(|usage| usage.unwrap_or_default())
    }
    pub(crate) fn counterfactual_capture_limited(&self) -> bool {
        self.counterfactual
            .as_ref()
            .is_some_and(|scope| scope.work.limited())
    }
    /// Same global counterfactual copy ledger; ordinary invocations use the
    /// separately bounded compact protocol owner without a new scientific scope.
    pub(crate) fn retain_documentary(&self, bytes: usize) -> Result<(), collagene_model::Error> {
        match &self.counterfactual {
            Some(scope) => scope.work.documentary(bytes),
            None => Ok(()),
        }
    }
    pub(crate) fn with_native_evaluation<T>(&mut self, run: impl FnOnce(&mut Self) -> T) -> T {
        let previous = self.native_evaluation_depth;
        self.native_evaluation_depth = previous.saturating_add(1);
        let result = run(self);
        self.native_evaluation_depth = previous;
        result
    }
    pub(crate) fn is_outermost_native_evaluation(&self) -> bool {
        self.native_evaluation_depth == 1
    }
    /// Promote one native material subtree to shared science accounting. Only
    /// policy changes; all counters, trace identities and reservations stay put.
    pub(crate) fn with_shared_job<T>(
        &mut self,
        run: impl FnOnce(&mut Self) -> Result<T, collagene_model::Error>,
    ) -> Result<T, collagene_model::Error> {
        let previous = self.scope;
        self.scope = ReplayScope::SharedJob;
        let result = run(self);
        self.scope = previous;
        result
    }
    /// Native child chemistry retains its ordinary local PCR/cleavage scope,
    /// while optional phase work and capability retention remain one job ledger.
    pub(crate) fn nested_local<T>(
        &mut self,
        run: impl FnOnce(&mut ReplayBudget<'_>) -> Result<T, collagene_model::Error>,
    ) -> Result<T, collagene_model::Error> {
        let mut cleavage = CleavageBudget::new(100_000_000)?;
        let mut local = ReplayBudget::plan_local(&mut cleavage);
        local.advice_trace = self.advice_trace.clone();
        local.native_evaluation_depth = self.native_evaluation_depth;
        std::mem::swap(&mut self.standards, &mut local.standards);
        let result = run(&mut local);
        std::mem::swap(&mut self.standards, &mut local.standards);
        result
    }
    pub fn is_shared_job(&self) -> bool {
        self.scope == ReplayScope::SharedJob
    }
    pub fn exhausted(&self) -> bool {
        self.pcr.remaining() == 0 || self.cleavage.remaining() == 0
    }
    pub fn pcr_used(&self) -> usize {
        self.pcr.used()
    }
    pub fn cleavage_used(&self) -> usize {
        self.cleavage.used()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        chemistry::Strand,
        planning::plan::{DesignPlan, Operation, PlanInput, Source},
        sequence::analysis::Primer,
        verification::engine,
    };
    use collagene_model::{Molecule, Topology};

    fn fixture() -> (DesignPlan, Molecule) {
        let source = Molecule::dna(
            "literal template",
            "AGTCCGATGCTACGTAGGACTTCAGACCTGTA",
            Topology::Linear,
        )
        .unwrap();
        let target = Molecule::dna(
            "literal expected PCR",
            "GGAGTCCGATGCTACGTAGGACTTCAGACCTGTACC",
            Topology::Linear,
        )
        .unwrap();
        let plan = DesignPlan {
            standard: None,
            name: "exact PCR budget fixture".into(),
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "template".into(),
                revision: source.revision(),
                molecule: source,
            }],
            steps: vec![Operation::Pcr {
                binding: None,
                template: Source::Input("template".into()),
                forward: Primer::new("forward", "AGTCCGAT", "GG").unwrap(),
                reverse: Primer::new("reverse", "TACAGGTC", "GG").unwrap(),
                template_strand: Strand::Top,

                parental_template_treatment: None,
            }],
        };
        (plan, target)
    }
    #[test]
    fn separate_native_replays_share_actual_qc_pcr_work_even_without_trace_capture() {
        let (plan, target) = fixture();
        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut baseline = ReplayBudget::plan_local(&mut cleavage);
        let engine::Evaluation { report: report, .. } =
            engine::verify_with_tracked_scoped(&plan, &target, &mut baseline);
        assert_eq!(report.product(0).unwrap().sequence, target.sequence);
        let first_work = baseline.pcr_used();
        assert!(first_work > 0);

        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut qc = ReplayBudget::shared_job(&mut cleavage);
        // Lower the private test ledger instead of constructing an enormous
        // sequence. Each actual kernel charge still follows the production path.
        let limit = first_work + first_work / 2;
        qc.pcr = ExactSearchBudget::new(limit).unwrap();
        let engine::Evaluation { report: first, .. } =
            engine::verify_with_tracked_scoped(&plan, &target, &mut qc);
        assert!(first.product(0).is_some());
        assert_eq!(qc.pcr_used(), first_work);
        let engine::Evaluation { report: second, .. } =
            engine::verify_with_tracked_scoped(&plan, &target, &mut qc);
        assert!(second.product(0).is_none());
        assert_eq!(qc.pcr_used(), limit);
        assert!(qc.exhausted());
        let engine::Evaluation { report: third, .. } =
            engine::verify_with_tracked_scoped(&plan, &target, &mut qc);
        assert!(third.product(0).is_none());
        assert_eq!(qc.pcr_used(), limit);

        // A separate ordinary verification retains its own existing plan scope.
        assert!(engine::verify(&plan, &target).product(0).is_some());
    }
    #[test]
    fn nested_shared_loan_keeps_real_pcr_spending_and_restores_policy_after_error() {
        let (plan, target) = fixture();
        let mut baseline_cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut baseline = ReplayBudget::plan_local(&mut baseline_cleavage);
        assert!(
            engine::verify_with_tracked_scoped(&plan, &target, &mut baseline)
                .report
                .final_product()
                .is_some()
        );
        let one = baseline.pcr_used();
        let allowance = one + one / 2;
        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut budget = ReplayBudget::plan_local(&mut cleavage);
        budget.pcr = ExactSearchBudget::new(allowance).unwrap();
        let result: Result<(), collagene_model::Error> = budget.with_shared_job(|budget| {
            assert!(budget.is_shared_job());
            assert!(
                engine::verify_with_tracked_scoped(&plan, &target, budget)
                    .report
                    .final_product()
                    .is_some()
            );
            let failed: Result<(), collagene_model::Error> = budget.with_shared_job(|same| {
                assert!(same.is_shared_job());
                let limited = engine::verify_with_tracked_scoped(&plan, &target, same);
                assert!(limited.report.final_product().is_none());
                assert_eq!(same.pcr_used(), allowance);
                Err(collagene_model::Error::Unsupported(
                    "actual subtree work refused".into(),
                ))
            });
            assert!(failed.is_err());
            assert!(
                budget.is_shared_job(),
                "inner failure restores the enclosing shared policy"
            );
            failed
        });
        assert!(result.is_err());
        assert!(
            !budget.is_shared_job(),
            "ordinary caller policy is restored even on failure"
        );
        assert_eq!(budget.pcr_used(), allowance);
        assert!(
            engine::verify_with_tracked_scoped(&plan, &target, &mut budget)
                .report
                .final_product()
                .is_none()
        );
        assert_eq!(
            budget.pcr_used(),
            allowance,
            "spent matching work is not refunded or reset"
        );
    }
}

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
    pub(crate) advice_trace: super::ancestry::TraceBudget,
    pub(crate) standards: crate::cloning::assembly::standards::declaration::DeclarationBudget,
    pub(crate) pcr: ExactSearchBudget,
    /// Shared optional advice cannot consume work reserved for physical operations.
    pub(crate) parental_template: CleavageBudget,
    pub(crate) cleavage: &'a mut CleavageBudget,
    pub(crate) physical: crate::cloning::recombination::physical::Budget,
    scope: ReplayScope,
}
impl<'a> ReplayBudget<'a> {
    pub fn plan_local(cleavage: &'a mut CleavageBudget) -> Self {
        Self {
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
        }
    }
    pub fn shared_job(cleavage: &'a mut CleavageBudget) -> Self {
        Self {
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
        }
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
}

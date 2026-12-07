//! Fresh deterministic reconstruction over the one current typed plan.
use super::checks::{CheckFinding, CheckScope, CheckVerdict, RuleId};
use super::{
    ENGINE_VERSION,
    evidence::{
        DerivedOriginEvidence, LigationOutcomeBinding, LigationOutcomeEvidence,
        MaterialStateEvidence, PhysicalProcessingEvidence, PhysicalProcessingStepReport,
        ReferenceStepEvidence, ReferenceStepReport, Status, StepOutcome, StepReport, StepState,
        VerificationReport, evidence_bytes,
    },
    pcr::{project_mutant_pcr, project_pcr_frame_annotations},
    projection::{project_into, project_into_with_collapse, region_map, reverse_reference_map},
    sources::{
        ReferenceChecks, declared_source_termini_preflight, recombination_inputs,
        retain_topo_source_incompleteness, validate_topo_shape,
    },
    terminal::{
        annealed_document_inner, carry_unmapped_evidence, repaired_document,
        simulate_oligo_annealing, tailed_document,
    },
};
use crate::{
    chemistry::{
        self, Duplex,
        tracked_duplex::{self as modified_duplex, CheckedDigestOptions, TrackedDuplex},
    },
    planning::plan::{DesignPlan, Operation, Source},
    sequence::analysis,
};
use collagene_model::annotations::MappingSegment;
use collagene_model::{Alphabet, Error, MAX_SEQUENCE_LEN, Molecule, Topology};
use std::collections::{BTreeMap, BTreeSet};
#[cfg(not(target_arch = "wasm32"))]
mod execution;
#[cfg(not(target_arch = "wasm32"))]
mod operation;
#[cfg(not(target_arch = "wasm32"))]
mod parental_template;
#[cfg(not(target_arch = "wasm32"))]
pub(crate) mod standard_prior;
use super::replay_budget::ReplayBudget;
#[cfg(not(target_arch = "wasm32"))]
use execution::Execution;
#[cfg(test)]
thread_local! {
    static NATIVE_EVALUATIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static TARGET_COMPARISONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}
#[cfg(test)]
pub(crate) fn take_evaluation_count() -> usize {
    NATIVE_EVALUATIONS.with(|count| count.replace(0))
}
#[cfg(test)]
pub(crate) fn take_target_comparison_count() -> usize {
    TARGET_COMPARISONS.with(|count| count.replace(0))
}
/// Bounded scalar observations retained from the actual native digest pass.
/// No imported report can provide these; unselected DNA is discarded immediately.
pub(crate) struct DigestBands {
    pub lengths: Vec<usize>,
    pub selected: usize,
    pub product_revision: String,
}
impl DigestBands {
    pub(super) fn capture(
        lengths: impl ExactSizeIterator<Item = usize>,
        selected: usize,
        retained: &mut usize,
    ) -> Option<Self> {
        let count = lengths.len();
        if count > 10_000 || selected >= count || retained.saturating_add(count) > 100_000 {
            return None;
        }
        *retained += count;
        Some(Self {
            lengths: lengths.collect(),
            selected,
            product_revision: String::new(),
        })
    }
}
pub(crate) struct Evaluation {
    pub report: VerificationReport,
    pub tracked: Vec<Option<TrackedDuplex>>,
    pub digest_bands: Vec<Option<DigestBands>>,
    pub trace: Option<Result<super::ancestry::ReconstructionTrace, Error>>,
    pub golden_gate: Option<crate::cloning::golden_gate::GoldenGateReport>,
}

#[cfg(not(target_arch = "wasm32"))]
pub fn verify(plan: &DesignPlan, target: &Molecule) -> VerificationReport {
    verify_with_tracked(plan, target).report
}
/// Same-pass native material and optional receipts. No serialized report can
/// populate these tracked slots or private phase capabilities.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn verify_with_tracked(plan: &DesignPlan, target: &Molecule) -> Evaluation {
    let mut cleavage =
        modified_duplex::CleavageBudget::new(100_000_000).expect("fixed native cleavage bound");
    let mut scientific = ReplayBudget::plan_local(&mut cleavage);
    evaluate_native(plan, Some(target), &mut scientific, None)
}
/// Reconstruct the declared operations without inventing an independent target.
/// Target-dependent operations remain unavailable in this mode.
#[cfg(not(target_arch = "wasm32"))]
pub fn reconstruct(plan: &DesignPlan) -> VerificationReport {
    reconstruct_with_tracked(plan).report
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn reconstruct_with_tracked(plan: &DesignPlan) -> Evaluation {
    let mut cleavage =
        modified_duplex::CleavageBudget::new(100_000_000).expect("fixed native cleavage bound");
    let mut scientific = ReplayBudget::plan_local(&mut cleavage);
    evaluate_native(plan, None, &mut scientific, None)
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn verify_with_tracked_scoped(
    plan: &DesignPlan,
    target: &Molecule,
    scientific: &mut ReplayBudget<'_>,
) -> Evaluation {
    evaluate_native(plan, Some(target), scientific, None)
}
/// Default bounded capture for a fresh native caller.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn verify_with_ancestry(plan: &DesignPlan, target: &Molecule) -> Evaluation {
    let mut cleavage =
        modified_duplex::CleavageBudget::new(100_000_000).expect("fixed native cleavage bound");
    let mut scientific = ReplayBudget::plan_local(&mut cleavage);
    let budget = scientific.advice_trace.clone();
    evaluate_native(plan, Some(target), &mut scientific, Some(budget))
}
/// Nested retained-origin replay shares the actual enclosing trace ledger.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn verify_with_tracked_ancestry_budget(
    plan: &DesignPlan,
    target: &Molecule,
    scientific: &mut ReplayBudget<'_>,
    trace_budget: super::ancestry::TraceBudget,
) -> Evaluation {
    evaluate_native(plan, Some(target), scientific, Some(trace_budget))
}

#[cfg(not(target_arch = "wasm32"))]
fn evaluate_native(
    plan: &DesignPlan,
    target: Option<&Molecule>,
    scientific: &mut ReplayBudget<'_>,
    capture_ancestry: Option<super::ancestry::TraceBudget>,
) -> Evaluation {
    scientific.with_native_evaluation(|scientific| {
        evaluate_native_inner(plan, target, scientific, capture_ancestry)
    })
}

#[cfg(not(target_arch = "wasm32"))]
fn evaluate_native_inner(
    plan: &DesignPlan,
    target: Option<&Molecule>,
    scientific: &mut ReplayBudget<'_>,
    capture_ancestry: Option<super::ancestry::TraceBudget>,
) -> Evaluation {
    #[cfg(test)]
    NATIVE_EVALUATIONS.with(|count| count.set(count.get() + 1));
    #[cfg(test)]
    if target.is_some() {
        TARGET_COMPARISONS.with(|count| count.set(count.get() + 1));
    }
    let mut report = VerificationReport {
        standard_review: None,
        plan_revision: String::new(), target_revision: String::new(),
        engine_version: ENGINE_VERSION.into(), status: Status::Invalid,
        findings: vec![], planned_steps: 0, steps: vec![], exhaustive_alternative_search: false,
        step_reports: vec![], physical_processing_reports: vec![], reference_step_reports: vec![],
        assumptions: vec!["Exact annealing/overlap model; no experimental outcome is guaranteed.".into(),
            "RecombineReference is a bounded full-site-profile reciprocal reference exchange. All components are computed before an explicit selection; neither its selected DNA nor target agreement establishes chemical strand state, biological repair, efficacy or a selected experimental winner. Reference-only ancestry cannot supply physical PCR or annealing material.".into(),
            "TOPO freshly replays declared strands, pairing and the ordered transfer, flap-cleavage and nick-sealing transcript. Saved graphs retain all calls and consumed activations. Topo and CheckedTopo supply a restrictive reference view; only TopoActions can bridge a proven representable contour to native tracked material. No implicit repair, supplier-kit state, isolation or experimental success is asserted.".into(),
            "The typed Pcr operations share one enclosing-plan 200M actual-work ledger for exact binding, native coverage and copied product bases; failed searches retain charges. Other method engines, intentional-mismatch PCR and nested saved-origin replay retain their explicitly bounded native scopes.".into(),
            "Exact-PCR operations consider exact non-overlapping binding sites within one template turn, including competing oligo orientations and single-oligo products. Intentional-mismatch PCR uses its separately recorded mismatch and 3′ policy; ambiguous and overlapping-domain products remain incomplete previews.".into(),
            "Golden Gate enumerates a bounded one-copy fragment pool under explicit options; recut paths, carryover and alternative source histories remain evidence, not a claim of exhaustive kinetic mixture uniqueness.".into(),
            "Ordinary digest is an explicit complete-cleavage assumption. Golden Gate and CheckedDigest evaluate actual tracked positions under the current pinned sensitivity profile; reaction conditions, secondary structure and genome-wide specificity are not established.".into(),
            "Ordered overlap/ligation candidates are checked for consistency; alternative mixture products are not exhaustively searched.".into(),
            "Uncatalogued Digest assumes complete cleavage with 5′-phosphate/3′-OH ends. DeclareSourceModifications applies only to original inputs under a closed Dam/Dcm/CpG generation model; it is not a methylation measurement or evidence about other modification systems. Tracked descendants preserve actual strand states; unknown/impaired checked sites withhold fully determined products.".into(),
            "Exact PCR physical intermediates are ideal blunt duplexes with unmodified 5′-OH/3′-OH termini. Polymerase-specific terminal additions and modified primers are not inferred; single-nucleotide additions require an explicit Tail3Prime operation.".into(),
            "End repair performs only explicit 3′ fill-in or removal under its accessible-OH policy; 5′ chemistry and internal nicks are not repaired. Oligo annealing assumes independently declared linear ssDNA inputs and explicitly supplied terminal chemistry, searches exact antiparallel placements, and forms no covalent bonds.".into(),
            "Single-nucleotide 3′ tailing is an explicit ideal blunt/OH endpoint transform, not predicted polymerase activity. Method-specific overlap recommendations are advisory sequence checks, not proprietary reagent or experimental compatibility evidence.".into(),
            "Product annotations are projected from source coordinates; clipped, interrupted and uncertain features require review. Unmapped annotations remain source-graph evidence. Imported metadata cannot assert end chemistry.".into()],
    };
    let admission = match execution::admit(plan, target) {
        Ok(admission) => admission,
        Err(error) => {
            let detail = error.to_string();
            let message = if detail.len() <= 3500 {
                format!(
                    "Request was refused before plan hashing or material reconstruction: {detail}"
                )
            } else {
                "Request failed bounded admission before hashing or reconstruction; overlong diagnostic detail was refused explicitly.".into()
            };
            report.findings.push(CheckFinding::new(
                RuleId::Admission,
                CheckVerdict::Fail,
                CheckScope::Plan,
                message,
            ));
            report.status = Status::Invalid;
            return Evaluation {
                report,
                tracked: Vec::new(),
                digest_bands: Vec::new(),
                golden_gate: None,
                trace: capture_ancestry.map(|_| {
                    Err(Error::Unsupported(
                        "Native ancestry request failed bounded plan admission".into(),
                    ))
                }),
            };
        }
    };

    report.plan_revision = plan.revision();
    report.target_revision = target.map(Molecule::revision).unwrap_or_default();
    report.planned_steps = plan.steps.len();
    report.steps = (0..plan.steps.len())
        .map(|step_index| StepOutcome {
            step_index,
            state: StepState::NotEvaluated,
            product: None,
            blocked_by: vec![],
        })
        .collect();
    let capture_ancestry = capture_ancestry.or_else(|| {
        plan.standard
            .as_ref()
            .filter(|d| d.reviews.iter().any(|r| !r.prior_bindings.is_empty()))
            .map(|_| scientific.advice_trace.clone())
    });
    if let Some(budget) = &capture_ancestry {
        scientific.advice_trace = budget.clone();
    }
    let (trace, trace_error) = match capture_ancestry
        .map(|budget| super::ancestry::TraceBuilder::with_budget(plan.steps.len(), budget))
    {
        Some(Ok(mut trace)) => match trace.bind_plan(&report.plan_revision) {
            Ok(()) => (Some(trace), None),
            Err(error) => (None, Some(error)),
        },
        Some(Err(error)) => (None, Some(error)),
        None => (None, None),
    };
    let mut execution = Execution::new(report, admission, scientific, trace, trace_error);
    execution.reconstruct(plan, target);
    if execution.assess_standard(plan).is_err() {
        return execution.refuse_evidence();
    }
    execution.finish(plan)
}

/// Coordinate comparison only; this helper confers no physical or report authority.
/// Callers bind and bound models separately. Ordinary plans retain their oriented
/// comparison; final CheckedTopo uses only its explicitly declared allowances.
pub fn plan_target_matches(plan: &DesignPlan, product: &Molecule, target: &Molecule) -> bool {
    if product.topology != target.topology
        || product.sequence.alphabet() != target.sequence.alphabet()
    {
        return false;
    }
    let policy = match plan.steps.last() {
        Some(Operation::CheckedTopo { policy, .. }) => Some(policy),
        _ => None,
    };
    let same = |candidate: &str| {
        candidate == target.sequence.as_str()
            || target.topology == Topology::Circular
                && policy.is_none_or(|p| p.allow_circular_rotation)
                && analysis::rotation_offset(candidate, target.sequence.as_str()).is_some()
    };
    same(product.sequence.as_str())
        || policy.is_some_and(|p| p.allow_reverse_complement)
            && product
                .sequence
                .reverse_complement()
                .is_ok_and(|rc| same(rc.as_str()))
}

#[cfg(not(target_arch = "wasm32"))]
fn assemble_overlap(
    fragments: &[&Molecule],
    overlaps: &[usize],
    circular: bool,
    index: usize,
    findings: &mut Vec<String>,
    ancestry: &mut super::ancestry::native::NativeStep<'_>,
    source_tokens: &[Option<super::ancestry::SnapshotToken>],
    product_token: &mut Option<super::ancestry::SnapshotToken>,
) -> Result<Molecule, Error> {
    if fragments.is_empty()
        || fragments.len() > 1000
        || overlaps.len() != fragments.len() - 1 + usize::from(circular)
    {
        return Err(Error::Format(
            "ordered assembly requires one overlap per junction".into(),
        ));
    }
    for f in fragments {
        if f.topology != Topology::Linear || f.sequence.alphabet() != Alphabet::Dna {
            return Err(Error::Unsupported(
                "overlap inputs must be linear DNA fragments".into(),
            ));
        }
        if f.sequence
            .as_str()
            .bytes()
            .any(|b| analysis::base_mask(b).count_ones() != 1)
        {
            return Err(Error::Unsupported("ambiguous assembly sequence".into()));
        }
    }
    for (i, fragment) in fragments.iter().enumerate() {
        let incoming = if i > 0 {
            overlaps[i - 1]
        } else if circular {
            *overlaps.last().unwrap()
        } else {
            0
        };
        let outgoing = if i + 1 < fragments.len() {
            overlaps[i]
        } else if circular {
            *overlaps.last().unwrap()
        } else {
            0
        };
        if incoming.saturating_add(outgoing) >= fragment.sequence.len() {
            return Err(Error::Unsupported(format!(
                "fragment {} has overlapping or exhaustive overlap arms; a more detailed assembly model is required",
                i + 1
            )));
        }
    }
    let mut sequence = fragments[0].sequence.as_str().to_owned();
    for (i, fragment) in fragments.iter().enumerate().skip(1) {
        let overlap = overlaps[i - 1];
        let next = fragment.sequence.as_str();
        let previous = fragments[i - 1].sequence.as_str();
        if overlap == 0
            || overlap >= previous.len()
            || overlap >= next.len()
            || previous[previous.len() - overlap..] != next[..overlap]
        {
            return Err(Error::Format(format!(
                "step {}: invalid overlap at junction {i}",
                index + 1
            )));
        }
        if sequence.len() + next.len() - overlap > MAX_SEQUENCE_LEN {
            return Err(Error::TooLarge);
        }
        sequence.push_str(&next[overlap..]);
    }
    if circular {
        let overlap = overlaps[overlaps.len() - 1];
        if overlap == 0
            || overlap >= fragments[0].sequence.len()
            || overlap >= fragments.last().unwrap().sequence.len()
            || overlap >= sequence.len()
            || sequence[sequence.len() - overlap..] != sequence[..overlap]
        {
            return Err(Error::Format(
                "circular closure overlap does not match".into(),
            ));
        }
        sequence.truncate(sequence.len() - overlap);
    }
    let mut product = Molecule::dna(
        format!("Assembly {}", index + 1),
        &sequence,
        if circular {
            Topology::Circular
        } else {
            Topology::Linear
        },
    )?;
    let mut offset = 0usize;
    for (i, fragment) in fragments.iter().enumerate() {
        let length = fragment.sequence.len();
        let n = product.sequence.len();
        let destination = offset % n;
        let first = length.min(n - destination);
        let mut map = vec![MappingSegment {
            source_start: 0,
            source_end: first,
            destination_start: destination,
            reverse: false,
        }];
        if first < length {
            map.push(MappingSegment {
                source_start: first,
                source_end: length,
                destination_start: 0,
                reverse: false,
            });
        }
        let native_projection = project_into_with_collapse(
            fragment,
            &map,
            &mut product,
            findings,
            circular && fragments.len() == 1,
        )?;
        ancestry.project(
            source_tokens.get(i).copied().flatten(),
            fragment,
            product_token,
            &product,
            &map,
            &native_projection,
            super::ancestry::ProjectionKind::HomologyCollapse,
            &[],
        );
        offset += length;
        if i < overlaps.len() {
            offset -= overlaps[i];
        }
    }
    Ok(product)
}

#[cfg(test)]
mod digest_band_tests {
    use super::*;

    #[test]
    fn same_pass_digest_band_storage_has_per_step_and_enclosing_bounds() {
        let mut retained = 0;
        assert!(DigestBands::capture(std::iter::repeat_n(5, 10_001), 0, &mut retained).is_none());
        assert_eq!(retained, 0);
        assert!(DigestBands::capture([5].into_iter(), 1, &mut retained).is_none());
        for _ in 0..10 {
            let bands =
                DigestBands::capture(std::iter::repeat_n(5, 10_000), 9_999, &mut retained).unwrap();
            assert_eq!(bands.selected, 9_999);
            assert_eq!(bands.lengths.len(), 10_000);
        }
        assert_eq!(retained, 100_000);
        assert!(DigestBands::capture([5].into_iter(), 0, &mut retained).is_none());
    }
}

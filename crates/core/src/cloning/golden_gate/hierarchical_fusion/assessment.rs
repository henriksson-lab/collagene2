//! Current-plan admission, same-execution native eligibility and joint ranking.
use super::{
    native::BoundReaction,
    search::{Assessed, Counters, Stop, Work},
    *,
};
use crate::{
    chemistry::tracked_duplex::CleavageBudget,
    cloning::{
        golden_gate::{fusion_rank, pool_scope::Capture},
        ligation::profiles,
    },
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::{capsule, lineage},
    planning::{combinatorial::resolve_event, plan::Operation},
    verification::{
        checks::CheckVerdict,
        engine::{self, Evaluation},
        evidence::{Status, VerificationReport},
        replay_budget::ReplayBudget,
    },
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum UnresolvedKind {
    NativeWorkLimit,
    EvaluationLimit,
    CaptureWorkLimit,
    NativeRefusal,
    IntendedPathChanged,
    DeclarationRebindRequired,
    ScoringLimit,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Diagnostic {
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Placement, 8>")]
    pub placements: Vec<Placement>,
    pub kind: UnresolvedKind,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub engine_version: String,
    pub context_revision: String,
    pub workspace_fingerprint: String,
    pub plan_revision: String,
    pub request: Request,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, profiles::Metadata, 8>")]
    pub profiles: Vec<profiles::Metadata>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Candidate, 256>")]
    pub candidates: Vec<Candidate>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Diagnostic, 64>")]
    pub diagnostics: Vec<Diagnostic>,
    pub diagnostics_omitted: usize,
    pub counters: Counters,
    pub endpoint_call_lookups: usize,
    pub exact_pcr_work: usize,
    pub native_evaluations: usize,
    pub capture_work: CaptureUsage,
    pub cleavage_work: usize,
    pub domain_complete: bool,
    pub eligibility_complete: bool,
    pub known_objective_complete: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub limit: Option<Stop>,
    pub statement: String,
    pub report_revision: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Materialized {
    pub context_revision: String,
    pub selection: Selection,
    pub plan: DesignPlan,
    pub verification: VerificationReport,
    pub candidate: Candidate,
}
const STATEMENT: &str = "Weighted worst-reaction comparison under explicitly pinned qualitative cohesive-end assays. All compatible native pool ends, including waste, are counted by distinct sequence identity, not concentration. Blunt/other-polarity ends and uncut circular carryover remain separate evidence, not modeled success penalties. This is neither assembly yield/product purity nor a cross-stage success probability. Native alternative enumeration and immutable saved-stock identity remain separate from intended-path eligibility.";
fn bad(message: &str) -> Error {
    Error::Unsupported(format!("joint Golden Gate optimization: {message}"))
}
fn hex(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
}
impl Request {
    pub fn validate_shape(&self) -> Result<(), Error> {
        self.limits.validate()?;
        capsule::plan_resource_preflight(&self.plan)?;
        capsule::plan_preflight(&self.plan)?;
        if self.reactions.is_empty()
            || self.reactions.len() > MAX_REACTIONS
            || self.mutable_preparations.is_empty()
            || self.mutable_preparations.len() > MAX_VARIABLES
            || self.inputs.len() != self.plan.inputs.len()
            || self.plan.inputs.len() > 64
        {
            return Err(Error::TooLarge);
        }
        crate::material::run::event_shape(&self.target)?;
        if self.target.revision != self.plan.target_revision {
            return Err(bad("target claim and plan revision differ"));
        }
        bounded_json::preflight(self, 32 << 20)?;
        let input_ids: Vec<_> = self
            .plan
            .inputs
            .iter()
            .map(|input| input.id.clone())
            .collect();
        crate::planning::editing::validate_steps(&input_ids, &self.plan.steps)?;
        let mut bindings = BTreeSet::new();
        for input in &self.plan.inputs {
            let matches: Vec<_> = self
                .inputs
                .iter()
                .filter(|binding| binding.input_id == input.id)
                .collect();
            if matches.len() != 1
                || !bindings.insert(&input.id)
                || input.revision != input.molecule.revision()
                || matches[0].event.revision != input.revision
            {
                return Err(bad("exact original source event/input claim changed"));
            }
            crate::material::run::event_shape(&matches[0].event)?;
        }
        let mut previous = None;
        for reaction in &self.reactions {
            reaction.weight.validate()?;
            if previous.is_some_and(|index| index >= reaction.assembly_step)
                || reaction.windows.len() > 32
                || reaction.enzyme_formulation.is_empty()
                || reaction.enzyme_formulation.len() > 128
                || reaction.enzyme_formulation.chars().any(char::is_control)
                || reaction.profile.profile_id.is_empty()
                || reaction.profile.profile_id.len() > 128
                || !hex(&reaction.profile.profile_revision)
            {
                return Err(bad(
                    "reactions require bounded unique ordered steps and exact profiles",
                ));
            }
            let (templates, options) = match self.plan.steps.get(reaction.assembly_step) {
                Some(Operation::SelectedGoldenGate {
                    templates, options, ..
                }) => (templates, options),
                _ => {
                    return Err(bad(
                        "full-pool reaction requires an explicit selected Golden Gate operation",
                    ));
                }
            };
            if templates.is_empty() || templates.len() > 32 {
                return Err(Error::TooLarge);
            }
            let profile = options.enzyme.profile();
            let k = usize::try_from(
                profile.mechanism.require_single_pair()?.bottom
                    - profile.mechanism.require_single_pair()?.top,
            )
            .map_err(|_| Error::TooLarge)?;
            if reaction.constraints.minimum_hamming > k
                || reaction.windows.iter().any(|window| {
                    window.min_shift < -128
                        || window.max_shift > 128
                        || window.min_shift > window.max_shift
                })
            {
                return Err(bad("bounded geometry/constraint values required"));
            }
            previous = Some(reaction.assembly_step);
        }
        let mut mutable = BTreeSet::new();
        for step in &self.mutable_preparations {
            if !mutable.insert(*step)
                || !matches!(self.plan.steps.get(*step), Some(Operation::Pcr { .. }))
            {
                return Err(bad(
                    "mutable sources must be unique actual exact-PCR producers",
                ));
            }
            let Operation::Pcr {
                forward, reverse, ..
            } = &self.plan.steps[*step]
            else {
                unreachable!()
            };
            if forward.name == reverse.name
                || [forward, reverse].iter().any(|primer| {
                    !(8..=80).contains(&primer.annealing.len())
                        || primer
                            .annealing
                            .len()
                            .checked_add(primer.tail.len())
                            .is_none_or(|n| n > 200)
                        || primer.name.is_empty()
                        || primer.name.len() > 1024
                        || primer.name.chars().any(char::is_control)
                })
            {
                return Err(bad(
                    "mutable actual PCRs require bounded distinct oligo role names and admitted8..80-base annealing domains",
                ));
            }
        }
        Ok(())
    }
    pub fn preflight(&self, workspace: &Workspace) -> Result<(), Error> {
        self.validate_shape()?;
        workspace.validate_receipt()?;
        capsule::validate_input_origins(&self.plan, &self.inputs)?;
        let target = resolve_event(workspace, &self.target)?;
        collagene_model::bounds::model_preflight(&[target])?;
        if target.revision() != self.plan.target_revision {
            return Err(bad("independent target changed"));
        }
        for input in &self.plan.inputs {
            let binding = self
                .inputs
                .iter()
                .find(|binding| binding.input_id == input.id)
                .ok_or_else(|| bad("input binding missing"))?;
            if resolve_event(workspace, &binding.event)?.revision() != input.revision {
                return Err(bad("exact original source event changed"));
            }
        }
        Ok(())
    }
}

pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    request.preflight(workspace)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        lineage::workspace_receipt_fingerprint(workspace)?,
        request,
    ))
}
#[cfg(not(target_arch = "wasm32"))]
fn profiles_for(request: &Request) -> Result<Vec<Arc<profiles::Profile>>, Error> {
    request
        .reactions
        .iter()
        .map(|reaction| {
            let profile = profiles::load(&reaction.profile)?;
            let options = match &request.plan.steps[reaction.assembly_step] {
                Operation::SelectedGoldenGate { options, .. } => options,
                _ => return Err(bad("reaction source changed")),
            };
            if profile.metadata().geometry_family != options.enzyme
                || profile.metadata().enzyme_formulation != reaction.enzyme_formulation
            {
                return Err(bad("exact published formulation/geometry profile changed"));
            }
            Ok(profile)
        })
        .collect()
}
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn evaluate(
    plan: &DesignPlan,
    target: &Molecule,
    scientific: &mut ReplayBudget<'_>,
    trace: bool,
) -> Result<Evaluation, Error> {
    let capture = scientific.begin_counterfactual()?;
    Ok(if trace {
        engine::verify_with_tracked_ancestry_budget(plan, target, scientific, capture)
    } else {
        engine::verify_with_tracked_scoped(plan, target, scientific)
    })
}
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn baseline<'a>(
    request: &Request,
    target: &'a Molecule,
    scientific: &mut ReplayBudget<'_>,
) -> Result<Evaluation, Error> {
    scientific.fusion_scopes = Some(Capture::new(
        request.plan.revision(),
        request
            .reactions
            .iter()
            .map(|reaction| reaction.assembly_step),
        request.mutable_preparations.iter().copied(),
    )?);
    scientific
        .fusion_scopes
        .as_mut()
        .ok_or_else(|| bad("native observer missing"))?
        .restrict_endpoint_remaining(request.limits.max_search_work);
    let mut baseline = evaluate(
        &request.plan,
        target,
        scientific,
        request.plan.standard.is_some(),
    )?;
    if let Some(Ok(trace)) = baseline.trace.as_mut() {
        trace.discard_phase_witnesses();
    }
    if baseline.report.status == Status::Invalid || baseline.report.final_product().is_none() {
        return Err(bad(
            "baseline intended live plan is not freshly reconstructable; no placeholder intermediate is supplied",
        ));
    }
    Ok(baseline)
}
fn bind<'a>(
    request: &'a Request,
    baseline: &'a Evaluation,
    capture: &Capture,
) -> Result<Vec<BoundReaction<'a>>, Error> {
    let reactions = request
        .reactions
        .iter()
        .map(|reaction| BoundReaction::bind(request, baseline, capture, reaction))
        .collect::<Result<Vec<_>, Error>>()?;
    let used: BTreeSet<_> = reactions
        .iter()
        .flat_map(BoundReaction::actual_mutable_producers)
        .collect();
    if used != request.mutable_preparations.iter().copied().collect() {
        return Err(bad(
            "a mutable producer is not actually incorporated by a selected reaction path",
        ));
    }
    Ok(reactions)
}
fn placements(bound: &[BoundReaction<'_>], assignment: &[i32]) -> Result<Vec<Placement>, Error> {
    let mut offset = 0usize;
    let mut result = Vec::new();
    for reaction in bound {
        let end = offset
            .checked_add(reaction.shifts_count())
            .ok_or(Error::TooLarge)?;
        let shifts = assignment
            .get(offset..end)
            .ok_or_else(|| bad("wrong joint placement dimensions"))?;
        let domains = reaction.domains()?;
        if shifts
            .iter()
            .zip(domains)
            .any(|(value, domain)| !domain.contains(value))
        {
            return Err(bad(
                "explicit selection exceeds its declared source placement domains",
            ));
        }
        result.push(Placement {
            assembly_step: reaction.declaration.assembly_step,
            shifts: shifts.to_vec(),
        });
        offset = end;
    }
    if offset != assignment.len() {
        return Err(bad("extra joint placement coordinates"));
    }
    Ok(result)
}
enum Outcome {
    Infeasible,
    Rejected,
    Unresolved(UnresolvedKind),
    Eligible(Materialized),
}
#[allow(clippy::too_many_arguments)]
#[cfg(not(target_arch = "wasm32"))]
fn assignment(
    request: &Request,
    context: &str,
    target: &Molecule,
    original: &Evaluation,
    bound: &[BoundReaction<'_>],
    profiles: &[Arc<profiles::Profile>],
    values: &[i32],
    plan_bytes: usize,
    candidate_bytes: usize,
    scientific: &mut ReplayBudget<'_>,
    work: &mut Work,
) -> Result<Outcome, Error> {
    let placements = placements(bound, values)?;
    let mut writes = BTreeMap::new();
    for (reaction, placement) in bound.iter().zip(&placements) {
        let Some(proposed) = reaction.writes(&placement.shifts, work)? else {
            return Ok(Outcome::Infeasible);
        };
        for (producer, pair) in proposed {
            if let Some(previous) = writes.get(&producer) {
                if bounded_json::hash(previous)? != bounded_json::hash(&pair)? {
                    return Ok(Outcome::Infeasible);
                }
            } else {
                writes.insert(producer, pair);
            }
        }
    }
    if scientific.exhausted() {
        work.stop = Some(Stop::NativeWork);
        return Ok(Outcome::Unresolved(UnresolvedKind::NativeWorkLimit));
    }
    if scientific.counterfactual_capture_limited() {
        work.stop = Some(Stop::CaptureWork);
        return Ok(Outcome::Unresolved(UnresolvedKind::CaptureWorkLimit));
    }
    if scientific.counterfactual_remaining() == 0 {
        work.stop = Some(Stop::EvaluationLimit);
        return Ok(Outcome::Unresolved(UnresolvedKind::EvaluationLimit));
    }
    // Each actual full-plan clone is admitted, in addition to native matching.
    if !work.geometry(plan_bytes) {
        return Ok(Outcome::Unresolved(UnresolvedKind::NativeWorkLimit));
    }
    let mut replacements = Vec::new();
    for (producer, write) in &writes {
        let operation = match &request.plan.steps[*producer] {
            Operation::Pcr {
                template,
                template_strand,
                parental_template_treatment,
                ..
            } => Operation::Pcr {
                binding: None,
                template: template.clone(),
                forward: write.forward.clone(),
                reverse: write.reverse.clone(),
                template_strand: *template_strand,
                parental_template_treatment: parental_template_treatment.clone(),
            },
            _ => return Err(bad("bound mutable producer changed kind")),
        };
        if bounded_json::hash(&operation)? != bounded_json::hash(&request.plan.steps[*producer])? {
            replacements.push((*producer, operation));
        }
    }
    let safeguarded = request.plan.clone().replaced_many(replacements)?;
    // A quarantined hypothesis, not an accepted rebind: actual body receipts
    // below must prove every canonical-edit-cleared view before it may escape.
    if !work.geometry(plan_bytes) {
        return Ok(Outcome::Unresolved(UnresolvedKind::NativeWorkLimit));
    }
    let mut edited = safeguarded.clone();
    edited.standard = request.plan.standard.clone();
    // Resolve path enumeration on the SAME native execution owner. The
    // provisional probe omits documentary advice, carries no selectable plan,
    // and never chooses an output by target or sequence equivalence. Its
    // actual intermediate products feed later reactions only by the captured
    // source/checked-fragment/orientation path.
    let declaration = edited.standard.take();
    let probe_revision = edited.revision();
    let endpoint_before = scientific
        .fusion_scopes
        .as_ref()
        .map(Capture::endpoint_work)
        .unwrap_or(0);
    scientific
        .fusion_scopes
        .as_mut()
        .ok_or_else(|| bad("native observer missing"))?
        .begin_resolution(
            probe_revision,
            bound
                .iter()
                .map(|reaction| {
                    (
                        reaction.declaration.assembly_step,
                        reaction.original_path.clone(),
                    )
                })
                .collect(),
        )?;
    scientific
        .fusion_scopes
        .as_mut()
        .ok_or_else(|| bad("native observer missing"))?
        .restrict_endpoint_remaining(work.geometry_remaining());
    let probe = match evaluate(&edited, target, scientific, false) {
        Ok(probe) => probe,
        Err(Error::TooLarge) => {
            work.stop = Some(if scientific.counterfactual_capture_limited() {
                Stop::CaptureWork
            } else {
                Stop::EvaluationLimit
            });
            return Ok(Outcome::Unresolved(
                if scientific.counterfactual_capture_limited() {
                    UnresolvedKind::CaptureWorkLimit
                } else {
                    UnresolvedKind::EvaluationLimit
                },
            ));
        }
        Err(error) => return Err(error),
    };
    let observed = scientific
        .fusion_scopes
        .as_ref()
        .ok_or_else(|| bad("native observer missing"))?;
    if !work.geometry(
        observed
            .endpoint_work()
            .checked_sub(endpoint_before)
            .ok_or(Error::TooLarge)?,
    ) {
        return Err(Error::TooLarge);
    }
    // A bounded prefix cannot prove the path unique. Fresh checked cut/frame
    // admission is repeated below for the final canonical selected operation.
    if observed.resolutions.len() != bound.len()
        || bound.iter().any(|reaction| {
            !reaction.matches_fresh_frames(observed, &writes)
                || !observed
                    .scopes
                    .get(&reaction.declaration.assembly_step)
                    .and_then(|scope| scope.as_ref().ok())
                    .is_some_and(|scope| {
                        scope.enumeration_complete && scope.selected_path == reaction.original_path
                    })
                || probe
                    .report
                    .product(reaction.declaration.assembly_step)
                    .is_none()
        })
    {
        return Ok(Outcome::Unresolved(UnresolvedKind::IntendedPathChanged));
    }
    if scientific.counterfactual_remaining() == 0 {
        work.stop = Some(Stop::EvaluationLimit);
        return Ok(Outcome::Unresolved(UnresolvedKind::EvaluationLimit));
    }
    if scientific.counterfactual_capture_limited() {
        work.stop = Some(Stop::CaptureWork);
        return Ok(Outcome::Unresolved(UnresolvedKind::CaptureWorkLimit));
    }
    if !work.geometry(plan_bytes) {
        return Ok(Outcome::Unresolved(UnresolvedKind::NativeWorkLimit));
    }
    let resolved = observed
        .resolutions
        .iter()
        .map(|(index, selection)| {
            let Operation::SelectedGoldenGate {
                templates, options, ..
            } = &edited.steps[*index]
            else {
                return Err(bad("resolved reaction changed kind"));
            };
            Ok((
                *index,
                Operation::SelectedGoldenGate {
                    templates: templates.clone(),
                    options: options.clone(),
                    candidate_index: selection.candidate_index,
                    directed_sequence_key: selection.directed_sequence_key.clone(),
                    physical_sequence_key: selection.physical_sequence_key.clone(),
                },
            ))
        })
        .collect::<Result<Vec<_>, Error>>()?;
    drop(probe);
    edited = edited.replaced_many(resolved)?;
    edited.standard = declaration;
    let edited_revision = edited.revision();
    scientific
        .fusion_scopes
        .as_mut()
        .ok_or_else(|| bad("native observer is missing"))?
        .begin(edited_revision.clone())?;
    let endpoint_before = scientific
        .fusion_scopes
        .as_ref()
        .map(Capture::endpoint_work)
        .unwrap_or(0);
    scientific
        .fusion_scopes
        .as_mut()
        .ok_or_else(|| bad("native observer missing"))?
        .restrict_endpoint_remaining(work.geometry_remaining());
    let fresh = match evaluate(&edited, target, scientific, request.plan.standard.is_some()) {
        Ok(fresh) => fresh,
        Err(Error::TooLarge) => {
            if scientific.counterfactual_capture_limited() {
                work.stop = Some(Stop::CaptureWork);
                return Ok(Outcome::Unresolved(UnresolvedKind::CaptureWorkLimit));
            }
            work.stop = Some(Stop::EvaluationLimit);
            return Ok(Outcome::Unresolved(UnresolvedKind::EvaluationLimit));
        }
        Err(error) => return Err(error),
    };
    let endpoint_after = scientific
        .fusion_scopes
        .as_ref()
        .map(Capture::endpoint_work)
        .unwrap_or(0);
    if !work.geometry(
        endpoint_after
            .checked_sub(endpoint_before)
            .ok_or(Error::TooLarge)?,
    ) {
        return Err(Error::TooLarge);
    }
    if scientific.exhausted() {
        work.stop = Some(Stop::NativeWork);
    }
    let capture = scientific
        .fusion_scopes
        .as_ref()
        .ok_or_else(|| bad("native observer was lost"))?;
    // The explicit selected source history must remain the same. An altered
    // enumeration index never authorizes selecting a different path by target.
    for reaction in bound {
        if !reaction.matches_fresh_frames(capture, &writes) {
            return Ok(Outcome::Unresolved(UnresolvedKind::NativeRefusal));
        }
        let Some(Ok(scope)) = capture.scopes.get(&reaction.declaration.assembly_step) else {
            return Ok(Outcome::Unresolved(UnresolvedKind::NativeRefusal));
        };
        if scope.selected_path != reaction.original_path
            || BoundReaction::bind_plan(request, &edited, &fresh, capture, reaction.declaration)
                .is_err()
        {
            return Ok(Outcome::Unresolved(UnresolvedKind::IntendedPathChanged));
        }
        let Some(product) = fresh.report.product(reaction.declaration.assembly_step) else {
            if fresh
                .report
                .findings
                .iter()
                .any(|finding| finding.verdict == CheckVerdict::Fail)
            {
                return Ok(Outcome::Rejected);
            }
            return Ok(Outcome::Unresolved(UnresolvedKind::NativeRefusal));
        };
        let baseline = original
            .report
            .product(reaction.declaration.assembly_step)
            .ok_or_else(|| bad("baseline product disappeared"))?;
        if product.sequence != baseline.sequence || product.topology != baseline.topology {
            return Ok(Outcome::Rejected);
        }
    }
    if fresh.report.status == Status::Invalid || fresh.report.final_product().is_none() {
        return Ok(
            if fresh
                .report
                .findings
                .iter()
                .any(|finding| finding.verdict == CheckVerdict::Fail)
            {
                Outcome::Rejected
            } else {
                Outcome::Unresolved(UnresolvedKind::NativeRefusal)
            },
        );
    }
    // Only explicitly authorized PCR preparations may change their encoded DNA.
    // Every other pre-existing intended product is preserved, including unrelated
    // controls and downstream reactions outside this objective's selected scope.
    let mutable: BTreeSet<_> = request.mutable_preparations.iter().copied().collect();
    for (index, prior) in original.report.steps.iter().enumerate() {
        if mutable.contains(&index) {
            continue;
        }
        if let Some(before) = &prior.product {
            let Some(after) = fresh.report.product(index) else {
                return Ok(Outcome::Unresolved(UnresolvedKind::NativeRefusal));
            };
            if before.sequence != after.sequence || before.topology != after.topology {
                return Ok(Outcome::Rejected);
            }
        }
    }
    let rebound_bindings = match rebind::prove(request, &safeguarded, original, &fresh, work) {
        Ok(bindings) => bindings,
        Err(Error::TooLarge) => {
            work.stop = Some(Stop::GeometryWork);
            return Ok(Outcome::Unresolved(
                UnresolvedKind::DeclarationRebindRequired,
            ));
        }
        Err(_) => {
            return Ok(Outcome::Unresolved(
                UnresolvedKind::DeclarationRebindRequired,
            ));
        }
    };
    if let Some(before) = &original.report.standard_review {
        let Some(after) = &fresh.report.standard_review else {
            return Ok(Outcome::Unresolved(
                UnresolvedKind::DeclarationRebindRequired,
            ));
        };
        for review in &before.reviews {
            let Some(new) = after.reviews.iter().find(|row| row.id == review.id) else {
                return Ok(Outcome::Unresolved(
                    UnresolvedKind::DeclarationRebindRequired,
                ));
            };
            if review.outcome
                == crate::cloning::assembly::standards::declaration::ReviewOutcome::Conforms
                && new.outcome != review.outcome
            {
                return Ok(Outcome::Unresolved(
                    UnresolvedKind::DeclarationRebindRequired,
                ));
            }
        }
    }
    let mut scores = Vec::new();
    for (reaction, profile) in bound.iter().zip(profiles) {
        let scope = capture
            .scopes
            .get(&reaction.declaration.assembly_step)
            .and_then(|value| value.as_ref().ok())
            .ok_or_else(|| bad("native reaction scope disappeared"))?;
        let score = if scope.unavailable.is_some() {
            None
        } else {
            let charge = fusion_rank::scoring_work(
                &scope.scoring,
                profile.metadata().overhang_length,
                request.limits.max_candidates,
            )?;
            if !work.scoring(charge) {
                return Ok(Outcome::Unresolved(UnresolvedKind::ScoringLimit));
            }
            Some(fusion_rank::summary(
                profile.prepare()?.score_with_competitors(
                    &scope.scoring.intended_junctions,
                    &scope.scoring.physical_competitors,
                )?,
            )?)
        };
        let scope_bytes = bounded_json::size(scope, candidate_bytes)?;
        if !work.geometry(scope_bytes) {
            return Ok(Outcome::Unresolved(UnresolvedKind::NativeWorkLimit));
        }
        scores.push(ReactionScore {
            assembly_step: reaction.declaration.assembly_step,
            weight: reaction.declaration.weight,
            score,
            scope: scope.clone(),
        });
    }
    let objective = Objective::for_scores(&scores)?;
    let candidate_id =
        bounded_json::hash(&(ENGINE_VERSION, context, &placements, &edited_revision))?;
    let selection = Selection {
        context_revision: context.into(),
        candidate_id,
        placements,
        acknowledge_incomplete: false,
    };
    let candidate = Candidate {
        selection: selection.clone(),
        edited_plan_revision: edited_revision,
        reactions: scores,
        objective,
        status: fresh.report.status,
        rebound_bindings,
    };
    bounded_json::preflight(&candidate, candidate_bytes)?;
    Ok(Outcome::Eligible(Materialized {
        context_revision: context.into(),
        selection,
        plan: edited,
        verification: fresh.report,
        candidate,
    }))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    workspace.validate()?;
    capsule::validate_plan_origins(workspace, &request.plan)?;
    let context = revision(workspace, request)?;
    let profiles = profiles_for(request)?;
    let metadata = profiles
        .iter()
        .map(|profile| profile.metadata().clone())
        .collect::<Vec<_>>();
    // Admit the borrowed large payload before the one retained request clone.
    bounded_json::preflight(
        &(request, &metadata),
        request.limits.max_report_bytes.saturating_sub(4096),
    )?;
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision: context.clone(),
        workspace_fingerprint: lineage::workspace_receipt_fingerprint(workspace)?,
        plan_revision: request.plan.revision(),
        request: request.clone(),
        profiles: metadata,
        candidates: Vec::new(),
        diagnostics: Vec::new(),
        diagnostics_omitted: 0,
        counters: Counters::default(),
        endpoint_call_lookups: 0,
        exact_pcr_work: 0,
        cleavage_work: 0,
        native_evaluations: 0,
        capture_work: Default::default(),
        domain_complete: false,
        eligibility_complete: false,
        known_objective_complete: false,
        limit: None,
        statement: STATEMENT.into(),
        report_revision: "0".repeat(64),
    };
    // The complete typed header is measured; reserve scalar digit/flag growth
    // plus a separately charged diagnostic page, never an unbounded append.
    let header = bounded_json::size(&report, request.limits.max_report_bytes)?
        .checked_add(2048)
        .ok_or(Error::TooLarge)?;
    let remainder = request
        .limits
        .max_report_bytes
        .checked_sub(header)
        .ok_or(Error::TooLarge)?;
    let diagnostic_allowance = (64 << 10).min(remainder / 4);
    let candidate_allowance = remainder
        .checked_sub(diagnostic_allowance)
        .ok_or(Error::TooLarge)?;
    if candidate_allowance < 8192 {
        return Err(Error::TooLarge);
    }
    let target = resolve_event(workspace, &request.target)?;
    let mut cleavage = CleavageBudget::new(100_000_000)?;
    let mut scientific = ReplayBudget::shared_job(&mut cleavage);
    scientific.counterfactuals(
        request.limits.max_native_evaluations,
        request.limits.max_capture_work_bytes,
    )?;
    let original = baseline(request, target, &mut scientific)?;
    let bound = bind(
        request,
        &original,
        scientific
            .fusion_scopes
            .as_ref()
            .ok_or_else(|| bad("baseline scopes missing"))?,
    )?;
    let domains = bound
        .iter()
        .map(BoundReaction::domains)
        .collect::<Result<Vec<_>, Error>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    if domains.len() > MAX_VARIABLES {
        return Err(Error::TooLarge);
    }
    let plan_bytes = bounded_json::size(&request.plan, 32 << 20)?;
    let mut diagnostics = Vec::new();
    let mut diagnostic_bytes = 0usize;
    let mut omitted = 0usize;
    let mut search_limits = request.limits.clone();
    search_limits.max_report_bytes = candidate_allowance;
    let baseline_endpoints = scientific
        .fusion_scopes
        .as_ref()
        .map(Capture::endpoint_work)
        .unwrap_or(0);
    let result = search::search(
        &domains,
        &search_limits,
        baseline_endpoints,
        |values, work| match assignment(
            request,
            &context,
            target,
            &original,
            &bound,
            &profiles,
            values,
            plan_bytes,
            candidate_allowance.saturating_sub(4096),
            &mut scientific,
            work,
        )? {
            Outcome::Infeasible => Ok(Assessed::Infeasible),
            Outcome::Rejected => Ok(Assessed::NativeRejected),
            Outcome::Unresolved(kind) => {
                let diagnostic = Diagnostic {
                    placements: placements(&bound, values)?,
                    kind,
                };
                if diagnostics.len() < 64 {
                    if let Ok(bytes) = bounded_json::size(
                        &diagnostic,
                        diagnostic_allowance.saturating_sub(diagnostic_bytes),
                    ) {
                        diagnostic_bytes += bytes;
                        diagnostics.push(diagnostic);
                    } else {
                        omitted += 1;
                    }
                } else {
                    omitted += 1;
                }
                Ok(Assessed::Unresolved)
            }
            Outcome::Eligible(materialized) => Ok(Assessed::Eligible(materialized.candidate)),
        },
    )?;
    report.candidates = result.retained;
    report.diagnostics = diagnostics;
    report.diagnostics_omitted = omitted;
    report.counters = result.counters;
    report.endpoint_call_lookups = scientific
        .fusion_scopes
        .as_ref()
        .map(Capture::endpoint_work)
        .unwrap_or(0);
    report.exact_pcr_work = scientific.pcr_used();
    report.cleavage_work = scientific.cleavage_used();
    report.native_evaluations = scientific.counterfactual_evaluations();
    report.capture_work = scientific.counterfactual_capture_usage()?;
    report.domain_complete = result.domain_complete;
    report.eligibility_complete = result.eligibility_complete;
    report.known_objective_complete = result.known_objective_complete;
    report.limit = result.stop;
    report.report_revision.clear();
    report.report_revision = bounded_json::hash(&report)?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}

#[cfg(not(target_arch = "wasm32"))]
pub fn materialize(
    workspace: &Workspace,
    request: &Request,
    selection: &Selection,
) -> Result<Materialized, Error> {
    workspace.validate()?;
    capsule::validate_plan_origins(workspace, &request.plan)?;

    let context = revision(workspace, request)?;
    if selection.context_revision != context
        || !hex(&selection.candidate_id)
        || selection.placements.len() != request.reactions.len()
    {
        return Err(bad("explicit selection context/shape changed"));
    }
    let target = resolve_event(workspace, &request.target)?;
    let profiles = profiles_for(request)?;
    let mut cleavage = CleavageBudget::new(100_000_000)?;
    let mut scientific = ReplayBudget::shared_job(&mut cleavage);
    scientific.counterfactuals(
        request.limits.max_native_evaluations,
        request.limits.max_capture_work_bytes,
    )?;
    let original = baseline(request, target, &mut scientific)?;
    let bound = bind(
        request,
        &original,
        scientific
            .fusion_scopes
            .as_ref()
            .ok_or_else(|| bad("baseline scopes missing"))?,
    )?;
    if selection
        .placements
        .iter()
        .zip(&bound)
        .any(|(placement, reaction)| placement.assembly_step != reaction.declaration.assembly_step)
    {
        return Err(bad("selected reaction order changed"));
    }
    if selection
        .placements
        .iter()
        .any(|placement| placement.shifts.len() > 32)
    {
        return Err(Error::TooLarge);
    }
    let values: Vec<_> = selection
        .placements
        .iter()
        .flat_map(|placement| placement.shifts.iter().copied())
        .collect();
    if values.len() > MAX_VARIABLES {
        return Err(Error::TooLarge);
    }
    let mut work = Work::new(&request.limits)?;
    if !work.geometry(
        scientific
            .fusion_scopes
            .as_ref()
            .map(Capture::endpoint_work)
            .unwrap_or(0),
    ) {
        return Err(Error::TooLarge);
    }
    let result = assignment(
        request,
        &context,
        target,
        &original,
        &bound,
        &profiles,
        &values,
        bounded_json::size(&request.plan, 32 << 20)?,
        request.limits.max_report_bytes.saturating_sub(4096),
        &mut scientific,
        &mut work,
    )?;
    let Outcome::Eligible(mut result) = result else {
        return Err(bad(
            "explicit assignment is not currently selectable under its native/source/declaration obligations",
        ));
    };
    if result.selection.candidate_id != selection.candidate_id {
        return Err(bad("explicit assignment candidate identity changed"));
    }
    if result.verification.status == Status::Incomplete && !selection.acknowledge_incomplete {
        return Err(bad(
            "explicit acknowledgement is required for incomplete native evidence",
        ));
    }
    result.selection = selection.clone();
    result.candidate.selection = selection.clone();
    result.validate_binding(&context)?;
    Ok(result)
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate_shape()?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !hex(expected)
            || !hex(&self.workspace_fingerprint)
            || !hex(&self.plan_revision)
            || !hex(&self.report_revision)
            || self.statement != STATEMENT
            || self.candidates.len() > self.request.limits.max_candidates
            || self.diagnostics.len() > 64
            || self.profiles.len() != self.request.reactions.len()
            || self.diagnostics_omitted > self.counters.states
            || self.counters.states > self.request.limits.max_states
            || self.counters.geometry_work > self.request.limits.max_search_work
            || self.counters.scoring_work > self.request.limits.max_scoring_work
            || self.counters.verified > self.counters.feasible
            || self.counters.feasible > self.counters.states
            || self.counters.rejected > self.counters.feasible
            || self.counters.unresolved > self.counters.feasible
            || self.candidates.len() > self.counters.verified
            || self.eligibility_complete
                != (self.domain_complete && self.limit.is_none() && self.counters.unresolved == 0)
            || self.known_objective_complete != self.eligibility_complete
            || self.native_evaluations == 0
            || self.native_evaluations > self.request.limits.max_native_evaluations
            || self
                .capture_work
                .total_bytes()
                .map_or(true, |n| n > self.request.limits.max_capture_work_bytes)
            || self.endpoint_call_lookups > fusion_design::MAX_SEARCH_WORK
            || self.exact_pcr_work > 200_000_000
            || self.cleavage_work > 100_000_000
        {
            return Err(bad("invalid bounded joint search report"));
        }
        self.request.limits.validate()?;
        self.capture_work.validate(
            self.native_evaluations,
            self.request.limits.max_capture_work_bytes,
        )?;
        if self.plan_revision != self.request.plan.revision() {
            return Err(bad("original plan pin changed"));
        }
        let mut ids = BTreeSet::new();
        for candidate in &self.candidates {
            if candidate.selection.context_revision != expected
                || candidate.selection.placements.len() != self.request.reactions.len()
                || candidate.selection.acknowledge_incomplete
                || candidate.reactions.len() != self.request.reactions.len()
                || !hex(&candidate.selection.candidate_id)
                || !ids.insert(&candidate.selection.candidate_id)
                || !hex(&candidate.edited_plan_revision)
                || candidate.status == Status::Invalid
            {
                return Err(bad("candidate source/selection roster changed"));
            }
            if candidate.objective != Objective::for_scores(&candidate.reactions)? {
                return Err(bad("weighted objective changed"));
            }
            if bounded_json::hash(&(
                ENGINE_VERSION,
                expected,
                &candidate.selection.placements,
                &candidate.edited_plan_revision,
            ))? != candidate.selection.candidate_id
            {
                return Err(bad("candidate assignment identity changed"));
            }
            for ((row, requested), metadata) in candidate
                .reactions
                .iter()
                .zip(&self.request.reactions)
                .zip(&self.profiles)
            {
                if row.assembly_step != requested.assembly_step
                    || row.weight != requested.weight
                    || metadata.profile != requested.profile
                    || metadata.enzyme_formulation != requested.enzyme_formulation
                    || row.scope.enzyme != metadata.geometry_family
                {
                    return Err(bad("reaction profile/weight binding changed"));
                }
                row.scope.validate()?;
                let options = match &self.request.plan.steps[requested.assembly_step] {
                    Operation::SelectedGoldenGate { options, .. } => options,
                    _ => return Err(bad("reaction operation changed")),
                };
                if row.scope.circular != options.circular
                    || matches!(
                        row.scope.unavailable,
                        Some(
                            super::super::pool_scope::Unavailable::IncompleteCleavage
                                | super::super::pool_scope::Unavailable::MissingSelectedPath
                        )
                    )
                {
                    return Err(bad("selected physical pool/assay scope is incomplete"));
                }
                match (&row.score, &row.scope.unavailable) {
                    (Some(score), None) => score.validate(
                        &row.scope.scoring.intended_junctions,
                        metadata.overhang_length,
                    )?,
                    (None, Some(_)) => {}
                    _ => return Err(bad("assay comparability/score association changed")),
                }
            }
        }
        if self.candidates.windows(2).any(|pair| {
            pair[0]
                .objective
                .compare(&pair[1].objective)
                .then(
                    pair[0]
                        .selection
                        .candidate_id
                        .cmp(&pair[1].selection.candidate_id),
                )
                .is_gt()
        }) {
            return Err(bad("joint best-found order changed"));
        }
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        let mut copy = self.clone();
        copy.report_revision.clear();
        if bounded_json::hash(&copy)? != self.report_revision {
            return Err(bad("joint report revision changed"));
        }
        Ok(())
    }
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        let context = revision(workspace, request)?;
        self.validate_binding(&context)?;
        if bounded_json::hash(&self.request)? != bounded_json::hash(request)?
            || self.workspace_fingerprint != lineage::workspace_receipt_fingerprint(workspace)?
        {
            return Err(bad("captured joint request/workspace changed"));
        }
        Ok(())
    }
}

/// A materialization identity binds the complete explicit selection, including
/// acknowledgement, separately from the source/request context.
pub fn selection_revision(context: &str, selection: &Selection) -> Result<String, Error> {
    if !hex(context)
        || selection.context_revision != context
        || !hex(&selection.candidate_id)
        || selection.placements.is_empty()
        || selection.placements.len() > MAX_REACTIONS
    {
        return Err(bad("invalid joint selection binding"));
    }
    let mut previous = None;
    let mut variables = 0usize;
    for placement in &selection.placements {
        if placement.assembly_step >= 1000
            || previous.is_some_and(|step| step >= placement.assembly_step)
            || placement.shifts.len() > 32
            || placement
                .shifts
                .iter()
                .any(|shift| !(-128..=128).contains(shift))
        {
            return Err(bad("invalid ordered joint placement"));
        }
        variables = variables
            .checked_add(placement.shifts.len())
            .ok_or(Error::TooLarge)?;
        if variables > MAX_VARIABLES {
            return Err(Error::TooLarge);
        }
        previous = Some(placement.assembly_step);
    }
    bounded_json::hash(&(ENGINE_VERSION, "materialize", context, selection))
}

impl Materialized {
    pub fn selection_revision(&self) -> Result<String, Error> {
        self.validate_binding(&self.context_revision)?;
        selection_revision(&self.context_revision, &self.selection)
    }

    pub fn validate_selection_binding(&self, expected: &str) -> Result<(), Error> {
        if self.selection_revision()? != expected {
            return Err(bad("materialized joint selection changed"));
        }
        Ok(())
    }

    /// Documentary association only; no decoded result grants material authority.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        capsule::plan_resource_preflight(&self.plan)?;
        if self.context_revision != expected
            || self.selection.context_revision != expected
            || !hex(expected)
            || self.candidate.selection.context_revision != expected
            || bounded_json::hash(&self.candidate.selection)?
                != bounded_json::hash(&self.selection)?
            || self.candidate.edited_plan_revision != self.plan.revision()
            || bounded_json::hash(&(
                ENGINE_VERSION,
                expected,
                &self.selection.placements,
                &self.candidate.edited_plan_revision,
            ))? != self.selection.candidate_id
            || self.candidate.status != self.verification.status
            || self.verification.status == Status::Invalid
            || self.verification.target_revision != self.plan.target_revision
        {
            return Err(bad("materialized native plan/selection binding changed"));
        }
        self.verification.validate_documentary()?;
        self.verification.validate_for_plan(&self.plan)?;
        bounded_json::preflight(self, MAX_REPORT_BYTES)
    }
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        self.validate_binding(&revision(workspace, request)?)?;
        if self.plan.target_revision != request.plan.target_revision
            || bounded_json::hash(&self.plan.inputs)? != bounded_json::hash(&request.plan.inputs)?
            || self.plan.steps.len() != request.plan.steps.len()
            || self.plan.name != request.plan.name
            || self.plan.standard != request.plan.standard
        {
            return Err(bad(
                "original source/target/declaration obligations changed",
            ));
        }
        let mutable: BTreeSet<_> = request.mutable_preparations.iter().copied().collect();
        for (index, (original, edited)) in
            request.plan.steps.iter().zip(&self.plan.steps).enumerate()
        {
            if mutable.contains(&index) {
                match (original, edited) {
                    (
                        Operation::Pcr {
                            template: a,
                            template_strand: sa,
                            parental_template_treatment: ta,
                            ..
                        },
                        Operation::Pcr {
                            template: b,
                            template_strand: sb,
                            parental_template_treatment: tb,
                            ..
                        },
                    ) if a == b && sa == sb && ta == tb => {}
                    _ => {
                        return Err(bad(
                            "mutable producer source/strand/treatment obligation changed",
                        ));
                    }
                }
            } else if request
                .reactions
                .iter()
                .any(|reaction| reaction.assembly_step == index)
            {
                match (original, edited) {
                    (
                        Operation::SelectedGoldenGate {
                            templates: a,
                            options: oa,
                            ..
                        },
                        Operation::SelectedGoldenGate {
                            templates: b,
                            options: ob,
                            candidate_index,
                            ..
                        },
                    ) if a == b && oa == ob => {
                        if !self
                            .candidate
                            .reactions
                            .iter()
                            .find(|reaction| reaction.assembly_step == index)
                            .is_some_and(|reaction| {
                                reaction.scope.selected_index == *candidate_index
                            })
                        {
                            return Err(bad("fresh resolved selected path changed"));
                        }
                    }
                    _ => return Err(bad("reaction physical inputs/options changed")),
                }
            } else if bounded_json::hash(original)? != bounded_json::hash(edited)? {
                return Err(bad("an undeclared operation changed"));
            }
        }
        Ok(())
    }
}

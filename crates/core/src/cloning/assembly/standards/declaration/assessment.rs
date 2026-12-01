//! One bounded evaluation over actual axes, local predicates and native receipts.
use super::*;

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn assess_declared(
    plan: &DesignPlan,
    budget: &mut DeclarationBudget,
    native: &NativeContext<'_>,
) -> Result<DeclaredAssessment, Error> {
    assess_with(plan, budget, native, &|profile| {
        let catalog = crate::cloning::restriction::catalog::builtin_catalog()?;
        Profile::builtin(&profile.profile_id, &catalog).map_err(super::super::lib_error)
    })
}
/// Profile injection is private to this owner; public declarations only resolve
/// the installed source catalogue. Tests use this same path with literal profiles.
pub(super) fn assess_with(
    plan: &DesignPlan,
    budget: &mut DeclarationBudget,
    native: &NativeContext<'_>,
    profiles: &dyn Fn(&ProfileRef) -> Result<Profile, Error>,
) -> Result<DeclaredAssessment, Error> {
    let Some(declaration) = &plan.standard else {
        return Ok(DeclaredAssessment {
            review: None,
            witnesses: Vec::new(),
        });
    };
    declaration.validate()?;
    budget.enter(declaration.limits.max_comparisons)?;
    let result = assess_scoped(plan, budget, native, profiles);
    budget.leave();
    result
}
fn assess_scoped(
    plan: &DesignPlan,
    budget: &mut DeclarationBudget,
    native: &NativeContext<'_>,
    profiles: &dyn Fn(&ProfileRef) -> Result<Profile, Error>,
) -> Result<DeclaredAssessment, Error> {
    let declaration = plan
        .standard
        .as_ref()
        .ok_or_else(|| bad("missing scoped declaration"))?;
    crate::material::capsule::plan_resource_preflight(plan)?;
    if native.maximum_review_bytes < minimum_review_bytes(declaration)? {
        return Err(Error::TooLarge);
    }
    let plan_revision = plan.revision();
    let mut envelope = DeclaredReview {
        engine_version: DECLARED_ENGINE.into(),
        plan_revision: plan_revision.clone(),
        declaration_revision: declaration.revision()?,
        requested_limits: declaration.limits.clone(),
        profiles: Vec::new(),
        shared_remaining_before: budget.remaining(),
        maximum_review_bytes: native.maximum_review_bytes,
        reviews: Vec::new(),
        scope: SCOPE.into(),
        review_revision: String::new(),
    };
    let mut resolver = resolve::Resolver::new();
    let mut rows = BTreeMap::new();
    let mut witnesses = Vec::new();
    let mut retained = 0usize;
    let mut profile_table = BTreeMap::new();
    let mut profile_bytes = 0usize;
    let aggregate_items = declaration
        .reviews
        .iter()
        .map(|review| review.items.len())
        .sum::<usize>();
    let mut findings = 0usize;
    let mut prior_count = 0usize;
    while rows.len() < declaration.reviews.len() {
        let before = rows.len();
        for declared in &declaration.reviews {
            if rows.contains_key(&declared.id)
                || declared.prior_bindings.iter().any(|prior| {
                    matches!(
                        &prior.producer,
                        ProducerBinding::Review { review_id } if !rows.contains_key(review_id)
                    )
                })
            {
                continue;
            }
            let remaining_bytes = native
                .maximum_review_bytes
                .saturating_sub(OVERHEAD + retained + profile_bytes);
            let mut row = if aggregate_items > declaration.limits.max_items {
                PhaseReview::unavailable(
                    &declared.id,
                    budget.remaining(),
                    UnavailableKind::ResourceLimit,
                    "Aggregate declared item roster exceeds the shared part cap.",
                )
            } else if remaining_bytes < 4096 {
                PhaseReview::unavailable(
                    &declared.id,
                    budget.remaining(),
                    UnavailableKind::ResourceLimit,
                    "Only compact phase refusal fits; molecular results are unchanged.",
                )
            } else if budget.remaining() == 0 {
                PhaseReview::unavailable(
                    &declared.id,
                    0,
                    UnavailableKind::SharedBudgetExhausted,
                    "Shared native phase allowance exhausted; no absence/conformance claim.",
                )
            } else {
                let before = budget.remaining();
                let projection_before = budget.projection_work();
                match evaluate(
                    plan,
                    &plan_revision,
                    declared,
                    declaration,
                    native,
                    &mut resolver,
                    budget,
                    &witnesses,
                    profiles,
                    remaining_bytes,
                    findings,
                    prior_count,
                    &mut profile_table,
                    &mut profile_bytes,
                ) {
                    Ok(row) => row,
                    Err(_) => {
                        let projection_work = budget.projection_work() - projection_before;
                        let native_charge =
                            (before - budget.remaining()).saturating_sub(projection_work);
                        let mut row = PhaseReview::unavailable(
                            &declared.id,
                            before,
                            UnavailableKind::NativeRefusal,
                            "Native advisory association failed; all spent/reserved work remains charged.",
                        );
                        row.projection_work = projection_work;
                        if native_charge != 0 {
                            let mut limits = declaration.limits.phase_limits();
                            limits.max_comparisons = native_charge;
                            row.effective_limits = Some(limits);
                            row.charge = Charge::ReservedOnNativeRefusal {
                                allowance: native_charge,
                            };
                        }
                        row
                    }
                }
            };
            if let DeclaredReviewState::Assessed(report) = &row.state {
                findings = findings
                    .checked_add(report.assessment.findings.len())
                    .ok_or(Error::TooLarge)?;
            }
            prior_count = prior_count
                .checked_add(row.priors.len())
                .ok_or(Error::TooLarge)?;
            row.execution_index = rows.len();
            row.outcome = row.recompute_outcome();
            // Only declared, actually resolved contexts of a complete native
            // phase can become private producer capabilities.
            if row.outcome == ReviewOutcome::Conforms {
                if let DeclaredReviewState::Assessed(report) = &row.state {
                    let phase = profile_table
                        .get(&(
                            report.assessment.profile_id.clone(),
                            report.assessment.profile_identity.clone(),
                        ))
                        .ok_or_else(|| bad("assessed profile absent from table"))?
                        .definition
                        .phases
                        .iter()
                        .find(|phase| phase.id == declared.phase_id)
                        .ok_or_else(|| bad("assessed phase disappeared"))?;
                    for context in &report.assessment.input.contexts {
                        if !phase
                            .contexts
                            .iter()
                            .any(|class| class.id == context.class_id)
                        {
                            continue;
                        }
                        let descriptor = declared
                            .contexts
                            .iter()
                            .find(|item| item.class_id == context.class_id)
                            .ok_or_else(|| bad("context declaration disappeared"))?;
                        let coordinate = row
                            .coordinates
                            .iter()
                            .find(|coordinate| coordinate.view_id() == descriptor.view_id)
                            .ok_or_else(|| bad("witness context coordinate missing"))?;
                        if let Ok(Some(witness)) = NativePhaseWitness::issue(
                            &plan_revision,
                            declared,
                            context,
                            coordinate,
                            native,
                        ) {
                            witnesses.push(witness);
                        }
                    }
                }
            }
            let remaining_bytes = native
                .maximum_review_bytes
                .saturating_sub(OVERHEAD + retained + profile_bytes);
            // Fixed envelope/descriptor allowance is retained separately. Payload
            // refusal preserves its spent/reserved native and projection work.
            let bytes = measured(&row, native.maximum_review_bytes);
            if let Some(bytes) = bytes.ok().filter(|bytes| *bytes <= remaining_bytes) {
                retained = retained.checked_add(bytes).ok_or(Error::TooLarge)?;
            } else {
                row.state = DeclaredReviewState::Unavailable {
                    reasons: vec![ReviewUnavailable {
                        kind: UnavailableKind::ResourceLimit,
                        view_index: None,
                        message: "Phase evidence exceeded its retained allowance.".into(),
                    }],
                };
                row.coordinates.clear();
                row.item_views.clear();
                row.context_views.clear();
                row.priors.clear();
                row.outcome = ReviewOutcome::Unavailable;
                witnesses.retain(|witness| witness.review_id() != declared.id);
                retained = retained
                    .checked_add(measured(&row, native.maximum_review_bytes)?)
                    .ok_or(Error::TooLarge)?;
            }
            rows.insert(declared.id.clone(), row);
        }
        if rows.len() == before {
            return Err(bad("phase scheduling cycle"));
        }
    }
    envelope.reviews = declaration
        .reviews
        .iter()
        .map(|row| rows.remove(&row.id).unwrap())
        .collect();
    let used_profiles = envelope
        .reviews
        .iter()
        .filter_map(|row| {
            if let DeclaredReviewState::Assessed(report) = &row.state {
                Some((
                    report.assessment.profile_id.clone(),
                    report.assessment.profile_identity.clone(),
                ))
            } else {
                None
            }
        })
        .collect::<BTreeSet<_>>();
    envelope.profiles = profile_table
        .into_iter()
        .filter_map(|(key, summary)| used_profiles.contains(&key).then_some(summary))
        .collect();
    envelope.review_revision = envelope.identity()?;
    if envelope
        .validate_binding(&plan_revision, declaration)
        .is_err()
    {
        // Compact rows retain exact options by declaration hash, original spent
        // ledgers and roster. Optional evidence cannot remove physical products.
        for row in &mut envelope.reviews {
            row.coordinates.clear();
            row.item_views.clear();
            row.context_views.clear();
            row.priors.clear();
            row.state = DeclaredReviewState::Unavailable {
                reasons: vec![ReviewUnavailable {
                    kind: UnavailableKind::ResourceLimit,
                    view_index: None,
                    message: "Bounded phase evidence unavailable.".into(),
                }],
            };
            row.outcome = ReviewOutcome::Unavailable;
        }
        witnesses.clear();
        envelope.profiles.clear();
        envelope.review_revision = envelope.identity()?;
        envelope.validate_binding(&plan_revision, declaration)?;
    }
    Ok(DeclaredAssessment {
        review: Some(envelope),
        witnesses,
    })
}
pub(in crate::cloning::assembly::standards) fn measured(
    value: &impl Serialize,
    maximum: usize,
) -> Result<usize, Error> {
    struct Count {
        used: usize,
        maximum: usize,
    }
    impl std::io::Write for Count {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.used = self
                .used
                .checked_add(bytes.len())
                .filter(|n| *n <= self.maximum)
                .ok_or_else(|| std::io::Error::other("phase evidence bound"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Count { used: 0, maximum };
    serde_json::to_writer(&mut count, value).map_err(|_| Error::TooLarge)?;
    Ok(count.used)
}
#[allow(clippy::too_many_arguments)]
fn evaluate(
    plan: &DesignPlan,
    plan_revision: &str,
    declared: &ReviewDeclaration,
    declaration: &Declaration,
    native: &NativeContext<'_>,
    resolver: &mut resolve::Resolver,
    budget: &mut DeclarationBudget,
    witnesses: &[NativePhaseWitness],
    profiles: &dyn Fn(&ProfileRef) -> Result<Profile, Error>,
    remaining_bytes: usize,
    retained_findings: usize,
    retained_priors: usize,
    profile_table: &mut BTreeMap<(String, String), ProfileSummary>,
    profile_bytes: &mut usize,
) -> Result<PhaseReview, Error> {
    let mut row = PhaseReview::unavailable(
        &declared.id,
        budget.remaining(),
        UnavailableKind::NativeRefusal,
        "Native phase evaluation unavailable.",
    );
    let profile = match profiles(&declared.profile) {
        Ok(profile) => profile,
        Err(_) => {
            row.set_unavailable(
                UnavailableKind::UnsupportedProfile,
                "Installed profile unavailable.",
            );
            return Ok(row);
        }
    };
    if profile.identity() != declared.profile.profile_identity {
        row.set_unavailable(
            UnavailableKind::ProfileIdentityMismatch,
            "Exact installed profile changed; no automatic repinning.",
        );
        return Ok(row);
    }
    let phase = match profile.phase(&declared.phase_id) {
        Ok(phase) => phase,
        Err(_) => {
            row.set_unavailable(
                UnavailableKind::UnsupportedProfile,
                "Declared phase is unavailable.",
            );
            return Ok(row);
        }
    };
    // Shape admission permits declarations for unavailable installed profiles.
    // Once this exact phase is resolved, every explicit prerequisite must refer
    // to one of its rules and an actual occurrence of the declared consumer slot.
    // An extra caller requirement must never disappear behind another passed rule.
    for binding in &declared.prior_bindings {
        let valid = phase
            .prior_requirements
            .iter()
            .find(|requirement| requirement.id == binding.requirement_id)
            .is_some_and(|requirement| {
                binding.producer_index < requirement.producers.len()
                    && declared.items.iter().any(|item| {
                        item.id == binding.consumer_item_id
                            && item.slot == requirement.consumer_slot
                    })
            });
        if !valid {
            row.set_unavailable(UnavailableKind::InvalidPriorBinding,
                "An explicit prior binding names an unknown phase requirement or a different consumer slot.");
            return Ok(row);
        }
    }
    let prior_pairs = phase
        .prior_requirements
        .iter()
        .map(|requirement| {
            declared
                .items
                .iter()
                .filter(|item| item.slot == requirement.consumer_slot)
                .count()
        })
        .sum::<usize>();
    if prior_pairs > 96usize.saturating_sub(retained_priors) {
        row.set_unavailable(
            UnavailableKind::ResourceLimit,
            "Aggregate native prior occurrence evidence exceeds its cap.",
        );
        return Ok(row);
    }
    let profile_key = (
        declared.profile.profile_id.clone(),
        declared.profile.profile_identity.clone(),
    );
    let newly_retained = if profile_table.contains_key(&profile_key) {
        0
    } else {
        if profile_table.len() >= MAX_REVIEW_PROFILES {
            row.set_unavailable(
                UnavailableKind::ResourceLimit,
                "Profile table entry allowance exhausted.",
            );
            return Ok(row);
        }
        let bytes = super::super::summary_bytes(&profile)?;
        if bytes > remaining_bytes.saturating_sub(4096) {
            row.set_unavailable(
                UnavailableKind::ResourceLimit,
                "Full profile facts do not fit the retained phase allowance.",
            );
            return Ok(row);
        }
        *profile_bytes = profile_bytes.checked_add(bytes).ok_or(Error::TooLarge)?;
        profile_table.insert(profile_key, super::super::summary(&profile));
        bytes
    };
    let remaining_bytes = remaining_bytes.saturating_sub(newly_retained);
    let mut limits = declaration.limits.phase_limits();
    limits.max_comparisons = limits.max_comparisons.min(budget.remaining());
    limits.max_findings = limits.max_findings.saturating_sub(retained_findings);
    limits.max_report_bytes = limits
        .max_report_bytes
        .min(remaining_bytes.saturating_sub(8192));
    if limits.validate().is_err() {
        row.set_unavailable(
            UnavailableKind::ResourceLimit,
            "No bounded local phase allowance remains.",
        );
        return Ok(row);
    }
    let (input, coordinates, sources) = match resolver.resolve(plan, declared, &limits, native) {
        Ok(resolved) => resolved,
        Err(reason) => {
            row.state = DeclaredReviewState::Unavailable {
                reasons: vec![reason],
            };
            return Ok(row);
        }
    };
    let context = bounded_json::hash(&(
        DECLARED_ENGINE,
        plan_revision,
        &declared,
        &coordinates,
        &limits,
    ))?;
    let reserved = limits.max_comparisons;
    budget.reserve(reserved)?;
    row.effective_limits = Some(limits.clone());
    row.charge = Charge::ReservedOnNativeRefusal {
        allowance: reserved,
    };
    let report = match super::super::assess_resolved(&profile, input, sources, &limits, context) {
        Ok(report) => report,
        Err(error) => {
            row.set_unavailable(
                if matches!(error, Error::TooLarge) {
                    UnavailableKind::ResourceLimit
                } else {
                    UnavailableKind::NativeRefusal
                },
                "Native local assessment refused; allowance stays reserved.",
            );
            return Ok(row);
        }
    };
    // Retain a measured source-bound report before releasing its reservation.
    report.validate_profile(&report.context_revision, &profile)?;
    budget.settle(reserved, report.assessment.comparisons)?;
    row.charge = Charge::Observed {
        comparisons: report.assessment.comparisons,
    };
    row.coordinates = coordinates;
    row.item_views = declared
        .items
        .iter()
        .map(|item| item.view_id.clone())
        .collect();
    row.context_views = declared
        .contexts
        .iter()
        .map(|context| context.view_id.clone())
        .collect();
    let prior_start = budget.projection_work();
    for requirement in &phase.prior_requirements {
        for item in report
            .assessment
            .input
            .items
            .iter()
            .filter(|item| item.slot == requirement.consumer_slot)
        {
            let mut prior = PriorFinding {
                requirement_id: requirement.id.clone(),
                consumer_item_id: item.id.clone(),
                producer_index: None,
                verdict: PriorVerdict::Indeterminate,
                producer_review_id: None,
                message: "No exact same-execution producer occurrence/body proof is available."
                    .into(),
            };
            let binding = declared.prior_bindings.iter().find(|binding| {
                binding.requirement_id == requirement.id && binding.consumer_item_id == item.id
            });
            let Some(binding) = binding else {
                row.priors.push(prior);
                continue;
            };
            prior.producer_index = Some(binding.producer_index);
            budget.charge_projection_work(1)?;
            let reference = requirement
                .producers
                .get(binding.producer_index)
                .ok_or_else(|| bad("selected producer index is outside the exact requirement"))?;
            let expected = reference.resolve(
                &declared.profile.profile_id,
                &declared.profile.profile_identity,
            );
            let declared_path_matches = match &binding.producer {
                ProducerBinding::Review { review_id } => declaration
                    .reviews
                    .iter()
                    .find(|review| review.id == *review_id)
                    .is_some_and(|review| {
                        review.profile.profile_id == expected.profile_id
                            && review.profile.profile_identity == expected.profile_identity
                            && review.phase_id == expected.phase_id
                    }),
                ProducerBinding::Retained {
                    profile,
                    phase_id,
                    output_context_id,
                    ..
                } => {
                    profile.profile_id == expected.profile_id
                        && profile.profile_identity == expected.profile_identity
                        && phase_id == expected.phase_id
                        && output_context_id == expected.output_context_id
                }
            };
            if !declared_path_matches {
                row.set_unavailable(
                    UnavailableKind::InvalidPriorBinding,
                    "The selected producer binding differs from the indexed profile/phase/context.",
                );
                row.projection_work = budget.projection_work() - prior_start;
                row.priors.clear();
                return Ok(row);
            }
            if let ProducerBinding::Retained { view_id, .. } = &binding.producer {
                let view = declared
                    .views
                    .iter()
                    .find(|view| view.id == *view_id)
                    .ok_or_else(|| bad("retained producer view disappeared"))?;
                if view.axis == PartAxis::OriginalReference {
                    prior.message = "An original-reference format view does not select a native producer occurrence.".into();
                    row.priors.push(prior);
                    continue;
                }
            }
            let locator = match &binding.producer {
                ProducerBinding::Retained { view_id, .. } => declared
                    .views
                    .iter()
                    .find(|view| view.id == *view_id)
                    .and_then(|view| view.prepared_source.clone()),
                _ => None,
            };
            let coordinate = row
                .coordinates
                .iter()
                .find(|coordinate| coordinate.axis_id() == item.axis_id)
                .ok_or_else(|| bad("prior body axis"))?;
            let query = PriorProjectionQuery {
                consumer: witness::identity(coordinate),
                coordinate: coordinate.clone(),
                item: item.clone(),
                body_start: item.body_start,
                body_length: item.body_end - item.body_start,
                producer_locator: locator,
            };
            let mut definite_failure = false;
            let mut uncertain = false;
            let Some(provider) = native.resolver else {
                row.priors.push(prior);
                continue;
            };
            for producer in witnesses.iter().chain(native.retained_witnesses) {
                if budget.charge_projection_work(1).is_err() {
                    uncertain = true;
                    break;
                }
                let selected = match &binding.producer {
                    ProducerBinding::Review { review_id } => {
                        producer.review_id() == review_id
                            && producer.plan_revision() == plan_revision
                            && producer.source().scope.is_empty()
                    }
                    ProducerBinding::Retained {
                        profile,
                        phase_id,
                        output_context_id,
                        ..
                    } => {
                        producer.profile() == profile
                            && producer.phase_id() == phase_id
                            && producer.context().class_id == *output_context_id
                    }
                };
                if !selected {
                    continue;
                }
                if producer.profile().profile_id != expected.profile_id
                    || producer.profile().profile_identity != expected.profile_identity
                    || producer.phase_id() != expected.phase_id
                    || producer.context().class_id != expected.output_context_id
                {
                    definite_failure = true;
                    continue;
                }
                let result = provider
                    .project(&query, producer, budget)
                    .and_then(|proof| {
                        budget.charge_projection_work(
                            proof
                                .segments
                                .len()
                                .checked_add(proof.introduced.len())
                                .ok_or(Error::TooLarge)?,
                        )?;
                        proof.satisfies(&query, producer, &requirement.use_policy)
                    });
                match result {
                    Ok(Some(true)) => {
                        prior.verdict = PriorVerdict::Satisfied;
                        prior.producer_review_id = Some(producer.review_id().into());
                        prior.message = "Exact native producer context and complete declared body projection satisfy this local prior predicate.".into();
                        break;
                    }
                    Ok(Some(false)) => definite_failure = true,
                    Ok(None) | Err(_) => {
                        uncertain = true;
                    }
                }
            }
            if prior.verdict != PriorVerdict::Satisfied && definite_failure && !uncertain {
                prior.verdict = PriorVerdict::Violated;
                prior.message = "A complete native proof contradicts the declared producer/profile/context or body-projection requirement.".into();
            }
            row.priors.push(prior);
        }
    }
    row.projection_work = budget.projection_work() - prior_start;
    row.state = DeclaredReviewState::Assessed(report);
    row.outcome = row.recompute_outcome();
    Ok(row)
}

/// Measured headroom for the complete current refusal roster, including the
/// longest charged ledger form. Reserve before molecular report admission.
pub fn minimum_review_bytes(declaration: &Declaration) -> Result<usize, Error> {
    declaration.validate()?;
    let mut reviews = Vec::with_capacity(declaration.reviews.len());
    for (index, declared) in declaration.reviews.iter().enumerate() {
        let mut row = PhaseReview::unavailable(
            &declared.id,
            64_000_000,
            UnavailableKind::ResourceLimit,
            "Bounded phase evidence unavailable.",
        );
        row.execution_index = index;
        row.effective_limits = Some(declaration.limits.phase_limits());
        row.charge = Charge::ReservedOnNativeRefusal {
            allowance: 64_000_000,
        };
        row.projection_work = 64_000_000;
        reviews.push(row);
    }
    let envelope = DeclaredReview {
        engine_version: DECLARED_ENGINE.into(),
        plan_revision: "0".repeat(64),
        declaration_revision: "0".repeat(64),
        requested_limits: declaration.limits.clone(),
        profiles: Vec::new(),
        shared_remaining_before: 64_000_000,
        maximum_review_bytes: MAX_DECLARED_REVIEW_BYTES,
        reviews,
        scope: SCOPE.into(),
        review_revision: "0".repeat(64),
    };
    Ok(measured(&envelope, MAX_DECLARED_REVIEW_BYTES)?
        .checked_add(256)
        .ok_or(Error::TooLarge)?
        .max(MIN_REVIEW_BYTES))
}

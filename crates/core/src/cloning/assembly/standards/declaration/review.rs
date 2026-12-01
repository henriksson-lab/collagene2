//! Retained advisory rows and exact documentary association; no replay authority.
use super::*;
use collagene_assembly_standards::assessment::FindingKind;
value! {
    pub enum UnavailableKind {
        MissingInput,
        DuplicateInput,
        SourceRevisionMismatch,
        InvalidSource,
        InvalidInterval,
        InvalidBody,
        UnsupportedCoordinateScope,
        UnresolvedPreparation,
        MissingPreparedStep,
        PreparedStepUnavailable,
        PreparedStateUnavailable,
        UnrelatedPreparedSource,
        UnsupportedProfile,
        ProfileIdentityMismatch,
        ResourceLimit,
        SharedBudgetExhausted,
        NativeRefusal,
        InvalidPriorBinding,
    }
}
value! {
    pub struct ReviewUnavailable {
        pub kind: UnavailableKind,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub view_index: Option<usize>,
        pub message: String,
    }
}
value! {
    pub enum PriorVerdict {
        Satisfied,
        Violated,
        Indeterminate,
    }
}
value! {
    pub struct PriorFinding {
        pub requirement_id: String,
        pub consumer_item_id: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub producer_index: Option<usize>,
        pub verdict: PriorVerdict,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub producer_review_id: Option<String>,
        pub message: String,
    }
}
value! {
    pub enum ReviewOutcome {
        Conforms,
        Violations,
        Indeterminate,
        Unavailable,
    }
}
data! {
    pub enum DeclaredReviewState {
        Assessed(AssessmentPayload),
        Unavailable {
            #[serde(
                deserialize_with = "collagene_model::decode::bounded_vec::<_, ReviewUnavailable, 128>"
            )]
            reasons: Vec<ReviewUnavailable>,
        },
    }
}
data! {
    pub struct PhaseReview {
        pub id: String,
        pub execution_index: usize,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub effective_limits: Option<Limits>,
        pub shared_remaining_before: usize,
        pub charge: Charge,
        pub projection_work: usize,
        pub state: DeclaredReviewState,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, CoordinateBinding, 128>"
        )]
        pub coordinates: Vec<CoordinateBinding>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub item_views: Vec<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub context_views: Vec<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PriorFinding, 64>")]
        pub priors: Vec<PriorFinding>,
        pub outcome: ReviewOutcome,
    }
}
data! {
    pub struct DeclaredReview {
        pub engine_version: String,
        pub plan_revision: String,
        pub declaration_revision: String,
        pub requested_limits: DeclarationLimits,
        pub shared_remaining_before: usize,
        pub maximum_review_bytes: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ProfileSummary, MAX_REVIEW_PROFILES>")]
        pub profiles: Vec<ProfileSummary>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PhaseReview, 96>")]
        pub reviews: Vec<PhaseReview>,
        pub scope: String,
        pub review_revision: String,
    }
}
impl PhaseReview {
    pub(super) fn unavailable(
        id: &str,
        remaining: usize,
        kind: UnavailableKind,
        message: &str,
    ) -> Self {
        Self {
            id: id.into(),
            execution_index: 0,
            effective_limits: None,
            shared_remaining_before: remaining,
            charge: Charge::NotRun,
            projection_work: 0,
            state: DeclaredReviewState::Unavailable {
                reasons: vec![ReviewUnavailable {
                    kind,
                    view_index: None,
                    message: message.into(),
                }],
            },
            coordinates: Vec::new(),
            item_views: Vec::new(),
            context_views: Vec::new(),
            priors: Vec::new(),
            outcome: ReviewOutcome::Unavailable,
        }
    }
    pub(super) fn set_unavailable(&mut self, kind: UnavailableKind, message: &str) {
        self.state = DeclaredReviewState::Unavailable {
            reasons: vec![ReviewUnavailable {
                kind,
                view_index: None,
                message: message.into(),
            }],
        };
        self.outcome = ReviewOutcome::Unavailable;
    }
    pub(super) fn recompute_outcome(&self) -> ReviewOutcome {
        let DeclaredReviewState::Assessed(report) = &self.state else {
            return ReviewOutcome::Unavailable;
        };
        if report.assessment.violations_observed > 0
            || self
                .priors
                .iter()
                .any(|prior| prior.verdict == PriorVerdict::Violated)
        {
            return ReviewOutcome::Violations;
        }
        if !report.assessment.complete
            || self
                .priors
                .iter()
                .any(|prior| prior.verdict != PriorVerdict::Satisfied)
        {
            return ReviewOutcome::Indeterminate;
        }
        for finding in &report.assessment.findings {
            if finding.severity != Severity::Indeterminate {
                continue;
            }
            match &finding.kind {
                FindingKind::Rule {
                    issue: RuleIssue::PriorUnassessed { requirement_id },
                    ..
                } if self.priors.iter().any(|prior| {
                    prior.requirement_id == *requirement_id
                        && prior.verdict == PriorVerdict::Satisfied
                }) => {}
                _ => return ReviewOutcome::Indeterminate,
            }
        }
        ReviewOutcome::Conforms
    }
}
impl DeclaredReview {
    /// Exact retained facts for this assessment; no installed-profile fallback.
    pub fn profile_for<'a>(
        &'a self,
        payload: &AssessmentPayload,
    ) -> Result<&'a ProfileSummary, Error> {
        self.profiles
            .iter()
            .find(|summary| {
                summary.profile_id == payload.assessment.profile_id
                    && summary.profile_identity == payload.assessment.profile_identity
            })
            .ok_or_else(|| bad("assessed profile missing from envelope table"))
    }

    pub(super) fn identity(&self) -> Result<String, Error> {
        bounded_json::preflight(self, self.maximum_review_bytes)?;
        bounded_json::hash(&(
            DECLARED_ENGINE,
            &self.plan_revision,
            &self.declaration_revision,
            &self.requested_limits,
            &self.profiles,
            self.shared_remaining_before,
            self.maximum_review_bytes,
            &self.reviews,
            &self.scope,
        ))
    }
    pub fn charged_comparisons(&self) -> usize {
        self.reviews.iter().fold(0usize, |sum, review| {
            sum.saturating_add(review.charge.charged())
        })
    }
    pub fn observed_comparisons(&self) -> usize {
        self.reviews.iter().fold(0usize, |sum, review| {
            sum.saturating_add(match review.charge {
                Charge::Observed { comparisons } => comparisons,
                _ => 0,
            })
        })
    }
    pub fn validate_documentary(&self) -> Result<(), Error> {
        if self.profiles.len() > MAX_REVIEW_PROFILES
            || self.reviews.is_empty()
            || self.reviews.len() > 96
            || !(MIN_REVIEW_BYTES..=MAX_DECLARED_REVIEW_BYTES).contains(&self.maximum_review_bytes)
        {
            return Err(bad("review envelope roster/bounds"));
        }
        bounded_json::preflight(self, self.maximum_review_bytes)?;
        self.requested_limits.validate()?;
        if self.engine_version != DECLARED_ENGINE
            || !hash(&self.plan_revision)
            || !hash(&self.declaration_revision)
            || self.scope != SCOPE
            || self.shared_remaining_before > 64_000_000
            || self.identity()? != self.review_revision
        {
            return Err(bad("review envelope identity"));
        }
        let mut profiles = BTreeMap::new();
        let mut previous = None;
        for summary in &self.profiles {
            let key = (
                summary.profile_id.as_str(),
                summary.profile_identity.as_str(),
            );
            if previous.is_some_and(|prior| prior >= key) {
                return Err(bad("profile table must have sorted unique exact keys"));
            }
            profiles.insert(key, summary.resolve()?);
            previous = Some(key);
        }
        let mut used_profiles = BTreeSet::new();
        let mut ids = BTreeSet::new();
        let mut remaining = self.shared_remaining_before;
        let mut source_axes = BTreeMap::new();
        let (mut items, mut bases, mut contexts) = (0usize, 0usize, 0usize);
        let (mut coordinates, mut findings, mut priors) = (0usize, 0usize, 0usize);
        // Execution order may be topological rather than declared order. Every
        // row nevertheless records its unique monotonically consumed allowance.
        let mut ordered = self.reviews.iter().collect::<Vec<_>>();
        ordered.sort_by_key(|row| row.execution_index);
        for (execution_index, row) in ordered.into_iter().enumerate() {
            if row.execution_index != execution_index
                || !text(&row.id, 96)
                || !ids.insert(&row.id)
                || row.shared_remaining_before != remaining
                || row.coordinates.len() > 128
                || row.priors.len() > 64
                || row.item_views.len() > 128
                || row.context_views.len() > 16
                || row
                    .item_views
                    .iter()
                    .chain(&row.context_views)
                    .any(|view| !text(view, 96))
            {
                return Err(bad("phase row ledger/roster"));
            }
            coordinates += row.coordinates.len();
            priors += row.priors.len();
            let used = row
                .charge
                .charged()
                .checked_add(row.projection_work)
                .ok_or(Error::TooLarge)?;
            remaining = remaining
                .checked_sub(used)
                .ok_or_else(|| bad("phase allowance overflow"))?;
            if let Some(limits) = &row.effective_limits {
                limits.validate().map_err(super::super::lib_error)?;
                if limits.max_parts > self.requested_limits.max_items.min(128)
                    || limits.max_bases > self.requested_limits.max_bases
                    || limits.max_findings > self.requested_limits.max_findings
                    || limits.max_comparisons > row.shared_remaining_before
                    || limits.max_comparisons > self.requested_limits.max_comparisons
                    || row.charge.charged() > limits.max_comparisons
                    || limits.max_report_bytes > self.requested_limits.max_phase_report_bytes
                {
                    return Err(bad("phase effective limits"));
                }
            } else if row.charge != Charge::NotRun {
                return Err(bad("unexecuted phase charge"));
            }
            let mut view_ids = BTreeSet::new();
            for coordinate in &row.coordinates {
                coordinate.validate()?;
                if !view_ids.insert(coordinate.view_id()) {
                    return Err(bad("duplicate coordinate view"));
                }
            }
            if row
                .item_views
                .iter()
                .chain(&row.context_views)
                .any(|view| !view_ids.contains(view.as_str()))
            {
                return Err(bad("view occurrence has no native coordinate"));
            }
            for prior in &row.priors {
                if prior.producer_index.is_some_and(|index| index >= 4)
                    || (prior.producer_index.is_none()
                        && (prior.verdict != PriorVerdict::Indeterminate
                            || prior.producer_review_id.is_some()))
                    || !text(&prior.requirement_id, 96)
                    || !text(&prior.consumer_item_id, 96)
                    || !text(&prior.message, 1024)
                    || prior
                        .producer_review_id
                        .as_ref()
                        .is_some_and(|id| !text(id, 96))
                {
                    return Err(bad("prior evidence shape"));
                }
            }
            match &row.state {
                DeclaredReviewState::Assessed(report) => {
                    let summary = self.profile_for(report)?;
                    let key = (
                        summary.profile_id.as_str(),
                        summary.profile_identity.as_str(),
                    );
                    used_profiles.insert(key);
                    report.validate_resolved(&report.context_revision, summary, &profiles[&key])?;
                    let phase = summary
                        .definition
                        .phases
                        .iter()
                        .find(|phase| phase.id == report.assessment.phase_id)
                        .ok_or_else(|| bad("retained phase definition missing"))?;
                    let expected_priors = phase
                        .prior_requirements
                        .iter()
                        .map(|requirement| {
                            report
                                .assessment
                                .input
                                .items
                                .iter()
                                .filter(|item| item.slot == requirement.consumer_slot)
                                .count()
                        })
                        .sum::<usize>();
                    if row.priors.len() != expected_priors {
                        return Err(bad("incomplete documentary prior roster"));
                    }
                    let mut prior_ids = BTreeSet::new();
                    for prior in &row.priors {
                        if !prior_ids.insert((&prior.requirement_id, &prior.consumer_item_id)) {
                            return Err(bad("duplicate documentary prior occurrence"));
                        }
                        self.producer_for(row, prior)?;
                    }
                    contexts = contexts
                        .checked_add(report.assessment.input.contexts.len())
                        .ok_or(Error::TooLarge)?;
                    items = items
                        .checked_add(report.assessment.input.items.len())
                        .ok_or(Error::TooLarge)?;
                    for source in &report.sources {
                        let pin = (&source.revision, source.source_length, source.topology);
                        if let Some(previous) = source_axes.insert(&source.id, pin) {
                            if previous != pin {
                                return Err(bad("same native axis has inconsistent pins"));
                            }
                        } else {
                            bases = bases
                                .checked_add(source.source_length)
                                .ok_or(Error::TooLarge)?;
                        }
                    }
                    findings = findings
                        .checked_add(report.assessment.findings.len())
                        .ok_or(Error::TooLarge)?;
                    if row.effective_limits.as_ref() != Some(&report.assessment.limits)
                        || row.charge
                            != (Charge::Observed {
                                comparisons: report.assessment.comparisons,
                            })
                    {
                        return Err(bad("phase report/charge association"));
                    }
                    if row.item_views.len() != report.assessment.input.items.len()
                        || row.context_views.len() != report.assessment.input.contexts.len()
                    {
                        return Err(bad("declared view occurrence roster"));
                    }
                    let axes = row
                        .coordinates
                        .iter()
                        .map(CoordinateBinding::axis_id)
                        .collect::<BTreeSet<_>>();
                    if axes.len() != report.sources.len() {
                        return Err(bad("canonical axis roster"));
                    }
                    for coordinate in &row.coordinates {
                        let source = report
                            .sources
                            .iter()
                            .find(|source| source.id == coordinate.axis_id())
                            .ok_or_else(|| bad("canonical axis absent"))?;
                        if source.revision != coordinate.view_revision()
                            || source.source_length != coordinate.source_length()
                            || source.topology != coordinate.topology()
                        {
                            return Err(bad("phase actual axis binding"));
                        }
                    }
                }
                DeclaredReviewState::Unavailable { reasons } => {
                    if !row.priors.is_empty()
                        || reasons.is_empty()
                        || reasons.len() > 128
                        || reasons.iter().any(|reason| {
                            !text(&reason.message, 4096)
                                || reason.view_index.is_some_and(|index| index >= 128)
                        })
                    {
                        return Err(bad("unavailable phase reasons"));
                    }
                }
            }
            if row.outcome != row.recompute_outcome() {
                return Err(bad("phase outcome disagrees with retained evidence"));
            }
        }
        if used_profiles.len() != self.profiles.len() {
            return Err(bad("profile table contains unused facts"));
        }
        if coordinates > 128
            || priors > 96
            || contexts > 192
            || items > self.requested_limits.max_items
            || bases > self.requested_limits.max_bases
            || findings > self.requested_limits.max_findings
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
    /// Resolve one retained documentary choice without hashing or physics.
    /// The caller still needs native receipt authority for an executable proof.
    pub fn producer_for<'a>(
        &'a self,
        row: &'a PhaseReview,
        prior: &PriorFinding,
    ) -> Result<Option<ResolvedProducer<'a>>, Error> {
        let DeclaredReviewState::Assessed(payload) = &row.state else {
            return Err(bad("unavailable row has no resolved producer metadata"));
        };
        let profile = self.profile_for(payload)?;
        let phase = profile
            .definition
            .phases
            .iter()
            .find(|phase| phase.id == payload.assessment.phase_id)
            .ok_or_else(|| bad("prior phase is absent from retained profile"))?;
        let requirement = phase
            .prior_requirements
            .iter()
            .find(|requirement| requirement.id == prior.requirement_id)
            .ok_or_else(|| bad("prior requirement is absent from retained phase"))?;
        if !payload
            .assessment
            .input
            .items
            .iter()
            .any(|item| item.id == prior.consumer_item_id && item.slot == requirement.consumer_slot)
        {
            return Err(bad("prior consumer differs from the required slot"));
        }
        match prior.producer_index {
            None if prior.verdict == PriorVerdict::Indeterminate
                && prior.producer_review_id.is_none() =>
            {
                Ok(None)
            }
            None => Err(bad("unselected prior cannot claim a producer verdict")),
            Some(index) => requirement
                .producers
                .get(index)
                .map(|reference| {
                    Some(reference.resolve(&profile.profile_id, &profile.profile_identity))
                })
                .ok_or_else(|| bad("retained selected producer index is outside the requirement")),
        }
    }
    pub fn validate_binding(
        &self,
        expected_plan: &str,
        declaration: &Declaration,
    ) -> Result<(), Error> {
        declaration.validate()?;
        self.validate_documentary()?;
        if self.maximum_review_bytes < minimum_review_bytes(declaration)? {
            return Err(bad("insufficient complete phase refusal reserve"));
        }
        if self.plan_revision != expected_plan
            || self.declaration_revision != declaration.revision()?
            || self.requested_limits != declaration.limits
            || self.reviews.len() != declaration.reviews.len()
        {
            return Err(bad("declared phase association"));
        }
        for (row, declared) in self.reviews.iter().zip(&declaration.reviews) {
            if row.id != declared.id {
                return Err(bad("phase row order"));
            }
            if !row.coordinates.is_empty() {
                if row.coordinates.len() != declared.views.len() {
                    return Err(bad("partial view roster"));
                }
                for (coordinate, view) in row.coordinates.iter().zip(&declared.views) {
                    coordinate.validate_view(view)?;
                }
            }
            if let DeclaredReviewState::Assessed(report) = &row.state {
                if report.assessment.profile_id != declared.profile.profile_id
                    || report.assessment.profile_identity != declared.profile.profile_identity
                    || report.assessment.phase_id != declared.phase_id
                {
                    return Err(bad("phase/profile changed"));
                }
                let resolved_item = |item: &DeclaredItem| {
                    let coordinate = row
                        .coordinates
                        .iter()
                        .find(|coordinate| coordinate.view_id() == item.view_id)
                        .ok_or_else(|| bad("item axis missing"))?;
                    Ok(Item {
                        id: item.id.clone(),
                        slot: item.slot.clone(),
                        axis_id: coordinate.axis_id().into(),
                        interval: item.interval.resolve(coordinate.source_length()),
                        reverse: item.reverse,
                        body_start: item.body_start,
                        body_end: item.body_end,
                    })
                };
                let expected = declared
                    .items
                    .iter()
                    .map(resolved_item)
                    .collect::<Result<Vec<_>, Error>>()?;
                if row.item_views
                    != declared
                        .items
                        .iter()
                        .map(|item| item.view_id.clone())
                        .collect::<Vec<_>>()
                    || report.assessment.input.items != expected
                {
                    return Err(bad("declared item geometry changed"));
                }
                let expected = declared
                    .contexts
                    .iter()
                    .map(|context| {
                        let coordinate = row
                            .coordinates
                            .iter()
                            .find(|coordinate| coordinate.view_id() == context.view_id)
                            .ok_or_else(|| bad("context axis missing"))?;
                        Ok(Context {
                            class_id: context.class_id.clone(),
                            axis_id: coordinate.axis_id().into(),
                            interval: context.interval.resolve(coordinate.source_length()),
                            reverse: context.reverse,
                            members: context.members.clone(),
                        })
                    })
                    .collect::<Result<Vec<_>, Error>>()?;
                if row.context_views
                    != declared
                        .contexts
                        .iter()
                        .map(|context| context.view_id.clone())
                        .collect::<Vec<_>>()
                    || report.assessment.input.contexts != expected
                {
                    return Err(bad("declared contexts changed"));
                }
                let phase = self
                    .profile_for(report)?
                    .definition
                    .phases
                    .iter()
                    .find(|phase| phase.id == declared.phase_id)
                    .ok_or_else(|| bad("phase definition missing"))?;
                let expected_priors = phase
                    .prior_requirements
                    .iter()
                    .map(|requirement| {
                        report
                            .assessment
                            .input
                            .items
                            .iter()
                            .filter(|item| item.slot == requirement.consumer_slot)
                            .count()
                    })
                    .sum::<usize>();
                if row.priors.len() != expected_priors {
                    return Err(bad("incomplete native prior roster"));
                }
                let mut prior_ids = BTreeSet::new();
                for prior in &row.priors {
                    let requirement = phase
                        .prior_requirements
                        .iter()
                        .find(|requirement| requirement.id == prior.requirement_id)
                        .ok_or_else(|| bad("unknown prior requirement"))?;
                    if !report.assessment.input.items.iter().any(|item| {
                        item.id == prior.consumer_item_id && item.slot == requirement.consumer_slot
                    }) || !prior_ids.insert((&prior.requirement_id, &prior.consumer_item_id))
                    {
                        return Err(bad("prior item/occurrence mismatch"));
                    }
                    let binding = declared.prior_bindings.iter().find(|binding| {
                        binding.requirement_id == prior.requirement_id
                            && binding.consumer_item_id == prior.consumer_item_id
                    });
                    if prior.producer_index != binding.map(|binding| binding.producer_index) {
                        return Err(bad("retained producer selection differs from the request"));
                    }
                    if let Some(binding) = binding {
                        let actual = self.producer_for(row, prior)?.ok_or_else(|| {
                            bad("explicit producer binding has no retained selection")
                        })?;
                        let matches = match &binding.producer {
                            ProducerBinding::Review { review_id } => declaration
                                .reviews
                                .iter()
                                .find(|review| review.id == *review_id)
                                .is_some_and(|review| {
                                    review.profile.profile_id == actual.profile_id
                                        && review.profile.profile_identity
                                            == actual.profile_identity
                                        && review.phase_id == actual.phase_id
                                }),
                            ProducerBinding::Retained {
                                profile,
                                phase_id,
                                output_context_id,
                                ..
                            } => {
                                profile.profile_id == actual.profile_id
                                    && profile.profile_identity == actual.profile_identity
                                    && phase_id == actual.phase_id
                                    && output_context_id == actual.output_context_id
                            }
                        };
                        if !matches {
                            return Err(bad(
                                "selected producer locator differs from its exact allowed path",
                            ));
                        }
                    }
                    if prior.verdict == PriorVerdict::Satisfied {
                        let binding = declared
                            .prior_bindings
                            .iter()
                            .find(|binding| {
                                binding.requirement_id == prior.requirement_id
                                    && binding.consumer_item_id == prior.consumer_item_id
                            })
                            .ok_or_else(|| bad("satisfied prior lacks explicit binding"))?;
                        if let ProducerBinding::Review { review_id } = &binding.producer {
                            if prior.producer_review_id.as_ref() != Some(review_id) {
                                return Err(bad("satisfied prior changed producer review"));
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn validate_native(
        &self,
        plan: &DesignPlan,
        native: &NativeContext<'_>,
    ) -> Result<(), Error> {
        let declaration = plan
            .standard
            .as_ref()
            .ok_or_else(|| bad("plan has no phase declaration"))?;
        self.validate_binding(&plan.revision(), declaration)?;
        let context = NativeContext::new(
            native.outcomes,
            native.tracked,
            self.maximum_review_bytes,
            native.resolver,
            native.retained_witnesses,
            None,
        );
        let fresh = assess_declared(
            plan,
            &mut DeclarationBudget::new(self.shared_remaining_before)?,
            &context,
        )?
        .review
        .ok_or_else(|| bad("fresh phase evidence absent"))?;
        if fresh.review_revision != self.review_revision {
            return Err(bad("same-execution native phase review changed"));
        }
        Ok(())
    }
    pub fn map_interval(
        &self,
        review_index: usize,
        item_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<MappedInterval>, Error> {
        let row = self
            .reviews
            .get(review_index)
            .ok_or_else(|| bad("review index"))?;
        let DeclaredReviewState::Assessed(report) = &row.state else {
            return Err(bad("phase axes unavailable"));
        };
        let item = report
            .assessment
            .input
            .items
            .get(item_index)
            .ok_or_else(|| bad("item index"))?;
        let coordinate = row
            .coordinates
            .iter()
            .find(|coordinate| {
                row.item_views
                    .get(item_index)
                    .is_some_and(|view| coordinate.view_id() == view)
            })
            .ok_or_else(|| bad("item coordinate missing"))?;
        coordinate.validate()?;
        check_source(report, coordinate)?;
        Ok(report
            .map_interval(item_index, start, end)?
            .into_iter()
            .map(|(start, end)| MappedInterval {
                review_index,
                item_index: Some(item_index),
                view_id: coordinate.view_id().into(),
                axis: coordinate.axis(),
                start,
                end,
                reverse: item.reverse,
            })
            .collect())
    }
    pub fn map_finding(
        &self,
        review_index: usize,
        finding_index: usize,
    ) -> Result<Vec<MappedInterval>, Error> {
        let row = self
            .reviews
            .get(review_index)
            .ok_or_else(|| bad("review index"))?;
        let DeclaredReviewState::Assessed(report) = &row.state else {
            return Err(bad("phase axes unavailable"));
        };
        let finding = report
            .assessment
            .findings
            .get(finding_index)
            .ok_or_else(|| bad("finding index"))?;
        let actual_item_index = finding.part_index.or_else(|| {
            if let collagene_assembly_standards::assessment::FindingKind::Rule {
                issue:
                    collagene_assembly_standards::rules::RuleIssue::MemberOrientation {
                        item_id, ..
                    },
                ..
            } = &finding.kind
            {
                report
                    .assessment
                    .input
                    .items
                    .iter()
                    .position(|item| item.id == *item_id)
            } else {
                None
            }
        });
        let view = if let Some(index) = actual_item_index {
            row.item_views.get(index)
        } else if let collagene_assembly_standards::assessment::FindingKind::Rule {
            rule_id, ..
        } = &finding.kind
        {
            let phase = self
                .profile_for(report)?
                .definition
                .phases
                .iter()
                .find(|phase| phase.id == report.assessment.phase_id)
                .ok_or_else(|| bad("finding phase"))?;
            let context = phase
                .rules
                .iter()
                .find(|rule| rule.id == *rule_id)
                .and_then(|rule| match &rule.predicate {
                    collagene_assembly_standards::rules::Predicate::Sites {
                        subject:
                            collagene_assembly_standards::rules::Subject::Context { context_id },
                        ..
                    }
                    | collagene_assembly_standards::rules::Predicate::ExactSequence {
                        subject:
                            collagene_assembly_standards::rules::Subject::Context { context_id },
                        ..
                    }
                    | collagene_assembly_standards::rules::Predicate::SequenceAt {
                        subject:
                            collagene_assembly_standards::rules::Subject::Context { context_id },
                        ..
                    }
                    | collagene_assembly_standards::rules::Predicate::ContextBounds {
                        context_id,
                        ..
                    } => Some(context_id),
                    _ => None,
                });
            context
                .and_then(|class| {
                    report
                        .assessment
                        .input
                        .contexts
                        .iter()
                        .position(|context| context.class_id == *class)
                })
                .and_then(|index| row.context_views.get(index))
        } else {
            None
        };
        report
            .map_finding(self.profile_for(report)?, finding_index)?
            .into_iter()
            .map(|span| {
                let coordinate = row
                    .coordinates
                    .iter()
                    .find(|coordinate| {
                        coordinate.axis_id() == span.axis_id
                            && view.is_some_and(|view| coordinate.view_id() == view)
                    })
                    .ok_or_else(|| bad("finding declared view occurrence"))?;
                coordinate.validate()?;
                check_source(report, coordinate)?;
                Ok(MappedInterval {
                    review_index,
                    item_index: actual_item_index,
                    view_id: coordinate.view_id().into(),
                    axis: coordinate.axis(),
                    start: span.start,
                    end: span.end,
                    reverse: span.reverse,
                })
            })
            .collect()
    }
    pub fn map_context_interval(
        &self,
        review_index: usize,
        context_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<MappedInterval>, Error> {
        let row = self
            .reviews
            .get(review_index)
            .ok_or_else(|| bad("review index"))?;
        let DeclaredReviewState::Assessed(report) = &row.state else {
            return Err(bad("phase axes unavailable"));
        };
        let context = report
            .assessment
            .input
            .contexts
            .get(context_index)
            .ok_or_else(|| bad("context index"))?;
        let coordinate = row
            .coordinates
            .iter()
            .find(|coordinate| {
                row.context_views
                    .get(context_index)
                    .is_some_and(|view| coordinate.view_id() == view)
            })
            .ok_or_else(|| bad("context coordinate missing"))?;
        coordinate.validate()?;
        check_source(report, coordinate)?;
        Ok(report
            .map_context_interval(context_index, start, end)?
            .into_iter()
            .map(|(start, end)| MappedInterval {
                review_index,
                item_index: None,
                view_id: coordinate.view_id().into(),
                axis: coordinate.axis(),
                start,
                end,
                reverse: context.reverse,
            })
            .collect())
    }
}

fn check_source(report: &AssessmentPayload, coordinate: &CoordinateBinding) -> Result<(), Error> {
    let source = report
        .sources
        .iter()
        .find(|source| source.id == coordinate.axis_id())
        .ok_or_else(|| bad("mapped native axis absent"))?;
    if source.revision != coordinate.view_revision()
        || source.source_length != coordinate.source_length()
        || source.topology != coordinate.topology()
    {
        return Err(bad("mapped native axis pins changed"));
    }
    Ok(())
}

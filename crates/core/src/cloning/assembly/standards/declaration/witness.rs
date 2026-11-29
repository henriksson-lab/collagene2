//! In-process capabilities emitted only by fresh assessment; never deserialized.
use super::*;
use crate::verification::ancestry::{
    OriginOccurrence, SnapshotToken, SourceHandle, SourceIdentity, TraceBudget,
};
use std::cell::RefCell;

pub(crate) struct NativeContext<'a> {
    pub(super) outcomes: &'a [StepOutcome],
    pub(super) tracked: &'a [Option<TrackedDuplex>],
    pub(super) maximum_review_bytes: usize,
    pub(super) resolver: Option<&'a dyn NativePriorResolver>,
    pub(super) retained_witnesses: &'a [NativePhaseWitness],
    pub(super) witness_budget: Option<&'a TraceBudget>,
    reference_bindings: RefCell<BTreeMap<usize, bool>>,
}
impl<'a> NativeContext<'a> {
    pub(crate) fn new(
        outcomes: &'a [StepOutcome],
        tracked: &'a [Option<TrackedDuplex>],
        maximum_review_bytes: usize,
        resolver: Option<&'a dyn NativePriorResolver>,
        retained_witnesses: &'a [NativePhaseWitness],
        witness_budget: Option<&'a TraceBudget>,
    ) -> Self {
        Self {
            outcomes,
            tracked,
            maximum_review_bytes: maximum_review_bytes.min(MAX_DECLARED_REVIEW_BYTES),
            resolver,
            retained_witnesses,
            witness_budget,
            reference_bindings: RefCell::new(BTreeMap::new()),
        }
    }
    fn reference_top_bound(&self, coordinate: &CoordinateBinding) -> bool {
        let CoordinateBinding::PreparedStrand { step_index, .. } = coordinate else {
            return true;
        };
        if let Some(bound) = self.reference_bindings.borrow().get(step_index) {
            return *bound;
        }
        let bound = self
            .outcomes
            .get(*step_index)
            .and_then(|outcome| outcome.product.as_ref())
            .zip(self.tracked.get(*step_index).and_then(Option::as_ref))
            .is_some_and(|(product, state)| {
                product.sequence == state.duplex.top && product.topology == state.duplex.topology
            });
        self.reference_bindings
            .borrow_mut()
            .insert(*step_index, bound);
        bound
    }
}
/// Root's native trace owner resolves an actual occurrence; absence of a
/// supported receipt is unknown, never a claim that matching letters were inherited.
pub(crate) trait NativePriorResolver {
    fn bind_source(&self, source: &SourceIdentity) -> Option<SnapshotToken>;
    fn project(
        &self,
        query: &PriorProjectionQuery,
        producer: &NativePhaseWitness,
        budget: &mut DeclarationBudget,
    ) -> Result<ProjectionProof, Error>;
}
#[derive(Debug)]
pub(crate) struct PriorProjectionQuery {
    pub consumer: SourceIdentity,
    pub coordinate: CoordinateBinding,
    pub item: Item,
    pub body_start: usize,
    pub body_length: usize,
    pub producer_locator: Option<Source>,
}
#[derive(Debug)]
pub(crate) struct ProjectionSegment {
    pub consumer_start: usize,
    pub producer_start: usize,
    pub length: usize,
    pub reverse: bool,
}
#[derive(Debug)]
pub(crate) struct ProjectionProof {
    pub exact_occurrence: bool,
    pub complete: bool,
    pub segments: Vec<ProjectionSegment>,
    pub introduced: Vec<(usize, usize)>,
}
/// This actual context passed all local predicates and private prerequisites in
/// this invocation. Cloning transport preserves its origin namespace explicitly.
#[derive(Debug, Clone)]
pub(crate) struct NativePhaseWitness {
    plan_revision: String,
    review_id: String,
    profile: ProfileRef,
    phase_id: String,
    context: Context,
    coordinate: CoordinateBinding,
    source: SourceIdentity,
    receipt: SnapshotToken,
    reference_top_bound: bool,
}
impl NativePhaseWitness {
    pub(crate) fn descriptor_bytes(&self) -> Result<usize, Error> {
        Self::descriptor_size(
            &self.plan_revision,
            &self.review_id,
            &self.profile,
            &self.phase_id,
            &self.context,
            &self.coordinate,
            &self.source,
        )
    }
    fn descriptor_size(
        plan_revision: &str,
        review_id: &str,
        profile: &ProfileRef,
        phase_id: &str,
        context: &Context,
        coordinate: &CoordinateBinding,
        source: &SourceIdentity,
    ) -> Result<usize, Error> {
        if source.scope.len() > 8 {
            return Err(Error::TooLarge);
        }
        coordinate.validate()?;
        if context.interval.length == 0
            || context.interval.start >= coordinate.source_length()
            || context.interval.length > coordinate.source_length()
            || (coordinate.topology() == Topology::Linear
                && context.interval.length > coordinate.source_length() - context.interval.start)
            || !text(&context.class_id, 96)
            || context.members.len() > 128
            || context.members.iter().any(|member| !text(member, 96))
        {
            return Err(bad("native witness context descriptor"));
        }
        let owned = assessment::measured(
            &(
                plan_revision,
                review_id,
                profile,
                phase_id,
                context,
                coordinate,
                &source.revision,
            ),
            256 * 1024,
        )?;
        let handle = match &source.source {
            SourceHandle::Plan(source) => assessment::measured(source, 1024)?,
            SourceHandle::Material(role) => assessment::measured(role, 1024)?,
            SourceHandle::MaterialProduct => 1,
            SourceHandle::ReferenceEvent(event) => assessment::measured(event, 4096)?,
            SourceHandle::ReferenceProduct { action_index } => std::mem::size_of_val(action_index),
            SourceHandle::TopoRole(role) => assessment::measured(role, 4096)?,
        };
        std::mem::size_of::<Self>()
            .checked_add(owned)
            .and_then(|bytes| bytes.checked_add(handle))
            .and_then(|bytes| {
                bytes.checked_add(source.scope.len() * std::mem::size_of::<OriginOccurrence>())
            })
            .and_then(|bytes| {
                bytes.checked_add(coordinate.roots().len() * std::mem::size_of::<InputAnchor>())
            })
            .and_then(|bytes| {
                bytes.checked_add(context.members.len() * std::mem::size_of::<String>())
            })
            .ok_or(Error::TooLarge)
    }
    pub(crate) fn receipt(&self) -> SnapshotToken {
        self.receipt
    }
    pub(crate) fn remap_receipt(&mut self, receipt: SnapshotToken) {
        self.receipt = receipt;
    }
    pub(crate) fn reference_top_bound(&self) -> bool {
        self.reference_top_bound
    }
    pub(crate) fn plan_revision(&self) -> &str {
        &self.plan_revision
    }
    pub(crate) fn review_id(&self) -> &str {
        &self.review_id
    }
    pub(crate) fn profile(&self) -> &ProfileRef {
        &self.profile
    }
    pub(crate) fn phase_id(&self) -> &str {
        &self.phase_id
    }
    pub(crate) fn context(&self) -> &Context {
        &self.context
    }
    pub(crate) fn coordinate(&self) -> &CoordinateBinding {
        &self.coordinate
    }
    pub(crate) fn source(&self) -> &SourceIdentity {
        &self.source
    }
    /// Called by the same native trace import that assigns the actual retained
    /// origin occurrence. No report hash/content join selects an occurrence.
    pub(crate) fn prepend_scope(&mut self, occurrence: OriginOccurrence) -> Result<(), Error> {
        if self.source.scope.len() >= 8 {
            return Err(Error::TooLarge);
        }
        self.source.scope.insert(0, occurrence);
        Ok(())
    }
    pub(super) fn issue(
        plan_revision: &str,
        declaration: &ReviewDeclaration,
        context: &Context,
        coordinate: &CoordinateBinding,
        native: &NativeContext<'_>,
    ) -> Result<Option<Self>, Error> {
        let source = identity(coordinate);
        let Some(receipt) = native
            .resolver
            .and_then(|resolver| resolver.bind_source(&source))
        else {
            return Ok(None);
        };
        let Some(budget) = native.witness_budget else {
            return Ok(None);
        };
        // Every descriptor/heap reservation is admitted while borrowed, before
        // cloning roots, context members or source strings into the capability.
        let bytes = Self::descriptor_size(
            plan_revision,
            &declaration.id,
            &declaration.profile,
            &declaration.phase_id,
            context,
            coordinate,
            &source,
        )?;
        budget.retain_phase_witness(bytes)?;
        let reference_top_bound = native.reference_top_bound(coordinate);
        Ok(Some(Self {
            plan_revision: plan_revision.into(),
            review_id: declaration.id.clone(),
            profile: declaration.profile.clone(),
            phase_id: declaration.phase_id.clone(),
            context: context.clone(),
            coordinate: coordinate.clone(),
            source,
            receipt,
            reference_top_bound,
        }))
    }
}
pub(super) fn identity(coordinate: &CoordinateBinding) -> SourceIdentity {
    SourceIdentity {
        scope: Vec::new(),
        source: SourceHandle::Plan(coordinate.native_source()),
        revision: match coordinate {
            CoordinateBinding::OriginalReference {
                source_revision, ..
            } => source_revision.clone(),
            CoordinateBinding::PreparedStrand {
                product_revision, ..
            } => product_revision.clone(),
        },
    }
}
pub(crate) struct DeclaredAssessment {
    pub review: Option<DeclaredReview>,
    pub witnesses: Vec<NativePhaseWitness>,
}
impl ProjectionProof {
    pub(super) fn satisfies(
        &self,
        query: &PriorProjectionQuery,
        producer: &NativePhaseWitness,
        policy: &PriorUse,
    ) -> Result<Option<bool>, Error> {
        if self.segments.len() > 4096 || self.introduced.len() > 4096 {
            return Err(Error::TooLarge);
        }
        if !self.complete {
            return Ok(None);
        }
        let mut intervals = Vec::with_capacity(self.segments.len() + self.introduced.len());
        for segment in &self.segments {
            let end = segment
                .consumer_start
                .checked_add(segment.length)
                .ok_or(Error::TooLarge)?;
            let producer_end = segment
                .producer_start
                .checked_add(segment.length)
                .ok_or(Error::TooLarge)?;
            if segment.length == 0
                || end > query.body_length
                || producer_end > producer.context.interval.length
            {
                return Err(bad("native projection extent"));
            }
            intervals.push((segment.consumer_start, end));
        }
        for &(start, end) in &self.introduced {
            if start >= end || end > query.body_length {
                return Err(bad("introduced body extent"));
            }
            intervals.push((start, end));
        }
        intervals.sort_unstable();
        let mut covered = 0;
        for (start, end) in intervals {
            if start != covered {
                return Ok(Some(false));
            }
            covered = end;
        }
        if covered != query.body_length {
            return Ok(Some(false));
        }
        match policy {
            PriorUse::ExactSourceOccurrence => Ok(Some(
                self.exact_occurrence
                    && self.introduced.is_empty()
                    && self.segments.len() == 1
                    && self.segments[0].producer_start == 0
                    && self.segments[0].length == producer.context.interval.length
                    && !self.segments[0].reverse,
            )),
            PriorUse::CompleteBodyProjection {
                allow_introduced_calls,
            } => {
                if (!allow_introduced_calls && !self.introduced.is_empty())
                    || self.segments.is_empty()
                {
                    return Ok(Some(false));
                }
                // A substring somewhere in a reviewed vector cannot inherit the
                // whole output-context claim. Preserve every producer context
                // call exactly once, in one coherent orientation/order.
                let mut mapped = self.segments.iter().collect::<Vec<_>>();
                mapped.sort_by_key(|segment| segment.consumer_start);
                let reverse = mapped[0].reverse;
                let n = producer.context.interval.length;
                let circular = producer.coordinate.topology() == Topology::Circular
                    && n == producer.coordinate.source_length();
                let initial = if reverse {
                    mapped[0]
                        .producer_start
                        .checked_add(mapped[0].length)
                        .ok_or(Error::TooLarge)?
                } else {
                    mapped[0].producer_start
                };
                if !circular && initial != if reverse { n } else { 0 } {
                    return Ok(Some(false));
                }
                let mut expected = initial;
                let mut total = 0usize;
                for segment in mapped {
                    if segment.reverse != reverse {
                        return Ok(Some(false));
                    }
                    total = total.checked_add(segment.length).ok_or(Error::TooLarge)?;
                    if reverse {
                        if circular && expected == 0 {
                            expected = n;
                        }
                        if segment.producer_start.checked_add(segment.length) != Some(expected) {
                            return Ok(Some(false));
                        }
                        expected = segment.producer_start;
                    } else {
                        if circular && expected == n {
                            expected = 0;
                        }
                        if segment.producer_start != expected {
                            return Ok(Some(false));
                        }
                        expected = expected
                            .checked_add(segment.length)
                            .ok_or(Error::TooLarge)?;
                    }
                }
                if total != n
                    || if circular {
                        expected % n != initial % n
                    } else {
                        expected != if reverse { 0 } else { n }
                    }
                {
                    return Ok(Some(false));
                }
                Ok(Some(true))
            }
        }
    }
}

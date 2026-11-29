//! Same-invocation phase proofs over the existing native receipt graph.
//! No alignment, content-based source selection, report restoration or replay.
use crate::{
    chemistry::{Strand, tracked_duplex::TrackedDuplex},
    cloning::assembly::standards::declaration::{
        CoordinateBinding, DeclarationBudget, NativePhaseWitness, NativePriorResolver, PartAxis,
        PriorProjectionQuery, ProjectionProof, ProjectionSegment,
    },
    planning::plan::Source,
    verification::{
        ancestry::{
            LookupSession, LookupStop, OriginBinding, ReconstructionTrace, SnapshotToken,
            SourceHandle, SourceIdentity,
        },
        evidence::StepOutcome,
    },
};
use collagene_model::{Error, Topology};
use std::{cell::RefCell, collections::BTreeMap, sync::Arc};

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum LocalSource {
    Input(String),
    Step(usize),
}
fn local(source: &Source) -> LocalSource {
    match source {
        Source::Input(id) => LocalSource::Input(id.clone()),
        Source::Step(index) => LocalSource::Step(*index),
    }
}
fn bad(message: &str) -> Error {
    Error::Unsupported(format!("native phase correspondence: {message}"))
}
fn unknown() -> ProjectionProof {
    ProjectionProof {
        exact_occurrence: false,
        complete: false,
        segments: vec![],
        introduced: vec![],
    }
}
fn same_identity(left: &SourceIdentity, right: &SourceIdentity) -> bool {
    left.source == right.source
        && left.revision == right.revision
        && left.scope.len() == right.scope.len()
        && left.scope.iter().zip(&right.scope).all(|(a, b)| {
            a.step_index == b.step_index
                && a.occurrence == b.occurrence
                && Arc::ptr_eq(&a.binding, &b.binding)
        })
}

pub(crate) struct PriorResolver<'a> {
    trace: &'a ReconstructionTrace,
    outcomes: &'a [StepOutcome],
    tracked: &'a [Option<TrackedDuplex>],
    sources: BTreeMap<LocalSource, Option<SnapshotToken>>,
    lookup: RefCell<LookupSession<'a>>,
    reference_bindings: RefCell<BTreeMap<usize, bool>>,
}
impl<'a> PriorResolver<'a> {
    pub(crate) fn new(
        trace: &'a ReconstructionTrace,
        outcomes: &'a [StepOutcome],
        tracked: &'a [Option<TrackedDuplex>],
    ) -> Self {
        let mut sources = BTreeMap::new();
        for (token, identity) in trace.sources() {
            if !identity.scope.is_empty() {
                continue;
            }
            let SourceHandle::Plan(source) = &identity.source else {
                continue;
            };
            sources
                .entry(local(source))
                .and_modify(|token| *token = None)
                .or_insert(Some(token));
        }
        Self {
            trace,
            outcomes,
            tracked,
            sources,
            lookup: RefCell::new(trace.lookup_session()),
            reference_bindings: RefCell::new(BTreeMap::new()),
        }
    }
    fn token(&self, source: &Source) -> Option<SnapshotToken> {
        self.sources.get(&local(source)).copied().flatten()
    }
    fn reference_bound(
        &self,
        coordinate: &CoordinateBinding,
        budget: &mut DeclarationBudget,
    ) -> Result<bool, Error> {
        let CoordinateBinding::PreparedStrand { step_index, .. } = coordinate else {
            return Ok(true);
        };
        if let Some(bound) = self.reference_bindings.borrow().get(step_index) {
            return Ok(*bound);
        }
        let bound = match (
            self.outcomes
                .get(*step_index)
                .and_then(|step| step.product.as_ref()),
            self.tracked.get(*step_index).and_then(Option::as_ref),
        ) {
            (Some(product), Some(state)) => {
                budget.charge_projection_work(state.duplex.top.len())?;
                product.sequence == state.duplex.top && product.topology == state.duplex.topology
            }
            _ => false,
        };
        self.reference_bindings
            .borrow_mut()
            .insert(*step_index, bound);
        Ok(bound)
    }
    fn axis_position(query: &PriorProjectionQuery, index: usize) -> Result<usize, Error> {
        let item = &query.item;
        let length = query.coordinate.source_length();
        let body_end = query
            .body_start
            .checked_add(query.body_length)
            .ok_or(Error::TooLarge)?;
        if length == 0
            || item.interval.length == 0
            || item.interval.length > length
            || item.interval.start >= length
            || query.body_start != item.body_start
            || body_end != item.body_end
            || body_end > item.interval.length
            || index >= query.body_length
            || (query.coordinate.topology() == Topology::Linear
                && item.interval.length > length - item.interval.start)
        {
            return Err(bad(
                "consumer body extent differs from its actual stored axis",
            ));
        }
        let position = query.body_start.checked_add(index).ok_or(Error::TooLarge)?;
        let offset = if item.reverse {
            item.interval.length - 1 - position
        } else {
            position
        };
        Ok(item
            .interval
            .start
            .checked_add(offset)
            .ok_or(Error::TooLarge)?
            % length)
    }
    /// Bottom calls use actual stored Bottom length and signed placement, not
    /// the reference/Top length. Unpaired extensions have no reference receipt.
    fn reference_position(coordinate: &CoordinateBinding, position: usize) -> Option<usize> {
        if position >= coordinate.source_length() {
            return None;
        }
        match coordinate {
            CoordinateBinding::OriginalReference { .. }
            | CoordinateBinding::PreparedStrand {
                strand: Strand::Top,
                ..
            } => Some(position),
            CoordinateBinding::PreparedStrand { geometry, .. } => {
                let offset = geometry
                    .bottom_length
                    .checked_sub(position.checked_add(1)?)?;
                let top = geometry
                    .bottom_start
                    .checked_add(i64::try_from(offset).ok()?)?;
                let top = usize::try_from(top).ok()?;
                (top < geometry.top_length).then_some(top)
            }
        }
    }
    fn stored_position(coordinate: &CoordinateBinding, reference: usize) -> Option<usize> {
        match coordinate {
            CoordinateBinding::OriginalReference { source_length, .. } => {
                (reference < *source_length).then_some(reference)
            }
            CoordinateBinding::PreparedStrand {
                strand: Strand::Top,
                source_length,
                ..
            } => (reference < *source_length).then_some(reference),
            CoordinateBinding::PreparedStrand { geometry, .. } => {
                if reference >= geometry.top_length {
                    return None;
                }
                let offset = i64::try_from(reference)
                    .ok()?
                    .checked_sub(geometry.bottom_start)?;
                let offset = usize::try_from(offset).ok()?;
                geometry.bottom_length.checked_sub(offset.checked_add(1)?)
            }
        }
    }
    fn context_position(producer: &NativePhaseWitness, position: usize) -> Option<usize> {
        let context = producer.context();
        let length = producer.coordinate().source_length();
        if length == 0
            || position >= length
            || context.interval.start >= length
            || context.interval.length == 0
            || context.interval.length > length
        {
            return None;
        }
        let local = if position >= context.interval.start {
            position - context.interval.start
        } else {
            length - (context.interval.start - position)
        };
        if local >= context.interval.length {
            return None;
        }
        Some(if context.reverse {
            context.interval.length - 1 - local
        } else {
            local
        })
    }
    fn direct_alias(
        &self,
        query: &PriorProjectionQuery,
        consumer: SnapshotToken,
        producer: &NativePhaseWitness,
        budget: &mut DeclarationBudget,
    ) -> Result<bool, Error> {
        if query.coordinate.axis() != producer.coordinate().axis() {
            return Ok(false);
        }
        if consumer == producer.receipt() {
            // Even the same native snapshot must honor an explicit producer
            // locator; identical consumer/producer tokens cannot authorize a
            // different source requested by the declaration.
            return Ok(query
                .producer_locator
                .as_ref()
                .is_none_or(|source| self.token(source) == Some(consumer)));
        }
        let Some(Source::Step(step)) = &query.producer_locator else {
            return Ok(false);
        };
        if !matches!(&query.consumer.source, SourceHandle::Plan(Source::Step(actual)) if actual == step)
        {
            return Ok(false);
        }
        let scope = &producer.source().scope;
        if !query.consumer.scope.is_empty() || scope.len() != 1 || scope[0].step_index != *step {
            return Ok(false);
        }
        let SourceHandle::Plan(Source::Step(selected)) = &producer.source().source else {
            return Ok(false);
        };
        let OriginBinding::Run { selection, .. } = scope[0].binding.as_ref() else {
            return Ok(false);
        };
        if selection.step_index != *selected {
            return Ok(false);
        }
        let same_state = match (&query.coordinate, producer.coordinate()) {
            (
                CoordinateBinding::PreparedStrand {
                    state_revision: a,
                    strand: sa,
                    ..
                },
                CoordinateBinding::PreparedStrand {
                    state_revision: b,
                    strand: sb,
                    ..
                },
            ) => a == b && sa == sb,
            _ => false,
        };
        if !same_state {
            return Ok(false);
        }
        self.trace.unchanged_presentation_alias(
            consumer,
            producer.receipt(),
            &selection.event,
            |amount| budget.charge_projection_work(amount),
        )
    }
    fn push_mapping(
        proof: &mut ProjectionProof,
        consumer: usize,
        producer: usize,
        reverse: bool,
    ) -> Result<(), Error> {
        if let Some(last) = proof.segments.last_mut() {
            let consecutive = if reverse {
                producer.checked_add(1) == Some(last.producer_start)
            } else {
                last.producer_start.checked_add(last.length) == Some(producer)
            };
            if last.reverse == reverse
                && last.consumer_start.checked_add(last.length) == Some(consumer)
                && consecutive
            {
                if reverse {
                    last.producer_start = producer;
                }
                last.length = last.length.checked_add(1).ok_or(Error::TooLarge)?;
                return Ok(());
            }
        }
        if proof.segments.len() + proof.introduced.len() >= 4096 {
            return Err(Error::TooLarge);
        }
        proof.segments.push(ProjectionSegment {
            consumer_start: consumer,
            producer_start: producer,
            length: 1,
            reverse,
        });
        Ok(())
    }
    fn push_introduction(proof: &mut ProjectionProof, index: usize) -> Result<(), Error> {
        if let Some(last) = proof.introduced.last_mut() {
            if last.1 == index {
                last.1 = index.checked_add(1).ok_or(Error::TooLarge)?;
                return Ok(());
            }
        }
        if proof.segments.len() + proof.introduced.len() >= 4096 {
            return Err(Error::TooLarge);
        }
        proof
            .introduced
            .push((index, index.checked_add(1).ok_or(Error::TooLarge)?));
        Ok(())
    }
}
impl NativePriorResolver for PriorResolver<'_> {
    fn bind_source(&self, source: &SourceIdentity) -> Option<SnapshotToken> {
        if !source.scope.is_empty() {
            return None;
        }
        let SourceHandle::Plan(handle) = &source.source else {
            return None;
        };
        let token = self.token(handle)?;
        same_identity(self.trace.snapshot_source(token)?, source).then_some(token)
    }
    fn project(
        &self,
        query: &PriorProjectionQuery,
        producer: &NativePhaseWitness,
        budget: &mut DeclarationBudget,
    ) -> Result<ProjectionProof, Error> {
        let Some(consumer) = self.bind_source(&query.consumer) else {
            return Ok(unknown());
        };
        let Some(source) = self.trace.snapshot_source(producer.receipt()) else {
            return Ok(unknown());
        };
        if !same_identity(source, producer.source()) {
            return Ok(unknown());
        }
        let locator = match &query.producer_locator {
            Some(source) => match self.token(source) {
                Some(token) => Some(token),
                None => return Ok(unknown()),
            },
            None => None,
        };
        let direct = self.direct_alias(query, consumer, producer, budget)?;
        let mut proof = ProjectionProof {
            exact_occurrence: direct,
            complete: true,
            segments: vec![],
            introduced: vec![],
        };
        if query.body_length == 0 || query.body_length > 2_000_000 {
            return Err(Error::TooLarge);
        }
        if direct {
            for index in 0..query.body_length {
                budget.charge_projection_work(1)?;
                let position = Self::axis_position(query, index)?;
                let Some(position) = Self::context_position(producer, position) else {
                    continue;
                };
                Self::push_mapping(
                    &mut proof,
                    index,
                    position,
                    query.item.reverse ^ producer.context().reverse,
                )?;
            }
            return Ok(proof);
        }
        if !producer.reference_top_bound() || !self.reference_bound(&query.coordinate, budget)? {
            return Ok(unknown());
        }
        let Some(consumer_length) = self.trace.snapshot_length(consumer) else {
            return Ok(unknown());
        };
        let Some(producer_length) = self.trace.snapshot_length(producer.receipt()) else {
            return Ok(unknown());
        };
        let expected_length = |coordinate: &CoordinateBinding| match coordinate {
            CoordinateBinding::OriginalReference { source_length, .. } => *source_length,
            CoordinateBinding::PreparedStrand { geometry, .. } => geometry.top_length,
        };
        if consumer_length != expected_length(&query.coordinate)
            || producer_length != expected_length(producer.coordinate())
        {
            return Ok(unknown());
        }
        for index in 0..query.body_length {
            budget.charge_projection_work(1)?;
            let axis_position = Self::axis_position(query, index)?;
            let Some(reference) = Self::reference_position(&query.coordinate, axis_position) else {
                return Ok(unknown());
            };
            let evidence = {
                let mut lookup = self.lookup.borrow_mut();
                lookup.restrict_remaining(budget.remaining());
                let before = lookup.remaining();
                let evidence = lookup.at_snapshot(
                    consumer,
                    reference,
                    Some(LookupStop::Snapshot(producer.receipt())),
                );
                let used = before - lookup.remaining();
                budget.charge_projection_work(used)?;
                evidence?
            };
            if !evidence.complete {
                return Ok(unknown());
            }
            if !evidence.introductions.is_empty() {
                if !evidence.origins.is_empty() {
                    return Ok(unknown());
                }
                Self::push_introduction(&mut proof, index)?;
                proof.exact_occurrence = false;
                continue;
            }
            if evidence.origins.is_empty() {
                return Ok(unknown());
            }
            let mut agreed = None;
            let mut foreign = false;
            let mut changed = false;
            for origin in &evidence.origins {
                if !std::ptr::eq(origin.source, source) {
                    foreign = true;
                    continue;
                }
                if let Some(locator) = locator {
                    if consumer != locator
                        && !origin.path.iter().any(|hop| {
                            hop.source_snapshot == locator || hop.destination_snapshot == locator
                        })
                    {
                        foreign = true;
                        continue;
                    }
                }
                if !origin.changes.is_empty() {
                    changed = true;
                    continue;
                }
                let Some(stored) = Self::stored_position(producer.coordinate(), origin.position)
                else {
                    return Ok(unknown());
                };
                let Some(position) = Self::context_position(producer, stored) else {
                    foreign = true;
                    continue;
                };
                let reverse = query.item.reverse
                    ^ (query.coordinate.axis() == PartAxis::PreparedBottom)
                    ^ origin.reverse
                    ^ (producer.coordinate().axis() == PartAxis::PreparedBottom)
                    ^ producer.context().reverse;
                match agreed {
                    None => agreed = Some((position, reverse)),
                    Some(value) if value == (position, reverse) => {}
                    _ => return Ok(unknown()),
                }
            }
            if foreign && evidence.origins.len() > 1 {
                return Ok(unknown());
            }
            if changed {
                if foreign || agreed.is_some() {
                    return Ok(unknown());
                }
                Self::push_introduction(&mut proof, index)?;
            } else if let Some((position, reverse)) = agreed {
                Self::push_mapping(&mut proof, index, position, reverse)?;
            }
            // An exhaustive different-origin call remains an uncovered body gap,
            // a definite failed transfer predicate rather than invented synthesis.
        }
        Ok(proof)
    }
}

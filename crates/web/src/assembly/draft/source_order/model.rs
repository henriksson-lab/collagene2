//! One source-capture and assignment lifecycle, never material reconstruction.
use crate::{
    assembly::draft::{
        assembly_role_ids::Role,
        model::{CapturedSource, Draft, Slot},
    },
    cloning::preparation::cloning_methods_model::{Mode, OverlapInput, OverlapPreparation},
    sources::identity::SourceInfo,
};
use collagene_core::{documents::history::DocumentHistory, planning::combinatorial::MAX_BINS};
use collagene_model::{Alphabet, Molecule};
use std::sync::Arc;

/// Borrowed admission at the actual history owner precedes every source copy.
pub(crate) struct CaptureRequest {
    pub sources: Vec<SourceInfo>,
    pub retained: Vec<Arc<CapturedSource>>,
}
impl CaptureRequest {
    pub(crate) fn capture(
        self,
        documents: &[DocumentHistory],
    ) -> Result<Vec<Arc<CapturedSource>>, String> {
        if self.sources.is_empty()
            || self.sources.len() > MAX_BINS
            || self.retained.len() > MAX_BINS * 2
        {
            return Err("Choose a bounded nonempty source collection.".into());
        }
        let requested = self
            .sources
            .iter()
            .map(|source| {
                let document = documents
                    .iter()
                    .find(|document| document.id == source.binding.document_id)
                    .ok_or("A selected source document is no longer retained.")?;
                let molecule = document
                    .revision_molecule_ref(&source.binding.event_id)
                    .map_err(|e| e.to_string())?;
                Ok(molecule)
            })
            .collect::<Result<Vec<_>, String>>()?;
        let mut all = self
            .retained
            .iter()
            .map(|source| &source.molecule)
            .collect::<Vec<_>>();
        all.extend(requested.iter().copied());
        admit_models(&all)?;
        collagene_core::encoding::bounded_json::preflight(&(&self.sources, &all), 32 << 20)
            .map_err(|e| e.to_string())?;
        for (source, molecule) in self.sources.iter().zip(&requested) {
            if molecule.revision() != source.binding.revision
                || molecule.name != source.name
                || molecule.sequence.len() != source.length
                || molecule.sequence.alphabet() != source.alphabet
                || molecule.topology != source.topology
                || source.alphabet != Alphabet::Dna
                || source.length == 0
            {
                return Err("A selected source event or its sequence details changed.".into());
            }
        }
        Ok(self
            .sources
            .into_iter()
            .zip(requested)
            .map(|(source, molecule)| {
                Arc::new(CapturedSource {
                    source,
                    molecule: molecule.clone(),
                })
            })
            .collect())
    }
}
fn admit_models(models: &[&Molecule]) -> Result<(), String> {
    // Same aggregate model and base policy as Draft::validate.
    collagene_model::bounds::model_preflight(models).map_err(|e| e.to_string())?;
    collagene_model::bounds::native_frame_preflight(models.iter().copied(), 32 << 20)
        .map_err(|e| e.to_string())?;
    models.iter().try_fold(0usize, |sum, model| {
        sum.checked_add(model.sequence.len())
            .filter(|sum| *sum <= 8 << 20)
            .ok_or("Assembly pinned source bases exceed8MiB")
    })?;
    Ok(())
}
impl Draft {
    /// Models which survive an explicit primary-source replacement; bottom-only
    /// replacement retains its actual top source. No source is reconstructed.
    pub(crate) fn source_capture_request(
        &self,
        sources: Vec<SourceInfo>,
        replace: Option<(usize, bool)>,
    ) -> Result<CaptureRequest, String> {
        self.validate()?;
        if self.alternatives.is_some() {
            return Err("Edit library source choices through their existing controls.".into());
        }
        if replace.is_some_and(|(index, _)| index >= self.slots.len()) {
            return Err("Choose a source row.".into());
        }
        let mut retained = Vec::new();
        for (index, slot) in self.slots.iter().enumerate() {
            if replace != Some((index, false)) {
                retained.extend(slot.captured.iter().cloned());
            }
            if replace.is_none_or(|(removed, _)| removed != index) {
                retained.extend(slot.anneal_bottom.iter().cloned());
            }
        }
        Ok(CaptureRequest { sources, retained })
    }
    fn assign_reference(
        &mut self,
        index: usize,
        capture: Arc<CapturedSource>,
        start: usize,
        end: usize,
    ) -> Result<(), String> {
        if index >= self.slots.len()
            || capture.source.alphabet != Alphabet::Dna
            || start >= end
            || end
                .checked_sub(start)
                .is_none_or(|length| length > capture.source.length)
            || start >= capture.source.length
            || end > capture.source.length.saturating_mul(2)
        {
            return Err("Choose a nonempty source interval within one source turn.".into());
        }
        self.clear_slot_substitutions(index)?;
        let reverse = self.methods.rows[index].reverse;
        self.slots[index].captured = Some(capture);
        self.slots[index].material_origin = None;
        self.slots[index].anneal_bottom = None;
        self.slots[index].digest_geometry = None;
        self.slots[index].selector =
            collagene_core::cloning::assembly::intent::Selector::ReferenceRange {
                start,
                end,
                reverse,
            };
        self.methods.rows[index] = OverlapInput {
            preparation: OverlapPreparation::ExactPcr,
            reverse,
            ..Default::default()
        };
        self.junction_edits.clear();
        Ok(())
    }
    pub(crate) fn with_reference_source(
        &self,
        index: usize,
        capture: Arc<CapturedSource>,
        start: usize,
        end: usize,
    ) -> Result<Self, String> {
        self.validate()?;
        if self.alternatives.is_some() {
            return Err("Edit source choices through the library controls.".into());
        }
        let mut models = self
            .slots
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != index)
            .flat_map(|(_, slot)| [slot.captured.as_ref(), slot.anneal_bottom.as_ref()])
            .flatten()
            .map(|source| &source.molecule)
            .collect::<Vec<_>>();
        models.push(&capture.molecule);
        admit_models(&models)?;
        let mut next = self.clone();
        next.assign_reference(index, capture, start, end)?;
        next.sync_rows();
        next.validate()?;
        Ok(next)
    }
    fn append_empty(&mut self) -> Result<(), String> {
        let roles = self.methods.role_ids(self.slots.len())?;
        let suffix = (1..=1000)
            .find(|suffix| {
                !roles.iter().any(|role| {
                    role.input_id == format!("source-{suffix}")
                        || role.role == format!("fragment-{suffix}")
                })
            })
            .ok_or("No unused fragment identity is available.")?;
        let mut roles = roles;
        roles.push(Role {
            input_id: format!("source-{suffix}"),
            role: format!("fragment-{suffix}"),
        });
        self.methods.source_roles = Some(roles);
        self.methods.rows.push(OverlapInput {
            preparation: OverlapPreparation::ExactPcr,
            ..Default::default()
        });
        if let Some(pool) = &mut self.methods.golden_gate_pool {
            pool.choices.resize(self.methods.rows.len(), 0);
            pool.candidate = None;
        }
        self.slots
            .push(Slot::empty(&format!("Fragment {}", self.slots.len() + 1)));
        Ok(())
    }
    pub(crate) fn appended_source_slots(&self, count: usize) -> Result<Self, String> {
        self.validate()?;
        if count == 0
            || self.alternatives.is_some()
            || self.methods.mode == Mode::Tailing
            || self
                .slots
                .len()
                .checked_add(count)
                .is_none_or(|total| total > MAX_BINS)
        {
            return Err("No additional source rows are available for this construct.".into());
        }
        let mut next = self.clone();
        for _ in 0..count {
            next.append_empty()?;
        }
        next.active_slot = next.slots.len() - 1;
        next.junction_edits.clear();
        next.sync_rows();
        next.validate()?;
        Ok(next)
    }
    pub(crate) fn moved_source(&self, from: usize, to: usize) -> Result<Self, String> {
        self.validate()?;
        if self
            .methods
            .golden_gate_pool
            .as_ref()
            .is_some_and(|pool| !pool.choices.is_empty() && pool.choices.len() != self.slots.len())
        {
            return Err("Reaction source choices differ from the row roster; repair them before reordering.".into());
        }
        if self.alternatives.is_some() || from >= self.slots.len() || to >= self.slots.len() {
            return Err("Choose rows in an ordinary draft to reorder.".into());
        }
        if from == to {
            return Ok(self.clone());
        }
        let mut next = self.clone();
        next.methods.source_roles = Some(next.methods.role_ids(next.slots.len())?);
        let mut at = from;
        while at != to {
            let other = if at < to { at + 1 } else { at - 1 };
            next.slots.swap(at, other);
            next.methods.swap_rows(at, other);
            at = other;
        }
        next.active_slot = to;
        next.junction_edits.clear();
        next.sync_rows();
        next.validate()?;
        Ok(next)
    }
    fn empty_default(&self, index: usize) -> bool {
        let Some(slot) = self.slots.get(index) else {
            return false;
        };
        let Some(row) = self.methods.rows.get(index) else {
            return false;
        };
        let expected = OverlapInput {
            document: index,
            preparation: OverlapPreparation::ExactPcr,
            ..Default::default()
        };
        slot.same_source_geometry(&Slot::empty(&slot.label))
            && row == &expected
            && self
                .methods
                .role_ids(self.slots.len())
                .ok()
                .and_then(|roles| roles.get(index).cloned())
                .is_some_and(|role| {
                    !self.substitutions.iter().any(|edit| edit.role == role.role)
                        && !self.edits.iter().any(|edit| edit.role == role.role)
                })
    }
    pub(crate) fn bulk_source_targets(&self, count: usize) -> Result<Vec<usize>, String> {
        self.validate()?;
        if count == 0
            || count > MAX_BINS
            || self.alternatives.is_some()
            || self.methods.mode == Mode::Tailing
        {
            return Err("Bulk assignment requires an ordinary multi-source draft.".into());
        }
        let mut targets = (0..self.slots.len())
            .filter(|index| self.empty_default(*index))
            .take(count)
            .collect::<Vec<_>>();
        let append = count - targets.len();
        if self
            .slots
            .len()
            .checked_add(append)
            .is_none_or(|total| total > MAX_BINS)
        {
            return Err("The selected sources exceed this draft's available rows.".into());
        }
        targets.extend(self.slots.len()..self.slots.len() + append);
        Ok(targets)
    }
    pub(crate) fn assigned_sources(
        &self,
        captures: Vec<Arc<CapturedSource>>,
    ) -> Result<Self, String> {
        let targets = self.bulk_source_targets(captures.len())?;
        let mut models = self
            .slots
            .iter()
            .flat_map(|slot| [slot.captured.as_ref(), slot.anneal_bottom.as_ref()])
            .flatten()
            .map(|capture| &capture.molecule)
            .collect::<Vec<_>>();
        models.extend(captures.iter().map(|capture| &capture.molecule));
        admit_models(&models)?;
        let mut next = self.clone();
        for _ in self.slots.len()..=targets.iter().copied().max().ok_or("Choose sources.")? {
            next.append_empty()?;
        }
        for (capture, index) in captures.into_iter().zip(targets.iter().copied()) {
            let length = capture.source.length;
            next.assign_reference(index, capture, 0, length)?;
        }
        next.active_slot = targets[0];
        next.sync_rows();
        next.validate()?;
        Ok(next)
    }
}

/// Local user-review transaction, never a serializable plan or source authority.
pub(crate) struct BulkReview {
    pub before: Arc<Draft>,
    pub epoch: u64,
    pub sources: Vec<SourceInfo>,
    pub targets: Vec<usize>,
}
impl BulkReview {
    pub(crate) fn prepare(
        draft: &Draft,
        epoch: u64,
        sources: Vec<SourceInfo>,
    ) -> Result<Self, String> {
        let targets = draft.bulk_source_targets(sources.len())?;
        if sources
            .iter()
            .any(|source| source.alphabet != Alphabet::Dna || source.length == 0)
        {
            return Err("Choose nonempty DNA sources.".into());
        }
        Ok(Self {
            before: Arc::new(draft.clone()),
            epoch,
            sources,
            targets,
        })
    }
    pub(crate) fn current(&self, draft: &Draft, epoch: u64, sources: &[SourceInfo]) -> bool {
        self.epoch == epoch
            && self.before.same_declaration(draft)
            && self
                .sources
                .iter()
                .all(|selected| sources.iter().any(|current| current == selected))
    }
    pub(crate) fn apply(
        &self,
        draft: &Draft,
        epoch: u64,
        sources: &[SourceInfo],
        captured: Vec<Arc<CapturedSource>>,
    ) -> Result<Draft, String> {
        if !self.current(draft, epoch, sources)
            || captured.len() != self.sources.len()
            || captured
                .iter()
                .zip(&self.sources)
                .any(|(actual, expected)| actual.source != *expected)
            || draft.bulk_source_targets(captured.len())? != self.targets
        {
            return Err(
                "Source events, order or draft settings changed; review the assignment again."
                    .into(),
            );
        }
        draft.assigned_sources(captured)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::material::lineage::EventBinding;
    use collagene_model::Topology;
    fn documents(count: usize) -> Vec<DocumentHistory> {
        (0..count)
            .map(|index| {
                DocumentHistory::new(
                    format!("source-document-{index}"),
                    Molecule::dna(
                        format!("Source {index}"),
                        "ACGACCCCGGGGTAAC",
                        Topology::Linear,
                    )
                    .unwrap(),
                )
                .unwrap()
            })
            .collect()
    }
    fn info(document: &DocumentHistory) -> SourceInfo {
        SourceInfo {
            binding: EventBinding {
                document_id: document.id.clone(),
                event_id: document.head_event().into(),
                revision: document.molecule.revision(),
            },
            name: document.molecule.name.clone(),
            length: document.molecule.sequence.len(),
            alphabet: Alphabet::Dna,
            topology: document.molecule.topology,
        }
    }
    fn captures(documents: &[DocumentHistory]) -> Vec<Arc<CapturedSource>> {
        CaptureRequest {
            sources: documents.iter().map(info).collect(),
            retained: Vec::new(),
        }
        .capture(documents)
        .unwrap()
    }
    #[test]
    fn twenty_seven_sources_fill_only_default_rows_and_reorder_with_stable_roles() {
        let docs = documents(27);
        let original = Draft::default();
        let captured = captures(&docs);
        assert_eq!(
            captured[0].molecule.sequence,
            captured[26].molecule.sequence
        );
        assert_ne!(captured[0].source.binding, captured[26].source.binding);
        let mut assigned = original.assigned_sources(captured.clone()).unwrap();
        assert_eq!(assigned.slots.len(), 27);
        assert_eq!(original.slots.len(), 2);
        for (slot, expected) in assigned.slots.iter().zip(&captured) {
            assert_eq!(slot.captured.as_ref().unwrap().source, expected.source);
        }
        assert!(
            assigned.moved_source(0, 0).unwrap() == assigned,
            "a no-op reorder preserves all draft intent"
        );
        assigned.methods.rows[26].forward_tail = "GGC".into();
        assigned.methods.rows[26].template_strand = collagene_core::chemistry::Strand::Bottom;
        let old_role = assigned.methods.role_ids(27).unwrap()[26].clone();
        let mut expected_preparation = assigned.methods.rows[26].clone();
        expected_preparation.document = 1;
        let moved = assigned.moved_source(26, 1).unwrap();
        assert_eq!(moved.methods.role_ids(27).unwrap()[1], old_role);
        assert_eq!(
            moved.slots[1].captured.as_ref().unwrap().source,
            captured[26].source
        );
        assert_eq!(moved.methods.rows[1].forward_tail, "GGC");
        assert_eq!(
            moved.methods.rows[1].template_strand,
            collagene_core::chemistry::Strand::Bottom
        );
        assert!(
            moved.methods.rows[1] == expected_preparation,
            "every unrelated preparation field travels with its exact source role"
        );
        assert_eq!(moved.active_slot, 1);
        let bytes = crate::assembly::draft::model::encode_raw(&moved).unwrap();
        assert!(crate::assembly::draft::model::decode(&bytes).unwrap() == moved);
        let full = original.appended_source_slots(MAX_BINS - 2).unwrap();
        assert_eq!(full.slots.len(), MAX_BINS);
        assert!(full.appended_source_slots(1).is_err());
        assert_eq!(full.slots.len(), MAX_BINS);
    }
    #[test]
    fn bulk_preserves_inactive_preparation_and_captured_paired_operands() {
        let docs = documents(4);
        let captured = captures(&docs);
        let mut unassigned = Draft::default();
        unassigned.methods.rows[0].forward = "ACGT".into();
        assert_eq!(unassigned.bulk_source_targets(2).unwrap(), vec![1, 2]);
        let assigned = unassigned.assigned_sources(captured[..2].to_vec()).unwrap();
        assert!(assigned.slots[0].captured.is_none());
        assert_eq!(assigned.methods.rows[0].forward, "ACGT");
        let mut paired = Draft::default()
            .assigned_sources(captured[..2].to_vec())
            .unwrap();
        paired.methods.mode = Mode::Ligation;
        paired.slots[0].anneal_bottom = Some(captured[2].clone());
        paired.methods.rows[0].preparation = OverlapPreparation::AnnealedOligos;
        paired.sync_rows();
        paired.validate().unwrap();
        let before = paired.slots[0].clone();
        let assigned = paired.assigned_sources(vec![captured[3].clone()]).unwrap();
        assert!(assigned.slots[0] == before);
        assert_eq!(
            assigned.methods.rows[0].preparation,
            OverlapPreparation::AnnealedOligos
        );
        assert_eq!(assigned.slots.len(), 3);
    }
    #[test]
    fn reviewed_assignment_refuses_changed_epoch_event_settings_or_fetch_order() {
        let docs = documents(2);
        let sources = docs.iter().map(info).collect::<Vec<_>>();
        let draft = Draft::default();
        let review = BulkReview::prepare(&draft, 9, sources.clone()).unwrap();
        let captured = captures(&docs);
        assert!(
            review
                .apply(&draft, 10, &sources, captured.clone())
                .is_err()
        );
        let mut changed = draft.clone();
        changed.methods.rows[0].forward_tail = "ACT".into();
        assert!(
            review
                .apply(&changed, 9, &sources, captured.clone())
                .is_err()
        );
        let mut source_events = sources.clone();
        source_events[0].binding.event_id = format!("event-{}", "0".repeat(64));
        assert!(
            review
                .apply(&draft, 9, &source_events, captured.clone())
                .is_err()
        );
        let mut wrong_order = captured.clone();
        wrong_order.reverse();
        assert!(review.apply(&draft, 9, &sources, wrong_order).is_err());
        assert_eq!(draft.slots.len(), 2);
        assert!(draft.slots.iter().all(|slot| slot.captured.is_none()));
        assert!(review.apply(&draft, 9, &sources, captured).is_ok());
        let assigned = draft.assigned_sources(captures(&docs)).unwrap();
        let library =
            crate::assembly::draft::assembly_alternatives::enable(&assigned, "bulk-test").unwrap();
        assert!(library.bulk_source_targets(1).is_err());
    }
    #[test]
    fn selected_region_rejects_linear_wrap_and_preserves_circular_outside_path() {
        let docs = documents(1);
        let linear = captures(&docs).remove(0);
        let draft = Draft::default();
        assert!(draft.with_reference_source(0, linear, 12, 20).is_err());
        assert!(draft.slots[0].captured.is_none());
        let circular = vec![
            DocumentHistory::new(
                "circular-source",
                Molecule::dna(
                    "Actual circular source",
                    "ACGACCCCGGGGTAAC",
                    Topology::Circular,
                )
                .unwrap(),
            )
            .unwrap(),
        ];
        let circle = captures(&circular).remove(0);
        // Keeping outside the explicit original interval [4,12) means exactly
        // [12,16)+[0,4), represented by the existing one-turn [12,20) owner.
        let selected = draft
            .with_reference_source(0, circle.clone(), 12, 20)
            .unwrap();
        assert!(matches!(
            selected.slots[0].selector,
            collagene_core::cloning::assembly::intent::Selector::ReferenceRange {
                start: 12,
                end: 20,
                reverse: false
            }
        ));
        assert_eq!(
            selected.slots[0]
                .captured
                .as_ref()
                .unwrap()
                .molecule
                .sequence
                .len(),
            16
        );
        assert_eq!(
            selected.slots[0].captured.as_ref().unwrap().source.binding,
            circle.source.binding
        );
        selected.validate().unwrap();
    }
    #[test]
    fn borrowed_capture_admits_retained_plus_requested_annotations_before_copies() {
        use collagene_model::{Feature, Location};
        let docs = (0..27)
            .map(|index| {
                let mut molecule =
                    Molecule::dna(format!("Annotated {index}"), "ACGT", Topology::Linear).unwrap();
                molecule.features = (0..200)
                    .map(|_| Feature {
                        kind: "misc_feature".into(),
                        location: Location::range(0, 1),
                        qualifiers: Vec::new(),
                        needs_review: false,
                    })
                    .collect();
                DocumentHistory::new(format!("annotated-{index}"), molecule).unwrap()
            })
            .collect::<Vec<_>>();
        let request = CaptureRequest {
            sources: docs.iter().map(info).collect(),
            retained: Vec::new(),
        };
        assert!(
            request.capture(&docs).is_err(),
            "aggregate annotation policy cannot be bypassed by small DNA lengths"
        );
        let docs = documents(2);
        let captured = captures(&docs);
        let draft = Draft::default().assigned_sources(captured).unwrap();
        let replacing = draft
            .source_capture_request(vec![info(&docs[0])], Some((0, false)))
            .unwrap();
        assert_eq!(replacing.retained.len(), 1);
        assert_eq!(replacing.retained[0].source.binding, info(&docs[1]).binding);
    }
}

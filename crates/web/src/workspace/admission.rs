//! One full-frame admission boundary for persisted editor mutations.
use collagene_core::{
    documents::{history::DocumentHistory, workflow_session, workspace::Workspace},
    formats::original::source::{self, Files},
};
use collagene_model::Molecule;
use std::collections::BTreeSet;

pub(crate) const MAX_WORKSPACE_BYTES: usize = 64 * 1024 * 1024;

pub(crate) fn document_bytes(m: &Molecule) -> usize {
    m.sequence.len()
        + m.name.len()
        + m.metadata
            .iter()
            .map(|(key, value)| key.len() + value.len())
            .sum::<usize>()
        + m.original_genbank.as_ref().map_or(0, String::len)
        + m.features
            .iter()
            .map(|f| {
                128 + f
                    .qualifiers
                    .iter()
                    .map(|(key, value)| key.len() + value.as_ref().map_or(0, String::len))
                    .sum::<usize>()
            })
            .sum::<usize>()
}

/// The one current, fully admitted frame used while editing retained drafts.
/// Only draft assets may change without rebuilding this immutable scientific frame.
pub(crate) struct AdmittedFrame {
    frame: Workspace,
    expanded_bytes: usize,
    referenced_assets: BTreeSet<String>,
}
#[derive(Clone)]
pub(crate) struct DraftDelta {
    kind: &'static str,
    replacement: Option<(
        String,
        collagene_core::documents::workspace::WorkspaceAttachment,
    )>,
}
impl DraftDelta {
    pub(crate) fn apply(self, assets: &mut Files) {
        assets.retain(|_, asset| asset.kind != self.kind);
        if let Some((hash, asset)) = self.replacement {
            assets.insert(hash, asset);
        }
    }
}
impl AdmittedFrame {
    pub(crate) fn new(frame: Workspace) -> Result<Self, String> {
        use collagene_core::documents::history::transition::{
            AnalysisOrigin, AnalysisRecord, Transition,
        };
        if frame.attachments.values().any(|asset| {
            (asset.kind.starts_with("assembly-draft-v")
                && asset.kind != crate::assembly::draft::model::ATTACHMENT_KIND)
                || (asset.kind.starts_with("primer-pair-draft-v")
                    && asset.kind != crate::primers::primer_pair_storage::ATTACHMENT_KIND)
        }) {
            return Err("Unsupported internal draft format.".into());
        }
        let expanded_bytes = validated_bytes(&frame)?;
        let referenced_assets = frame
            .history
            .iter()
            .filter_map(|event| match &event.transition {
                Transition::Analysis {
                    origin:
                        AnalysisOrigin {
                            record: AnalysisRecord::Attachment { hash },
                            ..
                        },
                } => Some(hash.clone()),
                _ => None,
            })
            .collect();
        Ok(Self {
            frame,
            expanded_bytes,
            referenced_assets,
        })
    }
    pub(crate) fn frame(&self) -> &Workspace {
        &self.frame
    }
    #[cfg(test)]
    pub(crate) fn into_frame(self) -> Workspace {
        self.frame
    }
    /// All checks precede mutation; unchanged scientific data and assets are not
    /// cloned, encoded or hashed by a draft replacement.
    pub(crate) fn replace_draft(
        &mut self,
        kind: &'static str,
        asset: Option<collagene_core::documents::workspace::WorkspaceAttachment>,
    ) -> Result<DraftDelta, String> {
        use collagene_core::documents::workspace::{
            MAX_ATTACHMENTS, MAX_ENTRY_BYTES, MAX_EXPANDED_BYTES,
        };
        if !matches!(
            kind,
            crate::assembly::draft::model::ATTACHMENT_KIND
                | crate::primers::primer_pair_storage::ATTACHMENT_KIND
        ) {
            return Err("Unsupported editable draft kind.".into());
        }
        let replacement = asset
            .map(|asset| -> Result<_, String> {
                if asset.kind != kind
                    || asset.name != "Editable draft"
                    || asset.media_type != "application/json"
                    || asset.bytes.len() > MAX_ENTRY_BYTES
                {
                    return Err("Invalid editable draft asset.".into());
                }
                Ok((blake3::hash(&asset.bytes).to_hex().to_string(), asset))
            })
            .transpose()?;
        let removed = self
            .frame
            .attachments
            .iter()
            .filter(|(_, asset)| asset.kind == kind)
            .collect::<Vec<_>>();
        let removed_bytes = removed.iter().try_fold(0usize, |total, (_, asset)| {
            total
                .checked_add(asset.bytes.len())
                .ok_or("Draft byte accounting overflowed.")
        })?;
        if removed.iter().any(|(hash, _)| {
            self.referenced_assets.contains(*hash)
                && replacement.as_ref().is_none_or(|(new, _)| new != *hash)
        }) {
            return Err(
                "This draft asset is retained by a history event and cannot be replaced.".into(),
            );
        }
        if let Some((hash, _)) = &replacement {
            if self
                .frame
                .attachments
                .get(hash)
                .is_some_and(|existing| existing.kind != kind)
            {
                return Err("Draft bytes conflict with another retained asset.".into());
            }
        }
        let count =
            self.frame.attachments.len() - removed.len() + usize::from(replacement.is_some());
        if count > MAX_ATTACHMENTS {
            return Err("Workspace attachment limit reached.".into());
        }
        let bytes = self
            .expanded_bytes
            .checked_sub(removed_bytes)
            .and_then(|bytes| {
                bytes.checked_add(
                    replacement
                        .as_ref()
                        .map_or(0, |(_, asset)| asset.bytes.len()),
                )
            })
            .filter(|bytes| *bytes <= MAX_EXPANDED_BYTES)
            .ok_or("Workspace expanded data exceeds128MiB.")?;
        let delta = DraftDelta { kind, replacement };
        delta.clone().apply(&mut self.frame.attachments);
        self.expanded_bytes = bytes;
        Ok(delta)
    }
}
/// A changed generation always rebuilds from the actual current snapshot.
#[derive(Default)]
pub(crate) struct DraftAdmission {
    current: Option<(u64, AdmittedFrame)>,
}
impl DraftAdmission {
    pub(crate) fn current(
        &mut self,
        generation: u64,
        build: impl FnOnce() -> Result<Workspace, String>,
    ) -> Result<&mut AdmittedFrame, String> {
        if self
            .current
            .as_ref()
            .is_none_or(|(held, _)| *held != generation)
        {
            let admitted = AdmittedFrame::new(build()?)?;
            self.current = Some((generation, admitted));
        }
        Ok(&mut self.current.as_mut().expect("admitted frame installed").1)
    }
    pub(crate) fn published(&mut self, generation: u64) {
        if let Some((held, _)) = &mut self.current {
            *held = generation;
        }
    }
}

/// Memo invalidation is synchronous. Reading after a signal write observes its
/// new generation even before effects run; no content bytes enter this token.
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) fn snapshot_generation(track: impl Fn() + Send + Sync + 'static) -> Memo<u64> {
    let next = std::sync::atomic::AtomicU64::new(0);
    Memo::new(move |_| {
        track();
        next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    })
}
#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
#[cfg(all(test, not(target_arch = "wasm32")))]
use reactive_graph::{computed::Memo, traits::*};

/// The supplied frame includes the current workflow session, bindings and all
/// retained history. Each proposed mutation stays private until finish succeeds.
pub(crate) struct Mutation {
    frame: Workspace,
}
impl Mutation {
    pub(crate) fn new(frame: Workspace) -> Self {
        Self { frame }
    }

    pub(crate) fn append(&mut self, additions: &[DocumentHistory]) -> Result<(), String> {
        for document in additions {
            document
                .contribute(&mut self.frame)
                .map_err(|error| error.to_string())?;
        }
        if let Some(first) = additions.first() {
            self.frame.active_document.clone_from(&first.id);
        }
        Ok(())
    }

    pub(crate) fn replace(&mut self, document: &DocumentHistory) -> Result<(), String> {
        let position = self
            .frame
            .documents
            .iter()
            .position(|old| old.id == document.id)
            .ok_or("The edited document is unavailable.")?;
        self.frame.documents.remove(position);
        self.frame
            .history
            .retain(|event| event.document_id != document.id);
        document
            .contribute(&mut self.frame)
            .map_err(|error| error.to_string())?;
        let replacement = self
            .frame
            .documents
            .pop()
            .ok_or("The edited document is unavailable.")?;
        self.frame.documents.insert(position, replacement);
        Ok(())
    }

    pub(crate) fn documents(
        &mut self,
        documents: &[DocumentHistory],
        active: usize,
    ) -> Result<(), String> {
        let ids = documents
            .iter()
            .map(|doc| doc.id.as_str())
            .collect::<BTreeSet<_>>();
        if ids.len() != documents.len()
            || self
                .frame
                .documents
                .iter()
                .any(|doc| !ids.contains(doc.id.as_str()))
        {
            return Err("The staged documents do not match this workspace.".into());
        }
        for document in documents {
            match self
                .frame
                .documents
                .iter()
                .find(|old| old.id == document.id)
            {
                Some(_) => self.replace(document)?,
                None => self.append(std::slice::from_ref(document))?,
            }
        }
        self.frame.active_document = documents
            .get(active)
            .ok_or("No active workspace document")?
            .id
            .clone();
        Ok(())
    }

    /// Apply only the actual asset delta. The full snapshot may contain fresher
    /// workflow/binding assets than the editor's retained attachment map.
    pub(crate) fn attachments(&mut self, before: &Files, after: &Files) {
        for hash in before.keys().filter(|hash| !after.contains_key(*hash)) {
            self.frame.attachments.remove(hash);
        }
        for (hash, file) in after {
            if !before.get(hash).is_some_and(|old| {
                old.kind == file.kind
                    && old.name == file.name
                    && old.media_type == file.media_type
                    && old.bytes == file.bytes
            }) {
                self.frame.attachments.insert(hash.clone(), file.clone());
            }
        }
    }

    pub(crate) fn workflows(
        &mut self,
        workflows: &workflow_session::Session,
    ) -> Result<(), String> {
        workflows.store(&mut self.frame.attachments)
    }
    pub(crate) fn replace_asset(
        &mut self,
        kind: &str,
        asset: Option<collagene_core::documents::workspace::WorkspaceAttachment>,
    ) {
        self.frame.attachments.retain(|_, old| old.kind != kind);
        if let Some(asset) = asset {
            self.frame
                .attachments
                .insert(blake3::hash(&asset.bytes).to_hex().to_string(), asset);
        }
    }
    pub(crate) fn finish(self) -> Result<Workspace, String> {
        validate(&self.frame)?;
        Ok(self.frame)
    }
}

pub(crate) fn validate(frame: &Workspace) -> Result<(), String> {
    validated_bytes(frame).map(|_| ())
}
fn validated_bytes(frame: &Workspace) -> Result<usize, String> {
    let bytes = frame.documents.iter().try_fold(0usize, |bytes, document| {
        let head = frame
            .head(&document.id)
            .map_err(|error| error.to_string())?;
        bytes
            .checked_add(document_bytes(head))
            .ok_or_else(|| "Workspace size accounting exceeded its bound.".to_owned())
    })?;
    if bytes > MAX_WORKSPACE_BYTES {
        return Err("Workspace supports at most 64 MiB of current sequence document data.".into());
    }
    let expanded = frame
        .receipt_expanded_bytes()
        .map_err(|error| error.to_string())?;
    workflow_session::Session::from_attachments(&frame.attachments)?.validate_workspace(&frame)?;
    source::validate_references(frame.revisions.values(), &frame.attachments)
        .map_err(|error| error.to_string())?;
    Ok(expanded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::documents::workspace::WorkspaceAttachment;
    use collagene_model::Topology;
    fn original(name: &str, padding: usize) -> collagene_core::formats::sequence::ImportReport {
        let xml = format!(
            "<oneseq><!--{}--><sequence name='{name}' su='ACGT' sl='TGCA' circular='false'/></oneseq>",
            "x".repeat(padding)
        );
        collagene_core::formats::original::import_collagene_xml(xml.as_bytes()).unwrap()
    }
    #[test]
    fn full_workspace_admission_charges_models_history_and_sources_together() {
        let molecules = (0..3)
            .map(|index| {
                Molecule::dna(
                    format!("Existing {index}"),
                    &"A".repeat(9 << 20),
                    Topology::Linear,
                )
                .unwrap()
            })
            .collect();
        let mut current = Workspace::from_documents("Near full", molecules, 0).unwrap();
        for byte in [b'b', b'c', b'd'] {
            let bytes = vec![byte; 31 << 20];
            current.attachments.insert(
                blake3::hash(&bytes).to_hex().to_string(),
                WorkspaceAttachment {
                    kind: "retained-note".into(),
                    name: "Retained source".into(),
                    media_type: "application/octet-stream".into(),
                    bytes,
                },
            );
        }
        current.validate_receipt().unwrap();
        let before = current.receipt_expanded_bytes().unwrap();
        for with_sources in [false, true] {
            let (molecule, sources) = if with_sources {
                let mut report = original("New with original", 10 << 20);
                (report.molecules.remove(0), report.sources)
            } else {
                (
                    Molecule::dna("New plain sequence", &"C".repeat(9 << 20), Topology::Linear)
                        .unwrap(),
                    Files::new(),
                )
            };
            let addition = DocumentHistory::new("added", molecule).unwrap();
            let mut mutation = Mutation::new(current.clone());
            mutation.append(&[addition]).unwrap();
            source::merge(&mut mutation.frame.attachments, sources).unwrap();
            assert!(mutation.finish().is_err());
            assert_eq!(current.documents.len(), 3);
            assert_eq!(current.attachments.len(), 3);
            assert_eq!(current.receipt_expanded_bytes().unwrap(), before);
        }
        // A small edit retains another full nine-MiB model although current
        // heads and the edited document's individual history stay under64MiB.
        let mut edited = DocumentHistory::restore_receipts(&current)
            .unwrap()
            .remove(0);
        edited
            .commit_receipt(
                vec![
                    collagene_core::documents::reference_edit::Operation::Rename {
                        name: "Renamed".into(),
                    },
                ],
                "Rename",
            )
            .unwrap();
        let mut mutation = Mutation::new(current.clone());
        mutation.replace(&edited).unwrap();
        assert!(mutation.finish().is_err());
        // A specialized retained collection must pass that same full-frame cap.
        let mut assets = current.attachments.clone();
        let bytes = vec![b'e'; 9 << 20];
        assets.insert(
            blake3::hash(&bytes).to_hex().to_string(),
            WorkspaceAttachment {
                kind: "retained-note".into(),
                name: "New collection".into(),
                media_type: "application/octet-stream".into(),
                bytes,
            },
        );
        let mut mutation = Mutation::new(current.clone());
        mutation.attachments(&current.attachments, &assets);
        assert!(mutation.finish().is_err());
        assert_eq!(current.receipt_expanded_bytes().unwrap(), before);
    }

    #[test]
    fn combined_document_limit_includes_live_workflows() {
        let molecule = Molecule::dna("Existing", "ACGT", Topology::Linear).unwrap();
        let mut frame = Workspace::from_documents("Many workflows", vec![molecule], 0).unwrap();
        let session = workflow_session::Session {
            documents: (1..=999)
                .map(|id| workflow_session::Document {
                    id,
                    workflow: collagene_core::planning::workflow::Workflow::new(format!(
                        "Workflow {id}"
                    )),
                })
                .collect(),
            ..Default::default()
        };
        session.store(&mut frame.attachments).unwrap();
        session.validate_workspace(&frame).unwrap();
        let added = DocumentHistory::new(
            "added",
            Molecule::dna("Primer", "GCTA", Topology::Linear).unwrap(),
        )
        .unwrap();
        let mut mutation = Mutation::new(frame.clone());
        mutation.append(&[added]).unwrap();
        assert!(mutation.finish().is_err());
        assert_eq!(frame.documents.len(), 1);
        assert_eq!(
            workflow_session::Session::from_attachments(&frame.attachments)
                .unwrap()
                .documents
                .len(),
            999
        );
    }

    #[test]
    fn asset_delta_preserves_fresh_workflow_snapshot() {
        let molecule = Molecule::dna("Existing", "ACGT", Topology::Linear).unwrap();
        let mut frame = Workspace::from_documents("Live snapshot", vec![molecule], 0).unwrap();
        workflow_session::Session::default()
            .store(&mut frame.attachments)
            .unwrap();
        let before = frame.attachments.clone();
        let mut live = workflow_session::Session::default();
        live.documents.push(workflow_session::Document {
            id: 1,
            workflow: collagene_core::planning::workflow::Workflow::new("Live workflow".into()),
        });
        live.store(&mut frame.attachments).unwrap();
        let mut after = before.clone();
        let bytes = b"A retained collection".to_vec();
        let hash = blake3::hash(&bytes).to_hex().to_string();
        after.insert(
            hash.clone(),
            WorkspaceAttachment {
                kind: "retained-note".into(),
                name: "Collection".into(),
                media_type: "application/octet-stream".into(),
                bytes,
            },
        );
        let mut mutation = Mutation::new(frame);
        mutation.attachments(&before, &after);
        let admitted = mutation.finish().unwrap();
        assert!(admitted.attachments.contains_key(&hash));
        assert_eq!(
            workflow_session::Session::from_attachments(&admitted.attachments)
                .unwrap()
                .documents
                .len(),
            1
        );
    }

    #[test]
    fn staged_history_edit_preserves_exact_navigation_and_revisions() {
        use collagene_core::documents::reference_edit::Operation;
        let molecule = Molecule::dna("Existing", "ACGT", Topology::Linear).unwrap();
        let frame = Workspace::from_documents("Edit", vec![molecule], 0).unwrap();
        let mut documents = DocumentHistory::restore_receipts(&frame).unwrap();
        let old = documents[0].head_event().to_owned();
        documents[0]
            .commit_receipt(
                vec![Operation::Rename {
                    name: "Renamed".into(),
                }],
                "Rename",
            )
            .unwrap();
        let renamed = documents[0].head_event().to_owned();
        documents[0].undo().unwrap();
        let mut mutation = Mutation::new(frame);
        mutation.documents(&documents, 0).unwrap();
        let admitted = mutation.finish().unwrap();
        let restored = DocumentHistory::restore_receipts(&admitted).unwrap();
        assert_eq!(restored[0].head_event(), old);
        assert!(restored[0].can_redo());
        assert!(admitted.history.iter().any(|event| event.id == renamed));
    }

    #[test]
    fn staged_import_reuses_existing_original_without_charging_its_bytes_twice() {
        let mut report = original("Imported", 1024);
        let addition = DocumentHistory::new("added", report.molecules.remove(0)).unwrap();
        let existing = Molecule::dna("Existing", "GCTA", Topology::Linear).unwrap();
        let mut current = Workspace::from_documents("Current", vec![existing], 0).unwrap();
        current.attachments = report.sources.clone();
        let mut mutation = Mutation::new(current);
        mutation.append(&[addition]).unwrap();
        source::merge(&mut mutation.frame.attachments, report.sources).unwrap();
        assert_eq!(mutation.finish().unwrap().attachments.len(), 1);
    }
    fn editable_asset(text: &str) -> collagene_core::documents::workspace::WorkspaceAttachment {
        let mut draft = crate::primers::primer_pair_model::PairDraft::default();
        draft.forward.name = text.into();
        crate::workspace::drafts::asset(&draft).unwrap().unwrap()
    }
    #[test]
    fn draft_delta_keeps_immutable_sources_and_exact_full_frame_accounting() {
        let mut frame = Workspace::from_documents(
            "Current",
            vec![Molecule::dna("Source", &"A".repeat(4096), Topology::Circular).unwrap()],
            0,
        )
        .unwrap();
        let bytes = vec![b'X'; 8192];
        let hash = blake3::hash(&bytes).to_hex().to_string();
        frame.attachments.insert(
            hash.clone(),
            WorkspaceAttachment {
                kind: "retained-note".into(),
                name: "Note".into(),
                media_type: "application/octet-stream".into(),
                bytes,
            },
        );
        let mut owner = DraftAdmission::default();
        let mut live = frame.attachments.clone();
        let admitted = owner.current(1, || Ok(frame)).unwrap();
        let dna = admitted
            .frame
            .revisions
            .values()
            .next()
            .unwrap()
            .sequence
            .as_str()
            .as_ptr();
        let original = admitted.frame.attachments[&hash].bytes.as_ptr();
        for (generation, name) in [(1, "First"), (2, "Second"), (3, "Third")] {
            let admitted = owner
                .current(generation, || {
                    panic!("Draft typing rebuilt immutable source data")
                })
                .unwrap();
            admitted
                .replace_draft(
                    crate::primers::primer_pair_storage::ATTACHMENT_KIND,
                    Some(editable_asset(name)),
                )
                .unwrap()
                .apply(&mut live);
            assert_eq!(admitted.frame.attachments[&hash].bytes.as_ptr(), original);
            assert_eq!(
                admitted
                    .frame
                    .revisions
                    .values()
                    .next()
                    .unwrap()
                    .sequence
                    .as_str()
                    .as_ptr(),
                dna
            );
            assert_eq!(
                admitted.expanded_bytes,
                admitted.frame.receipt_expanded_bytes().unwrap()
            );
            assert_eq!(
                serde_json::to_value(&admitted.frame.attachments).unwrap(),
                serde_json::to_value(&live).unwrap()
            );
            owner.published(generation + 1);
        }
        let admitted = owner
            .current(4, || panic!("Current admitted frame lost"))
            .unwrap();
        admitted
            .replace_draft(crate::primers::primer_pair_storage::ATTACHMENT_KIND, None)
            .unwrap()
            .apply(&mut live);
        assert_eq!(
            admitted.expanded_bytes,
            admitted.frame.receipt_expanded_bytes().unwrap()
        );
        assert_eq!(live.len(), 1);
    }
    #[test]
    fn draft_delta_rejects_asset_collisions_and_history_reference_removal_atomically() {
        use collagene_core::documents::history::transition::{
            AnalysisOrigin, AnalysisProducer, AnalysisRecord, Transition,
        };
        let mut frame = Workspace::from_documents(
            "Current",
            vec![Molecule::dna("Source", "ACGT", Topology::Circular).unwrap()],
            0,
        )
        .unwrap();
        let asset = editable_asset("Retained");
        let hash = blake3::hash(&asset.bytes).to_hex().to_string();
        let mut other = asset.clone();
        other.kind = "retained-note".into();
        frame.attachments.insert(hash.clone(), other);
        let mut admitted = AdmittedFrame::new(frame.clone()).unwrap();
        assert!(
            admitted
                .replace_draft(
                    crate::primers::primer_pair_storage::ATTACHMENT_KIND,
                    Some(asset.clone())
                )
                .is_err()
        );
        assert_eq!(
            serde_json::to_value(&admitted.frame.attachments).unwrap(),
            serde_json::to_value(&frame.attachments).unwrap()
        );
        frame.attachments.insert(hash.clone(), asset);
        let doc = &frame.documents[0];
        let event = collagene_core::documents::workspace::RevisionEvent::new(
            &doc.id,
            &doc.head,
            vec![doc.head_event.clone().unwrap()],
            "Retained analysis",
            Transition::Analysis {
                origin: AnalysisOrigin {
                    producer: AnalysisProducer::AssemblyIntent,
                    record: AnalysisRecord::Attachment { hash },
                },
            },
        )
        .unwrap();
        frame.history.push(event);
        let mut admitted = AdmittedFrame::new(frame.clone()).unwrap();
        assert!(
            admitted
                .replace_draft(crate::primers::primer_pair_storage::ATTACHMENT_KIND, None)
                .is_err()
        );
        assert_eq!(
            serde_json::to_value(&admitted.frame.attachments).unwrap(),
            serde_json::to_value(&frame.attachments).unwrap()
        );
        assert_eq!(
            admitted.expanded_bytes,
            frame.receipt_expanded_bytes().unwrap()
        );
    }
    #[test]
    fn scientific_changes_invalidate_draft_admission_before_any_effect_runs() {
        use reactive_graph::{owner::Owner, signal::RwSignal};
        let owner = Owner::new();
        owner.with(|| {
            let source = RwSignal::new(0u64);
            let generation = snapshot_generation(move || source.track());
            let first = generation.get_untracked();
            let mut admission = DraftAdmission::default();
            admission
                .current(first, || {
                    Ok(Workspace::from_documents(
                        "First",
                        vec![Molecule::dna("Source", "ACGT", Topology::Linear).unwrap()],
                        0,
                    )
                    .unwrap())
                })
                .unwrap();
            source.set(1);
            let second = generation.get_untracked();
            assert_ne!(first, second);
            assert!(
                admission
                    .current(second, || Err("Changed frame refused".into()))
                    .is_err()
            );
            let frame = admission
                .current(second, || {
                    Ok(Workspace::from_documents(
                        "Changed",
                        vec![Molecule::dna("Source", "TTTT", Topology::Linear).unwrap()],
                        0,
                    )
                    .unwrap())
                })
                .unwrap();
            assert_eq!(
                frame
                    .frame
                    .head(&frame.frame.active_document)
                    .unwrap()
                    .sequence
                    .as_str(),
                "TTTT"
            );
        });
    }
    #[test]
    fn transient_projection_changes_do_not_invalidate_scientific_admission() {
        use reactive_graph::{owner::Owner, signal::RwSignal};
        let owner = Owner::new();
        owner.with(|| {
            let entry = RwSignal::new((0u64, String::new()));
            let authored = Memo::new(move |_| entry.with(|entry| entry.0));
            let generation = snapshot_generation(move || authored.with(|_| ()));
            let first = generation.get_untracked();
            for transient in ["focus", "running", "error"] {
                entry.update(|entry| entry.1 = transient.into());
                assert_eq!(generation.get_untracked(), first);
            }
            entry.update(|entry| entry.0 += 1);
            assert_ne!(generation.get_untracked(), first);
        });
    }
    #[test]
    fn draft_delta_keeps_the_complete_attachment_count_limit() {
        let mut frame = Workspace::from_documents(
            "Current",
            vec![Molecule::dna("Source", "ACGT", Topology::Linear).unwrap()],
            0,
        )
        .unwrap();
        for index in 0..collagene_core::documents::workspace::MAX_ATTACHMENTS {
            let bytes = format!("Retained {index}").into_bytes();
            frame.attachments.insert(
                blake3::hash(&bytes).to_hex().to_string(),
                WorkspaceAttachment {
                    kind: "retained-note".into(),
                    name: "Retained".into(),
                    media_type: "text/plain".into(),
                    bytes,
                },
            );
        }
        let mut admitted = AdmittedFrame::new(frame).unwrap();
        let before = admitted.expanded_bytes;
        assert!(
            admitted
                .replace_draft(
                    crate::primers::primer_pair_storage::ATTACHMENT_KIND,
                    Some(editable_asset("Additional"))
                )
                .is_err()
        );
        assert_eq!(
            admitted.frame.attachments.len(),
            collagene_core::documents::workspace::MAX_ATTACHMENTS
        );
        assert_eq!(admitted.expanded_bytes, before);
    }
}

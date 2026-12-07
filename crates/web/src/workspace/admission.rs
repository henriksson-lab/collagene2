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
    frame
        .validate_receipt()
        .map_err(|error| error.to_string())?;
    workflow_session::Session::from_attachments(&frame.attachments)?.validate_workspace(&frame)?;
    source::validate_references(frame.revisions.values(), &frame.attachments)
        .map_err(|error| error.to_string())?;
    Ok(())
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
}

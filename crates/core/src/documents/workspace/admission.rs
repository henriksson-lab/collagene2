//! Borrowed resource admission for one new documentary reference and attachment.
//! The complete mutated workspace still passes the same final native validator.
use super::*;

impl Workspace {
    pub(crate) fn preflight_reference_extension(
        &self,
        molecule: &Molecule,
        event: &RevisionEvent,
        document: &WorkspaceDocument,
        attachment_hash: &str,
        attachment: &WorkspaceAttachment,
    ) -> Result<usize, Error> {
        let mut expanded = self.validated_expanded_bytes()?;
        collagene_model::bounds::annotation_edit_preflight(&[molecule])?;
        molecule.validate()?;
        let revision = molecule.revision();
        let new_revision = !self.revisions.contains_key(&revision);
        let new_attachment = !self.attachments.contains_key(attachment_hash);
        if self.documents.len() >= MAX_DOCUMENTS
            || self.history.len() >= MAX_HISTORY_EVENTS
            || new_revision && self.revisions.len() >= MAX_REVISIONS
            || new_attachment && self.attachments.len() >= MAX_ATTACHMENTS
            || attachment.bytes.len() > MAX_ENTRY_BYTES
        {
            return Err(Error::TooLarge);
        }
        event.check_fields()?;
        if !identifier(&document.id)
            || self.documents.iter().any(|old| old.id == document.id)
            || document.head != revision
            || document.head_event.as_deref() != Some(event.id.as_str())
            || !document.undo.is_empty()
            || !document.redo.is_empty()
            || !document.undo_events.is_empty()
            || !document.redo_events.is_empty()
            || event.document_id != document.id
            || event.revision != revision
            || !matches!(&event.transition, Transition::Analysis { .. })
            || event.id != event.expected_id()?
            || !digest(attachment_hash)
            || blake3::hash(&attachment.bytes).to_hex().as_str() != attachment_hash
        {
            return Err(bad("invalid documentary reference extension"));
        }
        // Existing immutable models plus a genuinely new revision share the
        // canonical frame tree/text ledger before the workspace is copied.
        collagene_model::bounds::native_frame_preflight(
            self.revisions
                .values()
                .chain(new_revision.then_some(molecule)),
            MAX_EXPANDED_BYTES,
        )?;
        let metadata = self.revisions.values().try_fold(0usize, |count, model| {
            count
                .checked_add(model.metadata.len())
                .ok_or(Error::TooLarge)
        })?;
        if metadata
            .checked_add(if new_revision {
                molecule.metadata.len()
            } else {
                0
            })
            .is_none_or(|count| count > 200_000)
            || molecule.metadata.len() > 10_000
        {
            return Err(Error::TooLarge);
        }
        charge(
            &mut expanded,
            json_size(&event.transition, MAX_ENTRY_BYTES)?,
            MAX_EXPANDED_BYTES,
        )?;
        if new_revision {
            charge(&mut expanded, molecule_size(molecule)?, MAX_EXPANDED_BYTES)?;
        }
        if new_attachment {
            charge(&mut expanded, attachment.bytes.len(), MAX_EXPANDED_BYTES)?;
        }
        // Reuse the canonical history descriptor serializer. Each existing
        // sequence is nonempty in ordinary native workspaces. This sum is exact
        // then, and conservative by one byte for an empty admitted history.
        let mut manifest = json_size(
            &(
                &self.name,
                &document.id,
                &self.documents,
                &HistoryDescriptors(&self.history),
                &self.active_candidate,
            ),
            MAX_MANIFEST_BYTES,
        )?;
        charge(
            &mut manifest,
            json_size(document, MAX_MANIFEST_BYTES)?,
            MAX_MANIFEST_BYTES,
        )?;
        charge(
            &mut manifest,
            json_size(
                &HistoryDescriptors(std::slice::from_ref(event)),
                MAX_MANIFEST_BYTES,
            )?,
            MAX_MANIFEST_BYTES,
        )?;
        Ok(expanded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::documents::history::transition::{AnalysisOrigin, AnalysisProducer, AnalysisRecord};
    use collagene_model::Sequence;
    #[test]
    fn prospective_reference_ledger_matches_actual_native_frame_without_model_duplication() {
        let dna = Molecule::dna("source", "ATGAAA", Topology::Linear).unwrap();
        let workspace = Workspace::from_documents("source", vec![dna], 0).unwrap();
        let attachment = WorkspaceAttachment {
            kind: "documentary-note".into(),
            name: "note.txt".into(),
            media_type: "text/plain".into(),
            bytes: b"Declared reference intent".to_vec(),
        };
        let hash = blake3::hash(&attachment.bytes).to_hex().to_string();
        let protein = Molecule {
            name: "declared protein".into(),
            sequence: Sequence::new(Alphabet::Protein, "MK").unwrap(),
            topology: Topology::Linear,
            features: vec![],
            metadata: Default::default(),
            original_genbank: None,
        };
        for molecule in [&protein, &workspace.revisions[&workspace.documents[0].head]] {
            let revision = molecule.revision();
            let event = RevisionEvent::new(
                "new-reference",
                revision.clone(),
                vec![workspace.documents[0].head_event.clone().unwrap()],
                "Declared computational reference",
                Transition::Analysis {
                    origin: AnalysisOrigin {
                        producer: AnalysisProducer::AssemblyIntent,
                        record: AnalysisRecord::Attachment { hash: hash.clone() },
                    },
                },
            )
            .unwrap();
            let document = WorkspaceDocument {
                id: "new-reference".into(),
                head: revision.clone(),
                head_event: Some(event.id.clone()),
                undo: vec![],
                redo: vec![],
                undo_events: vec![],
                redo_events: vec![],
            };
            let admitted = workspace
                .preflight_reference_extension(molecule, &event, &document, &hash, &attachment)
                .unwrap();
            let mut appended = workspace.clone();
            appended
                .revisions
                .entry(revision)
                .or_insert_with(|| molecule.clone());
            appended.history.push(event);
            appended.documents.push(document);
            appended.active_document = "new-reference".into();
            appended
                .attachments
                .insert(hash.clone(), attachment.clone());
            assert_eq!(admitted, appended.validated_expanded_bytes().unwrap());
            // Reusing a genuine retained attachment must not charge its bytes twice.
            let mut with_attachment = workspace.clone();
            with_attachment
                .attachments
                .insert(hash.clone(), attachment.clone());
            let document = appended.documents.last().unwrap();
            let event = appended.history.last().unwrap();
            assert_eq!(
                with_attachment
                    .preflight_reference_extension(molecule, event, document, &hash, &attachment)
                    .unwrap(),
                admitted
            );
        }
    }
}

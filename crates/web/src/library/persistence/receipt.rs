//! Bind durable queue metadata to the exact native record it carries.
use super::record::LocalDocument;
use collagene_library_protocol as wire;

/// A rejected CAS may report the exact requested state already present. This
/// confirms content; it never grants permission to replace a different head.
pub(super) fn current_head_matches(
    expected_document: &wire::DocumentId,
    payload: &wire::Payload,
    current: &wire::Document,
) -> bool {
    current.id == *expected_document
        && current.head.archive_hash == payload.archive_hash
        && current.head.archive_size == payload.bytes.len() as u64
        && current.head.kind == payload.kind
        && current.head.selection == payload.selection
        && current.head.sharing == payload.sharing
}

pub(super) fn validate_local_payload(
    local: &LocalDocument,
    payload: &wire::Payload,
) -> Result<(), String> {
    payload.validate().map_err(|error| error.to_string())?;
    let workflow = local.id.strip_prefix("cloning-workflow:");
    match payload.kind {
        wire::PayloadKind::WorkspaceArchive => {
            let selected = payload
                .selection
                .as_ref()
                .ok_or("The pending save has no selected document.")?;
            if workflow.is_some()
                || !matches!(
                    payload.sharing,
                    Some(
                        wire::WorkspaceSharing::DocumentClosure
                            | wire::WorkspaceSharing::PrivateDocumentClosure
                    )
                )
                || selected.document_id.as_str() != local.id
                || selected.revision != local.revision
                || selected.head_event.as_ref().map(|event| event.as_str())
                    != local.head_event.as_deref()
            {
                return Err(
                    "The pending save does not match its selected document history.".into(),
                );
            }
        }
        wire::PayloadKind::CloningWorkflow => {
            if !workflow.is_some_and(|id| {
                id.parse::<u64>()
                    .is_ok_and(|number| number.to_string() == id)
            }) || local.head_event.is_some()
                || payload.archive_hash != local.revision
            {
                return Err("The pending save does not match its cloning workflow.".into());
            }
        }
        wire::PayloadKind::NativeDocument => {
            return Err("Save the document with its native history.".into());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn document() -> (LocalDocument, wire::Payload) {
        let bytes = b"opaque native archive bytes".to_vec();
        let revision = wire::Digest::of(b"molecule revision");
        let local = LocalDocument {
            id: "document-1".into(),
            name: "Plasmid".into(),
            revision: revision.clone(),
            head_event: Some("event-1".into()),
            workspace_epoch: 7,
        };
        let payload = wire::Payload {
            kind: wire::PayloadKind::WorkspaceArchive,
            archive_hash: wire::Digest::of(&bytes),
            bytes: wire::Blob::new(bytes).unwrap(),
            selection: Some(wire::NativeSelection {
                document_id: wire::Text::new("document-1").unwrap(),
                revision,
                head_event: Some(wire::Text::new("event-1").unwrap()),
            }),
            sharing: Some(wire::WorkspaceSharing::DocumentClosure),
        };
        (local, payload)
    }

    #[test]
    fn existing_head_confirmation_requires_every_payload_pin_and_remote_document() {
        let (_, payload) = document();
        let id = wire::DocumentId::new(format!("doc-{:032x}", 1)).unwrap();
        let current = wire::Document {
            id: id.clone(),
            folder: None,
            name: wire::Text::new("Plasmid").unwrap(),
            generation: 2,
            head: wire::RevisionSummary {
                id: wire::RevisionId::new("1".repeat(64)).unwrap(),
                parent: None,
                number: 1,
                archive_hash: payload.archive_hash.clone(),
                archive_size: payload.bytes.len() as u64,
                kind: payload.kind,
                selection: payload.selection.clone(),
                sharing: payload.sharing,
                created_at: 1,
            },
        };
        assert!(current_head_matches(&id, &payload, &current));
        let mut changed = current.clone();
        changed.id = wire::DocumentId::new(format!("doc-{:032x}", 2)).unwrap();
        assert!(!current_head_matches(&id, &payload, &changed));
        changed = current.clone();
        changed.head.sharing = Some(wire::WorkspaceSharing::PrivateDocumentClosure);
        assert!(!current_head_matches(&id, &payload, &changed));
        changed = current.clone();
        changed.head.selection.as_mut().unwrap().head_event =
            Some(wire::Text::new("other-event").unwrap());
        assert!(!current_head_matches(&id, &payload, &changed));
        changed = current.clone();
        changed.head.kind = wire::PayloadKind::NativeDocument;
        assert!(!current_head_matches(&id, &payload, &changed));
        changed = current.clone();
        changed.head.archive_size += 1;
        assert!(!current_head_matches(&id, &payload, &changed));
        changed = current;
        changed.head.archive_hash = wire::Digest::of(b"different content");
        assert!(!current_head_matches(&id, &payload, &changed));
    }

    #[test]
    fn receipt_rejects_rebinding_an_archive_to_another_document_revision_or_event() {
        let (local, payload) = document();
        validate_local_payload(&local, &payload).unwrap();
        let mut changed = local.clone();
        changed.id = "another-document".into();
        assert!(validate_local_payload(&changed, &payload).is_err());
        changed = local.clone();
        changed.revision = wire::Digest::of(b"another revision");
        assert!(validate_local_payload(&changed, &payload).is_err());
        changed = local;
        changed.head_event = Some("another-event".into());
        assert!(validate_local_payload(&changed, &payload).is_err());
    }

    #[test]
    fn record_queue_accepts_private_closures_but_rejects_whole_workspace_snapshots() {
        let (local, mut payload) = document();
        payload.sharing = Some(wire::WorkspaceSharing::PrivateDocumentClosure);
        validate_local_payload(&local, &payload).unwrap();
        payload.sharing = Some(wire::WorkspaceSharing::ExplicitWholeWorkspace);
        assert!(validate_local_payload(&local, &payload).is_err());
    }

    #[test]
    fn workflow_receipt_requires_its_own_file_hash_and_canonical_local_identity() {
        let bytes = b"opaque workflow bytes".to_vec();
        let hash = wire::Digest::of(&bytes);
        let payload = wire::Payload {
            kind: wire::PayloadKind::CloningWorkflow,
            archive_hash: hash.clone(),
            bytes: wire::Blob::new(bytes).unwrap(),
            selection: None,
            sharing: None,
        };
        let mut local = LocalDocument {
            id: "cloning-workflow:7".into(),
            name: "Assembly".into(),
            revision: hash,
            head_event: None,
            workspace_epoch: 1,
        };
        validate_local_payload(&local, &payload).unwrap();
        local.id = "cloning-workflow:07".into();
        assert!(validate_local_payload(&local, &payload).is_err());
        local.id = "cloning-workflow:7".into();
        local.revision = wire::Digest::of(b"another workflow");
        assert!(validate_local_payload(&local, &payload).is_err());
    }

    #[test]
    fn corrupt_payload_and_historyless_document_cannot_be_acknowledged_as_records() {
        let (local, mut payload) = document();
        payload.archive_hash = wire::Digest::of(b"another archive");
        assert!(validate_local_payload(&local, &payload).is_err());
        payload.kind = wire::PayloadKind::NativeDocument;
        payload.archive_hash = wire::Digest::of(payload.bytes.as_slice());
        payload.selection = None;
        payload.sharing = None;
        assert!(validate_local_payload(&local, &payload).is_err());
    }
}

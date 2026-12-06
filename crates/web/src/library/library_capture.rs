//! Separate private native persistence from explicit public document publication.
//! This module performs no transport, hostname detection or scientific inference.
use collagene_library_protocol as wire;

/// This existing browser pane publishes selected document closures only. Reject
/// private local snapshots before serializing or constructing any HTTP request.
/// A future whole-workspace publication UI needs a separate explicit boundary.
pub fn ensure_public_document_request(request: &wire::Request) -> Result<(), String> {
    if let wire::Request::ImportTree { documents, .. } = request {
        for document in documents.iter() {
            ensure_public_payload(&document.payload)?;
        }
        return Ok(());
    }
    let payload = match request {
        wire::Request::ImportDocument { payload, .. }
        | wire::Request::SaveRevision { payload, .. } => payload,
        _ => return Ok(()),
    };
    ensure_public_payload(payload)
}
fn ensure_public_payload(payload: &wire::Payload) -> Result<(), String> {
    if payload.kind == wire::PayloadKind::WorkspaceArchive
        && payload.sharing != Some(wire::WorkspaceSharing::DocumentClosure)
    {
        return Err("Private local workspace snapshots cannot be sent by the shared plasmid library. Prepare an explicit selected-document publication instead.".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::documents::workspace::{self, Workspace, WorkspaceAttachment};
    use collagene_library_sharing::Selection;
    use collagene_model::{Molecule, Topology};
    pub(super) fn fixture() -> Workspace {
        let raw=serde_json::to_vec(&serde_json::json!({
            "@context":{"sbol":"http://sbols.org/v3#"},
            "@graph":[
                {"@id":"https://private.invalid/c","@type":"sbol:Component","sbol:hasNamespace":{"@id":"https://private.invalid"},"sbol:type":[{"@id":collagene_design_exchange::DNA},{"@id":collagene_design_exchange::LINEAR}],"sbol:hasSequence":{"@id":"https://private.invalid/s"}},
                {"@id":"https://private.invalid/s","@type":"sbol:Sequence","sbol:hasNamespace":{"@id":"https://private.invalid"},"sbol:encoding":{"@id":collagene_design_exchange::NUCLEIC_ENCODING},"sbol:elements":"AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA"},
                {"@id":"https://private.invalid/original","@type":"https://private.invalid/Activity","https://private.invalid/note":"LOCAL-ORIGINAL-MUST-SURVIVE"}
            ]
        })).unwrap();
        let mut molecule = Molecule::dna(
            "Offline plasmid",
            "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
            Topology::Linear,
        )
        .unwrap();
        let hash = blake3::hash(&raw).to_hex().to_string();
        molecule
            .metadata
            .insert("sbol:source_hash".into(), hash.clone());
        molecule.metadata.insert(
            "sbol:component_iri".into(),
            "https://private.invalid/c".into(),
        );
        molecule.metadata.insert(
            "sbol:sequence_iri".into(),
            "https://private.invalid/s".into(),
        );
        molecule.metadata.insert(
            "sbol:exchange_profile".into(),
            collagene_design_exchange::PROFILE.into(),
        );
        let mut workspace = Workspace::from_documents(
            "Private local work",
            vec![
                molecule,
                Molecule::dna("Unrelated local branch", "CCCGGGTTTAAA", Topology::Circular)
                    .unwrap(),
            ],
            0,
        )
        .unwrap();
        workspace.attachments.insert(
            hash,
            WorkspaceAttachment {
                kind: collagene_library_sharing::SBOL_SOURCE_ATTACHMENT_KIND.into(),
                name: "Exact private original.jsonld".into(),
                media_type: "application/ld+json".into(),
                bytes: raw,
            },
        );
        workspace
    }
    fn private_payload_fixture() -> wire::Payload {
        let w = fixture();
        let selection = Selection {
            document_id: w.active_document.clone(),
            revision: w.documents[0].head.clone(),
            head_event: w.documents[0].head_event.clone(),
        };
        let closure =
            collagene_library_sharing::project_private_document_closure(&w, &selection).unwrap();
        assert_eq!(closure.workspace.documents.len(), 1);
        assert!(
            closure
                .workspace
                .attachments
                .values()
                .any(|attachment| attachment.kind
                    == collagene_library_sharing::SBOL_SOURCE_ATTACHMENT_KIND
                    && String::from_utf8_lossy(&attachment.bytes)
                        .contains("LOCAL-ORIGINAL-MUST-SURVIVE"))
        );
        let bytes = workspace::save_workspace(&closure.workspace).unwrap();
        wire::Payload {
            kind: wire::PayloadKind::WorkspaceArchive,
            archive_hash: wire::Digest::of(&bytes),
            bytes: wire::Blob::new(bytes).unwrap(),
            selection: Some(wire::NativeSelection {
                document_id: wire::Text::new(selection.document_id).unwrap(),
                revision: wire::Digest::new(selection.revision).unwrap(),
                head_event: selection.head_event.map(|id| wire::Text::new(id).unwrap()),
            }),
            sharing: Some(wire::WorkspaceSharing::PrivateDocumentClosure),
        }
    }
    #[test]
    fn public_request_gate_refuses_private_import_and_save_before_transport() {
        let payload = private_payload_fixture();
        let import = wire::Request::ImportDocument {
            folder: None,
            name: wire::Text::new("Local plasmid").unwrap(),
            payload: payload.clone(),
        };
        let save = wire::Request::SaveRevision {
            id: wire::DocumentId::new(format!("doc-{:032x}", 1)).unwrap(),
            base_revision: wire::RevisionId::new("11".repeat(32)).unwrap(),
            payload: payload.clone(),
        };
        assert!(ensure_public_document_request(&import).is_err());
        assert!(ensure_public_document_request(&save).is_err());
        let mut public = payload;
        public.sharing = Some(wire::WorkspaceSharing::DocumentClosure);
        assert!(
            ensure_public_document_request(&wire::Request::ImportDocument {
                folder: None,
                name: wire::Text::new("Selected publication").unwrap(),
                payload: public
            })
            .is_ok()
        );
        assert!(
            ensure_public_document_request(&wire::Request::Browse {
                parent: None,
                page: wire::PageRequest::default()
            })
            .is_ok()
        );
    }
}

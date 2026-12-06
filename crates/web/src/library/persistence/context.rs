//! Input proof for domain attachments; UI navigation and editing scratchpads are
//! not record content. Archive hashes remain the authority for actual payloads.
use collagene_core::documents::workspace::WorkspaceAttachment;
use std::collections::BTreeMap;

fn runtime(kind: &str) -> bool {
    matches!(
        kind,
        collagene_core::documents::workflow_session::ATTACHMENT_KIND
            | crate::assembly::draft::model::ATTACHMENT_KIND
            | crate::primers::primer_pair_storage::ATTACHMENT_KIND
            | crate::library::library_bindings::ATTACHMENT_KIND
            | crate::library::library_documents::BRANCH_KIND
            | crate::viewer::sequence::annotation_visibility::KIND
            | collagene_core::material::outputs::VISIBILITY_KIND
    )
}

pub(crate) fn fingerprint(attachments: &BTreeMap<String, WorkspaceAttachment>) -> String {
    let mut hash = blake3::Hasher::new();
    hash.update(b"collagene-record-domain-context-v1\0");
    for (id, asset) in attachments
        .iter()
        .filter(|(_, asset)| !runtime(&asset.kind))
    {
        for field in [
            id.as_str(),
            asset.kind.as_str(),
            asset.name.as_str(),
            asset.media_type.as_str(),
        ] {
            hash.update(&(field.len() as u64).to_le_bytes());
            hash.update(field.as_bytes());
        }
    }
    hash.finalize().to_hex().to_string()
}

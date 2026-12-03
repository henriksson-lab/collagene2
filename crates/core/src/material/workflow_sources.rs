//! Explicit portable source histories for cloning workflows.
//!
//! Publication scope is computed by the selected-document owner in library-sharing.
//! This owner admits that bounded context and merges immutable identities without
//! changing local document heads or inventing history for sequence-only imports.
use crate::documents::workspace::{self, Workspace};
use collagene_model::Error;
use std::collections::{BTreeMap, BTreeSet};

pub const MAX_CONTEXT_BYTES: usize = 8 << 20;
fn bad(message: &str) -> Error {
    Error::Format(format!("Workflow sources: {message}"))
}
/// Cheap documentary admission, shared with WASM. Workspace/session attachments
/// cannot recursively retain workflow tabs or unrelated private UI state.
pub fn validate_context(context: &Workspace) -> Result<(), Error> {
    if !context.candidates.is_empty() || context.active_candidate.is_some() {
        return Err(bad("source context cannot contain workspace candidates"));
    }
    for document in &context.documents {
        if !document.undo.is_empty()
            || !document.redo.is_empty()
            || !document.undo_events.is_empty()
            || !document.redo_events.is_empty()
        {
            return Err(bad("source context must contain selected history only"));
        }
    }
    for attachment in context.attachments.values() {
        if !matches!(
            attachment.kind.as_str(),
            super::lineage::WORKSPACE_ATTACHMENT_KIND
                | super::derivation::WORKSPACE_ATTACHMENT_KIND
                | super::reference_evidence::KIND
                | super::physical_evidence::KIND
                | crate::cloning::topo::graph_history::WORKSPACE_ATTACHMENT_KIND
                | crate::cloning::restriction::setups::KIND
                | crate::documents::rna_history::KIND
                | "sbol-selected-subset-v1"
                | "sbol-selected-source-receipt-v1"
        ) {
            return Err(bad(
                "source context contains an unrelated workspace attachment",
            ));
        }
    }
    context.validate_receipt()?;
    crate::encoding::bounded_json::preflight(context, MAX_CONTEXT_BYTES)
}
/// Merge a selected portable context. Existing live heads/navigation are retained;
/// immutable collisions are rejected. Exact event IDs keep independent roots distinct.
/// No imported summary grants physical authority: native callers subsequently
/// attest the actual origin against this merged history and replay its recipe.
#[cfg(not(target_arch = "wasm32"))]
pub fn merge(local: &Workspace, context: &Workspace) -> Result<Workspace, Error> {
    local.validate()?;
    validate_context(context)?;
    context.validate()?;
    let mut documents = local
        .documents
        .iter()
        .map(|document| (document.id.as_str(), document))
        .collect::<BTreeMap<_, _>>();
    let mut revisions = local
        .revisions
        .iter()
        .map(|(id, molecule)| (id.as_str(), molecule))
        .collect::<BTreeMap<_, _>>();
    let mut events = local
        .history
        .iter()
        .map(|event| (event.id.as_str(), event))
        .collect::<BTreeMap<_, _>>();
    let mut attachments = local
        .attachments
        .iter()
        .map(|(hash, attachment)| (hash.as_str(), attachment))
        .collect::<BTreeMap<_, _>>();
    for (id, molecule) in &context.revisions {
        if revisions
            .get(id.as_str())
            .is_some_and(|existing| *existing != molecule)
        {
            return Err(bad("immutable source revision collision"));
        }
        revisions.insert(id, molecule);
    }
    for event in &context.history {
        if let Some(existing) = events.get(event.id.as_str()) {
            if crate::encoding::bounded_json::hash(*existing)?
                != crate::encoding::bounded_json::hash(event)?
            {
                return Err(bad("immutable source event collision"));
            }
        }
        events.insert(&event.id, event);
    }
    let local_event_ids = local
        .history
        .iter()
        .map(|event| event.id.as_str())
        .collect::<BTreeSet<_>>();
    for document in &context.documents {
        documents.entry(document.id.as_str()).or_insert(document);
    }
    for (hash, attachment) in &context.attachments {
        if let Some(existing) = attachments.get(hash.as_str()) {
            if existing.kind != attachment.kind
                || existing.media_type != attachment.media_type
                || existing.name != attachment.name
                || existing.bytes != attachment.bytes
            {
                return Err(bad("immutable source attachment collision"));
            }
        }
        attachments.insert(hash, attachment);
    }
    if documents.len() > workspace::MAX_DOCUMENTS
        || revisions.len() > workspace::MAX_REVISIONS
        || events.len() > workspace::MAX_HISTORY_EVENTS
        || attachments.len() > workspace::MAX_ATTACHMENTS
    {
        return Err(Error::TooLarge);
    }
    let merged = Workspace {
        name: local.name.clone(),
        active_document: local.active_document.clone(),
        documents: local
            .documents
            .iter()
            .chain(context.documents.iter().filter(|document| {
                !local
                    .documents
                    .iter()
                    .any(|existing| existing.id == document.id)
            }))
            .cloned()
            .collect(),
        revisions: revisions
            .into_iter()
            .map(|(id, molecule)| (id.to_string(), molecule.clone()))
            .collect(),
        history: local
            .history
            .iter()
            .chain(
                context
                    .history
                    .iter()
                    .filter(|event| !local_event_ids.contains(event.id.as_str())),
            )
            .cloned()
            .collect(),
        attachments: attachments
            .into_iter()
            .map(|(hash, attachment)| (hash.to_string(), attachment.clone()))
            .collect(),
        candidates: local.candidates.clone(),
        active_candidate: local.active_candidate.clone(),
    };
    merged.validate()?;
    Ok(merged)
}

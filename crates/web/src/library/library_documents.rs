//! Native document capture and library import. The caller owns the workspace
//! transaction and must recheck its epoch/open guard before applying a result.
use crate::library::library_bindings;
use crate::library::library_bindings::Binding;
use crate::library::library_bindings::Bindings;
use crate::library::library_view::Opened;
use crate::library::persistence::record::Captured;
use crate::library::persistence::record::LocalDocument;
use collagene_core::documents::workspace::{Workspace, WorkspaceAttachment};
use collagene_library_protocol as wire;
use collagene_library_sharing::{
    Selection,
    import::{ImportOptions, SelectedPolicy},
    service::{self, Outcome},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const BRANCH_KIND: &str = "lab-library-branches-v1";
type Attachments = BTreeMap<String, WorkspaceAttachment>;

pub fn bindings(attachments: &Attachments) -> Result<Bindings, String> {
    let mut values = attachments
        .values()
        .filter(|attachment| attachment.kind == library_bindings::ATTACHMENT_KIND);
    let Some(value) = values.next() else {
        return Ok(Bindings::default());
    };
    if values.next().is_some() || value.media_type != "application/json" {
        return Err("Workspace has ambiguous or unsupported lab-library link metadata.".into());
    }
    Bindings::decode(&value.bytes)
}

/// Commit only after the native import or a validated remote save receipt.
pub fn record_binding(attachments: &mut Attachments, binding: Binding) -> Result<(), String> {
    let mut records = bindings(attachments)?;
    records.record(binding)?;
    replace_attachment(
        attachments,
        library_bindings::ATTACHMENT_KIND,
        "Lab library links",
        records.encode()?,
    )
}

/// Transient bindings come from the authenticated record session, never archive authority.
pub fn install_bindings(attachments: &mut Attachments, bindings: &Bindings) -> Result<(), String> {
    attachments.retain(|_, asset| asset.kind != library_bindings::ATTACHMENT_KIND);
    replace_attachment(
        attachments,
        library_bindings::ATTACHMENT_KIND,
        "Library links",
        bindings.encode()?,
    )
}

fn replace_attachment(
    attachments: &mut Attachments,
    kind: &str,
    name: &str,
    bytes: Vec<u8>,
) -> Result<(), String> {
    let old: Vec<_> = attachments
        .iter()
        .filter(|(_, value)| value.kind == kind)
        .map(|(id, _)| id.clone())
        .collect();
    if old.len() > 1 {
        return Err("Workspace has duplicate library bookkeeping attachments.".into());
    }
    if old.is_empty() && attachments.len() >= collagene_core::documents::workspace::MAX_ATTACHMENTS
    {
        return Err(
            "Workspace attachment limit reached; library bookkeeping was not changed.".into(),
        );
    }
    let hash = blake3::hash(&bytes).to_hex().to_string();
    if attachments.get(&hash).is_some_and(|value| {
        value.kind != kind || value.bytes != bytes || value.media_type != "application/json"
    }) {
        return Err("Library bookkeeping conflicts with another immutable attachment.".into());
    }
    let next = WorkspaceAttachment {
        kind: kind.into(),
        name: name.into(),
        media_type: "application/json".into(),
        bytes,
    };
    for id in old {
        attachments.remove(&id);
    }
    attachments.insert(hash, next);
    Ok(())
}

pub fn current(frame: &Workspace, epoch: u64) -> Result<LocalDocument, String> {
    let document = frame
        .documents
        .iter()
        .find(|document| document.id == frame.active_document)
        .ok_or("No active plasmid to share")?;
    let molecule = frame
        .head(&document.id)
        .map_err(|error| error.to_string())?;
    Ok(LocalDocument {
        id: document.id.clone(),
        name: molecule.name.clone(),
        revision: wire::Digest::new(&document.head).map_err(|error| error.to_string())?,
        head_event: document.head_event.clone(),
        workspace_epoch: epoch,
    })
}

#[derive(Clone, Default)]
pub struct CaptureRequest {
    pub choices: collagene_library_sharing::sbol_subset::PublicationChoices,
    pub approved: Option<collagene_library_sharing::sbol_subset::ReviewedPublication>,
    pub expected: Option<LocalDocument>,
}
#[derive(Clone)]
pub struct CaptureReview {
    pub local: LocalDocument,
    pub review: collagene_library_sharing::sbol_subset::PublicationReview,
}
pub enum CaptureOutcome {
    Ready(Captured),
    ReviewRequired(CaptureReview),
    ChoicesRequired {
        local: LocalDocument,
        requirements: Vec<collagene_library_sharing::sbol_subset::ChoiceRequirement>,
    },
}

async fn native(request: service::Request) -> Result<Outcome, String> {
    let frame = request.encode()?;
    let session = crate::platform::analysis::NativeAnalysisSession::new()?;
    let response = session.library(frame.clone()).await?;
    service::Response::decode(&response, &frame)
}
fn selection(local: &LocalDocument) -> Selection {
    Selection {
        document_id: local.id.clone(),
        revision: local.revision.as_str().into(),
        head_event: local.head_event.clone(),
    }
}
fn captured(
    local: LocalDocument,
    context: String,
    archive: Vec<u8>,
    returned: Selection,
    private: bool,
) -> Result<CaptureOutcome, String> {
    if returned != selection(&local) {
        return Err("Native library preparation changed the selected plasmid.".into());
    }
    let payload = wire::Payload {
        kind: wire::PayloadKind::WorkspaceArchive,
        archive_hash: wire::Digest::of(&archive),
        bytes: wire::Blob::new(archive).map_err(|error| error.to_string())?,
        selection: Some(wire::NativeSelection {
            document_id: wire::Text::new(&returned.document_id)
                .map_err(|error| error.to_string())?,
            revision: local.revision.clone(),
            head_event: returned
                .head_event
                .map(wire::Text::new)
                .transpose()
                .map_err(|error| error.to_string())?,
        }),
        sharing: Some(if private {
            wire::WorkspaceSharing::PrivateDocumentClosure
        } else {
            wire::WorkspaceSharing::DocumentClosure
        }),
    };
    payload.validate().map_err(|error| error.to_string())?;
    Ok(CaptureOutcome::Ready(Captured {
        local,
        payload,
        context,
    }))
}
/// Native local persistence retains this record and its exact private dependencies.
pub async fn capture_private_local(
    frame: Workspace,
    epoch: u64,
    request: CaptureRequest,
) -> Result<CaptureOutcome, String> {
    bindings(&frame.attachments)?;
    let local = current(&frame, epoch)?;
    let context = crate::library::persistence::context::fingerprint(&frame.attachments);
    if request.approved.is_some() || !request.choices.is_empty() {
        return Err("Publication review does not apply to a private local catalog save. Prepare a fresh local save.".into());
    }
    if request
        .expected
        .as_ref()
        .is_some_and(|expected| expected != &local)
    {
        return Err("The local plasmid changed; prepare a fresh local save.".into());
    }
    let result = native(service::Request::CapturePrivate {
        workspace: frame,
        selection: selection(&local),
    })
    .await?;
    match result {
        Outcome::Captured { archive, selection } => {
            captured(local, context, archive, selection, true)
        }
        _ => Err("Unexpected private library preparation response.".into()),
    }
}
/// Prepare one reviewed source roster. Public closures are evaluated together;
/// desktop-local archives retain each selected graph and its exact private sources.
pub async fn capture_batch(
    mut frame: Workspace,
    epoch: u64,
    documents: &[String],
    private: bool,
) -> Result<Vec<Captured>, String> {
    if documents.is_empty() || documents.len() > 1000 {
        return Err("Select at most 1000 documents to import.".into());
    }
    bindings(&frame.attachments)?;
    let mut ids = std::collections::BTreeSet::new();
    let mut locals = Vec::with_capacity(documents.len());
    for id in documents {
        if !ids.insert(id) {
            return Err("The import contains a duplicate document selection.".into());
        }
        frame.active_document.clone_from(id);
        locals.push(current(&frame, epoch)?);
    }
    let selections = locals.iter().map(selection).collect();
    let context = crate::library::persistence::context::fingerprint(&frame.attachments);
    let request = if private {
        service::Request::CapturePrivateBatch {
            workspace: frame,
            selections,
        }
    } else {
        service::Request::CapturePublicBatch {
            workspace: frame,
            selections,
        }
    };
    let response = native(request).await?;
    let Outcome::CapturedBatch { publications } = response else {
        return Err("The selected sources need individual publication review.".into());
    };
    if publications.len() != locals.len() {
        return Err("Native library preparation omitted a selected document.".into());
    }
    let mut prepared = Vec::with_capacity(locals.len());
    let mut bytes = 0usize;
    for (local, publication) in locals.into_iter().zip(publications) {
        bytes = bytes
            .checked_add(publication.archive.len())
            .filter(|bytes| *bytes <= wire::MAX_ARCHIVE_BYTES)
            .ok_or("The selected library import exceeds 64 MiB.")?;
        let CaptureOutcome::Ready(value) = captured(
            local,
            context.clone(),
            publication.archive,
            publication.selection,
            private,
        )?
        else {
            return Err("Unexpected library preparation response.".into());
        };
        prepared.push(value);
    }
    Ok(prepared)
}

/// The native host evaluates source closure and any source-bound publication review.
pub async fn capture(
    frame: Workspace,
    epoch: u64,
    request: CaptureRequest,
) -> Result<CaptureOutcome, String> {
    bindings(&frame.attachments)?;
    let local = current(&frame, epoch)?;
    let context = crate::library::persistence::context::fingerprint(&frame.attachments);
    if request.approved.is_some() && request.expected.is_none() {
        return Err(
            "Reviewed publication requires its exact local document and workspace epoch pin."
                .into(),
        );
    }
    if request
        .expected
        .as_ref()
        .is_some_and(|expected| expected != &local)
    {
        return Err(
            "The selected plasmid changed; prepare a new publication review. Nothing was sent."
                .into(),
        );
    }
    let result = native(service::Request::CapturePublic {
        workspace: frame,
        selection: selection(&local),
        choices: request.choices,
        approved: request.approved,
    })
    .await?;
    match result {
        Outcome::Captured { archive, selection } => {
            captured(local, context, archive, selection, false)
        }
        Outcome::ChoicesRequired(requirements) => Ok(CaptureOutcome::ChoicesRequired {
            local,
            requirements,
        }),
        Outcome::ReviewRequired(review) => Ok(CaptureOutcome::ReviewRequired(CaptureReview {
            local,
            review,
        })),
        _ => Err("Unexpected publication preparation response.".into()),
    }
}

pub struct Decoded {
    pub frame: Workspace,
    pub selection: Selection,
}

pub async fn decode(opened: &Opened) -> Result<Decoded, String> {
    opened
        .payload
        .validate()
        .map_err(|error| error.to_string())?;
    if !opened.guard.is_current() {
        return Err("Library session changed before import.".into());
    }
    let request = match opened.payload.kind {
        wire::PayloadKind::WorkspaceArchive => {
            let pin = opened
                .payload
                .selection
                .as_ref()
                .ok_or("Library archive has no exact document selection")?;
            service::Request::DecodeArchive {
                bytes: opened.payload.bytes.as_slice().to_vec(),
                selection: Selection {
                    document_id: pin.document_id.to_string(),
                    revision: pin.revision.as_str().into(),
                    head_event: pin
                        .head_event
                        .as_ref()
                        .map(|event| event.as_str().to_owned()),
                },
                private: opened.guard.is_private_local()
                    && matches!(
                        opened.payload.sharing,
                        Some(
                            wire::WorkspaceSharing::PrivateDocumentClosure
                                | wire::WorkspaceSharing::ExplicitWholeWorkspace
                        )
                    ),
            }
        }
        wire::PayloadKind::CloningWorkflow => {
            return Err("Open this item as a cloning workflow.".into());
        }
        wire::PayloadKind::NativeDocument => {
            let mut identity = blake3::Hasher::new();
            for part in [
                opened.remote.server.as_str(),
                opened.remote.lab.as_str(),
                opened.document.id.as_str(),
            ] {
                identity.update(&(part.len() as u64).to_le_bytes());
                identity.update(part.as_bytes());
            }
            service::Request::DecodeDocument {
                bytes: opened.payload.bytes.as_slice().to_vec(),
                document_id: format!("library-{}", identity.finalize().to_hex()),
            }
        }
    };
    let result = native(request).await?;
    if !opened.guard.is_current() {
        return Err("Library session changed during import; local work was not changed.".into());
    }
    let Outcome::Decoded {
        workspace,
        selection,
    } = result
    else {
        return Err("Unexpected library import response.".into());
    };
    workspace
        .validate_receipt()
        .map_err(|error| error.to_string())?;
    Ok(Decoded {
        frame: workspace,
        selection,
    })
}

pub async fn merge(
    local: &Workspace,
    decoded: &Decoded,
    opened: &Opened,
) -> Result<Workspace, String> {
    let records = bindings(&local.attachments)?;
    let mut options = ImportOptions::default();
    if let Some(binding) = records.get(&opened.remote, &decoded.selection.document_id) {
        if binding.remote_document == opened.document.id {
            if let Some(document) = local
                .documents
                .iter()
                .find(|document| document.id == binding.local_document)
            {
                // Pull only fast-forwards a still-clean local copy. A dirty or
                // unrelated head goes through strict conflict handling instead.
                if document.head == binding.local_revision.as_str()
                    && document.head_event == binding.local_head_event
                {
                    let expected_local = Selection {
                        document_id: document.id.clone(),
                        revision: document.head.clone(),
                        head_event: document.head_event.clone(),
                    };
                    options.selected_policy = if opened.revision.id != opened.document.head.id {
                        // Choosing a historical revision is an explicit checkout of
                        // a clean copy. Keep its previous navigation as a bookmark;
                        // dirty local branches still take the strict conflict path.
                        SelectedPolicy::Checkout { expected_local }
                    } else {
                        SelectedPolicy::FastForward { expected_local }
                    };
                }
            }
        }
    }
    if !opened.guard.is_current() {
        return Err("Library session changed before import.".into());
    }
    let result = native(service::Request::Merge {
        local: local.clone(),
        fetched: decoded.frame.clone(),
        selection: decoded.selection.clone(),
        options,
        private: opened.guard.is_private_local()
            && matches!(
                opened.payload.sharing,
                Some(
                    wire::WorkspaceSharing::PrivateDocumentClosure
                        | wire::WorkspaceSharing::ExplicitWholeWorkspace
                )
            ),
    })
    .await?;
    if !opened.guard.is_current() {
        return Err("Library session changed during import; local work was not changed.".into());
    }
    let Outcome::Merged(report) = result else {
        return Err("Unexpected library merge response.".into());
    };
    let mut frame = report.workspace;
    if let Some(bookmark) = report.displaced_selected {
        retain_branch(&mut frame.attachments, bookmark)?;
    }
    frame
        .validate_receipt()
        .map_err(|error| error.to_string())?;
    Ok(frame)
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Branches {
    version: u16,
    records: Vec<collagene_library_sharing::import::HeadBookmark>,
}

fn retain_branch(
    attachments: &mut Attachments,
    bookmark: collagene_library_sharing::import::HeadBookmark,
) -> Result<(), String> {
    let mut existing = attachments
        .values()
        .filter(|attachment| attachment.kind == BRANCH_KIND);
    let mut records = if let Some(attachment) = existing.next() {
        if existing.next().is_some()
            || attachment.media_type != "application/json"
            || attachment.bytes.len() > 4 * 1024 * 1024
        {
            return Err("Unsupported local branch bookmarks; import was not committed.".into());
        }
        let value: Branches = serde_json::from_slice(&attachment.bytes)
            .map_err(|_| "Malformed local branch bookmarks; import was not committed.")?;
        if value.version != 1 || value.records.len() > 128 {
            return Err("Unsupported local branch bookmarks; import was not committed.".into());
        }
        value
    } else {
        Branches {
            version: 1,
            records: vec![],
        }
    };
    if !records.records.iter().any(|old| {
        old.document.id == bookmark.document.id
            && old.document.head_event == bookmark.document.head_event
            && old.document.head == bookmark.document.head
    }) {
        if records.records.len() >= 128 {
            return Err("Local branch bookmark limit reached; export or review branches before importing another update.".into());
        }
        records.records.push(bookmark);
    }
    let bytes = serde_json::to_vec(&records).map_err(|error| error.to_string())?;
    if bytes.len() > 4 * 1024 * 1024 {
        return Err("Local branch bookmark size limit reached; import was not committed.".into());
    }
    replace_attachment(
        attachments,
        BRANCH_KIND,
        "Retained local library branches",
        bytes,
    )
}

/// Current document identity uses the same canonical workflow fingerprint as its
/// native file bytes. Reopening retains sources, never cached verification.
pub fn current_workflow(
    workflow: &collagene_core::planning::workflow::Workflow,
    id: u64,
    epoch: u64,
) -> Result<LocalDocument, String> {
    Ok(LocalDocument {
        id: format!("cloning-workflow:{id}"),
        name: workflow.name.clone(),
        revision: wire::Digest::new(workflow.fingerprint()?).map_err(|e| e.to_string())?,
        head_event: None,
        workspace_epoch: epoch,
    })
}
/// Normalize workflow sources for collection, explicit export and mutation preparation.
pub async fn prepare_workflow(
    workspace: Workspace,
    workflow: collagene_core::planning::workflow::Workflow,
) -> Result<collagene_core::planning::workflow::Workflow, String> {
    let (workflow, _bytes) = capture_workflow_parts(workspace, workflow).await?;
    Ok(workflow)
}
async fn capture_workflow_parts(
    workspace: Workspace,
    workflow: collagene_core::planning::workflow::Workflow,
) -> Result<(collagene_core::planning::workflow::Workflow, Vec<u8>), String> {
    let Outcome::WorkflowCaptured { bytes, workflow } = native(service::Request::CaptureWorkflow {
        workspace,
        workflow,
    })
    .await?
    else {
        return Err("Unexpected workflow preparation response.".into());
    };
    Ok((workflow, bytes))
}
/// Capture once, then bind the record identity to the native-normalized workflow.
pub async fn capture_workflow_record(
    workspace: Workspace,
    workflow: collagene_core::planning::workflow::Workflow,
    id: u64,
    epoch: u64,
) -> Result<(Captured, collagene_core::planning::workflow::Workflow), String> {
    let context = crate::library::persistence::context::fingerprint(&workspace.attachments);
    let (workflow, bytes) = capture_workflow_parts(workspace, workflow).await?;
    let local = current_workflow(&workflow, id, epoch)?;
    let payload = wire::Payload {
        kind: wire::PayloadKind::CloningWorkflow,
        archive_hash: wire::Digest::of(&bytes),
        bytes: wire::Blob::new(bytes).map_err(|error| error.to_string())?,
        selection: None,
        sharing: None,
    };
    payload.validate().map_err(|error| error.to_string())?;
    if payload.archive_hash != local.revision {
        return Err("Native workflow save changed its revision.".into());
    }
    Ok((
        Captured {
            local,
            payload,
            context,
        },
        workflow,
    ))
}
pub async fn decode_workflow(
    opened: &Opened,
) -> Result<collagene_core::planning::workflow::Workflow, String> {
    if !opened.guard.is_current() || opened.payload.kind != wire::PayloadKind::CloningWorkflow {
        return Err("Workflow library selection changed.".into());
    }
    opened.payload.validate().map_err(|e| e.to_string())?;
    let Outcome::WorkflowDecoded(workflow) = native(service::Request::DecodeWorkflow {
        bytes: opened.payload.bytes.as_slice().to_vec(),
    })
    .await?
    else {
        return Err("Unexpected workflow import response.".into());
    };
    if !opened.guard.is_current() || workflow.fingerprint()? != opened.payload.archive_hash.as_str()
    {
        return Err("Workflow library selection changed during import.".into());
    }
    Ok(workflow)
}

pub fn checkout_workflow(
    local: &Workspace,
    workflow: collagene_core::planning::workflow::Workflow,
    opened: &Opened,
    epoch: u64,
) -> Result<(Workspace, LocalDocument), String> {
    use collagene_core::documents::workflow_session::{Document, Session};
    let mut next = local.clone();
    let mut state = Session::from_attachments(&next.attachments)?;
    let records = bindings(&next.attachments)?;
    let clean = state
        .documents
        .iter()
        .find(|document| {
            records
                .get(&opened.remote, &format!("cloning-workflow:{}", document.id))
                .is_some_and(|binding| {
                    binding.remote_document == opened.document.id
                        && document.workflow.fingerprint().ok().as_deref()
                            == Some(binding.local_revision.as_str())
                })
        })
        .map(|document| document.id);
    let id = match clean {
        Some(id) => {
            state
                .documents
                .iter_mut()
                .find(|document| document.id == id)
                .ok_or("Missing workflow")?
                .workflow = workflow.clone();
            id
        }
        None => {
            let id = state
                .documents
                .iter()
                .map(|d| d.id)
                .max()
                .unwrap_or(0)
                .checked_add(1)
                .ok_or("Workflow identity limit reached")?;
            state.documents.push(Document {
                id,
                workflow: workflow.clone(),
            });
            id
        }
    };
    let tab = format!("cloning-workflow:{id}");
    if !state.open_tabs.contains(&tab) {
        state.open_tabs.push(tab.clone());
    }
    state.active_tab = Some(tab);
    state.destination = Some(id);
    state.validate_workspace(&next)?;
    state.store(&mut next.attachments)?;
    let info = current_workflow(&workflow, id, epoch)?;
    Ok((next, info))
}

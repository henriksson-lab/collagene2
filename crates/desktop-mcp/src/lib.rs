//! Operator-selected, saved native documents in an isolated in-process MCP.
#![cfg(not(target_arch = "wasm32"))]
use collagene_core::{documents::workspace, protocol};
use collagene_desktop_host::open_local_repository;
use collagene_lab_library::{DocumentId, PayloadKind, RevisionId};
use collagene_library_sharing::{self as sharing, Inventory};
use collagene_mcp::server::CollageneServer;
use std::{collections::BTreeSet, path::Path, str::FromStr};

pub const MAX_SELECTIONS: usize = 32;
const MAX_PRELOAD_BYTES: usize = 64 * 1024 * 1024;
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("select a saved local document as doc-32hex@revision64hex")]
    InvalidSelection,
    #[error("at most 32 unique saved document/revision selections are allowed")]
    SelectionLimit,
    #[error("native local repository is unavailable")]
    Repository,
    #[error("the exact selected saved revision is unavailable or invalid")]
    InvalidSavedRevision,
    #[error("the selected document dependency closure cannot be exported")]
    Closure,
    #[error("selected session data exceeds memory limits")]
    Capacity,
    #[error("managed MCP session storage configuration is invalid")]
    Storage,
    #[error("selected native data could not be preloaded")]
    Preload,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NativeSelection {
    pub document: DocumentId,
    pub revision: RevisionId,
}
impl NativeSelection {
    pub fn parse(text: &str) -> Result<Self, Error> {
        let (document, revision) = text.split_once('@').ok_or(Error::InvalidSelection)?;
        Ok(Self {
            document: DocumentId::parse(document).map_err(|_| Error::InvalidSelection)?,
            revision: RevisionId::parse(revision).map_err(|_| Error::InvalidSelection)?,
        })
    }
}
impl FromStr for NativeSelection {
    type Err = Error;
    fn from_str(s: &str) -> Result<Self, Error> {
        Self::parse(s)
    }
}
/// Secret-free description of exactly what entered the memory-only session.
/// The inventory is documentary scope, never inherited scientific authority.
pub struct Preloaded {
    pub selection: NativeSelection,
    pub inventory: Option<Inventory>,
    pub receipt: serde_json::Value,
}
pub struct Session {
    server: CollageneServer,
    pub preloaded: Vec<Preloaded>,
}
impl Session {
    /// Bare --mcp: no repository or managed scratch directory is opened.
    pub fn empty() -> Self {
        Self {
            server: CollageneServer::default(),
            preloaded: vec![],
        }
    }
    pub fn server(&self) -> &CollageneServer {
        &self.server
    }
    pub fn into_server(self) -> CollageneServer {
        self.server
    }
}
enum SelectedScientificSource {
    Workspace(sharing::Projection),
    Molecule(collagene_model::Molecule),
}
impl SelectedScientificSource {
    fn molecules(&self) -> impl Iterator<Item = &collagene_model::Molecule> {
        let (molecule, frame) = match self {
            Self::Molecule(molecule) => (Some(molecule), None),
            Self::Workspace(projection) => (None, Some(&projection.workspace)),
        };
        molecule
            .into_iter()
            .chain(frame.into_iter().flat_map(|frame| frame.revisions.values()))
    }
}

/// `root` is operator/shell configuration, never an MCP tool argument. Opening
/// the repository-only native factory validates its private root. No working
/// database is opened. Empty sessions do not access the configured root at all.
pub fn create(root: impl AsRef<Path>, selections: &[NativeSelection]) -> Result<Session, Error> {
    create_with_storage(root, selections, None)
}
/// Reuse the existing managed-session storage policy when the operator supplies
/// --storage-root. This path is never accepted from an MCP request.
pub fn create_with_storage(
    root: impl AsRef<Path>,
    selections: &[NativeSelection],
    managed_storage_root: Option<&Path>,
) -> Result<Session, Error> {
    if selections.len() > MAX_SELECTIONS {
        return Err(Error::SelectionLimit);
    }
    let mut seen = BTreeSet::new();
    for pin in selections {
        if !seen.insert((pin.document.as_str(), pin.revision.as_str())) {
            return Err(Error::SelectionLimit);
        }
    }
    let server = match managed_storage_root {
        Some(path) => CollageneServer::with_storage_root(path).map_err(|_| Error::Storage)?,
        None => CollageneServer::default(),
    };
    if selections.is_empty() {
        return Ok(Session {
            server,
            preloaded: vec![],
        });
    }
    let repository = open_local_repository(root).map_err(|_| Error::Repository)?;
    let mut scoped = Vec::new();
    let mut bytes = 0usize;
    for pin in selections {
        let payload = repository
            .open_document(&pin.document, Some(&pin.revision))
            .map_err(|_| Error::InvalidSavedRevision)?;
        payload
            .validate()
            .map_err(|_| Error::InvalidSavedRevision)?;
        let selected = match payload.kind {
            PayloadKind::WorkspaceArchive => {
                let selected = payload
                    .selection
                    .as_ref()
                    .ok_or(Error::InvalidSavedRevision)?;
                let frame = workspace::load_workspace(&payload.bytes)
                    .map_err(|_| Error::InvalidSavedRevision)?;
                let projected = sharing::project_scientific_document_closure(
                    &frame,
                    &sharing::Selection {
                        document_id: selected.document_id.clone(),
                        revision: selected.revision.as_str().into(),
                        head_event: selected.head_event.clone(),
                    },
                )
                .map_err(|_| Error::Closure)?;
                bytes = bytes
                    .checked_add(
                        projected
                            .workspace
                            .receipt_expanded_bytes()
                            .map_err(|_| Error::Capacity)?,
                    )
                    .ok_or(Error::Capacity)?;
                SelectedScientificSource::Workspace(projected)
            }
            PayloadKind::CloningWorkflow => return Err(Error::InvalidSavedRevision),
            PayloadKind::NativeDocument => {
                let document = protocol::document::NativeDocument::load(&payload.bytes)
                    .map_err(|_| Error::InvalidSavedRevision)?;
                bytes = bytes
                    .checked_add(
                        collagene_core::encoding::bounded_json::size(
                            &document.molecule,
                            MAX_PRELOAD_BYTES,
                        )
                        .map_err(|_| Error::Capacity)?,
                    )
                    .ok_or(Error::Capacity)?;
                SelectedScientificSource::Molecule(document.molecule)
            }
        };
        if bytes > MAX_PRELOAD_BYTES {
            return Err(Error::Capacity);
        }
        scoped.push((pin.clone(), selected));
    }
    // Admit the actual complete selected roster once. This permits an explicitly
    // selected complete foreign record batch without granting its raw package.
    let molecules = scoped
        .iter()
        .flat_map(|(_, source)| source.molecules())
        .cloned()
        .collect();
    let admitted = server
        .preload_molecules(molecules)
        .map_err(|_| Error::Preload)?;
    let admitted = admitted.structured_content.ok_or(Error::Preload)?;
    let mut preloaded = Vec::new();
    for (selection, source) in scoped {
        let (receipt, inventory) = match source {
            SelectedScientificSource::Workspace(projection) => (
                server
                    .preload_scientific_workspace(projection.workspace)
                    .map_err(|_| Error::Preload)?
                    .structured_content
                    .ok_or(Error::Preload)?,
                Some(projection.inventory),
            ),
            SelectedScientificSource::Molecule(molecule) => {
                let revision = molecule.revision();
                let document = admitted["documents"]
                    .as_array()
                    .and_then(|documents| {
                        documents
                            .iter()
                            .find(|document| document["id"].as_str() == Some(revision.as_str()))
                    })
                    .ok_or(Error::Preload)?;
                (
                    serde_json::json!({"documents":[document],"persistence":"session only","warnings":[],"warnings_truncated":false}),
                    None,
                )
            }
        };
        preloaded.push(Preloaded {
            selection,
            inventory,
            receipt,
        });
    }
    Ok(Session { server, preloaded })
}
pub async fn serve(session: Session) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
    collagene_mcp::server::serve_stdio(session.into_server()).await
}

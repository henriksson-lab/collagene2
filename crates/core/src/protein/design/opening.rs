//! Explicitly open declared sequence intent in the current native history owner.
use super::*;
use crate::{
    documents::{
        history::transition::{AnalysisOrigin, AnalysisProducer, AnalysisRecord, Transition},
        workspace::{RevisionEvent, Workspace, WorkspaceAttachment, WorkspaceDocument},
    },
    encoding::bounded_json,
};
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum OutputSelection {
    TargetProtein,
    CodingVariant { variant_id: String },
}
impl Report {
    pub fn sequence(&self, selection: &OutputSelection) -> Result<&Molecule, Error> {
        match selection {
            OutputSelection::TargetProtein => Ok(&self.target),
            OutputSelection::CodingVariant { variant_id } => {
                if !text(variant_id, 128) {
                    return Err(bad("Invalid coding output ID"));
                }
                self.variants
                    .iter()
                    .find(|v| &v.id == variant_id)
                    .and_then(|v| v.design.candidate.as_ref())
                    .ok_or_else(|| bad("Selected coding variant has no checked candidate"))
            }
        }
    }
    /// A documentary reference transition, never a reconstructed stock or fresh
    /// verification claim. All exact source parents and the report are retained.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn open_reference(
        &self,
        workspace: &Workspace,
        selection: &OutputSelection,
    ) -> Result<Workspace, Error> {
        workspace.validate()?;
        let result = self.open_reference_receipt(workspace, selection)?;
        result.validate()?;
        Ok(result)
    }
    pub fn open_reference_receipt(
        &self,
        workspace: &Workspace,
        selection: &OutputSelection,
    ) -> Result<Workspace, Error> {
        self.validate_request(workspace, &self.request)?;
        let molecule = self.sequence(selection)?;
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        let bytes = serde_json::to_vec(self).map_err(|_| Error::TooLarge)?;
        let hash = blake3::hash(&bytes).to_hex().to_string();
        let revision = molecule.revision();
        let id = format!(
            "protein-design-{}",
            bounded_json::hash(&(&self.context_revision, selection, &revision))?
        );
        let parents = self
            .sources
            .iter()
            .map(|source| source.event.event_id.clone())
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect();
        let event = RevisionEvent::new(
            id.clone(),
            revision.clone(),
            parents,
            "Opened declared protein-design sequence intent; no physical material or fresh verification",
            Transition::Analysis {
                origin: AnalysisOrigin {
                    producer: AnalysisProducer::AssemblyIntent,
                    record: AnalysisRecord::Attachment { hash: hash.clone() },
                },
            },
        )?;
        let attachment = WorkspaceAttachment {
            kind: "protein-design-v1".into(),
            name: "protein-design.json".into(),
            media_type: "application/json".into(),
            bytes,
        };
        let document = WorkspaceDocument {
            id: id.clone(),
            head: revision.clone(),
            undo: vec![],
            redo: vec![],
            head_event: Some(event.id.clone()),
            undo_events: vec![],
            redo_events: vec![],
        };
        workspace.preflight_reference_extension(molecule, &event, &document, &hash, &attachment)?;
        let mut frame = workspace.clone();
        frame
            .revisions
            .entry(revision)
            .or_insert_with(|| molecule.clone());
        frame.attachments.entry(hash).or_insert(attachment);
        frame.documents.push(document);
        frame.history.push(event);
        frame.active_document = id;
        frame.validate_receipt()?;
        Ok(frame)
    }
}

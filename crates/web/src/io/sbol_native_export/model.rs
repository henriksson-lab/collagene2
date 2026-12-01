use crate::assembly::{draft::model::Draft, library::assembly_batch_projection as projection};
use collagene_core::{
    documents::workspace::Workspace,
    formats::sbol as native,
    material::lineage::{self, EventBinding},
    protocol::schema::AnalysisJob,
};
use std::collections::BTreeSet;
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Form {
    pub namespace: String,
    pub scope: String,
    pub rows: BTreeSet<String>,
    pub statement: String,
}
#[derive(Clone, Debug)]
pub struct Capture {
    pub form: Form,
    pub context: String,
    pub epoch: u64,
    pub draft_revision: String,
    pub workspace_fingerprint: String,
}
fn draft_key(draft: &Draft, scope: &str) -> Result<String, String> {
    if scope == "implementation" {
        Ok("retained-document-only".into())
    } else {
        projection::declaration_revision(draft)
    }
}
impl Capture {
    pub fn new(
        draft: &Draft,
        workspace: Workspace,
        document_id: &str,
        form: Form,
        epoch: u64,
    ) -> Result<(Self, AnalysisJob), String> {
        let draft_revision = draft_key(draft, &form.scope)?;
        let fingerprint =
            lineage::workspace_receipt_fingerprint(&workspace).map_err(|e| e.to_string())?;
        let ids = native::Ids {
            namespace: form.namespace.clone(),
        };
        let (context, job) = match form.scope.as_str() {
            "selected" => {
                let matrix = projection::sbol_selected(draft, &form.rows)?;
                let context = native::selected_revision(&workspace, &matrix, &ids)
                    .map_err(|e| e.to_string())?;
                (
                    context,
                    AnalysisJob::ExportSbolSelectedLibrary {
                        workspace,
                        matrix,
                        ids,
                    },
                )
            }
            "cartesian" => {
                let design = projection::sbol_design(draft)?;
                let context = native::design_revision(&workspace, &design, &ids)
                    .map_err(|e| e.to_string())?;
                (
                    context,
                    AnalysisJob::ExportSbolLibraryDesign {
                        workspace,
                        design,
                        ids,
                    },
                )
            }
            "implementation" => {
                let document = workspace
                    .documents
                    .iter()
                    .find(|d| d.id == document_id)
                    .ok_or("The exact retained source document is unavailable.")?;
                let event = EventBinding {
                    document_id: document.id.clone(),
                    event_id: document
                        .head_event
                        .clone()
                        .ok_or("The selected source has no retained event.")?,
                    revision: document.head.clone(),
                };
                let claim = native::PhysicalImplementationClaim {
                    event,
                    statement: form.statement.clone(),
                };
                let context = native::implementation_revision(&workspace, &claim, &ids)
                    .map_err(|e| e.to_string())?;
                (
                    context,
                    AnalysisJob::ExportSbolImplementation {
                        workspace,
                        claim,
                        ids,
                    },
                )
            }
            _ => return Err("Choose which native data to export.".into()),
        };
        Ok((
            Self {
                form,
                context,
                epoch,
                draft_revision,
                workspace_fingerprint: fingerprint,
            },
            job,
        ))
    }
    pub fn current(
        &self,
        draft: &Draft,
        workspace: &Workspace,
        form: &Form,
        epoch: u64,
    ) -> Result<(), String> {
        if &self.form != form
            || self.epoch != epoch
            || draft_key(draft, &self.form.scope)? != self.draft_revision
            || lineage::workspace_receipt_fingerprint(workspace).map_err(|e| e.to_string())?
                != self.workspace_fingerprint
        {
            return Err("The exact library, selected event, workspace or export settings changed. Prepare a fresh export.".into());
        }
        Ok(())
    }
}

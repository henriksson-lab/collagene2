//! Current native SBOL export actions, sharing the one core source exporter.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::{DocumentRef, WorkspaceRef},
    tools::assembly::combinatorial_tools::{LibraryDesign, LibraryRequest},
};
use collagene_core::{
    formats::sbol as native,
    material::lineage::EventBinding,
    planning::combinatorial::{SelectedMatrix, batch::RowRequest},
};
use collagene_design_exchange::ExportIds;
use rmcp::{ErrorData, model::CallToolResult};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;

#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Source {
    Sequence {
        document: DocumentRef,
        ids: ExportIds,
    },
    Library {
        workspace: WorkspaceRef,
        design: LibraryDesign,
        ids: native::Ids,
    },
    SelectedLibrary {
        workspace: WorkspaceRef,
        matrix: LibraryRequest,
        ids: native::Ids,
    },
    Implementation {
        workspace: WorkspaceRef,
        event: EventBinding,
        statement: String,
        ids: native::Ids,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub source: Source,
    pub accept_omissions: bool,
}
fn source_shape(design: &LibraryDesign) -> Result<(), ErrorData> {
    if !design.material_bindings.is_empty()
        || design.bins.iter().flat_map(|b| &b.choices).any(|c| {
            !matches!(
                c.preparation,
                None | Some(collagene_core::cloning::assembly::recipe::Preparation::WholeLinear)
            ) || c.treatment.is_some()
                || c.generation.is_some()
                || c.anneal_bottom.is_some()
        })
    {
        return Err(bad(
            "source-only SBOL export refuses saved/material/prepared sources instead of accepting capsule JSON",
        ));
    }
    Ok(())
}
impl CollageneServer {
    pub(crate) fn sbol_export_native(&self, args: Query) -> Result<CallToolResult, ErrorData> {
        bounded_json_size(&args.source, 32 << 20)?;
        let generated = match args.source {
            Source::Sequence { document, ids } => {
                return self.sbol_export_native_sequence(document, ids, args.accept_omissions);
            }
            Source::Library {
                workspace,
                design,
                ids,
            } => {
                let frame = self.session.restore_workspace(&workspace)?;
                source_shape(&design)?;
                let design = design.into_native(&frame)?;
                native::export_design(&frame, &design, &ids).map_err(bad)?
            }
            Source::SelectedLibrary {
                workspace,
                matrix,
                ids,
            } => {
                let frame = self.session.restore_workspace(&workspace)?;
                if let Some(design) = &matrix.design {
                    source_shape(design)?;
                }
                for row in &matrix.rows {
                    if let RowRequest::Ready(row) = row {
                        if let Some(overrides) = &row.overrides {
                            for prep in &overrides.preparations {
                                if !matches!(prep.preparation,None|Some(collagene_core::cloning::assembly::recipe::Preparation::WholeLinear)) || prep.treatment.is_some() || prep.generation.is_some() {
                                    return Err(bad("prepared/material source changes cannot be passed as opaque SBOL export inputs"));
                                }
                            }
                        }
                    }
                }
                let request = matrix.into_native(&frame)?;
                let design = request
                    .design
                    .ok_or_else(|| bad("source library is unavailable"))?;
                let constructs = request
                    .rows
                    .into_iter()
                    .map(|row| match row {
                        RowRequest::Ready(row) => Ok(row),
                        RowRequest::DraftError { id, message, .. } => {
                            Err(bad(format!("{id}: {message}")))
                        }
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                native::export_selected(&frame, &SelectedMatrix { design, constructs }, &ids)
                    .map_err(bad)?
            }
            Source::Implementation {
                workspace,
                event,
                statement,
                ids,
            } => {
                let frame = self.session.restore_workspace(&workspace)?;
                native::export_implementation(
                    &frame,
                    &native::PhysicalImplementationClaim { event, statement },
                    &ids,
                )
                .map_err(bad)?
            }
        };
        generated
            .validate_binding(&generated.context_revision)
            .map_err(bad)?;
        #[derive(Serialize)]
        struct Review<'a> {
            context_revision: &'a str,
            source_events: &'a [EventBinding],
            derivations: &'a [String],
            issues: &'a [collagene_design_exchange::Issue],
            proposed_graph_bytes: usize,
            proposed_graph_blake3: String,
            authority: &'static str,
        }
        let review_text = bounded_json_limit(
            &Review {
                context_revision: &generated.context_revision,
                source_events: &generated.source_events,
                derivations: &generated.derivations,
                issues: &generated.issues,
                proposed_graph_bytes: generated.bytes.len(),
                proposed_graph_blake3: blake3::hash(&generated.bytes).to_hex().to_string(),
                authority: "Complete documentary export review. This is not an importable plan, native material receipt or experimental verification.",
            },
            8 << 20,
        )?;
        let issues = generated.issues.iter().take(40).collect::<Vec<_>>();
        if !args.accept_omissions && !generated.issues.is_empty() {
            let review_artifact = self.session.text_artifact(
                review_text,
                "application/json",
                "sbol-native-review.json",
            )?;
            return output(json!({
                "state": "review_required",
                "context_revision": generated.context_revision,
                "issues": issues,
                "issues_total": generated.issues.len(),
                "issues_omitted": generated.issues.len().saturating_sub(40),
                "artifact_id": null,
                "review_artifact_id": review_artifact,
                "limitations_in_artifact": true,
                "authority":"Documentary source choices only; no physical or experimental verification. Repeat the exact request with accept_omissions=true after review."
            }));
        }
        let bytes = generated.bytes.len();
        let hash = blake3::hash(&generated.bytes).to_hex().to_string();
        let text = String::from_utf8(generated.bytes).map_err(bad)?;
        let (review_artifact, artifact) = self.session.paired_text_artifacts([
            (review_text, "application/json", "sbol-native-review.json"),
            (text, "application/ld+json", "design.sbol.jsonld"),
        ])?;
        let summary = json!({
            "state": "prepared",
            "context_revision": generated.context_revision,
            "profile": collagene_design_exchange::PROFILE,
            "artifact_id": artifact,
            "review_artifact_id": review_artifact,
            "bytes": bytes,
            "blake3": hash,
            "mime_type": "application/ld+json",
            "filename": "design.sbol.jsonld",
            "derivations": generated.derivations,
            "source_events": generated.source_events,
            "issues": issues,
            "issues_total": generated.issues.len(),
            "issues_omitted": generated.issues.len().saturating_sub(40),
            "limitations_in_artifact": true,
            "authority":"Documentary source choices and explicit declarations. No native stock, scientific verification, experimental success or fabrication is certified."
        });
        bounded_json_size(&summary, 512 << 10)?;
        output(summary)
    }
}

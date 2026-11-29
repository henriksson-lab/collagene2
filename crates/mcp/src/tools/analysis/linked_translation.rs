//! Exact retained translation reconstruction and read-only nucleotide projection.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::WorkspaceRef,
};
use collagene_core::sequence::translation_reference::linked as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Action {
    Inspect,
    Export { format: native::Format },
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LinkedTranslationQuery {
    pub workspace: WorkspaceRef,
    pub request: native::Request,
    pub action: Action,
}

#[tool_router(router = linked_translation_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Inspect or export actual source codons for selected protein intervals only when the immutable workspace retains the exact native Translation ancestor, source event and policy. Fresh native Rust translation must reproduce the complete current protein. Reverse, joined and origin-spanning locations use actual biological-path coordinates; repeated identical source calls are explicitly unsupported. Protein-only imports, changed protein/policy and unretained ancestry cannot acquire coordinates. Inspect returns bounded codon previews plus complete JSON; Export produces TSV or nucleotide FASTA from those actual oriented codons. Frame/trailing bases and an omitted CDS terminal stop do not gain residue indices. This does not validate CDR interpretation, expression, function, experimental outcome or physical stock; no workspace/material writes and no imported report authority."
    )]
    pub(crate) async fn inspect_linked_translation(
        &self,
        Parameters(args): Parameters<LinkedTranslationQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        args.request.limits.validate().map_err(bad)?;
        bounded_json_size(&args.request, 64 * 1024)?;
        let server = self.clone();
        self.compute(move || {
            let workspace = server.session.restore_workspace(&args.workspace)?;
            match args.action {
                Action::Inspect => {
                    let context = native::revision(&workspace, &args.request).map_err(bad)?;
                    let report = native::inspect(&workspace, &args.request).map_err(bad)?;
                    report
                        .validate_request(&workspace, &args.request)
                        .map_err(bad)?;
                    let intervals = report
                        .intervals
                        .iter()
                        .map(|interval| {
                            json!({
                                "interval": interval.interval,
                                "codon_count": interval.codons.len(),
                                "codons": interval.codons.iter().take(32).collect::<Vec<_>>(),
                                "codon_preview_truncated": interval.codons.len() > 32
                            })
                        })
                        .collect::<Vec<_>>();
                    let mut summary = json!({
                        "workspace": args.workspace,
                        "context_revision": context,
                        "protein": report.protein,
                        "source": report.source,
                        "translation_event": report.translation_event,
                        "source_alphabet": report.source_alphabet,
                        "options": report.options,
                        "code": report.code,
                        "protein_length": report.protein_length,
                        "translated_bases": report.translated_bases,
                        "trailing_bases": report.trailing_bases,
                        "terminal_stop_omitted": report.terminal_stop_omitted,
                        "intervals": intervals,
                        "statement": report.statement
                    });
                    bounded_json_size(&summary, 512 * 1024 - 1024)?;
                    let artifact = server.session.text_artifact(
                        bounded_json_limit(&report, native::MAX_REPORT_BYTES)?,
                        "application/json",
                        "linked-translation.json",
                    )?;
                    summary["artifact_id"] = json!(artifact);
                    output(summary)
                }
                Action::Export { format } => {
                    let context =
                        native::export_revision(&workspace, &args.request, format.clone())
                            .map_err(bad)?;
                    let exported =
                        native::export(&workspace, &args.request, format).map_err(bad)?;
                    exported.validate_binding(&context).map_err(bad)?;
                    let byte_count = exported.bytes.len();
                    let text = String::from_utf8(exported.bytes).map_err(bad)?;
                    let artifact = server.session.text_artifact(
                        text,
                        exported.format.mime(),
                        exported.format.filename(),
                    )?;
                    output(json!({
                        "workspace": args.workspace,
                        "context_revision": context,
                        "request_revision": exported.request_revision,
                        "format": exported.format,
                        "artifact_id": artifact,
                        "filename": exported.filename,
                        "mime": exported.mime,
                        "byte_count": byte_count,
                        "statement": native::STATEMENT
                    }))
                }
            }
        })
        .await
    }
}

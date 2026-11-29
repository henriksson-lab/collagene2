//! Native source-bound protein handoff, not a cloning/material planner.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_size, output},
    },
    session::{
        ArtifactData,
        references::{EvidenceRef, WorkspaceRef},
    },
};
use collagene_core::protein::design as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompileQuery {
    pub workspace: WorkspaceRef,
    pub request: native::Request,
    /// Explicitly retain target and checked coding candidates as immutable reference documents.
    pub install_sequences: bool,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportQuery {
    pub workspace: WorkspaceRef,
    pub report: EvidenceRef,
    pub format: native::ExportFormat,
}
#[tool_router(router=protein_design_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Compile an ordered protein design from exact retained workspace protein-source events, zero-based half-open AA intervals and explicit literal AA linkers. Distinct occurrence IDs preserve repeated source copies. Optional coding variants use existing ordinary-codon constraints and Uniform/Explicit caller preferences or an exact installed observed host-codon profile; no host expression, promoter-strength, folding or success model is inferred. Returns source/annotation mapping, bounded native statuses and complete JSON. install_sequences explicitly publishes target and independently checked coding candidates atomically as immutable reference documents, never physical material. Internal stops/ambiguous selected calls refuse; a terminal stop is an explicit separate choice."
    )]
    pub(crate) async fn compile_protein_design(
        &self,
        Parameters(args): Parameters<CompileQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        args.request.validate().map_err(bad)?;
        let server = self.clone();
        self.compute(move|| {
            let workspace=server.session.restore_workspace(&args.workspace)?;
            let report=native::compile(&workspace,&args.request).map_err(bad)?;
            report.validate_request(&workspace,&args.request).map_err(bad)?;
            let mut response=json!({
                "workspace":args.workspace,"context_revision":report.context_revision,"report_revision":report.report_revision,
                "sources":report.sources,"target_name":report.target.name,"target_length":report.target.sequence.len(),
                "target_preview":report.target.sequence.as_str().chars().take(160).collect::<String>(),
                "target_preview_truncated":report.target.sequence.len()>160,"segments":report.segments,
                "annotation_feature_count":report.target.features.len(),"coding_source_revision":report.coding_source_revision,
                "variants":report.variants.iter().map(|row|json!({"id":row.id,"preferences":row.design.options.preferences,
                    "genetic_code":row.design.options.genetic_code,"status":row.design.status,"search_complete":row.design.search_complete,
                    "optimality_proven":row.design.optimality_proven,"candidate_available":row.design.candidate.is_some(),
                    "checker_satisfies":row.design.candidate_check.as_ref().and_then(|c|c.satisfies)})).collect::<Vec<_>>(),
                "work":report.work,"statement":report.statement,"material_authority":"none"
            });
            bounded_json_size(&response,512*1024-16384)?;
            let (artifact,documents)=server.session.protein_design_outputs(&report,args.install_sequences)?;
            response["report"]=json!({"id":artifact,"revision":artifact});
            response["documents"]=json!(documents);
            output(response)
        }).await
    }
    #[tool(
        description = "Export an exact retained protein-design report under the same immutable source workspace without rerunning coding search. Formats are complete JSON, source-occurrence mapping TSV, printable HTML, declared target FASTA or an explicitly named checked coding-variant FASTA. Refuses wrong workspace/report pins and variants without a checked candidate. No document mutation or physical material authority."
    )]
    pub(crate) async fn export_protein_design(
        &self,
        Parameters(args): Parameters<ExportQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move|| {
            let workspace=server.session.restore_workspace(&args.workspace)?;
            let report={
                let store=server.session.store.lock().unwrap();
                if args.report.id.len()!=64 || !args.report.id.bytes().all(|b|b.is_ascii_digit() || (b'a'..=b'f').contains(&b)) || args.report.id!=args.report.revision {return Err(bad("Report reference revision differs"));}
                let artifact=store.artifacts.get(&args.report.id).ok_or_else(||bad("Report unavailable"))?;
                if artifact.filename!="protein-design.json" || artifact.mime_type!="application/json" {return Err(bad("Not a native protein-design report"));}
                let ArtifactData::Text(text)=&artifact.data else{return Err(bad("Report is not JSON"));};
                if text.len()>native::MAX_REPORT_BYTES {return Err(bad("Report exceeds native bound"));}
                serde_json::from_str::<native::Report>(text).map_err(bad)?
            };
            let exported=report.export(&workspace,args.format).map_err(bad)?;
            // Native closed format selects fixed names/MIMEs; no caller-supplied path.
            let (mime,filename)=match &exported.format {
                native::ExportFormat::ReportJson=>("application/json","protein-design.json"),
                native::ExportFormat::MappingTsv=>("text/tab-separated-values","protein-design-mapping.tsv"),
                native::ExportFormat::Html=>("text/html","protein-design.html"),
                native::ExportFormat::TargetFasta=>("text/plain","protein-design-target.faa"),
                native::ExportFormat::CodingVariantFasta{..}=>("text/plain","protein-design-coding.fna"),
            };
            let summary=json!({"context_revision":exported.context_revision,"report_revision":exported.report_revision,
                "export_revision":exported.export_revision,"format":exported.format,"filename":exported.filename,"mime":exported.mime});
            bounded_json_size(&summary,16*1024)?;
            let id=server.session.text_artifact(exported.text,mime,filename)?;
            let mut summary=summary;summary["artifact_id"]=json!(id);output(summary)
        }).await
    }
}

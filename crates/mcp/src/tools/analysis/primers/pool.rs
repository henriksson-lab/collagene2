//! Stateless supplied-pool advice through the same native workspace/event owner.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_size, output},
    },
    session::references::WorkspaceRef,
};
use collagene_core::cloning::pcr::pool as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub workspace: WorkspaceRef,
    pub request: native::Request,
}
#[tool_router(router=primer_pool_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Analyze an explicit supplied oligo pool against exact retained reference events in an immutable workspace. Uses shared bounded native work for single-primer metrics, every homo/cross contiguous complementarity screen, selected-reference binding and exact cross-primer PCR geometries (both roles, self priming, circular one-turn spans and declared tails). Contiguous structure screens remain runs. The required-nullable structures opt-in additionally assesses full ordered DNA hairpins/self/cross reference energies at fixed 37 C / 1 M NaCl / pH 7 through one global bounded native energy batch; these are separate from PCR-buffer duplex Tm, not concentrations, an overall physical MFE or success probabilities. Requested/effective limits, every unsupported/unassessed occurrence index and missing parameter coverage remain explicit. Explicit intended pair IDs and reference intervals label matching predictions; all other products are unlisted, not automatically biological off-targets. Unsupported mismatch/ambiguous amplification remains unassessed, while binding thermodynamics retains supported/unavailable facts. Complete native JSON artifact includes every assessed/unsearched/limited roster row and extractable predicted sequences. No documents, plans or physical stocks are published."
    )]
    pub(crate) async fn analyze_primer_pool(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        args.request.validate().map_err(bad)?;
        let server = self.clone();
        self.compute(move || {
            let workspace = server.session.restore_workspace(&args.workspace)?;
            let report = native::assess(&workspace, &args.request).map_err(bad)?;
            report
                .validate_request(&workspace, &args.request)
                .map_err(bad)?;
            let mut summary = compact(&report, &args.workspace);
            bounded_json_size(&summary, 512 * 1024 - 16384)?;
            bounded_json_size(&report, native::MAX_REPORT_BYTES)?;
            let text = serde_json::to_string(&report).map_err(bad)?;
            let artifact = server.session.text_artifact(
                text,
                "application/json",
                "primer-pool-analysis.json",
            )?;
            summary["artifact_id"] = json!(artifact);
            output(summary)
        })
        .await
    }
}

fn compact(report: &native::Report, workspace: &WorkspaceRef) -> serde_json::Value {
    json!({
    "workspace":workspace,"context_revision":report.context_revision,"complete":report.complete,"scope":report.scope,"usage":report.usage,
    "reference_energies":energy_summary(report),
    "oligo_count":report.singles.len(),"interaction_count":report.interactions.len(),"reference_count":report.references.len(),"amplicon_scan_count":report.scans.len(),"amplicon_count":report.amplicons.len(),
    "interactions":report.interactions.iter().take(25).map(|r|json!({"a":report.request.collection.oligos[r.a].id,"b":report.request.collection.oligos[r.b].id,"state":r.state,"contiguous_run":r.screen.as_ref().map(|screen|json!({"longest":screen.max_run,"physical_three_prime":screen.max_three_prime_run}))})).collect::<Vec<_>>(),
    "references":report.references.iter().map(|r|json!({"role":report.request.references[r.reference_index].id,"name":r.name,"state":r.state,"binding_hits":r.binding.as_ref().map(|b|b.search.hits.len())})).collect::<Vec<_>>(),
    "amplicons":report.amplicons.iter().enumerate().take(25).map(|(index,a)|json!({"index":index,"reference":report.request.references[a.reference_index].id,"template_start":a.forward_start,"template_length":a.template_length,"crosses_origin":a.crosses_origin,"length":a.sequence.len(),"intended_indices":a.intended_indices,"roles":a.roles.iter().take(25).collect::<Vec<_>>(),"role_count":a.roles.len(),"roles_truncated":a.roles.len()>25})).collect::<Vec<_>>(),
    "display_truncated":report.interactions.len()>25||report.amplicons.len()>25,"material_authority":"none"
             })
}

fn energy_summary(report: &native::Report) -> serde_json::Value {
    let Some(review) = &report.structures else {
        return serde_json::Value::Null;
    };
    let rows=(0..review.edge_count.min(25)).map(|index| {
        let kind=native::structure_edge_kind(report.singles.len(),index);
        let sources=match kind {
            Some(native::StructureEdgeKind::Hairpin{oligo})=>vec![report.request.collection.oligos[oligo].id.as_str()],
            Some(native::StructureEdgeKind::Dimer{a,b})=>vec![report.request.collection.oligos[a].id.as_str(),report.request.collection.oligos[b].id.as_str()],
            None=>vec![],
        };
        let mut row=json!({"index":index,"kind":if matches!(kind,Some(native::StructureEdgeKind::Hairpin{..})){"hairpin"}else{"dimer"},"oligo_ids":sources});
        match review.edge(&report.request,index) {
            Ok(native::StructureEdgeState::Unsupported(reason))=>{row["state"]=json!("unsupported");row["reason"]=json!(reason.label());},
            Ok(native::StructureEdgeState::Unavailable(reason))=>{row["state"]=json!("unassessed");row["reason"]=json!(reason.label());},
            Ok(native::StructureEdgeState::Native(value))=>{
                row["state"]=json!(value.state);
                if let Some(value)=&value.report {
                    row["best_evaluated_microkcal_per_mol"]=json!(value.best_evaluated_energy_microkcal_per_mol);
                    row["search_complete"]=json!(value.search_complete);
                    row["parameter_coverage_complete"]=json!(value.parameter_coverage_complete);
                    row["best_trace_retained"]=json!(value.best_trace_retained);
                    row["retained_traces"]=json!(value.retained.len());
                }
            },
            Err(_)=>{row["state"]=json!("invalid_mapping");},
        }
        row
    }).collect::<Vec<_>>();
    json!({"requested":true,"reference_conditions":"unmodified DNA; 37 C; 1 M NaCl; pH 7","requested_settings":report.request.structures,"effective_limits":review.effective_limits,"limited_by_parent_work":review.limited_by_parent_work,"limited_by_parent_output":review.limited_by_parent_output,"usage":review.usage,"edge_count":review.edge_count,"rows":rows,"display_truncated":review.edge_count>25,"scope":"reference folded-state energy, not overall MFE, PCR activity or success probability"})
}

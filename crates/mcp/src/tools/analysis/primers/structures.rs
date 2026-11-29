//! Bounded reference-condition energies; no material or verification authority.
use crate::server::{
    CollageneServer,
    response::{bad, bounded_json_size, output},
};
use collagene_core::cloning::pcr::primers::thermodynamics::structure as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub request: native::BatchRequest,
}

#[tool_router(router=oligo_structure_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Evaluate bounded DNA hairpin, homodimer and heterodimer searches under an explicitly selected primary unbranched energy profile at 37 C / 1 M NaCl / no Mg / pH7. Ordered oligos include declared tails. Actual physical 3-prime pairing constraints are optional explicit objectives; dangling or unpaired bases do not satisfy them. One shared work/live-memory/trace/evaluation allowance covers the exact supplied interaction roster. Reports retain coordinates, signed energy terms, source-family citations and separately distinguish search limits, missing parameters and trace retention. The best evaluated stacking state is not a complete physical MFE, structure Tm, equilibrium probability, PCR-success prediction or material verification. Other temperatures/ions are unavailable for this profile. Does not edit source documents or publish material."
    )]
    pub(crate) async fn analyze_oligo_structures(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        args.request.validate().map_err(bad)?;
        let server = self.clone();
        self.compute(move || {
            let mut budget = native::Budget::new(args.request.limits().map_err(bad)?).map_err(bad)?;
            let report = native::assess(&args.request, &mut budget).map_err(bad)?;
            report.validate_request(&args.request).map_err(bad)?;
            bounded_json_size(&report, native::MAX_BATCH_BYTES)?;
            let mut summary = json!({
                "engine":report.engine,
                "context_revision":report.context_revision,
                "parameter_revision":report.parameter_revision,
                "scope":report.scope,
                "search_complete":report.search_complete,
                "interaction_count":report.rows.len(),
                "usage":report.usage_after,
                "interactions":report.rows.iter().take(25).map(|row| {
                    let request = &args.request.requests[row.request_index];
                    json!({
                        "index":row.request_index,
                        "mode":request.mode,
                        "profile":request.profile.label(),
                        "conditions":request.conditions,
                        "strands":request.strands.iter().map(|strand| &strand.id).collect::<Vec<_>>(),
                        "state":row.state,
                        "search_complete":row.report.as_ref().map(|result| result.search_complete),
                        "parameter_coverage_complete":row.report.as_ref().map(|result| result.parameter_coverage_complete),
                        "trace_retention_complete":row.report.as_ref().map(|result| result.trace_retention_complete),
                        "best_evaluated_kcal_per_mol":row.report.as_ref().and_then(|result| result.best_evaluated_energy_microkcal_per_mol).map(|value| value as f64 / 1_000_000.),
                        "retained_structure_count":row.report.as_ref().map(|result| result.retained.len()),
                    })
                }).collect::<Vec<_>>(),
                "display_truncated":report.rows.len() > 25,
                "material_authority":"none",
            });
            bounded_json_size(&summary, 512 * 1024 - 16384)?;
            let text = serde_json::to_string(&report).map_err(bad)?;
            let artifact = server.session.text_artifact(
                text,
                "application/json",
                "oligo-structure-energies.json",
            )?;
            summary["artifact_id"] = json!(artifact);
            output(summary)
        }).await
    }
}

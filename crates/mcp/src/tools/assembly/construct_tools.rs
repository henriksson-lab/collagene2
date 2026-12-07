//! High-level construction requests over the canonical workflow planner.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, output},
    },
    tools::assembly::intents::BoundInput,
};
use collagene_core::planning::{construct, plan::PlanInput};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
use std::collections::BTreeSet;

#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, BoundInput, 8>")]
    pub inputs: Vec<BoundInput>,
    pub request: construct::Request,
}

#[tool_router(router = construct_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Recommended first design tool: describe a desired edit or ordered assembly from pinned source selections. Resolves exact native annotations and source geometry, creates one canonical workflow and returns its deterministic assessment. Does not invent materials or establish laboratory success. Full canonical workflow and evidence are retained in the returned artifact."
    )]
    pub(crate) async fn plan_construct(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            if args.inputs.is_empty() || args.inputs.len() > construct::MAX_SOURCES {
                return Err(bad("Choose 1–8 pinned source documents."));
            }
            let inputs = {
                let store = server.session.store.lock().unwrap();
                let mut seen = BTreeSet::new();
                args.inputs
                    .iter()
                    .map(|binding| {
                        if binding.id.is_empty()
                            || binding.id.len() > 64
                            || !seen.insert(binding.id.as_str())
                        {
                            return Err(bad(
                                "Source aliases must be distinct and contain 1–64 bytes.",
                            ));
                        }
                        let molecule = store.document(&binding.document)?;
                        Ok(PlanInput {
                            id: binding.id.clone(),
                            revision: molecule.revision(),
                            molecule: molecule.clone(),
                        })
                    })
                    .collect::<Result<Vec<_>, ErrorData>>()?
            };
            let report = construct::plan(&inputs, &args.request).map_err(bad)?;
            report.resolved.validate_receipt().map_err(bad)?;
            let workflow_artifact = server.session.binary_artifact(
                report.resolved.workflow.encode().map_err(bad)?,
                "application/vnd.collagene.workflow",
                "cloning-workflow.cg2workflow",
            )?;
            let evidence = json!({
                "inputs": args.inputs,
                "request": args.request,
                "report": report,
            });
            let artifact = server.session.text_artifact(
                bounded_json_limit(&evidence, 16 << 20)?,
                "application/json",
                "construct-workflow.json",
            )?;
            let target = &report.target;
            let assessment = &report.resolved.assessment;
            let verification = report.verification.as_ref().map(|verification| {
                json!({
                    "status": verification.status,
                    "engine_version": verification.engine_version,
                    "plan_revision": verification.plan_revision,
                    "target_revision": verification.target_revision,
                    "exhaustive_alternative_search": verification.exhaustive_alternative_search,
                    "finding_count": verification.findings.len(),
                    "findings": verification.findings.iter().take(20).collect::<Vec<_>>(),
                    "findings_truncated": verification.findings.len() > 20,
                    "assumptions": verification.assumptions.iter().take(10).collect::<Vec<_>>(),
                    "assumptions_truncated": verification.assumptions.len() > 10,
                })
            });
            let product = assessment.product.as_ref().map(|molecule| {
                json!({
                    "name": molecule.name,
                    "length": molecule.sequence.len(),
                    "topology": molecule.topology,
                    "revision": molecule.revision(),
                })
            });
            let steps = &report.resolved.workflow.plan.steps;
            let step_cards = steps.iter().enumerate().take(32).map(|(index, step)| {
                json!({"index": index, "kind": step.label(), "operation": step})
            }).collect::<Vec<_>>();
            output(json!({
                "request_fingerprint": report.resolved.request_fingerprint,
                "method": report.method,
                "used_sources": report.used_sources,
                "contributions": report.contributions,
                "edit": report.edit,
                "target": {
                    "name": target.name,
                    "length": target.sequence.len(),
                    "topology": target.topology,
                    "revision": target.revision(),
                },
                "assessment": {
                    "status": assessment.status,
                    "detail": assessment.detail,
                    "product": product,
                },
                "verification": verification,
                "step_count": steps.len(),
                "steps": step_cards,
                "steps_complete": steps.len() <= 32,
                "artifact_id": artifact,
                "workflow_artifact_id": workflow_artifact,
            }))
        })
        .await
    }
}

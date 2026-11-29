//! Explicit control comparisons of one immutable retained cloning candidate.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, output},
    },
    session::references::PlanRef,
};
use collagene_core::{documents::transfer::Candidate, planning::controls};
use rmcp::{ErrorData, model::CallToolResult};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Action {
    Inspect {
        request: controls::Request,
    },
    Export {
        proposal: controls::Request,
        request: controls::export::Request,
    },
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub plan: PlanRef,
    pub action: Action,
}
impl CollageneServer {
    pub(crate) async fn requested_controls(
        &self,
        args: Query,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            let proposal = match &args.action {
                Action::Inspect { request } => request,
                Action::Export { proposal, request } => {
                    request.validate().map_err(bad)?;
                    proposal
                }
            };
            proposal.validate().map_err(bad)?;
            if proposal.expected_plan_revision != args.plan.plan_revision {
                return Err(bad("control request names another plan"));
            }
            let (candidate, target) = {
                let store = server.session.store.lock().unwrap();
                let saved = store
                    .plans
                    .get(&args.plan.plan_revision)
                    .ok_or_else(|| bad("unknown exact plan revision"))?;
                // Borrowed resource/geometry admission before copying saved models.
                collagene_model::bounds::native_frame_preflight(
                    saved
                        .plan
                        .inputs
                        .iter()
                        .map(|input| &input.molecule)
                        .chain(std::iter::once(&saved.target)),
                    collagene_core::formats::sequence::MAX_IMPORT_BYTES,
                )
                .map_err(bad)?;
                collagene_core::material::capsule::plan_preflight(&saved.plan).map_err(bad)?;
                (Candidate::new(saved.plan.clone()), saved.target.clone())
            };
            match args.action {
                Action::Inspect { request } => {
                    let report = controls::inspect(&candidate, &target, &request, &mut || false)
                        .map_err(bad)?;
                    let artifact = server.session.text_artifact(
                        bounded_json_limit(&report, controls::MAX_REPORT_BYTES)?,
                        "application/json",
                        "control-proposals.json",
                    )?;
                    let controls = report
                        .controls
                        .iter()
                        .map(|control| {
                            json!({
                                "id": control.id,
                                "source": control.source,
                                "source_revision": control.source_revision,
                                "comparison_ids": control.comparison_ids,
                                "name": control.molecule.name,
                                "bases": control.molecule.sequence.len(),
                                "topology": control.molecule.topology,
                            })
                        })
                        .collect::<Vec<_>>();
                    output(json!({
                        "state": "requested-reference-controls",
                        "plan_revision": report.plan_revision,
                        "context_revision": report.context_revision,
                        "report_revision": report.report_revision,
                        "target_revision": report.target_revision,
                        "intended_status": report.intended_status,
                        "intended_failed_checks": report.intended_failed_checks,
                        "intended_blocked_checks": report.intended_blocked_checks,
                        "outcomes": report.outcomes,
                        "artifact_id": artifact,
                        "scope": controls::STATEMENT,
                        "controls": controls,
                    }))
                }
                Action::Export { proposal, request } => {
                    let exported = controls::export::prepare(
                        &candidate,
                        &target,
                        &proposal,
                        &request,
                        &mut || false,
                    )
                    .map_err(bad)?;
                    let size = exported.bytes.len();
                    let artifact = server.session.binary_artifact(
                        exported.bytes,
                        exported.selection.mime(),
                        exported.selection.filename(),
                    )?;
                    output(json!({
                        "state": "control-reference-export",
                        "artifact_id": artifact,
                        "encoding": "base64",
                        "filename": exported.filename,
                        "mime_type": exported.mime,
                        "bytes": size,
                        "context_revision": exported.context_revision,
                        "report_revision": exported.report_revision,
                        "content_revision": exported.content_revision,
                        "warnings": exported.warnings,
                    }))
                }
            }
        })
        .await
    }
}

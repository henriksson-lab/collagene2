//! Joint native placement inquiry over one existing plan and explicit events.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::{MAX_ITEMS, MAX_STORE_BYTES, StoredPlan, references::WorkspaceRef},
};
use collagene_core::{
    cloning::golden_gate::hierarchical_fusion as native,
    material::lineage::{EventBinding, InputEventBinding},
};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;

#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BoundPlan {
    pub workspace: WorkspaceRef,
    pub plan_revision: String,
    pub target: EventBinding,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, InputEventBinding, 64>")]
    pub inputs: Vec<InputEventBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, native::Reaction, 8>")]
    pub reactions: Vec<native::Reaction>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 128>")]
    pub mutable_preparations: Vec<usize>,
    pub limits: native::Limits,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InspectQuery {
    pub source: BoundPlan,
    pub offset: usize,
    pub limit: usize,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MaterializeQuery {
    pub source: BoundPlan,
    pub selection: native::Selection,
}
impl CollageneServer {
    fn joint_source(
        &self,
        source: BoundPlan,
    ) -> Result<
        (
            collagene_core::documents::workspace::Workspace,
            native::Request,
            collagene_model::Molecule,
        ),
        ErrorData,
    > {
        if source.plan_revision.len() != 64
            || !source
                .plan_revision
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        {
            return Err(bad("Choose an exact current plan revision"));
        }
        bounded_json_size(&source, native::MAX_REPORT_BYTES)?;
        source.limits.validate().map_err(bad)?;
        let workspace = self.session.restore_workspace(&source.workspace)?;
        let store = self.session.store.lock().unwrap();
        let saved = store
            .plans
            .get(&source.plan_revision)
            .ok_or_else(|| bad("Unknown candidate plan revision"))?;
        collagene_core::material::capsule::plan_resource_preflight(&saved.plan).map_err(bad)?;
        collagene_model::bounds::model_preflight(&[&saved.target]).map_err(bad)?;
        bounded_json_size(
            &(&saved.plan, &saved.target, &source),
            native::MAX_REPORT_BYTES,
        )?;
        let request = native::Request {
            plan: saved.plan.clone(),
            target: source.target,
            inputs: source.inputs,
            reactions: source.reactions,
            mutable_preparations: source.mutable_preparations,
            limits: source.limits,
        };
        request.preflight(&workspace).map_err(bad)?;
        Ok((workspace, request, saved.target.clone()))
    }
}
#[tool_router(router = hierarchical_fusion_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Inspect joint Golden Gate junction placements in one stored multi-stage plan. Supply an immutable workspace and exact independent target/input event bindings, explicit reaction assay profiles/formulations, mutable PCR steps, placement windows and work limits. Keeps native intended paths and verifies each retained candidate with the ordinary verifier. Returns paged changes, paths, verification and separate search/eligibility/objective completeness, with conditional pairing comparisons in details and a complete bounded JSON artifact. Best among searched candidates is not a global optimum or an experimental success probability. No product, stock or saved run is created."
    )]
    pub(crate) async fn inspect_hierarchical_fusion(
        &self,
        Parameters(args): Parameters<InspectQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        if args.limit == 0 || args.limit > 20 {
            return Err(bad("Choose a candidate page size 1–20"));
        }
        let server = self.clone();
        self.compute(move || {
            let (workspace, request, _) = server.joint_source(args.source)?;
            let report = native::inspect(&workspace, &request).map_err(bad)?;
            report.validate_request(&workspace, &request).map_err(bad)?;
            if args.offset > report.candidates.len() {
                return Err(bad("Candidate offset exceeds retained alternatives"));
            }
            let end = args
                .offset
                .saturating_add(args.limit)
                .min(report.candidates.len());
            let candidates =
                report.candidates[args.offset..end]
                    .iter()
                    .map(|candidate| {
                        let paths = candidate.reactions.iter().map(|reaction| {
                    let conditional = json!({
                        "weight": reaction.weight,
                        "class": reaction.score.as_ref().map(|score| &score.class),
                        "log_fidelity": reaction.score.as_ref()
                            .and_then(|score| score.log_overall_fidelity),
                    });
                    json!({
                        "assembly_step": reaction.assembly_step,
                        "intended_path": reaction.scope.selected_path,
                        "circular": reaction.scope.circular,
                        "carryover_sources": reaction.scope.carryover_sources,
                        "pool_enumeration_complete": reaction.scope.enumeration_complete,
                        "unavailable": reaction.scope.unavailable,
                        "conditional_pairing": conditional,
                    })
                }).collect::<Vec<_>>();
                        json!({
                            "selection": candidate.selection,
                            "edited_plan_revision": candidate.edited_plan_revision,
                            "verification_status": candidate.status,
                            "paths": paths,
                            "conditional_objective": candidate.objective,
                            "rebound_binding_count": candidate.rebound_bindings.len(),
                        })
                    })
                    .collect::<Vec<_>>();
            let mut summary = json!({
                "context_revision": report.context_revision,
                "workspace_fingerprint": report.workspace_fingerprint,
                "plan_revision": report.plan_revision,
                "report_revision": report.report_revision,
                "candidate_count": report.candidates.len(),
                "offset": args.offset,
                "next_offset": end,
                "done": end == report.candidates.len(),
                "candidates": candidates,
                "domain_complete": report.domain_complete,
                "eligibility_complete": report.eligibility_complete,
                "known_objective_complete": report.known_objective_complete,
                "limit": report.limit,
                "counters": report.counters,
                "exact_pcr_work": report.exact_pcr_work,
                "cleavage_work": report.cleavage_work,
                "native_evaluations": report.native_evaluations,
                "capture_work": report.capture_work,
                "endpoint_call_lookups": report.endpoint_call_lookups,
                "diagnostics": report.diagnostics.iter().take(20).collect::<Vec<_>>(),
                "diagnostics_page_truncated": report.diagnostics.len() > 20,
                "diagnostics_omitted": report.diagnostics_omitted,
                "statement": report.statement,
                "mutation": "none",
            });
            bounded_json_size(&summary, 512 * 1024 - 1024)?;
            let artifact = server.session.text_artifact(
                bounded_json_limit(&report, native::MAX_REPORT_BYTES)?,
                "application/json",
                "hierarchical-fusion.json",
            )?;
            summary["artifact_id"] = json!(artifact);
            output(summary)
        })
        .await
    }

    #[tool(
        description = "Freshly materialize one explicitly selected joint Golden Gate placement from the same immutable workspace, plan, event bindings and settings. The selection includes its exact candidate pin, ordered shifts and explicit acknowledgement for incomplete native verification. Reconstructs and verifies through the canonical native owner, then registers the edited candidate plan and provides its complete bounded verification artifact. Does not install material, publish stock, record a run or infer experimental success. Use export_candidate for the current binary candidate; later source use still needs ordinary native reconstruction."
    )]
    pub(crate) async fn materialize_hierarchical_fusion(
        &self,
        Parameters(args): Parameters<MaterializeQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            let parent_revision = args.source.plan_revision.clone();
            let (workspace, request, target) = server.joint_source(args.source)?;
            let context = native::revision(&workspace, &request).map_err(bad)?;
            let selection_revision = native::selection_revision(&context, &args.selection).map_err(bad)?;
            let result = native::materialize(&workspace, &request, &args.selection).map_err(bad)?;
            result.validate_request(&workspace, &request).map_err(bad)?;
            result.validate_selection_binding(&selection_revision).map_err(bad)?;
            let revision = result.plan.revision();
            let artifact = server.session.text_artifact(
                bounded_json_limit(&result, native::MAX_REPORT_BYTES)?,
                "application/json",
                "hierarchical-fusion-materialized.json",
            )?;
            let response = output(json!({
                "parent_plan_revision": parent_revision,
                "plan_revision": revision,
                "context_revision": context,
                "selection_revision": selection_revision,
                "selection": result.selection,
                "verification_status": result.verification.status,
                "artifact_id": artifact,
                "state": "candidate",
                "material_installed": false,
                "scope": "Fresh native assessment under the retained explicit assumptions; no physical stock created.",
            }))?;
            let mut store = server.session.store.lock().unwrap();
            if !store.plans.contains_key(&revision) {
                if store.plans.len() >= MAX_ITEMS {
                    return Err(bad("Candidate plan limit reached"));
                }
                let size = bounded_json_size(&(&result.plan, &target), MAX_STORE_BYTES)?;
                store.reserve(size)?;
                store.plans.insert(revision, StoredPlan {
                    plan: result.plan,
                    target,
                });
            }
            Ok(response)
        }).await
    }
}

//! Explicit live-plan reaction inquiry and fresh-key selection, never stock import.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::{MAX_ITEMS, MAX_STORE_BYTES, StoredPlan},
};
use collagene_core::cloning::golden_gate::{plan_reaction as native, prepared::Selection};
use rmcp::{ErrorData, model::CallToolResult};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InspectQuery {
    pub plan_revision: String,
    pub step_index: usize,
    pub offset: usize,
    pub limit: usize,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SelectQuery {
    pub plan_revision: String,
    pub step_index: usize,
    pub selection: Selection,
}
impl CollageneServer {
    fn live_reaction_source(&self, revision: &str) -> Result<StoredPlan, ErrorData> {
        let store = self.session.store.lock().unwrap();
        let saved = store
            .plans
            .get(revision)
            .ok_or_else(|| bad("Unknown candidate plan revision"))?;
        collagene_core::material::capsule::plan_resource_preflight(&saved.plan).map_err(bad)?;
        collagene_model::bounds::model_preflight(&[&saved.target]).map_err(bad)?;
        collagene_core::encoding::bounded_json::preflight(
            &(&saved.plan, &saved.target),
            native::MAX_BYTES,
        )
        .map_err(bad)?;
        Ok(saved.clone())
    }
    pub(crate) async fn live_reaction_inspect(
        &self,
        args: InspectQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            if args.limit == 0 || args.limit > 50 {
                return Err(bad("Choose a candidate page size 1–50"));
            }
            let saved = server.live_reaction_source(&args.plan_revision)?;
            let request = native::Request { plan: saved.plan, step_index: args.step_index };
            let report = request.inspect(&saved.target).map_err(bad)?;
            report.validate_binding(&request.revision(&saved.target).map_err(bad)?).map_err(bad)?;
            let count = report.pool.as_ref().map_or(0, |pool| pool.candidates.len());
            if args.offset > count {
                return Err(bad("Candidate page starts after the retained pool"));
            }
            let end = args.offset.saturating_add(args.limit).min(count);
            let candidates = report.pool.as_ref().map(|pool| {
                pool.candidates.iter().enumerate()
                    .skip(args.offset).take(end - args.offset)
                    .map(|(index, candidate)| {
                        let path = candidate.path.iter().map(|part| {
                            let fragment = &pool.fragments[part.fragment];
                            json!({
                                "source_index": fragment.source_index,
                                "fragment_index": fragment.fragment_index,
                                "reverse": part.reverse,
                            })
                        }).collect::<Vec<_>>();
                        json!({
                            "candidate_index": index,
                            "length": candidate.duplex.top.len(),
                            "topology": candidate.duplex.topology,
                            "restriction_site_free": candidate.restriction_site_free,
                            "recut_assessment_complete": candidate.cleavage.complete,
                            "recut_sites": candidate.recut_sites.len(),
                            "directed_sequence_key": candidate.directed_sequence_key,
                            "physical_sequence_key": candidate.physical_sequence_key,
                            "path": path,
                        })
                    }).collect::<Vec<_>>()
            }).unwrap_or_default();
            let diagnostics = report.diagnostics.iter().take(20).map(|finding| {
                json!({
                    "rule": finding.rule,
                    "verdict": finding.verdict,
                    "scope": finding.scope,
                    "message": finding.message.chars().take(1024).collect::<String>(),
                    "message_truncated": finding.message.chars().take(1025).count() > 1024,
                })
            }).collect::<Vec<_>>();
            let sources = report.pool.as_ref().map(|pool| {
                pool.sources.iter().map(|source| json!({
                    "source_index": source.source_index,
                    "name": source.name,
                    "revision": source.revision,
                    "recognition_site_count": source.recognition_sites.len(),
                })).collect::<Vec<_>>()
            });
            let warnings = report.pool.as_ref().map(|pool| {
                pool.warnings.iter().take(10)
                    .map(|warning| warning.chars().take(1024).collect::<String>())
                    .collect::<Vec<_>>()
            });
            let artifact = server.session.text_artifact(
                bounded_json_limit(&report, native::MAX_BYTES)?,
                "application/json",
                "live-golden-gate-reaction.json",
            )?;
            output(json!({
                "plan_revision": args.plan_revision,
                "step_index": args.step_index,
                "context_revision": report.context_revision,
                "state": "reaction-inquiry",
                "verified": false,
                "templates": report.templates,
                "options": report.options,
                "upstream_states": report.upstream_states,
                "diagnostic_count": report.diagnostics.len(),
                "diagnostics": diagnostics,
                "pool_available": report.pool.is_some(),
                "sources": sources,
                "warning_count": report.pool.as_ref().map_or(0, |pool| pool.warnings.len()),
                "warnings": warnings,
                "carryover_sources": report.pool.as_ref().map(|pool| &pool.carryover_sources),
                "enumeration_complete": report.pool.as_ref().is_some_and(|pool| pool.enumeration_complete),
                "exhaustive_mixture_search": false,
                "truncation_reasons": report.pool.as_ref().map(|pool| &pool.truncation_reasons),
                "candidate_count": count,
                "offset": args.offset,
                "next_offset": end,
                "done": end == count,
                "candidates": candidates,
                "artifact_id": artifact,
                "authority": report.scope,
            }))
        }).await
    }
    pub(crate) async fn live_reaction_select(
        &self,
        args: SelectQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            let saved = server.live_reaction_source(&args.plan_revision)?;
            let request = native::Request { plan: saved.plan, step_index: args.step_index };
            let selected = request.select(&saved.target,&args.selection).map_err(bad)?;
            selected.validate_binding(&request.selection_revision(&saved.target,&args.selection).map_err(bad)?).map_err(bad)?;
            let revision = selected.plan.revision();
            // Build the response and admit the single insert before publishing it.
            let response = output(json!({
                "plan_revision": revision,
                "parent_plan_revision": args.plan_revision,
                "step_index": args.step_index,
                "context_revision": selected.context_revision,
                "selection": args.selection,
                "state": "candidate",
                "verified": false,
                "authority": "Exact path selected by fresh native inquiry; no product or stock created. Verify the full plan against its unchanged target. Use export_candidate for the binary plan artifact.",
            }))?;
            let mut store = server.session.store.lock().unwrap();
            if !store.plans.contains_key(&revision) {
                if store.plans.len() >= MAX_ITEMS {
                    return Err(bad("Candidate plan limit reached"));
                }
                let size = bounded_json_size(&(&selected.plan,&saved.target),MAX_STORE_BYTES)?;
                store.reserve(size)?;
                store.plans.insert(revision,StoredPlan {plan:selected.plan,target:saved.target});
            }
            Ok(response)
        }).await
    }
}

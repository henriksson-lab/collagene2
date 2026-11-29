use crate::server::CollageneServer;
use crate::server::response::bad;
use crate::server::response::bounded_json_limit;
use crate::server::response::output;
use crate::session::references::WorkspaceRef;
use crate::tools::assembly::TopoSourceRef;
use crate::tools::assembly::intents::BoundInput;
use crate::tools::assembly::topo_graph_tools;
use rmcp::ErrorData;
use rmcp::model::CallToolResult;
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
use std::collections::BTreeSet;

use collagene_core::cloning::{
    golden_gate::fusion_rank as ranking, ligation::profiles, topo::preparation as topo_preparation,
};
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ListQuery {}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScoreQuery {
    pub profile: profiles::ProfileRef,
    pub ends: Vec<String>,
    #[serde(default)]
    pub physical_competitors: Vec<String>,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RankQuery {
    pub inputs: Vec<BoundInput>,
    pub request: ranking::Request,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TopoQuery {
    pub sources: Vec<TopoSourceRef>,
    pub declaration: topo_graph_tools::Declaration,
    #[serde(deserialize_with = "Option::deserialize")]
    pub origin_workspace: Option<WorkspaceRef>,
    #[serde(deserialize_with = "Option::deserialize")]
    pub template: Option<topo_graph_tools::BoundTemplate>,
}
impl CollageneServer {
    pub(crate) async fn published_profiles_list(
        &self,
        _args: ListQuery,
    ) -> Result<CallToolResult, ErrorData> {
        self.compute(move||output(json!({"catalog_revision":profiles::catalog_revision().map_err(bad)?,
            "profiles":profiles::list().map_err(bad)?,"verified":false,
            "authority":"Published experimental frequency data under its exact cited conditions, separately attributed CC-BY data. Profiles do not establish actual supplied enzyme formulation, reaction yield or physical compatibility."}))).await
    }
    pub(crate) async fn published_profile_score(
        &self,
        args: ScoreQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move||{
            let report=profiles::score_with_competitors(&args.profile,&args.ends,&args.physical_competitors).map_err(bad)?;
            report.validate_binding(&profiles::score_revision_with_competitors(&args.profile,&args.ends,&args.physical_competitors).map_err(bad)?).map_err(bad)?;
            let artifact=server.session.text_artifact(bounded_json_limit(&report,16*1024*1024)?,"application/json","published-ligation-frequency-score.json")?;
            output(json!({"state":"conditional-published-frequency-estimate","verified":false,"report":report,"artifact_id":artifact}))
        }).await
    }
    pub(crate) async fn published_fusion_rank(
        &self,
        args: RankQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            let inputs = server.fusion_sources(&args.inputs, &args.request.design)?;
            let report = ranking::inspect(&inputs, &args.request).map_err(bad)?;
            report.validate_binding(
                &ranking::inspect_revision(&inputs, &args.request).map_err(bad)?,
            ).map_err(bad)?;
            let ranked = report.ranked.iter().take(20).map(|row| {
                let candidate = report.search.candidates.iter()
                    .find(|candidate| candidate.id == row.candidate_id)
                    .ok_or_else(|| bad("Ranked placement is absent from its current retained evidence"))?;
                let selection = collagene_core::cloning::golden_gate::fusion_design::Selection {
                    context_revision: report.search.context_revision.clone(),
                    candidate_id: candidate.id.clone(),
                    shifts: candidate.shifts.clone(),
                };
                Ok(json!({
                    "rank": row.rank, "candidate_id": row.candidate_id, "score": row.score,
                    "shifts": candidate.shifts, "fusions": candidate.fusions,
                    "selection": selection,
                }))
            }).collect::<Result<Vec<_>, ErrorData>>()?;
            let artifact = server.session.text_artifact(
                bounded_json_limit(&json!({"inputs":args.inputs,"report":report}),32*1024*1024)?,
                "application/json", "ranked-golden-gate-fusions.json",
            )?;
            output(json!({
                "state":"advisory-best-found-fusion-ranking", "verified":false,
                "context_revision":report.context_revision,
                "selection_context_revision":report.search.context_revision,
                "metadata":report.metadata, "ranked":ranked,
                "retention":report.search.retention,
                "states_examined":report.search.states_examined,
                "feasible_candidates":report.search.feasible_candidates,
                "candidates_scored":report.search.candidates_scored,
                "retained_count":report.search.candidates.len(),
                "search_work":report.search.search_work,
                "scoring_work":report.search.scoring_work,
                "search_complete":report.search.search_complete,
                "scoring_complete":report.scoring_complete,
                "limit":report.search.limit,
                "limits":report.limits, "warnings":report.warnings, "artifact_id":artifact,
                "authority":"Best found among scored placements under the exact declared published experiment and finite constraints. An incomplete geometry or scoring search does not establish a global optimum or absence of better placements. Retention capacity bounds stored best-found sets, not the search prefix. No reaction winner, recipe, intended DNA or physical product is selected. Explicitly materialize the complete selection, including signed shifts, then freshly verify its full preparation."
            }))
        }).await
    }

    pub(crate) async fn topo_compile_preparation(
        &self,
        args: TopoQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move||{
            let (declaration,template)=server.hydrate_topo_declaration(&args.declaration,args.origin_workspace.as_ref(),args.template.as_ref())?;
            let compiled=topo_preparation::compile(&declaration).map_err(bad)?;
            {let store=server.session.store.lock().unwrap();let mut seen=BTreeSet::new();let mut refs=vec![];let mut sources=vec![];
                for source in &args.sources {if source.role.trim().is_empty()||source.role.len()>256||!seen.insert(source.role.as_str()){return Err(bad("unique bounded preparation source roles required"));}refs.push(store.document(&source.document)?);sources.push(collagene_core::planning::plan::TopoSource{role:source.role.clone(),source:collagene_core::planning::plan::Source::Input(source.role.clone())});}
                collagene_core::cloning::topo::run_preparation::source_inputs(&sources,&refs,&compiled.request,template.as_ref()).map_err(bad)?;
            }
            let artifact=server.session.text_artifact(bounded_json_limit(&json!({"sources":args.sources,"declaration":args.declaration,"origin_workspace":args.origin_workspace,"template":args.template,"compiled":compiled}),32*1024*1024)?,"application/json","topo-preparation-declaration.json")?;
            let compact=json!({"request":topo_graph_tools::Preparation::from_native(&compiled.request),"vector_strands":compiled.vector_strands,"insert_strands":compiled.insert_strands,"directional":compiled.directional,"assumptions":compiled.assumptions});
            output(json!({"state":"declared-preparation","verified":false,"sources":args.sources,"origin_workspace":args.origin_workspace,"template":args.template,"compiled":compact,"artifact_id":artifact,"authority":"Current source-bound compiler instructions only. Saved graph/template records are owned native declarations; full chemistry is freshly replayed by inspection. Resume reuses existing insert calls and does not synthesize another insert or activation."}))
        }).await
    }
}

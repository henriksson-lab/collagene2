//! Fresh native saved-source inspection; report documents never become stock.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::WorkspaceRef,
};
use collagene_core::cloning::recombination::physical;
use rmcp::{ErrorData, model::CallToolResult};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Action {
    Discover { exchange: physical::Exchange },
    Inspect { request: physical::Request },
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InspectQuery {
    pub workspace: WorkspaceRef,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, physical::BoundSource, 5>"
    )]
    pub sources: Vec<physical::BoundSource>,
    pub action: Action,
}
impl CollageneServer {
    pub(crate) async fn physical_recombination_inspect(
        &self,
        args: InspectQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move||{
            bounded_json_size(&(&args.sources,&args.action),2*1024*1024)?;
            let workspace=server.session.restore_workspace(&args.workspace)?;
            match args.action {
                Action::Discover {exchange} => {
                    let context=physical::discovery_revision(&workspace,&args.sources,&exchange).map_err(bad)?;
                    let discovery=physical::discover_bound(&workspace,&args.sources,&exchange).map_err(bad)?;
                    discovery.validate_binding(&context).map_err(bad)?;
                    discovery.validate_request(&workspace,&args.sources,&exchange).map_err(bad)?;
                    let selections=discovery.geometry.selections();
                    let candidates=selections.iter().map(|selection|{
                        let document=discovery.geometry.selected_document(selection).map_err(bad)?;
                        Ok(json!({"selection":selection,"length":document.sequence.len(),"topology":document.topology}))
                    }).collect::<Result<Vec<_>,ErrorData>>()?;
                    let artifact=server.session.text_artifact(bounded_json_limit(&discovery,32*1024*1024)?,"application/json","physical-recombination-discovery.json")?;
                    output(json!({"action":"Discover","workspace":args.workspace,"sources":args.sources,
                        "exchange":exchange,"context_revision":discovery.context_revision,
                        "model_version":physical::MODEL_VERSION,
                        "geometry_revision":discovery.geometry.geometry_revision(),"complete":discovery.geometry.complete(),
                        "states":discovery.states,
                        "components":candidates,"artifact_id":artifact,"verified":false,
                        "authority":"Read-only bounded reference geometry from the exact supplied native sources. Choose an explicit returned selection and call Inspect with a completed-exchange/activity hypothesis. Discovery does not establish chemical admissibility, activity, experimental success, preferred products or isolated material. No product document or physical stock was published."}))
                }
                Action::Inspect {request} => {
                    let context=physical::inspect_revision(&workspace,&args.sources,&request).map_err(bad)?;
                    let inspection=physical::inspect(&workspace,&args.sources,&request).map_err(bad)?;
                    inspection.validate_binding(&context).map_err(bad)?;
                    inspection.validate_request(&workspace,&args.sources,&request).map_err(bad)?;
                    let report=&inspection.report;
                    let components=report.components.iter().map(|component|json!({
                        "component_id":component.component_id,"reference_revision":component.reference_revision,
                        "state_revision":component.state_revision,"duplex":component.duplex,
                        "modifications":component.modifications,"mapping_count":component.mappings.len(),
                        "exchange_bond_count":component.bonds.len()
                    })).collect::<Vec<_>>();
                    let artifact=server.session.text_artifact(bounded_json_limit(&inspection,32*1024*1024)?,"application/json","physical-recombination-inspection.json")?;
                    output(json!({"action":"Inspect","workspace":args.workspace,"sources":args.sources,"request":request,
                        "engine_version":report.engine_version,"model_version":report.model_version,
                        "context_revision":inspection.context_revision,"native_context_revision":report.context_revision,
                        "complete":report.complete,"components":components,"reservations":report.reservations,
                        "warnings":report.warnings,"citations":report.citations,"artifact_id":artifact,"verified":false,
                        "authority":"Conditional completed-exchange reconstruction under the exact declared substrate activity hypothesis. All reciprocal components and actual inherited strand/modification mappings are retained. No activity tolerance, experimental success, preferred biological winner, purification or selection is established. The artifact is documentary evidence; use the canonical PhysicalRecombine operation in propose_plan with an independent target and actual source preparations for a separately verified design. No material or product document was published."}))
                }
            }
        }).await
    }
}

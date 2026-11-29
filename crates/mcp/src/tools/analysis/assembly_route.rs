//! Read-only projection of exact retained native material dependencies.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::WorkspaceRef,
};
use collagene_core::material::route as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

fn node_page() -> usize {
    16
}
fn edge_page() -> usize {
    32
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AssemblyRouteQuery {
    pub workspace: WorkspaceRef,
    pub request: native::Request,
    #[serde(default)]
    pub node_start: usize,
    #[serde(default = "node_page")]
    pub max_nodes: usize,
    #[serde(default)]
    pub edge_start: usize,
    #[serde(default = "edge_page")]
    pub max_edges: usize,
}

fn preview(text: &native::DisplayText) -> serde_json::Value {
    let mut end = text.value.len().min(256);
    while !text.value.is_char_boundary(end) {
        end -= 1;
    }
    json!({
        "value": &text.value[..end],
        "complete": text.complete && end == text.value.len(),
        "summary_truncated": end != text.value.len()
    })
}

#[tool_router(router = assembly_route_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Project documentary assembly dependencies from one exact saved material selection in an immutable workspace. Returns retained native run/derivation/graph identities and distinct operand occurrences, recorded historical assessments, explicit frontiers and completeness. Original operands stop at exact selected events; history parent links and equal DNA do not imply incorporation. This does not replay reconstruction, assess current availability, publish stock or prove per-base physical ancestry. Request accepts a native MaterialSelection and display limits only, never arbitrary capsule JSON or an imported report. Paged compact output accompanies the complete bounded native JSON artifact, including all retained frontiers and omissions."
    )]
    pub(crate) async fn inspect_assembly_route(
        &self,
        Parameters(args): Parameters<AssemblyRouteQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        if !(1..=32).contains(&args.max_nodes) || !(1..=64).contains(&args.max_edges) {
            return Err(bad("Route page sizes must be nodes 1..32 and edges 1..64"));
        }
        args.request.limits.validate().map_err(bad)?;
        bounded_json_size(&args.request, 64 * 1024)?;
        let server = self.clone();
        self.compute(move || {
            let workspace = server.session.restore_workspace(&args.workspace)?;
            let context = native::revision(&workspace, &args.request).map_err(bad)?;
            let report = native::project(&workspace, &args.request).map_err(bad)?;
            report.validate_binding(&context).map_err(bad)?;
            report
                .validate_request(&workspace, &args.request)
                .map_err(bad)?;
            if args.node_start > report.nodes.len() || args.edge_start > report.edges.len() {
                return Err(bad("Route offset exceeds the retained node or edge count"));
            }
            let node_end = args
                .node_start
                .saturating_add(args.max_nodes)
                .min(report.nodes.len());
            let edge_end = args
                .edge_start
                .saturating_add(args.max_edges)
                .min(report.edges.len());
            let nodes = report.nodes[args.node_start..node_end]
                .iter()
                .map(|node| {
                    json!({
                        "id": node.id,
                        "identity": node.identity,
                        "title": preview(&node.title),
                        "operation": node.operation.as_ref().map(preview),
                        "recorded": node.recorded
                    })
                })
                .collect::<Vec<_>>();
            let mut summary = json!({
                "workspace": args.workspace,
                "engine_version": report.engine_version,
                "context_revision": report.context_revision,
                "workspace_fingerprint": report.workspace_fingerprint,
                "report_revision": report.report_revision,
                "request": report.request,
                "root_node": report.root_node,
                "complete": report.complete,
                "fresh_assessment_performed": report.fresh_assessment_performed,
                "limits_hit": report.limits_hit,
                "node_count": report.nodes.len(),
                "node_start": args.node_start,
                "next_node_start": node_end,
                "nodes_done": node_end == report.nodes.len(),
                "nodes_page_truncated": args.node_start != 0 || node_end != report.nodes.len(),
                "nodes": nodes,
                "edge_count": report.edges.len(),
                "edge_start": args.edge_start,
                "next_edge_start": edge_end,
                "edges_done": edge_end == report.edges.len(),
                "edges_page_truncated": args.edge_start != 0 || edge_end != report.edges.len(),
                "edges": &report.edges[args.edge_start..edge_end],
                "boundary_count": report.boundaries.len(),
                "boundaries": report.boundaries.iter().take(32).collect::<Vec<_>>(),
                "boundaries_preview_truncated": report.boundaries.len() > 32,
                "statement": report.statement,
                "persistence": "session evidence only"
            });
            // Existing session quota admission publishes the artifact only after
            // both the compact reply and full retained report are bounded.
            bounded_json_size(&summary, 1024 * 1024 - 1024)?;
            let artifact = server.session.text_artifact(
                bounded_json_limit(&report, native::MAX_REPORT_BYTES)?,
                "application/json",
                "assembly-route.json",
            )?;
            summary["artifact_id"] = json!(artifact);
            output(summary)
        })
        .await
    }
}

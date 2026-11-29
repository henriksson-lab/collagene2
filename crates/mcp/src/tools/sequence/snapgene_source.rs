//! Stateless inspection of immutable original-source data; no imported report authority.
use crate::{
    server::{
        CollageneServer,
        response::{bad, output},
    },
    session::references::DocumentRef,
};
use collagene_core::formats::snapgene::inspection;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub document: DocumentRef,
}
#[tool_router(router=snapgene_source_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Inspect the exact original SnapGene file retained by an immutable document. Returns ordered full oligos, distinct source binding/components, imported history labels and bounded decoded snapshot DNA with explicit unsupported losses. Binding coordinates are zero-based inclusive. These are documentary source assertions, never native verified ancestry, stock, PCR/annealing authority or experimental confirmation. No history is executed and no document/artifact is published."
    )]
    pub(crate) async fn inspect_snapgene_source(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            let molecule = {
                let store = server.session.store.lock().unwrap();
                let source = store.document(&args.document)?;
                inspection::revision(source).map_err(bad)?;
                source.clone()
            };
            let report = inspection::inspect(&molecule).map_err(bad)?;
            report.validate_request(&molecule).map_err(bad)?;
            output(json!({"document":args.document,"inspection":report}))
        })
        .await
    }
}

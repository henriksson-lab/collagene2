//! A request-scoped native MCP session, containing only the submitted document.
use collagene_mcp::server::CollageneServer;
use collagene_model::Molecule;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};

mod cards;
mod errors;

pub(crate) const MAX_TOOL_RESULT_BYTES: usize = 16 << 10;

type Client = RunningService<RoleClient, ()>;
pub(crate) struct Session {
    client: Client,
    task: tokio::task::JoinHandle<()>,
    server: CollageneServer,
    admission: std::sync::Arc<tokio::sync::OwnedSemaphorePermit>,
    pub document: Value,
    source_length: usize,
}
impl Drop for Session {
    fn drop(&mut self) {
        self.server.close_compute();
        self.task.abort();
        if self.server.has_pending_compute() {
            // Native blocking work cannot be aborted with its HTTP future. Keep
            // the host admission slot until that existing job has released its
            // MCP compute permit, including after cancellation or timeout.
            let admission = self.admission.clone();
            let server = self.server.clone();
            if let Ok(runtime) = tokio::runtime::Handle::try_current() {
                runtime.spawn(async move {
                    let _admission = admission;
                    while server.has_pending_compute() {
                        tokio::time::sleep(std::time::Duration::from_millis(50)).await;
                    }
                });
            }
        }
    }
}
impl Session {
    pub async fn open(
        molecule: &Molecule,
        admission: tokio::sync::OwnedSemaphorePermit,
    ) -> Result<Self, String> {
        let server = CollageneServer::default();
        let bytes =
            collagene_core::protocol::save_document(molecule).map_err(|error| error.to_string())?;
        let result = server
            .preload_document_bytes(&bytes)
            .map_err(|_| "Could not prepare the current plasmid for analysis.")?;
        let summary = result
            .structured_content
            .ok_or("Missing current plasmid summary.")?;
        let document = &summary["documents"][0];
        if !document["id"].is_string() || !document["revision"].is_string() {
            return Err("Missing current plasmid reference.".into());
        }
        let document = json!({"id":document["id"],"revision":document["revision"]});
        let (server_io, client_io) = tokio::io::duplex(65536);
        let worker = server.clone();
        let task = tokio::spawn(async move {
            if let Ok(service) = worker.serve(server_io).await {
                let _ = service.waiting().await;
            }
        });
        let client = match ().serve(client_io).await {
            Ok(client) => client,
            Err(_) => {
                task.abort();
                return Err("Could not start native sequence analysis.".into());
            }
        };
        Ok(Self {
            client,
            task,
            server,
            admission: std::sync::Arc::new(admission),
            document,
            source_length: molecule.sequence.len(),
        })
    }
    pub async fn definitions(&self) -> Result<Vec<Value>, String> {
        self.client
            .list_tools(Default::default())
            .await
            .map_err(|_| "Could not load native analysis tools.")?
            .tools
            .iter()
            .map(|tool| {
                serde_json::to_value(tool).map_err(|_| "Invalid native tool definition.".into())
            })
            .collect()
    }
    async fn call(&self, name: &str, arguments: Value) -> Result<Value, String> {
        let arguments = arguments
            .as_object()
            .ok_or("Tool arguments must be a JSON object.")?
            .clone();
        let response = self
            .client
            .call_tool(CallToolRequestParams::new(name.to_owned()).with_arguments(arguments))
            .await
            .map_err(|error| errors::transport(name, error))?;
        if response.is_error == Some(true) {
            let text = response
                .content
                .iter()
                .filter_map(|content| content.as_text().map(|text| text.text.as_str()))
                .collect::<Vec<_>>()
                .join(" ");
            return Err(errors::rejected(name, &text));
        }
        response
            .structured_content
            .ok_or("Native analysis returned no result.".into())
    }
    pub async fn execute(&self, name: &str, arguments: Value) -> Result<Value, String> {
        let native_arguments =
            crate::tools::prepare(name, arguments.clone(), &self.document, self.source_length)?;
        let result = self.call(name, native_arguments).await?;
        // Literal DNA and artifact pages retain exact text and native offsets.
        // Host argument bounds guarantee their ordinary encoded envelope fits.
        if matches!(name, "read_sequence_region" | "read_artifact") {
            if !cards::within_budget(&result) {
                return Err("The literal result page exceeds the chat envelope. Request a smaller explicit region or artifact page.".into());
            }
            return Ok(result);
        }
        let card = cards::project(name, &result, &arguments);
        let existing_artifact = result
            .get("artifact_id")
            .and_then(Value::as_str)
            .map(str::to_owned);
        let (artifact, artifact_error) = match existing_artifact {
            Some(artifact) => (Some(artifact), None),
            None => match self.server.retain_json_artifact(result).await {
                Ok(artifact) => (Some(artifact), None),
                Err(error) => (None, Some(errors::rejected(name, &error.message))),
            },
        };
        card.finish(&self.document, artifact, artifact_error)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test]
    async fn literal_current_document_preserves_features_and_blocks_foreign_references() {
        let mut molecule =
            Molecule::dna("test", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap();
        molecule.features.push(collagene_model::Feature {
            kind: "CDS".into(),
            location: collagene_model::Location::range(0, 9),
            needs_review: false,
            qualifiers: vec![
                ("gene".into(), Some("test_gene".into())),
                ("codon_start".into(), Some("1".into())),
            ],
        });
        let admission = std::sync::Arc::new(tokio::sync::Semaphore::new(1))
            .acquire_owned()
            .await
            .unwrap();
        let session = Session::open(&molecule, admission).await.unwrap();
        let report = session
            .execute("translate_cds", json!({"feature_index":0}))
            .await
            .unwrap();
        assert_eq!(report["coordinate_convention"], "one-based inclusive");
        assert_eq!(report["spans"][0]["first_base"], 1);
        assert_eq!(report["spans"][0]["last_base"], 9);
        assert_eq!(report["complete_under_model"], true);
        assert!(
            session
                .execute(
                    "translate_cds",
                    json!({"document":{"id":"other","revision":"other"},"feature_index":0})
                )
                .await
                .is_err()
        );
        assert!(
            session
                .execute(
                    "read_artifact",
                    json!({"artifact_id":"0".repeat(64),"start":0,"max_bytes":100})
                )
                .await
                .is_err()
        );
    }
    #[tokio::test]
    async fn compact_catalog_retains_native_evidence_and_actionable_argument_errors() {
        let molecule =
            Molecule::dna("catalog", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap();
        let admission = std::sync::Arc::new(tokio::sync::Semaphore::new(1))
            .acquire_owned()
            .await
            .unwrap();
        let session = Session::open(&molecule, admission).await.unwrap();
        let card = session
            .execute("lookup_enzyme_catalog", json!({"query":""}))
            .await
            .unwrap();
        assert!(cards::within_budget(&card));
        assert!(!card["enzymes"].as_array().unwrap().is_empty());
        assert_eq!(card["presentation"]["bound_document"], session.document);
        let artifact = card["artifact_id"].as_str().unwrap();
        let page = session
            .execute("read_artifact", json!({"artifact_id":artifact,"start":0}))
            .await
            .unwrap();
        assert!(!page["text"].as_str().unwrap().is_empty());
        assert_eq!(page["encoding"], "utf-8");
        let error = session
            .call(
                "read_sequence_region",
                json!({"document":session.document,"start":0}),
            )
            .await
            .unwrap_err();
        assert!(error.contains("end"), "{error}");
        assert!(!error.contains("Native sequence analysis failed"));
        let error = session
            .execute("read_sequence_region", json!({"start":0}))
            .await
            .unwrap_err();
        assert!(error.contains("end"), "{error}");
    }

    #[tokio::test]
    async fn large_cds_uses_canonical_native_scalar_summary() {
        let sequence = format!("ATG{}TAA", "GCT".repeat(80_000));
        let mut molecule =
            Molecule::dna("large_cds", &sequence, collagene_model::Topology::Linear).unwrap();
        molecule.features.push(collagene_model::Feature {
            kind: "CDS".into(),
            location: collagene_model::Location::range(0, sequence.len()),
            needs_review: false,
            qualifiers: vec![("codon_start".into(), Some("1".into()))],
        });
        let admission = std::sync::Arc::new(tokio::sync::Semaphore::new(1))
            .acquire_owned()
            .await
            .unwrap();
        let session = Session::open(&molecule, admission).await.unwrap();
        let card = session
            .execute("translate_cds", json!({"feature_index":0}))
            .await
            .unwrap();
        assert!(cards::within_budget(&card));
        assert_eq!(card["has_terminal_stop"], true);
        assert_eq!(card["internal_stops"], 0);
        assert_eq!(card["trailing_bases"], 0);
        assert_eq!(card["unresolved_codons"], 0);
        assert_eq!(card["complete_under_model"], true);
        assert!(card["protein_length"].as_u64().unwrap() > 65_000);
        assert_eq!(card["presentation"]["bound_document"], session.document);
        assert!(card["artifact_id"].is_string());
    }
}

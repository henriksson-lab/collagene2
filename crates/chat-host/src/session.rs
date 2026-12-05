//! A request-scoped native MCP session, containing only the submitted document.
use collagene_mcp::server::CollageneServer;
use collagene_model::Molecule;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};

type Client = RunningService<RoleClient, ()>;
pub(crate) struct Session {
    client: Client,
    task: tokio::task::JoinHandle<()>,
    server: CollageneServer,
    admission: std::sync::Arc<tokio::sync::OwnedSemaphorePermit>,
    pub document: Value,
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
            .map_err(|_| "Native sequence analysis failed.")?;
        if response.is_error == Some(true) {
            let text = response
                .content
                .iter()
                .filter_map(|content| content.as_text().map(|text| text.text.as_str()))
                .collect::<Vec<_>>()
                .join(" ");
            return Err(text.chars().take(1000).collect());
        }
        response
            .structured_content
            .ok_or("Native analysis returned no result.".into())
    }
    pub async fn execute(&self, name: &str, arguments: Value) -> Result<Value, String> {
        // A model cannot substitute a stale or unrelated current-document binding.
        if arguments
            .get("document")
            .is_some_and(|reference| reference != &self.document)
        {
            return Err(
                "Use the bound current_document.reference object exactly as supplied.".into(),
            );
        }
        let result = self.call(name, arguments).await?;
        let result = if name == "translate_cds" {
            self.cds_card(result).await?
        } else {
            result
        };
        if serde_json::to_vec(&result)
            .map_err(|_| "Invalid analysis result.")?
            .len()
            > 16 << 10
        {
            return Err("The analysis result is too large for chat. Request a smaller region or fewer items.".into());
        }
        Ok(result)
    }
    async fn cds_card(&self, summary: Value) -> Result<Value, String> {
        let mut text = String::new();
        let mut start = 0;
        loop {
            let page = self
                .call(
                    "read_artifact",
                    json!({"artifact_id":summary["artifact_id"],"start":start,"max_bytes":16384}),
                )
                .await?;
            let part = page["text"]
                .as_str()
                .ok_or("Missing native translation report.")?;
            if text.len().saturating_add(part.len()) > 128 << 10 {
                return Err("Native translation report exceeds the chat budget.".into());
            }
            text.push_str(part);
            if page["done"] == true {
                break;
            }
            let next = page["next_start"]
                .as_u64()
                .ok_or("Invalid translation continuation.")?;
            if next <= start {
                return Err("Invalid translation continuation.".into());
            }
            start = next;
        }
        let report: Value =
            serde_json::from_str(&text).map_err(|_| "Invalid native translation report.")?;
        let cds = &report["cds"];
        if !cds.is_object() {
            return Err("Missing native CDS findings.".into());
        }
        let location: collagene_model::Location = serde_json::from_value(cds["location"].clone())
            .map_err(|_| "Missing native CDS location.")?;
        let spans: Vec<_> = location.spans().into_iter().map(|(start,end,reverse)|json!({"first_base":start+1,"last_base":end,"strand":if reverse{"reverse"}else{"forward"}})).collect();
        Ok(
            json!({"document":summary["document"],"feature_index":summary["feature_index"],"coordinate_convention":"one-based inclusive","spans":spans,
            "genetic_code":summary["code"],"codon_start":cds["codon_start"],"protein_length":summary["amino_acids"],"has_terminal_stop":cds["has_terminal_stop"],
            "internal_stops":cds["internal_stops"],"trailing_bases":cds["translation"]["trailing_bases"],"unresolved_codons":cds["translation"]["unresolved_codons"],
            "possible_stop_codons":cds["translation"]["possible_stop_codons"],"complete_under_model":cds["complete_under_model"],
            "stored_translation_matches":cds["stored_translation_matches"],"warnings":cds["warnings"],"artifact_id":summary["artifact_id"]}),
        )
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
            .execute(
                "translate_cds",
                json!({"document":session.document,"feature_index":0}),
            )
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
}

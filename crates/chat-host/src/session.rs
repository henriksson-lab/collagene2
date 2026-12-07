//! A request-scoped native MCP session, containing only explicitly submitted sources.
use collagene_chat_protocol::{Source, WorkflowProposal};
use collagene_mcp::server::CollageneServer;
use collagene_model::Molecule;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
use std::collections::BTreeMap;

mod cards;
#[cfg(test)]
mod construct_tests;
mod errors;

pub(crate) const MAX_TOOL_RESULT_BYTES: usize = 16 << 10;

type Client = RunningService<RoleClient, ()>;
pub(crate) struct Session {
    client: Client,
    task: tokio::task::JoinHandle<()>,
    server: CollageneServer,
    admission: std::sync::Arc<tokio::sync::OwnedSemaphorePermit>,
    pub document: Value,
    pub sources: BTreeMap<String, Value>,
    source_lengths: BTreeMap<String, usize>,
    proposal: std::sync::Mutex<Option<WorkflowProposal>>,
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
        sources: &[Source],
        admission: tokio::sync::OwnedSemaphorePermit,
    ) -> Result<Self, String> {
        let server = CollageneServer::default();
        collagene_chat_protocol::validate_sources(molecule, sources)
            .map_err(|error| error.to_string())?;
        let submitted =
            std::iter::once(molecule).chain(sources.iter().map(|source| &source.molecule));
        let admitted = server
            .preload_molecules(submitted.cloned().collect())
            .map_err(|error| errors::rejected("prepare_source", &error.message))?;
        let summary = admitted
            .structured_content
            .ok_or("Missing source plasmid summary.")?;
        let documents = summary["documents"]
            .as_array()
            .ok_or("Missing source plasmid references.")?;
        let mut references = BTreeMap::new();
        let mut lengths = BTreeMap::new();
        for (alias, molecule) in std::iter::once(("current", molecule)).chain(
            sources
                .iter()
                .map(|source| (source.alias.as_str(), &source.molecule)),
        ) {
            let revision = molecule.revision();
            let reference = documents
                .iter()
                .find(|document| document["id"].as_str() == Some(revision.as_str()))
                .ok_or("Missing source plasmid reference.")?;
            if !reference["id"].is_string() || !reference["revision"].is_string() {
                return Err("Missing source plasmid reference.".into());
            }
            references.insert(
                alias.to_owned(),
                json!({"id":reference["id"],"revision":reference["revision"]}),
            );
            lengths.insert(alias.to_owned(), molecule.sequence.len());
        }
        let document = references["current"].clone();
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
            sources: references,
            source_lengths: lengths,
            proposal: std::sync::Mutex::new(None),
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
        if name == "plan_construct" {
            self.proposal
                .lock()
                .map_err(|_| "Workflow proposal is unavailable.")?
                .take();
        }
        let mut arguments = arguments;
        let alias = if crate::tools::document_scoped(name) {
            match arguments
                .as_object_mut()
                .and_then(|object| object.remove("source"))
            {
                Some(Value::String(alias)) => alias,
                Some(_) => return Err("source must be an available source alias.".into()),
                None => "current".into(),
            }
        } else {
            "current".into()
        };
        let document = self.sources.get(&alias).ok_or_else(|| {
            format!("Unknown source alias {alias}. Use an alias from the supplied source roster.")
        })?;
        let mut native_arguments = crate::tools::prepare(
            name,
            arguments.clone(),
            document,
            self.source_lengths[&alias],
        )?;
        if name == "plan_construct" {
            native_arguments["inputs"] = json!(
                self.sources
                    .iter()
                    .map(|(alias, reference)| json!({"id":alias,"document":reference}))
                    .collect::<Vec<_>>()
            );
        }
        let mut result = self.call(name, native_arguments).await?;
        if name == "plan_construct" {
            let artifact = result["workflow_artifact_id"]
                .as_str()
                .ok_or("Native design did not return its workflow.")?;
            let workflow = self
                .server
                .read_workflow_artifact(artifact)
                .await
                .map_err(|error| errors::rejected(name, &error.message))?;
            let proposal_name = result["target"]["name"]
                .as_str()
                .ok_or("Native design did not return its name.")?
                .to_owned();
            let proposal = WorkflowProposal {
                name: proposal_name,
                workflow,
            };
            // The model receives compact checked facts. The canonical binary
            // goes to the application, not through paged JSON in model context.
            let object = result
                .as_object_mut()
                .ok_or("Invalid native construct result.")?;
            object.remove("artifact_id");
            object.remove("workflow_artifact_id");
            object.insert("workflow_attached".into(), json!(true));
            let card = cards::project(name, &result, &arguments).finish(document, None, None)?;
            *self
                .proposal
                .lock()
                .map_err(|_| "Workflow proposal is unavailable.")? = Some(proposal);
            return Ok(card);
        }
        // Literal DNA and artifact pages retain exact text and native offsets.
        // Host argument bounds guarantee their ordinary encoded envelope fits.
        if matches!(name, "read_sequence_region" | "read_artifact") {
            if !cards::within_budget(&result) {
                return Err("The literal result page exceeds the chat envelope. Request a smaller explicit region or artifact page.".into());
            }
            return Ok(result);
        }
        // Preserve the alias in continuation requests; native offsets stay exact.
        if crate::tools::document_scoped(name) && alias != "current" {
            arguments["source"] = json!(alias);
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
        card.finish(document, artifact, artifact_error)
    }

    pub fn take_proposal(&self) -> Option<WorkflowProposal> {
        self.proposal
            .lock()
            .unwrap_or_else(|error| error.into_inner())
            .take()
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
        let session = Session::open(&molecule, &[], admission).await.unwrap();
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
        let session = Session::open(&molecule, &[], admission).await.unwrap();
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
        let session = Session::open(&molecule, &[], admission).await.unwrap();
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

//! Native, read-only chat about the current editor document.
mod activity;
pub mod catalog;
mod config;
mod personal;
pub use personal::Personal;
mod conversation;
pub use conversation::TOTAL_BUDGET as CHAT_BUDGET;
mod document;
pub mod provider;
mod session;
mod store;
mod tools;
mod trace;
mod validity;

use collagene_chat_protocol::{
    ConnectionModels, Message, ModelCatalog, ModelChoice, Response, Settings, Source,
};
use collagene_model::Molecule;
pub use config::{Config, Connection, DEFAULT_ENDPOINT, DEFAULT_MODEL};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::{
        Arc, RwLock,
        atomic::{AtomicU64, Ordering},
    },
    time::{Duration, Instant},
};
pub use store::ConfigStore;
use tokio::sync::{Mutex, Semaphore};
pub use trace::{TraceEvent, TraceObserver};
pub type ProgressObserver = Arc<dyn Fn(collagene_chat_protocol::Progress) + Send + Sync>;

struct Configuration {
    config: Config,
    revision: Arc<AtomicU64>,
}
struct CachedModels {
    revision: u64,
    at: Instant,
    row: ConnectionModels,
}
#[derive(Clone)]
pub struct Host {
    config: Arc<RwLock<Configuration>>,
    models: Arc<Mutex<BTreeMap<String, CachedModels>>>,
    personal_connections: Arc<BTreeSet<String>>,
    credentials: Option<personal::Credentials>,
    permits: Arc<Semaphore>,
    validity: validity::Validity,
}
impl Host {
    pub fn new(config: Config) -> Result<Self, String> {
        config.validate()?;
        Ok(Self::configured(config))
    }
    fn configured(config: Config) -> Self {
        Self {
            config: Arc::new(RwLock::new(Configuration {
                config,
                revision: Arc::new(AtomicU64::new(0)),
            })),
            models: Arc::new(Mutex::new(BTreeMap::new())),
            personal_connections: Arc::new(BTreeSet::new()),
            credentials: None,
            permits: Arc::new(Semaphore::new(2)),
            validity: validity::Validity::default(),
        }
    }
    pub(crate) fn with_configuration(
        &self,
        config: Config,
        personal_connections: BTreeSet<String>,
        credentials: personal::Credentials,
        validity: validity::Validity,
    ) -> Result<Self, String> {
        config.validate_effective()?;
        validity.current()?;
        let mut host = Self::configured(config);
        host.permits = self.permits.clone();
        host.personal_connections = Arc::new(personal_connections);
        host.credentials = Some(credentials);
        host.validity = validity;
        Ok(host)
    }
    /// Resolve ownership from the native roster, never a request-supplied prefix.
    pub fn is_personal_connection(&self, id: &str) -> bool {
        self.personal_connections.contains(id)
    }
    fn configuration_snapshot(&self) -> Result<(Config, u64), String> {
        self.validity.current()?;
        let state = self
            .config
            .read()
            .map_err(|_| "AI settings are unavailable.")?;
        Ok((state.config.clone(), state.revision.load(Ordering::SeqCst)))
    }
    fn validity_for(&self, revision: u64) -> Result<validity::Validity, String> {
        let state = self
            .config
            .read()
            .map_err(|_| "AI settings are unavailable.")?;
        let validity = self
            .validity
            .clone()
            .with_revision(state.revision.clone(), revision);
        validity.current()?;
        Ok(validity)
    }
    pub fn settings(&self) -> Settings {
        self.configuration().settings()
    }
    /// Native-only configuration access, for the private settings store.
    pub fn configuration(&self) -> Config {
        self.config
            .read()
            .unwrap_or_else(|p| p.into_inner())
            .config
            .clone()
    }
    pub fn replace_config(&self, config: Config) -> Result<Settings, String> {
        config.validate()?;
        let settings = config.settings();
        let mut state = self
            .config
            .write()
            .map_err(|_| "AI settings are unavailable.")?;
        let next = state
            .revision
            .load(Ordering::SeqCst)
            .checked_add(1)
            .ok_or("AI settings generation limit reached.")?;
        state.revision.store(next, Ordering::SeqCst);
        state.config = config;
        Ok(settings)
    }
    pub async fn models(&self, refresh: bool) -> Response {
        match self.model_catalog(refresh).await {
            Ok((catalog, _)) => Response::Models(catalog),
            Err(message) => Response::Failed { message },
        }
    }
    async fn model_catalog(&self, refresh: bool) -> Result<(ModelCatalog, u64), String> {
        let (config, revision) = self.configuration_snapshot()?;
        let mut jobs = tokio::task::JoinSet::new();
        let enabled = config.enabled;
        for (index, connection) in config.connections.into_iter().enumerate() {
            let host = self.clone();
            jobs.spawn(async move {
                let row = host
                    .connection_models(connection, enabled, revision, refresh)
                    .await;
                (index, row)
            });
        }
        let mut rows = Vec::new();
        while let Some(result) = jobs.join_next().await {
            rows.push(result.map_err(|_| "Could not discover AI models.")?);
        }
        rows.sort_by_key(|(index, _)| *index);
        if self.configuration_snapshot()?.1 != revision {
            return Err("AI connections changed. Refresh the model list.".into());
        }
        Ok((
            ModelCatalog {
                connections: rows.into_iter().map(|(_, row)| row).collect(),
            },
            revision,
        ))
    }
    async fn connection_models(
        &self,
        connection: Connection,
        enabled: bool,
        revision: u64,
        refresh: bool,
    ) -> ConnectionModels {
        if !refresh {
            let cached = self.models.lock().await;
            if let Some(row) = cached.get(&connection.id).filter(|row| {
                row.revision == revision && row.at.elapsed() < Duration::from_secs(300)
            }) {
                return row.row.clone();
            }
        }
        let mut row = ConnectionModels {
            connection_id: connection.id.clone(),
            models: Vec::new(),
            error: None,
        };
        if enabled && connection.enabled {
            let result = async {
                let connection = self.resolve_connection(connection).await?;
                provider::Provider::new(&connection, String::new(), 256)?
                    .with_validity(self.validity_for(revision)?)
                    .models()
                    .await
            }
            .await;
            match result {
                Ok(models) => row.models = models,
                Err(error) => row.error = Some(error),
            }
        }
        let mut cached = self.models.lock().await;
        if let Ok((current, current_revision)) = self.configuration_snapshot() {
            if current_revision == revision {
                // Repeated lab edits must not accumulate removed provider IDs.
                cached.retain(|id, _| current.connections.iter().any(|entry| &entry.id == id));
                cached.insert(
                    row.connection_id.clone(),
                    CachedModels {
                        revision,
                        at: Instant::now(),
                        row: row.clone(),
                    },
                );
            }
        }
        row
    }
    async fn resolve_connection(&self, connection: Connection) -> Result<Connection, String> {
        if connection.kind == collagene_chat_protocol::ConnectionKind::ChatGpt {
            self.credentials
                .as_ref()
                .ok_or("ChatGPT account is unavailable.")?
                .connection(&connection.id)
                .await
        } else {
            Ok(connection)
        }
    }
    async fn selected_provider(
        &self,
        choice: &ModelChoice,
        max_tokens: u32,
    ) -> Result<provider::Provider, String> {
        choice
            .validate()
            .map_err(|_| "Choose an available AI model.".to_owned())?;
        let (config, revision) = self.configuration_snapshot()?;
        if !config.enabled {
            return Err("AI chat is disabled. Enable it in Settings → AI.".into());
        }
        let connection = config
            .connections
            .into_iter()
            .find(|connection| connection.id == choice.connection_id && connection.enabled)
            .ok_or("The selected AI connection is unavailable.")?;
        // A question about one model must not discover or refresh unrelated providers.
        let row = self
            .connection_models(connection.clone(), true, revision, false)
            .await;
        if let Some(error) = row.error {
            return Err(error);
        }
        if !row.models.contains(&choice.model) {
            return Err(
                "The selected model is unavailable. Refresh the model list and choose a model."
                    .into(),
            );
        }
        let connection = self.resolve_connection(connection).await?;
        if self.configuration_snapshot()?.1 != revision {
            return Err("AI connections changed. Refresh the model list.".into());
        }
        let validity = self.validity_for(revision)?;
        Ok(
            provider::Provider::new(&connection, choice.model.clone(), max_tokens)?
                .with_validity(validity),
        )
    }
    pub async fn test_connection(&self, selection: ModelChoice) -> Response {
        let Ok(_permit) = self.permits.clone().try_acquire_owned() else {
            return Response::Failed {
                message: "AI is busy. Try again shortly.".into(),
            };
        };
        let result = async {
            let provider = self.selected_provider(&selection, 2048).await?;
            provider.test_tools().await
        }
        .await;
        match result {
            Ok(tool_calling) => Response::ConnectionTest {
                tool_calling,
                message: if tool_calling {
                    "Connection and tool calls work."
                } else {
                    "Connected, but this model did not complete the tool-call check."
                }
                .into(),
            },
            Err(message) => Response::Failed { message },
        }
    }
    pub async fn chat(
        &self,
        molecule: Molecule,
        sources: Vec<Source>,
        selection: Option<(usize, usize)>,
        selected_feature: Option<usize>,
        messages: Vec<Message>,
        selection_model: ModelChoice,
        planning_instruction: String,
        on_progress: ProgressObserver,
        on_trace: TraceObserver,
    ) -> Response {
        let result = self
            .answer(
                molecule,
                sources,
                selection,
                selected_feature,
                messages,
                selection_model,
                planning_instruction,
                on_progress,
                on_trace.clone(),
            )
            .await;
        match result {
            Ok(response) => {
                if let Response::Answer {
                    message,
                    model,
                    tools_used,
                    proposal,
                } = &response
                {
                    if let Some(proposal) = proposal {
                        on_trace(TraceEvent::new(
                            "workflow_proposal",
                            serde_json::json!({"name":proposal.name,"bytes":proposal.workflow.len(),"digest":blake3::hash(&proposal.workflow).to_hex().to_string()}),
                        ));
                    }
                    on_trace(TraceEvent::new(
                        "answer",
                        serde_json::json!({"message":message,"model":model,"tools_used":tools_used}),
                    ));
                }
                if let Response::NativeProposal {
                    proposal,
                    model,
                    tools_used,
                } = &response
                {
                    on_trace(TraceEvent::new(
                        "workflow_proposal",
                        serde_json::json!({"name":proposal.name,"bytes":proposal.workflow.len(),"digest":blake3::hash(&proposal.workflow).to_hex().to_string()}),
                    ));
                    on_trace(TraceEvent::new(
                        "native_proposal",
                        serde_json::json!({"model":model,"tools_used":tools_used,"summary_available":false}),
                    ));
                }
                response
            }
            Err(message) => {
                on_trace(TraceEvent::new(
                    "error",
                    serde_json::json!({"message":message}),
                ));
                Response::Failed { message }
            }
        }
    }
    async fn answer(
        &self,
        molecule: Molecule,
        sources: Vec<Source>,
        selection: Option<(usize, usize)>,
        selected_feature: Option<usize>,
        messages: Vec<Message>,
        selection_model: ModelChoice,
        planning_instruction: String,
        on_progress: ProgressObserver,
        on_trace: TraceObserver,
    ) -> Result<Response, String> {
        collagene_chat_protocol::validate_chat(
            &molecule,
            &sources,
            selection,
            selected_feature,
            &messages,
        )
        .map_err(|error| error.to_string())?;
        selection_model
            .validate()
            .map_err(|error| error.to_string())?;
        collagene_chat_protocol::validate_planning_instruction(&planning_instruction)
            .map_err(|error| error.to_string())?;
        on_trace(TraceEvent::new(
            "source",
            serde_json::json!({"molecule":molecule,"sources":sources,"selection":selection,"selected_feature":selected_feature,"messages":messages,"selection_model":selection_model,"planning_instruction":planning_instruction}),
        ));
        let permit = self
            .permits
            .clone()
            .try_acquire_owned()
            .map_err(|_| "AI chat is busy. Try again shortly.")?;
        let provider = self
            .selected_provider(&selection_model, 2048)
            .await?
            .with_trace(on_trace.clone());
        conversation::answer(
            &provider,
            molecule,
            sources,
            selection,
            selected_feature,
            messages,
            &planning_instruction,
            permit,
            &*on_progress,
            &*on_trace,
        )
        .await
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test]
    async fn no_models_is_a_normal_state_and_arbitrary_models_are_rejected() {
        let host = Host::new(Config {
            connections: vec![],
            default_connection: None,
            enabled: true,
        })
        .unwrap();
        assert_eq!(
            host.models(false).await,
            Response::Models(ModelCatalog::default())
        );
        assert!(
            host.selected_provider(
                &ModelChoice {
                    connection_id: "missing".into(),
                    model: "invented".into()
                },
                256
            )
            .await
            .is_err()
        );
        let mut config = Config::default();
        config.enabled = false;
        host.replace_config(config).unwrap();
        let Response::Models(models) = host.models(false).await else {
            panic!("expected empty catalog")
        };
        assert!(
            models
                .connections
                .iter()
                .all(|row| row.models.is_empty() && row.error.is_none())
        );
        assert!(!host.settings().connections[0].has_api_key);
    }
    #[tokio::test]
    async fn source_trace_is_complete_and_excludes_provider_credentials() {
        let host = Host::new(Config::scilifelab(
            DEFAULT_ENDPOINT.into(),
            DEFAULT_MODEL.into(),
            Some("private-provider-key".into()),
            false,
        ))
        .unwrap();
        let molecule = Molecule::dna(
            "private-source",
            "ATGGCTTAA",
            collagene_model::Topology::Circular,
        )
        .unwrap();
        let expected = serde_json::to_value(&molecule).unwrap();
        let sources = vec![Source {
            alias: "donor".into(),
            molecule: molecule.clone(),
        }];
        let expected_sources = serde_json::to_value(&sources).unwrap();
        let events = Arc::new(std::sync::Mutex::new(Vec::new()));
        let capture = events.clone();
        let response = host
            .chat(
                molecule,
                sources,
                Some((1, 5)),
                None,
                vec![Message {
                    role: collagene_chat_protocol::Role::User,
                    content: "Inspect the selected region".into(),
                }],
                ModelChoice {
                    connection_id: "scilifelab".into(),
                    model: DEFAULT_MODEL.into(),
                },
                collagene_chat_protocol::DEFAULT_PLANNING_INSTRUCTION.into(),
                Arc::new(|_| {}),
                Arc::new(move |event| capture.lock().unwrap().push(event)),
            )
            .await;
        assert!(matches!(response, Response::Failed { .. }));
        let events = events.lock().unwrap();
        assert_eq!(
            events
                .iter()
                .map(|event| event.kind.as_str())
                .collect::<Vec<_>>(),
            vec!["source", "error"]
        );
        assert_eq!(events[0].payload["molecule"], expected);
        assert_eq!(events[0].payload["sources"], expected_sources);
        assert_eq!(events[0].payload["selection"], serde_json::json!([1, 5]));
        assert_eq!(
            events[0].payload["messages"][0]["content"],
            "Inspect the selected region"
        );
        assert!(
            !serde_json::to_string(&*events)
                .unwrap()
                .contains("private-provider-key")
        );
    }
}

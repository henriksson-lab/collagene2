//! Native, read-only chat about the current editor document.
mod activity;
pub mod catalog;
mod config;
mod conversation;
mod document;
pub mod provider;
mod session;

use collagene_chat_protocol::{Message, Response, Settings};
use collagene_model::Molecule;
pub use config::{Config, DEFAULT_ENDPOINT, DEFAULT_MODEL};
use std::sync::{Arc, RwLock};
use tokio::sync::Semaphore;
pub type ToolObserver = Arc<dyn Fn(collagene_chat_protocol::ToolCall) + Send + Sync>;

#[derive(Clone)]
pub struct Host {
    config: Arc<RwLock<Config>>,
    permits: Arc<Semaphore>,
}
impl Host {
    pub fn new(config: Config) -> Result<Self, String> {
        config.validate()?;
        Ok(Self {
            config: Arc::new(RwLock::new(config)),
            permits: Arc::new(Semaphore::new(2)),
        })
    }
    pub fn settings(&self) -> Settings {
        self.configuration().settings()
    }
    /// Native-only configuration access, for the server's private settings store.
    pub fn configuration(&self) -> Config {
        self.config
            .read()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .clone()
    }
    pub fn replace_config(&self, config: Config) -> Result<Settings, String> {
        config.validate()?;
        let settings = config.settings();
        *self
            .config
            .write()
            .map_err(|_| "AI settings are unavailable.")? = config;
        Ok(settings)
    }
    pub async fn chat(
        &self,
        molecule: Molecule,
        selection: Option<(usize, usize)>,
        selected_feature: Option<usize>,
        messages: Vec<Message>,
        on_tool: ToolObserver,
    ) -> Response {
        let result = self
            .answer(molecule, selection, selected_feature, messages, on_tool)
            .await;
        match result {
            Ok(response) => response,
            Err(message) => Response::Failed { message },
        }
    }
    async fn answer(
        &self,
        molecule: Molecule,
        selection: Option<(usize, usize)>,
        selected_feature: Option<usize>,
        messages: Vec<Message>,
        on_tool: ToolObserver,
    ) -> Result<Response, String> {
        collagene_chat_protocol::validate_chat(&molecule, selection, selected_feature, &messages)
            .map_err(|error| error.to_string())?;
        let config = self.configuration();
        if !config.enabled {
            return Err("AI chat is disabled. Enable it in Settings → AI.".into());
        }
        let key = config
            .api_key
            .ok_or("Set the AI API key in Settings → AI.")?;
        let permit = self
            .permits
            .clone()
            .try_acquire_owned()
            .map_err(|_| "AI chat is busy. Try again shortly.")?;
        let provider = provider::Provider::new(config.endpoint, config.model, key, 2048)?;
        tokio::time::timeout(
            std::time::Duration::from_secs(180),
            conversation::answer(
                &provider,
                molecule,
                selection,
                selected_feature,
                messages,
                permit,
                &*on_tool,
            ),
        )
        .await
        .map_err(|_| "The AI request timed out. Try a more focused question.")?
    }
}

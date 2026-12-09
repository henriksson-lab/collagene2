//! Local inference shares the lab host and binary chat protocol, without a lab login.
use collagene_chat_host::{ConfigStore, Host, Personal};
use collagene_chat_protocol as wire;
use std::{
    collections::HashMap,
    path::Path,
    sync::{Arc, Mutex},
};
use tauri::ipc::{InvokeBody, JavaScriptChannelId};
use tokio::sync::{Semaphore, oneshot};

#[tauri::command]
pub async fn collagene_chat_open_sign_in(
    window: tauri::WebviewWindow,
    url: String,
) -> Result<(), String> {
    if window.label() != "main"
        || url.len() > 8192
        || !url.starts_with("https://auth.openai.com/api/accounts/authorize?")
    {
        return Err("Invalid ChatGPT sign-in link.".into());
    }
    tauri::async_runtime::spawn_blocking(move || {
        open::that(url).map_err(|_| {
            "Could not open your browser. Open the sign-in link in your browser.".to_owned()
        })
    })
    .await
    .map_err(|_| "Could not open your browser.".to_owned())?
}

pub struct ChatState {
    host: Host,
    store: Arc<ConfigStore>,
    personal: Personal,
    configuration: Arc<tokio::sync::Mutex<()>>,
    active: Arc<Mutex<HashMap<String, oneshot::Sender<()>>>>,
    permits: Arc<Semaphore>,
}
impl ChatState {
    pub fn open(root: &Path) -> Result<Self, String> {
        if !root.exists() {
            let mut builder = std::fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            builder
                .create(root)
                .map_err(|_| "Cannot create private AI settings directory.")?;
        }
        let store = Arc::new(ConfigStore::open(root)?);
        let config = store.load()?.unwrap_or_default();
        Ok(Self {
            host: Host::new(config)?,
            personal: Personal::new(store.clone()),
            store,
            configuration: Arc::new(tokio::sync::Mutex::new(())),
            active: Arc::new(Mutex::new(HashMap::new())),
            permits: Arc::new(Semaphore::new(4)),
        })
    }
    pub fn cancel_all(&self) {
        if let Ok(mut active) = self.active.lock() {
            for (_, cancel) in active.drain() {
                let _ = cancel.send(());
            }
        }
    }
    async fn dispatch(
        &self,
        request: wire::Request,
        observer: collagene_chat_host::ProgressObserver,
        lease: Arc<tokio::sync::OwnedSemaphorePermit>,
    ) -> wire::Response {
        if let Some(result) = self.personal.request(&request, "desktop", true).await {
            return result;
        }
        let scoped = matches!(
            &request,
            wire::Request::AvailableSettings
                | wire::Request::Models { .. }
                | wire::Request::TestConnection { .. }
                | wire::Request::Chat { .. }
        );
        let host = match if scoped {
            self.personal.host(&self.host, "desktop", true).await
        } else {
            Ok(self.host.clone())
        } {
            Ok(host) => host,
            Err(message) => return wire::Response::Failed { message },
        };
        let result = match request {
            wire::Request::AvailableSettings => return wire::Response::Settings(host.settings()),
            wire::Request::PersonalSettings
            | wire::Request::ConfigurePersonal { .. }
            | wire::Request::StartChatGpt { .. }
            | wire::Request::PollChatGpt { .. }
            | wire::Request::CancelChatGpt { .. }
            | wire::Request::DisconnectChatGpt { .. }
            | wire::Request::RemoveChatGpt { .. } => {
                return wire::Response::Failed {
                    message: "Personal AI request was not handled.".into(),
                };
            }
            wire::Request::Settings => return wire::Response::Settings(self.host.settings()),
            wire::Request::UserPreferences => {
                return match self
                    .store
                    .access(move |store| {
                        let _lease = lease;
                        store.load_user_preferences("desktop")
                    })
                    .await
                {
                    Ok(planning_instruction) => wire::Response::UserPreferences {
                        planning_instruction,
                    },
                    Err(message) => wire::Response::Failed { message },
                };
            }
            wire::Request::SaveUserPreferences {
                planning_instruction,
            } => {
                return match self
                    .store
                    .access(move |store| {
                        let _lease = lease;
                        store.save_user_preferences("desktop", &planning_instruction)
                    })
                    .await
                {
                    Ok(planning_instruction) => wire::Response::UserPreferences {
                        planning_instruction,
                    },
                    Err(message) => wire::Response::Failed { message },
                };
            }
            wire::Request::Models { refresh } => return host.models(refresh).await,
            wire::Request::TestConnection { selection } => {
                return host.test_connection(selection).await;
            }
            wire::Request::Chat {
                molecule,
                sources,
                selection,
                selected_feature,
                messages,
                selection_model,
                conversation_id: _,
            } => {
                let planning_instruction = match self
                    .store
                    .access(move |store| {
                        let _lease = lease;
                        store.load_user_preferences("desktop")
                    })
                    .await
                {
                    Ok(value) => value,
                    Err(message) => return wire::Response::Failed { message },
                };
                return host
                    .chat(
                        molecule,
                        sources,
                        selection,
                        selected_feature,
                        messages,
                        selection_model,
                        planning_instruction,
                        observer,
                        Arc::new(|_| {}),
                    )
                    .await;
            }
            wire::Request::Configure {
                connections,
                default_connection,
                enabled,
            } => {
                let configuration = self.configuration.clone().lock_owned().await;
                let host = self.host.clone();
                self.store
                    .access(move |store| {
                        let _configuration = configuration;
                        let _lease = lease;
                        let config = host.configuration().updated(
                            connections,
                            default_connection,
                            enabled,
                        )?;
                        store.save(&config)?;
                        host.replace_config(config)
                    })
                    .await
            }
        };
        match result {
            Ok(settings) => wire::Response::Settings(settings),
            Err(message) => wire::Response::Failed { message },
        }
    }
}
struct ActiveRequest {
    active: Arc<Mutex<HashMap<String, oneshot::Sender<()>>>>,
    id: String,
}
impl Drop for ActiveRequest {
    fn drop(&mut self) {
        if let Ok(mut active) = self.active.lock() {
            active.remove(&self.id);
        }
    }
}
fn trusted(window: &tauri::WebviewWindow) -> Result<(), String> {
    if window.label() == "main"
        && window
            .url()
            .ok()
            .as_ref()
            .is_some_and(crate::policy::trusted_url)
    {
        Ok(())
    } else {
        Err("AI access is restricted to the embedded main window.".into())
    }
}
#[tauri::command]
pub async fn collagene_chat(
    request: tauri::ipc::Request<'_>,
    window: tauri::WebviewWindow,
    state: tauri::State<'_, ChatState>,
) -> Result<tauri::ipc::Response, String> {
    trusted(&window)?;
    let InvokeBody::Raw(bytes) = request.body() else {
        return Err("AI requests must use the binary chat protocol.".into());
    };
    if bytes.len() > wire::MAX_REQUEST_BYTES {
        return Err("AI request exceeds its size limit.".into());
    }
    let id = request
        .headers()
        .get("x-collagene-chat-request")
        .and_then(|value| value.to_str().ok())
        .filter(|value| {
            !value.is_empty()
                && value.len() <= 64
                && value
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-')
        })
        .ok_or("Invalid AI request identity.")?
        .to_owned();
    let channel = request
        .headers()
        .get("x-collagene-chat-channel")
        .and_then(|value| value.to_str().ok())
        .ok_or("Missing AI event channel.")?
        .parse::<JavaScriptChannelId>()
        .map_err(|_| "Invalid AI event channel.")?
        .channel_on::<_, tauri::ipc::Response>(window.as_ref().clone());
    let permit = state
        .permits
        .clone()
        .try_acquire_owned()
        .map_err(|_| "AI is busy. Try again shortly.")?;
    let permit = Arc::new(permit);
    let (cancel, cancelled) = oneshot::channel();
    {
        let mut active = state
            .active
            .lock()
            .map_err(|_| "AI request registry is unavailable.")?;
        if active.contains_key(&id) {
            return Err("AI request identity is already active.".into());
        }
        active.insert(id.clone(), cancel);
    }
    let _active = ActiveRequest {
        active: state.active.clone(),
        id,
    };
    let decoded = wire::decode_request(bytes).map_err(|error| error.to_string())?;
    let streaming = matches!(decoded, wire::Request::Chat { .. });
    let progress = channel.clone();
    let observer = Arc::new(move |call| {
        if let Ok(frame) = wire::encode_stream_frame(&wire::Response::Progress(call)) {
            let _ = progress.send(tauri::ipc::Response::new(frame));
        }
    });
    let answer = tokio::select! {
        biased;
        _ = cancelled => wire::Response::Failed { message: "AI request cancelled.".into() },
        result = tokio::time::timeout(collagene_chat_host::CHAT_BUDGET + std::time::Duration::from_secs(15), state.dispatch(decoded, observer, permit.clone())) => result.unwrap_or_else(|_| wire::Response::Failed { message: "The AI request timed out.".into() }),
    };
    let bytes = if streaming {
        wire::encode_stream_frame(&answer)
    } else {
        wire::encode_response(&answer)
    }
    .map_err(|error| error.to_string())?;
    channel
        .send(tauri::ipc::Response::new(bytes))
        .map_err(|_| "Could not deliver the AI reply.")?;
    Ok(tauri::ipc::Response::new(Vec::new()))
}
#[tauri::command]
pub fn collagene_chat_cancel(
    request: tauri::ipc::Request<'_>,
    window: tauri::WebviewWindow,
    state: tauri::State<'_, ChatState>,
) -> Result<(), String> {
    trusted(&window)?;
    let InvokeBody::Raw(bytes) = request.body() else {
        return Err("Invalid AI cancellation.".into());
    };
    if bytes.len() > 64 {
        return Err("Invalid AI cancellation.".into());
    }
    let id = std::str::from_utf8(bytes).map_err(|_| "Invalid AI cancellation.")?;
    if let Some(cancel) = state
        .active
        .lock()
        .map_err(|_| "AI request registry is unavailable.")?
        .remove(id)
    {
        let _ = cancel.send(());
    }
    Ok(())
}

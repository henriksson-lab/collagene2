//! Same-origin AI boundary. The provider key and settings file never enter a response.
use super::*;
mod history;
mod stream;
use collagene_chat_host::{Config, ConfigStore, Host, Personal};
use collagene_chat_protocol as chat;
use std::path::Path;

const MAX_SETTINGS_BYTES: usize = 128 * 1024;

#[cfg(test)]
mod tests;

pub(super) struct Chat {
    host: Host,
    history: history::History,
    store: Option<Arc<ConfigStore>>,
    personal: Option<Personal>,
    configuration: Arc<tokio::sync::Mutex<()>>,
    permits: Arc<Semaphore>,
    ingress: Arc<Semaphore>,
}
impl Chat {
    pub(super) fn disabled() -> Self {
        let mut config = Config::default();
        config.enabled = false;
        Self {
            host: Host::new(config).expect("constant AI defaults"),
            store: None,
            personal: None,
            history: history::History::disabled(),
            configuration: Arc::new(tokio::sync::Mutex::new(())),
            permits: Arc::new(Semaphore::new(2)),
            ingress: Arc::new(Semaphore::new(4)),
        }
    }
    pub(super) fn open(config: Config, root: &Path) -> Result<Self> {
        let store = Arc::new(
            ConfigStore::open(root).map_err(|_| Error::Configuration("AI settings storage"))?,
        );
        let config = store
            .load()
            .map_err(|_| Error::Configuration("invalid or unsupported AI settings file"))?
            .unwrap_or(config);
        let host =
            Host::new(config).map_err(|_| Error::Configuration("AI provider configuration"))?;
        Ok(Self {
            host,
            personal: Some(Personal::new(store.clone())),
            store: Some(store),
            history: history::History::open(root),
            configuration: Arc::new(tokio::sync::Mutex::new(())),
            permits: Arc::new(Semaphore::new(2)),
            ingress: Arc::new(Semaphore::new(4)),
        })
    }
    async fn planning_instruction(&self, owner: &str) -> std::result::Result<String, String> {
        let owner = owner.to_owned();
        match &self.store {
            Some(store) => {
                store
                    .access(move |store| store.load_user_preferences(&owner))
                    .await
            }
            None => Ok(chat::DEFAULT_PLANNING_INSTRUCTION.into()),
        }
    }
    async fn save_user_preferences(
        &self,
        owner: &str,
        planning_instruction: String,
    ) -> chat::Response {
        let Some(store) = &self.store else {
            return chat::Response::Failed {
                message: "Personal AI settings are unavailable.".into(),
            };
        };
        let owner = owner.to_owned();
        let result = store
            .access(move |store| store.save_user_preferences(&owner, &planning_instruction))
            .await;
        match result {
            Ok(planning_instruction) => chat::Response::UserPreferences {
                planning_instruction,
            },
            Err(message) => chat::Response::Failed { message },
        }
    }
    async fn configure(
        &self,
        connections: Vec<chat::ConnectionInput>,
        default_connection: Option<String>,
        enabled: bool,
        authorized: impl FnOnce() -> bool + Send + 'static,
    ) -> chat::Response {
        let Ok(configuration) = self.configuration.clone().try_lock_owned() else {
            return chat::Response::Failed {
                message: "AI settings are being updated. Try again shortly.".into(),
            };
        };
        let Some(store) = &self.store else {
            return chat::Response::Failed {
                message: "AI settings are unavailable on this server.".into(),
            };
        };
        let host = self.host.clone();
        let result = store
            .access(move |store| {
                let _configuration = configuration;
                if !authorized() {
                    return Err("Administrator access changed. Reconnect to the lab.".into());
                }
                let config =
                    host.configuration()
                        .updated(connections, default_connection, enabled)?;
                store
                    .save(&config)
                    .map_err(|_| "Could not save AI settings.".to_owned())?;
                // Persist and publish under the same owned native operation:
                // cancelling the HTTP future cannot separate these commits.
                host.replace_config(config)
            })
            .await;
        match result {
            Ok(settings) => chat::Response::Settings(settings),
            Err(message) => chat::Response::Failed { message },
        }
    }
}

pub(super) async fn request(State(state): State<ServerState>, request: Request<Body>) -> Response {
    let headers = request.headers();
    let local_sign_in = headers
        .get(header::ORIGIN)
        .and_then(|v| v.to_str().ok())
        .and_then(|value| url::Url::parse(value).ok())
        .is_some_and(|url| matches!(url.host_str(), Some("localhost" | "127.0.0.1" | "[::1]")));
    let credential = match state.0.members.credential(headers) {
        Ok(credential) => credential,
        Err(status) => return rejection(status),
    };
    let Some(member) = state.0.members.authenticate(credential.as_ref()) else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if !state.0.origin.accepts(headers) {
        return rejection(StatusCode::FORBIDDEN);
    }
    if let Err(status) = expected_lab_pin(headers, state.0.access.lab_id().as_str(), true) {
        return rejection(status);
    }
    if request.uri().query().is_some()
        || request.uri().authority().is_some()
        || request.uri().scheme().is_some()
    {
        return rejection(StatusCode::BAD_REQUEST);
    }
    if headers.get_all(header::CONTENT_TYPE).iter().count() != 1
        || headers
            .get(header::CONTENT_TYPE)
            .is_none_or(|value| value.as_bytes() != chat::MEDIA_TYPE.as_bytes())
        || headers.get_all(header::CONTENT_ENCODING).iter().count() > 1
        || headers
            .get(header::CONTENT_ENCODING)
            .is_some_and(|value| value.as_bytes() != b"identity")
    {
        return rejection(StatusCode::UNSUPPORTED_MEDIA_TYPE);
    }
    if headers.get_all(header::CONTENT_LENGTH).iter().count() > 1 {
        return rejection(StatusCode::BAD_REQUEST);
    }
    if let Some(length) = headers.get(header::CONTENT_LENGTH) {
        let Ok(length) = length.to_str().unwrap_or("").parse::<usize>() else {
            return rejection(StatusCode::BAD_REQUEST);
        };
        if length > chat::MAX_REQUEST_BYTES {
            return rejection(StatusCode::PAYLOAD_TOO_LARGE);
        }
    }
    let Ok(ingress) = state.0.chat.ingress.clone().try_acquire_owned() else {
        return rejection(StatusCode::TOO_MANY_REQUESTS);
    };
    let bytes = match tokio::time::timeout(
        state.0.limits.body_timeout,
        to_bytes(request.into_body(), chat::MAX_REQUEST_BYTES),
    )
    .await
    {
        Ok(Ok(bytes)) => bytes,
        Ok(Err(_)) => return rejection(StatusCode::PAYLOAD_TOO_LARGE),
        Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
    };
    let decoded = if bytes.len() <= MAX_SETTINGS_BYTES {
        let decoded = chat::decode_request(&bytes);
        drop(ingress);
        decoded
    } else {
        match tokio::time::timeout(
            state.0.limits.body_timeout,
            tokio::task::spawn_blocking(move || {
                let _ingress = ingress;
                chat::decode_request(&bytes)
            }),
        )
        .await
        {
            Ok(Ok(decoded)) => decoded,
            Ok(Err(_)) => return rejection(StatusCode::INTERNAL_SERVER_ERROR),
            Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
        }
    };
    let Ok(decoded) = decoded else {
        return rejection(StatusCode::BAD_REQUEST);
    };
    let Some(current_member) = state.0.members.authenticate(credential.as_ref()) else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if current_member.author.id != member.author.id {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    let member = current_member;
    if let chat::Request::ConfigurePersonal { connections, .. } = &decoded {
        if member.role != collagene_lab_library::collaboration::Role::Maintainer
            && connections.iter().any(|connection| {
                !state
                    .0
                    .chat
                    .host
                    .configuration()
                    .permits_personal_connection(connection.kind, &connection.endpoint)
            })
        {
            return binary(chat::Response::Failed {
                message:
                    "Ask a lab administrator to add this model server under Lab connections first."
                        .into(),
            });
        }
    }
    if let Some(personal) = &state.0.chat.personal {
        if let Some(result) = personal
            .request(&decoded, member.author.id.as_str(), local_sign_in)
            .await
        {
            if !state
                .0
                .members
                .authenticate(credential.as_ref())
                .is_some_and(|current| current.author.id == member.author.id)
            {
                return rejection(StatusCode::UNAUTHORIZED);
            }
            return binary(result);
        }
    }
    let needs_personal = matches!(
        decoded,
        chat::Request::AvailableSettings
            | chat::Request::Models { .. }
            | chat::Request::TestConnection { .. }
            | chat::Request::Chat { .. }
    );
    let host = match &state.0.chat.personal {
        Some(personal) if needs_personal => {
            personal
                .host(
                    &state.0.chat.host,
                    member.author.id.as_str(),
                    member.role == collagene_lab_library::collaboration::Role::Maintainer,
                )
                .await
        }
        _ => Ok(state.0.chat.host.clone()),
    };
    let host = match host {
        Ok(host) => host,
        Err(message) => return binary(chat::Response::Failed { message }),
    };
    let administrative = matches!(&decoded, chat::Request::Configure { .. });
    let result = match decoded {
        chat::Request::AvailableSettings => chat::Response::Settings(host.settings()),
        chat::Request::PersonalSettings
        | chat::Request::ConfigurePersonal { .. }
        | chat::Request::StartChatGpt { .. }
        | chat::Request::PollChatGpt { .. }
        | chat::Request::CancelChatGpt { .. }
        | chat::Request::DisconnectChatGpt { .. }
        | chat::Request::RemoveChatGpt { .. } => chat::Response::Failed {
            message: "Personal AI settings are unavailable.".into(),
        },
        chat::Request::Settings => chat::Response::Settings(state.0.chat.host.settings()),
        chat::Request::UserPreferences => {
            match state
                .0
                .chat
                .planning_instruction(member.author.id.as_str())
                .await
            {
                Ok(planning_instruction) => chat::Response::UserPreferences {
                    planning_instruction,
                },
                Err(message) => chat::Response::Failed { message },
            }
        }
        chat::Request::SaveUserPreferences {
            planning_instruction,
        } => {
            state
                .0
                .chat
                .save_user_preferences(member.author.id.as_str(), planning_instruction)
                .await
        }
        chat::Request::Configure {
            connections,
            default_connection,
            enabled,
        } => {
            if member.role != collagene_lab_library::collaboration::Role::Maintainer {
                return rejection(StatusCode::FORBIDDEN);
            }
            let authorization = state.clone();
            let actor = member.author.id.clone();
            let admission = credential.clone();
            state
                .0
                .chat
                .configure(connections, default_connection, enabled, move || {
                    authorization
                        .0
                        .members
                        .authenticate(admission.as_ref())
                        .is_some_and(|current| {
                            current.author.id == actor
                                && current.role
                                    == collagene_lab_library::collaboration::Role::Maintainer
                        })
                })
                .await
        }
        chat::Request::Models { refresh } => {
            let Ok(_permit) = state.0.chat.permits.clone().try_acquire_owned() else {
                return rejection(StatusCode::TOO_MANY_REQUESTS);
            };
            match tokio::time::timeout(Duration::from_secs(240), host.models(refresh)).await {
                Ok(response) => response,
                Err(_) => chat::Response::Failed {
                    message: "Model discovery timed out. Try again.".into(),
                },
            }
        }
        chat::Request::TestConnection { selection } => {
            if member.role != collagene_lab_library::collaboration::Role::Maintainer
                && !host.is_personal_connection(&selection.connection_id)
            {
                return rejection(StatusCode::FORBIDDEN);
            }
            let Ok(_permit) = state.0.chat.permits.clone().try_acquire_owned() else {
                return rejection(StatusCode::TOO_MANY_REQUESTS);
            };
            match tokio::time::timeout(Duration::from_secs(240), host.test_connection(selection))
                .await
            {
                Ok(response) => response,
                Err(_) => chat::Response::Failed {
                    message: "Connection test timed out. Try again.".into(),
                },
            }
        }
        chat::Request::Chat {
            molecule,
            sources,
            selection,
            selected_feature,
            messages,
            selection_model,
            conversation_id,
        } => {
            let Ok(permit) = state.0.chat.permits.clone().try_acquire_owned() else {
                return rejection(StatusCode::TOO_MANY_REQUESTS);
            };
            let permit = Arc::new(permit);
            let endpoint = host
                .configuration()
                .connections
                .iter()
                .find(|connection| connection.id == selection_model.connection_id)
                .map(|connection| connection.endpoint.clone());
            let mut source_hash = blake3::Hasher::new();
            let document_digest = serde_json::to_writer(&mut source_hash, &molecule)
                .ok()
                .map(|_| source_hash.finalize().to_hex().to_string());
            let planning_instruction = match &state.0.chat.store {
                Some(store) => {
                    let owner = member.author.id.as_str().to_owned();
                    let lease = permit.clone();
                    store
                        .access(move |store| {
                            let _lease = lease;
                            store.load_user_preferences(&owner)
                        })
                        .await
                }
                None => Ok(chat::DEFAULT_PLANNING_INSTRUCTION.into()),
            };
            let source_roster = std::iter::once((chat::CURRENT_SOURCE_ALIAS, &molecule))
                .chain(sources.iter().map(|source| (source.alias.as_str(), &source.molecule)))
                .map(|(alias, source)|serde_json::json!({"alias":alias,"name":source.name,"revision":source.revision()}))
                .collect::<Vec<_>>();
            let metadata = serde_json::json!({"connection_id":selection_model.connection_id,"endpoint":endpoint,"model":selection_model.model,"document_name":molecule.name,"document_digest":document_digest,"source_roster":source_roster,"selection":selection,"selected_feature":selected_feature,"planning_instruction":planning_instruction.as_ref().ok()});
            let recording =
                state
                    .0
                    .chat
                    .history
                    .begin(member.author.id.as_str(), &conversation_id, metadata);
            if let Some(turn) = &recording {
                state.0.chat.history.event(
                    turn,
                    "submitted",
                    serde_json::json!({"messages":messages}),
                );
            }
            let authorization = state.clone();
            let author = member.author.id.clone();
            return stream::response(
                state,
                host,
                molecule,
                sources,
                selection,
                selected_feature,
                messages,
                selection_model,
                planning_instruction,
                recording,
                move || {
                    authorization
                        .0
                        .members
                        .authenticate(credential.as_ref())
                        .is_some_and(|current| current.author.id == author)
                },
                permit,
            );
        }
    };
    let Some(current_member) = state.0.members.authenticate(credential.as_ref()) else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if current_member.author.id != member.author.id {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    if administrative
        && current_member.role != collagene_lab_library::collaboration::Role::Maintainer
    {
        return rejection(StatusCode::FORBIDDEN);
    }
    binary(result)
}
fn binary(response: chat::Response) -> Response {
    match chat::encode_response(&response) {
        Ok(bytes) => {
            let mut response = Response::new(Body::from(bytes));
            response.headers_mut().insert(
                header::CONTENT_TYPE,
                HeaderValue::from_static(chat::MEDIA_TYPE),
            );
            response
                .headers_mut()
                .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
            response
        }
        Err(_) => rejection(StatusCode::INTERNAL_SERVER_ERROR),
    }
}

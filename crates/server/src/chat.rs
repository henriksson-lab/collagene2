//! Same-origin AI boundary. The provider key and settings file never enter a response.
use super::*;
mod stream;
use cap_fs_ext::{FollowSymlinks, OpenOptionsFollowExt};
use cap_std::{ambient_authority, fs::Dir};
use collagene_chat_host::{Config, Host};
use collagene_chat_protocol as chat;
use std::{
    io::{Read, Write},
    path::Path,
    sync::atomic::{AtomicU64, Ordering},
};

const SETTINGS_FILE: &str = "ai-chat.json";
const MAX_SETTINGS_BYTES: usize = 32 * 1024;
static NEXT_FILE: AtomicU64 = AtomicU64::new(1);

#[cfg(test)]
mod tests;

#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedSettings {
    version: u16,
    config: Config,
}
struct SettingsStore {
    directory: Dir,
}
impl SettingsStore {
    fn open(root: &Path) -> Result<Self> {
        let metadata = std::fs::symlink_metadata(root)?;
        if !metadata.is_dir() || metadata.file_type().is_symlink() {
            return Err(Error::Configuration(
                "AI storage must be a real private directory",
            ));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if metadata.mode() & 0o077 != 0 {
                return Err(Error::Configuration("AI storage must be owner-only"));
            }
        }
        Ok(Self {
            directory: Dir::open_ambient_dir(root, ambient_authority())?,
        })
    }
    fn load(&self) -> Result<Option<Config>> {
        let mut options = cap_std::fs::OpenOptions::new();
        options.read(true).follow(FollowSymlinks::No);
        let mut file = match self.directory.open_with(SETTINGS_FILE, &options) {
            Ok(file) => file.into_std(),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error.into()),
        };
        let metadata = file.metadata()?;
        if !metadata.is_file() || metadata.len() > MAX_SETTINGS_BYTES as u64 {
            return Err(Error::Configuration(
                "AI settings must be a bounded regular file",
            ));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if metadata.mode() & 0o077 != 0 {
                return Err(Error::Configuration("AI settings must be owner-only"));
            }
        }
        let mut bytes = Vec::new();
        Read::by_ref(&mut file)
            .take(MAX_SETTINGS_BYTES as u64 + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() > MAX_SETTINGS_BYTES {
            return Err(Error::Configuration("AI settings exceed 32 KiB"));
        }
        let saved: SavedSettings = serde_json::from_slice(&bytes)
            .map_err(|_| Error::Configuration("invalid AI settings file"))?;
        if saved.version != 1 {
            return Err(Error::Configuration("unsupported AI settings version"));
        }
        Ok(Some(saved.config))
    }
    fn save(&self, config: Config) -> Result<()> {
        let bytes = serde_json::to_vec(&SavedSettings { version: 1, config })
            .map_err(|_| Error::Configuration("invalid AI settings"))?;
        if bytes.len() > MAX_SETTINGS_BYTES {
            return Err(Error::Configuration("AI settings exceed 32 KiB"));
        }
        let temporary = format!(
            ".ai-chat-{}-{}.tmp",
            std::process::id(),
            NEXT_FILE.fetch_add(1, Ordering::Relaxed)
        );
        let mut options = cap_std::fs::OpenOptions::new();
        options
            .write(true)
            .create_new(true)
            .follow(FollowSymlinks::No);
        #[cfg(unix)]
        {
            use cap_std::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let result = (|| {
            let mut file = self.directory.open_with(&temporary, &options)?;
            file.write_all(&bytes)?;
            file.write_all(b"\n")?;
            file.sync_all()?;
            drop(file);
            self.directory
                .rename(&temporary, &self.directory, SETTINGS_FILE)?;
            #[cfg(unix)]
            self.directory.open(".")?.sync_all()?;
            Ok(())
        })();
        if result.is_err() {
            let _ = self.directory.remove_file(&temporary);
        }
        result
    }
}

pub(super) struct Chat {
    host: Host,
    store: Option<SettingsStore>,
    configuration: tokio::sync::Mutex<()>,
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
            configuration: tokio::sync::Mutex::new(()),
            permits: Arc::new(Semaphore::new(2)),
            ingress: Arc::new(Semaphore::new(4)),
        }
    }
    pub(super) fn open(config: Config, root: &Path) -> Result<Self> {
        let store = SettingsStore::open(root)?;
        let config = store.load()?.unwrap_or(config);
        let host =
            Host::new(config).map_err(|_| Error::Configuration("AI provider configuration"))?;
        Ok(Self {
            host,
            store: Some(store),
            configuration: tokio::sync::Mutex::new(()),
            permits: Arc::new(Semaphore::new(2)),
            ingress: Arc::new(Semaphore::new(4)),
        })
    }
    async fn configure(
        &self,
        endpoint: String,
        model: String,
        api_key: Option<String>,
        enabled: bool,
    ) -> chat::Response {
        let Ok(_configuration) = self.configuration.try_lock() else {
            return chat::Response::Failed {
                message: "AI settings are being updated. Try again shortly.".into(),
            };
        };
        let config = Config {
            endpoint,
            model,
            api_key: api_key.or(self.host.configuration().api_key),
            enabled,
        };
        if let Err(message) = config.validate() {
            return chat::Response::Failed { message };
        }
        let Some(store) = &self.store else {
            return chat::Response::Failed {
                message: "AI settings are unavailable on this server.".into(),
            };
        };
        if store.save(config.clone()).is_err() {
            return chat::Response::Failed {
                message: "Could not save AI settings.".into(),
            };
        }
        match self.host.replace_config(config) {
            Ok(settings) => chat::Response::Settings(settings),
            Err(message) => chat::Response::Failed { message },
        }
    }
}

pub(super) async fn request(State(state): State<ServerState>, request: Request<Body>) -> Response {
    let headers = request.headers();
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
    if state
        .0
        .members
        .authenticate(credential.as_ref())
        .is_none_or(|current| current.author.id != member.author.id)
    {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    let result = match decoded {
        chat::Request::Settings => chat::Response::Settings(state.0.chat.host.settings()),
        chat::Request::Configure {
            endpoint,
            model,
            api_key,
            enabled,
        } => {
            if member.role != collagene_lab_library::collaboration::Role::Maintainer {
                return rejection(StatusCode::FORBIDDEN);
            }
            state
                .0
                .chat
                .configure(endpoint, model, api_key, enabled)
                .await
        }
        chat::Request::Chat {
            molecule,
            selection,
            selected_feature,
            messages,
        } => {
            let Ok(permit) = state.0.chat.permits.clone().try_acquire_owned() else {
                return rejection(StatusCode::TOO_MANY_REQUESTS);
            };
            let authorization = state.clone();
            let author = member.author.id.clone();
            return stream::response(
                state,
                molecule,
                selection,
                selected_feature,
                messages,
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
    if state
        .0
        .members
        .authenticate(credential.as_ref())
        .is_none_or(|current| current.author.id != member.author.id)
    {
        return rejection(StatusCode::UNAUTHORIZED);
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

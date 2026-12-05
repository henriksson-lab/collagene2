//! Authenticated same-origin HTTP adapter. No client identity/lab fields grant
//! permission; operator-configured individual credentials share one startup lab.
mod access;
mod account_http;
mod analysis;
mod assets;
mod chat;
mod hosted_mcp;
mod identity;
use access::Credential;
pub use access::{AccessControl, AuthenticatedMember};
pub use assets::AssetSnapshot;
use axum::{
    Router,
    body::{Body, Bytes, to_bytes},
    extract::State,
    http::{HeaderMap, HeaderValue, Method, Request, StatusCode, header},
    middleware::{self, Next},
    response::{IntoResponse, Response},
    routing::{any, get, post},
};
use collagene_lab_library::{LabAccess, Library};
use collagene_library_host as host;
use collagene_library_protocol as wire;
pub use hosted_mcp::HostedMcpLimits;
use wire::discussion;

use collagene_library_sync as sync;
use collagene_source_gateway::{self as sources, wire as source_wire};
use std::{
    future::Future,
    pin::Pin,
    sync::{Arc, Mutex},
    time::Duration,
};
use tokio::sync::{OwnedSemaphorePermit, Semaphore};

pub type Result<T> = std::result::Result<T, Error>;
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid server configuration: {0}")]
    Configuration(&'static str),
    #[error(transparent)]
    Accounts(#[from] collagene_accounts::Error),
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[error(transparent)]
    Storage(#[from] collagene_lab_library::Error),
    #[error(transparent)]
    Backup(#[from] collagene_lab_library::backup::BackupError),
}
#[derive(Debug, Clone)]
pub struct Limits {
    pub max_concurrent_library_requests: usize,
    pub max_body_bytes: usize,
    pub body_timeout: Duration,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_concurrent_library_requests: 2,
            max_body_bytes: wire::MAX_MESSAGE_BYTES + wire::HEADER_BYTES,
            body_timeout: Duration::from_secs(30),
        }
    }
}
impl Limits {
    fn validate(&self) -> Result<()> {
        if self.max_concurrent_library_requests == 0
            || self.max_concurrent_library_requests > 16
            || self.max_body_bytes == 0
            || self.max_body_bytes > wire::MAX_MESSAGE_BYTES + wire::HEADER_BYTES
            || self.body_timeout.is_zero()
            || self.body_timeout > Duration::from_secs(120)
        {
            return Err(Error::Configuration("request limits"));
        }
        Ok(())
    }
}
#[derive(Clone)]
struct CanonicalOrigin {
    canonical: String,
    development_aliases: bool,
}
impl CanonicalOrigin {
    fn parse(value: &str) -> Result<Self> {
        if value.trim() != value || value.chars().any(char::is_control) {
            return Err(Error::Configuration("origin"));
        }
        let url = url::Url::parse(value).map_err(|_| Error::Configuration("origin"))?;
        if !matches!(url.scheme(), "http" | "https")
            || url.host_str().is_none()
            || !url.username().is_empty()
            || url.password().is_some()
            || url.query().is_some()
            || url.fragment().is_some()
            || url.path() != "/"
        {
            return Err(Error::Configuration("origin"));
        }
        Ok(Self {
            canonical: url.origin().ascii_serialization(),
            development_aliases: false,
        })
    }
    fn for_access(mut self, access: &AccessControl) -> Self {
        self.development_aliases = access.is_development();
        self
    }
    fn accepts(&self, headers: &HeaderMap) -> bool {
        let mut hosts = headers.get_all(header::HOST).iter();
        let Some(host) = hosts.next().and_then(|h| h.to_str().ok()) else {
            return false;
        };
        if hosts.next().is_some()
            || host.contains(['/', '\\', '@', '?', '#'])
            || host.chars().any(char::is_whitespace)
        {
            return false;
        }
        let scheme = self.canonical.split_once("://").map(|p| p.0).unwrap_or("");
        let Ok(host_origin) = Self::parse(&format!("{scheme}://{host}")) else {
            return false;
        };
        if host_origin.canonical != self.canonical {
            if !self.development_aliases {
                return false;
            }
            let Ok(alias) = url::Url::parse(&host_origin.canonical) else {
                return false;
            };
            let Ok(configured) = url::Url::parse(&self.canonical) else {
                return false;
            };
            // Development links may use an IP, localhost, or a forwarded port
            // on the configured host. Arbitrary DNS names remain disallowed,
            // so matching attacker-controlled DNS/Origin headers is insufficient.
            let local_alias = match alias.host() {
                Some(url::Host::Ipv4(_)) | Some(url::Host::Ipv6(_)) => true,
                Some(url::Host::Domain(name)) => {
                    name == "localhost" || Some(name) == configured.host_str()
                }
                None => false,
            };
            if !local_alias {
                return false;
            }
        }
        let mut origins = headers.get_all(header::ORIGIN).iter();
        if let Some(origin) = origins.next() {
            if origins.next().is_some() {
                return false;
            }
            let Ok(origin) = origin.to_str() else {
                return false;
            };
            let Ok(origin) = Self::parse(origin) else {
                return false;
            };
            // Compare against the actual validated request authority, including
            // its port. An alias never grants a different browser origin access.
            if origin.canonical != host_origin.canonical {
                return false;
            }
        }
        true
    }
}
type SourceFuture = Pin<Box<dyn Future<Output = source_wire::Response> + Send>>;
type SourceExecute = dyn Fn(source_wire::Request, sources::Access, sources::Cancellation) -> SourceFuture
    + Send
    + Sync;
struct Inner {
    source: Box<SourceExecute>,
    source_ingress: Arc<Semaphore>,
    analysis: collagene_analysis_host::Host,
    analysis_ingress: Arc<Semaphore>,
    analysis_permits: Arc<Semaphore>,
    chat: chat::Chat,
    database: Mutex<Library>,
    access: LabAccess,
    members: AccessControl,
    origin: CanonicalOrigin,
    assets: AssetSnapshot,
    permits: Arc<Semaphore>,
    limits: Limits,
    hosted_mcp: Option<hosted_mcp::HostedMcp>,
    identity_provider: Option<identity::IdentityProvider>,
    directory_provider: Option<identity::DirectoryProvider>,
    account_permits: Arc<Semaphore>,
}
#[derive(Clone)]
pub struct ServerState(Arc<Inner>);
impl ServerState {
    /// All parameters are trusted operator configuration. Authentication on every
    /// API request grants this fixed lab only; archives never choose another lab.
    pub fn new(
        database: Library,
        access: LabAccess,
        members: AccessControl,
        origin: &str,
        assets: AssetSnapshot,
        limits: Limits,
    ) -> Result<Self> {
        Self::with_source_backend(
            database,
            access,
            members,
            origin,
            assets,
            limits,
            sources::NativeBackend,
        )
    }
    /// Injection is a trusted native host decision, never a request parameter.
    pub fn with_source_backend<B: sources::Backend>(
        database: Library,
        access: LabAccess,
        members: AccessControl,
        origin: &str,
        assets: AssetSnapshot,
        limits: Limits,
        backend: B,
    ) -> Result<Self> {
        limits.validate()?;
        database.lab(&access)?;
        let mut assets = assets;
        assets.configure_authentication(members.is_development())?;
        let origin = CanonicalOrigin::parse(origin)?.for_access(&members);
        // Only execute() is exposed: this config never creates another listener
        // or authorizes requests; the owning server enforces its lab policy.
        let gateway = sources::Gateway::with_backend(sources::Config::default(), backend);
        Ok(Self(Arc::new(Inner {
            source_ingress: Arc::new(Semaphore::new(4)),
            analysis: collagene_analysis_host::Host::default(),
            analysis_ingress: Arc::new(Semaphore::new(4)),
            analysis_permits: Arc::new(Semaphore::new(2)),
            chat: chat::Chat::disabled(),
            source: Box::new(move |request, access, cancellation| {
                let gateway = gateway.clone();
                Box::pin(async move { gateway.execute(request, Some(access), cancellation).await })
            }),
            database: Mutex::new(database),
            access,
            members,
            origin,
            assets,
            permits: Arc::new(Semaphore::new(limits.max_concurrent_library_requests)),
            limits,
            hosted_mcp: None,
            identity_provider: None,
            directory_provider: None,
            account_permits: Arc::new(Semaphore::new(2)),
        })))
    }

    /// Trusted opt-in: hosted scientific workspaces have no shared-library or
    /// arbitrary filesystem authority. Configure before cloning this state.
    pub fn with_hosted_mcp(
        mut self,
        root: collagene_local_storage::StorageRoot,
        limits: HostedMcpLimits,
    ) -> Result<Self> {
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::Configuration(
            "configure MCP before sharing server state",
        ))?;
        if inner.assets.overlaps_root(root.canonical_path()) {
            return Err(Error::Configuration(
                "MCP storage and asset roots must be separate",
            ));
        }
        inner.hosted_mcp = Some(hosted_mcp::HostedMcp::new(
            root,
            limits,
            inner.members.clone(),
            inner.access.lab_id().as_str().to_owned(),
            inner.origin.clone(),
        )?);
        Ok(self)
    }

    /// Configure AI before sharing this state. Its saved credentials remain in
    /// the private server storage directory, separate from public static assets.
    pub fn with_chat(
        mut self,
        config: collagene_chat_host::Config,
        storage_root: &std::path::Path,
    ) -> Result<Self> {
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::Configuration(
            "configure AI before sharing server state",
        ))?;
        if inner.assets.overlaps_root(&storage_root.canonicalize()?) {
            return Err(Error::Configuration(
                "AI storage and asset roots must be separate",
            ));
        }
        inner.chat = chat::Chat::open(config, storage_root)?;
        Ok(self)
    }

    pub async fn with_identity_provider(
        mut self,
        configuration: collagene_accounts::oidc::Config,
        label: String,
    ) -> Result<Self> {
        if label.trim().is_empty()
            || label.chars().any(char::is_control)
            || label.len() > 128
            || configuration.redirect_url
                != format!("{}/auth/oidc/callback", self.0.origin.canonical)
        {
            return Err(Error::Configuration("identity-provider configuration"));
        }
        let issuer = url::Url::parse(&configuration.issuer)
            .map_err(|_| Error::Configuration("invalid OIDC issuer"))?
            .to_string();
        let provider = collagene_accounts::oidc::Provider::discover(configuration)
            .await
            .map_err(|_| Error::Configuration("identity-provider discovery failed"))?;
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::Configuration(
            "configure identity provider before sharing server state",
        ))?;
        if inner.identity_provider.is_some() || inner.directory_provider.is_some() {
            return Err(Error::Configuration(
                "choose one institutional identity provider",
            ));
        }
        inner.members.store().configure_identity_issuer(&issuer)?;
        inner.identity_provider = Some(identity::IdentityProvider::new(
            identity::BrowserProvider::Oidc(Arc::new(provider)),
            label,
        ));
        Ok(self)
    }

    pub fn with_saml_provider(
        mut self,
        configuration: collagene_accounts::saml::Config,
        label: String,
    ) -> Result<Self> {
        if !self.0.origin.canonical.starts_with("https://")
            || configuration.acs_url != format!("{}/auth/saml/callback", self.0.origin.canonical)
            || label.trim().is_empty()
            || label.len() > 128
            || label.chars().any(char::is_control)
        {
            return Err(Error::Configuration(
                "SAML requires HTTPS and the configured callback origin",
            ));
        }
        let provider = collagene_accounts::saml::Provider::new(configuration)
            .map_err(|_| Error::Configuration("SAML provider configuration"))?;
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::Configuration(
            "configure SAML before sharing server state",
        ))?;
        if inner.identity_provider.is_some() || inner.directory_provider.is_some() {
            return Err(Error::Configuration(
                "choose one institutional identity provider",
            ));
        }
        inner
            .members
            .store()
            .configure_identity_issuer(provider.issuer())?;
        inner.identity_provider = Some(identity::IdentityProvider::new(
            identity::BrowserProvider::Saml(Arc::new(provider)),
            label,
        ));
        Ok(self)
    }
    pub fn with_directory_provider(
        mut self,
        configuration: collagene_accounts::ldap::Config,
        label: String,
    ) -> Result<Self> {
        if !self.0.origin.canonical.starts_with("https://")
            || label.trim().is_empty()
            || label.len() > 128
            || label.chars().any(char::is_control)
        {
            return Err(Error::Configuration(
                "directory login requires HTTPS and a valid label",
            ));
        }
        let provider = collagene_accounts::ldap::Provider::new(configuration)?;
        let inner = Arc::get_mut(&mut self.0).ok_or(Error::Configuration(
            "configure directory before sharing server state",
        ))?;
        if inner.identity_provider.is_some() || inner.directory_provider.is_some() {
            return Err(Error::Configuration(
                "choose one institutional identity provider",
            ));
        }
        inner
            .members
            .store()
            .configure_identity_issuer(provider.issuer())?;
        inner.directory_provider = Some(identity::DirectoryProvider { provider, label });
        Ok(self)
    }
    pub fn configure_minimum_password_length(&self, minimum: usize) -> Result<()> {
        self.0
            .members
            .store()
            .configure_minimum_password_length(minimum)?;
        Ok(())
    }
    /// Optional explicit operator policy overrides the saved administrator setting.
    pub fn configure_authentication(
        &self,
        password_login: Option<bool>,
        sso_only: Option<bool>,
    ) -> Result<()> {
        let store = self.0.members.store();
        let settings = store.authentication_settings()?;
        let password_login = password_login.unwrap_or(settings.password_login);
        let sso_only = sso_only.unwrap_or(settings.sso_only);
        if sso_only && self.0.identity_provider.is_none() {
            return Err(Error::Configuration("SSO-only mode requires OIDC or SAML"));
        }
        if !password_login
            && self.0.identity_provider.is_none()
            && self.0.directory_provider.is_none()
        {
            return Err(Error::Configuration(
                "institutional authentication is required before disabling passwords",
            ));
        }
        if settings.password_login != password_login || settings.sso_only != sso_only {
            store.update_authentication_settings(
                collagene_accounts::Principal::Development,
                settings.generation,
                password_login,
                sso_only,
            )?;
        }
        store.validate_sign_in_policy()?;
        Ok(())
    }
    /// Close scientific workspace transports before graceful listener shutdown.
    pub fn shutdown_hosted_mcp(&self) {
        if let Some(hosted) = &self.0.hosted_mcp {
            hosted.shutdown();
        }
    }
}
pub fn router(state: ServerState) -> Router {
    Router::new()
        .route(
            collagene_account_protocol::PATH,
            post(account_http::request),
        )
        .route("/auth/oidc/start", get(account_http::sso_start))
        .route("/auth/saml/start", get(account_http::sso_start))
        .route("/auth/saml/callback", post(account_http::sso_callback))
        .route("/auth/saml/metadata", get(account_http::saml_metadata))
        .route(
            "/auth/identity/pending",
            get(account_http::identity_pending),
        )
        .route("/auth/oidc/callback", get(account_http::sso_callback))
        .route("/auth/oidc/complete", get(account_http::sso_complete))
        .route(collagene_analysis_transport::PATH, post(analysis::request))
        .route(collagene_chat_protocol::PATH, post(chat::request))
        .route(
            collagene_analysis_transport::metadata::PATH,
            get(analysis::metadata),
        )
        .route("/api/library", post(library))
        .route("/api/library/sync", post(reliable_library))
        .route(sources::PATH, post(source_import))
        .route(discussion::ENDPOINT, post(discussion_request))
        .route("/api/mcp/{workspace}", any(hosted_mcp::request))
        .fallback(static_asset)
        .layer(middleware::from_fn(response_headers))
        .with_state(state)
}
async fn response_headers(request: Request<Body>, next: Next) -> Response {
    let identity_route = request.uri().path().starts_with("/auth/");
    let mut response = next.run(request).await;
    if identity_route {
        response
            .headers_mut()
            .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    }
    response.headers_mut().insert(
        header::X_CONTENT_TYPE_OPTIONS,
        HeaderValue::from_static("nosniff"),
    );
    response
        .headers_mut()
        .insert(header::X_FRAME_OPTIONS, HeaderValue::from_static("DENY"));
    response.headers_mut().insert(
        header::REFERRER_POLICY,
        HeaderValue::from_static("no-referrer"),
    );
    response
}
fn rejection(status: StatusCode) -> Response {
    let mut response = (
        status,
        status.canonical_reason().unwrap_or("Request rejected"),
    )
        .into_response();
    response
        .headers_mut()
        .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    if status == StatusCode::UNAUTHORIZED {
        response
            .headers_mut()
            .insert(header::WWW_AUTHENTICATE, HeaderValue::from_static("Bearer"));
    }
    response
}
#[derive(Clone, Copy)]
enum Endpoint {
    Library,
    Reliable,
    Discussion,
    Source,
}
impl Endpoint {
    fn media_type(self) -> &'static str {
        match self {
            Self::Library => wire::MEDIA_TYPE,
            Self::Reliable => sync::MEDIA_TYPE,
            Self::Source => sources::CONTENT_TYPE,
            Self::Discussion => discussion::MEDIA_TYPE,
        }
    }
}
async fn library(State(state): State<ServerState>, request: Request<Body>) -> Response {
    binary_library(state, request, Endpoint::Library).await
}
async fn reliable_library(State(state): State<ServerState>, request: Request<Body>) -> Response {
    binary_library(state, request, Endpoint::Reliable).await
}
async fn discussion_request(State(state): State<ServerState>, request: Request<Body>) -> Response {
    binary_library(state, request, Endpoint::Discussion).await
}
async fn source_import(State(state): State<ServerState>, request: Request<Body>) -> Response {
    binary_library(state, request, Endpoint::Source).await
}
pub const EXPECTED_LAB_HEADER: &str = "x-collagene-expected-lab";
fn expected_lab_pin(
    headers: &HeaderMap,
    expected: &str,
    required: bool,
) -> std::result::Result<bool, StatusCode> {
    let mut values = headers.get_all(EXPECTED_LAB_HEADER).iter();
    let Some(value) = values.next() else {
        return if required {
            Err(StatusCode::PRECONDITION_REQUIRED)
        } else {
            Ok(false)
        };
    };
    if values.next().is_some() {
        return Err(StatusCode::BAD_REQUEST);
    }
    let pin = value
        .to_str()
        .ok()
        .and_then(|value| wire::LabId::new(value).ok())
        .ok_or(StatusCode::BAD_REQUEST)?;
    if pin.as_str() != expected {
        return Err(StatusCode::PRECONDITION_FAILED);
    }
    Ok(true)
}
async fn binary_library(
    state: ServerState,
    request: Request<Body>,
    endpoint: Endpoint,
) -> Response {
    // Authenticate before reading, buffering, decoding or dispatching any body.
    let headers = request.headers();
    let credential = match state.0.members.credential(headers) {
        Ok(credential) => credential,
        Err(status) => return rejection(status),
    };
    if !state.0.origin.accepts(headers) {
        return rejection(StatusCode::FORBIDDEN);
    }
    let lab_pinned = match expected_lab_pin(
        headers,
        state.0.access.lab_id().as_str(),
        matches!(
            endpoint,
            Endpoint::Reliable | Endpoint::Source | Endpoint::Discussion
        ),
    ) {
        Ok(present) => present,
        Err(status) => return rejection(status),
    };
    if request.uri().query().is_some()
        || request.uri().authority().is_some()
        || request.uri().scheme().is_some()
    {
        return rejection(StatusCode::BAD_REQUEST);
    }
    if headers
        .get(header::CONTENT_TYPE)
        .is_none_or(|value| value.as_bytes() != endpoint.media_type().as_bytes())
        || headers.get_all(header::CONTENT_TYPE).iter().count() != 1
    {
        return rejection(StatusCode::UNSUPPORTED_MEDIA_TYPE);
    }
    if headers
        .get(header::CONTENT_ENCODING)
        .is_some_and(|value| value.as_bytes() != b"identity")
    {
        return rejection(StatusCode::UNSUPPORTED_MEDIA_TYPE);
    }
    if headers.get_all(header::CONTENT_LENGTH).iter().count() > 1
        || headers.get_all(header::CONTENT_ENCODING).iter().count() > 1
    {
        return rejection(StatusCode::BAD_REQUEST);
    }
    let max_body = if matches!(endpoint, Endpoint::Source) {
        state.0.limits.max_body_bytes.min(source_wire::MAX_REQUEST)
    } else if matches!(endpoint, Endpoint::Discussion) {
        state
            .0
            .limits
            .max_body_bytes
            .min(discussion::MAX_REQUEST_BYTES)
    } else {
        state.0.limits.max_body_bytes
    };
    if let Some(length) = headers.get(header::CONTENT_LENGTH) {
        let Ok(length) = length.to_str().unwrap_or("").parse::<u64>() else {
            return rejection(StatusCode::BAD_REQUEST);
        };
        if length > max_body as u64 {
            return rejection(StatusCode::PAYLOAD_TOO_LARGE);
        }
    }
    // Tiny source frames are admitted separately so Cancel/Dispose can reach
    // an occupied gateway. Ordinary source work still needs the heavy lease.
    let admission = if matches!(endpoint, Endpoint::Source) {
        &state.0.source_ingress
    } else {
        &state.0.permits
    };
    let Ok(permit) = admission.clone().try_acquire_owned() else {
        return rejection(StatusCode::TOO_MANY_REQUESTS);
    };
    let permit = Arc::new(permit);
    let bytes = match tokio::time::timeout(
        state.0.limits.body_timeout,
        to_bytes(request.into_body(), max_body),
    )
    .await
    {
        Ok(Ok(bytes)) => bytes,
        Ok(Err(_)) => return rejection(StatusCode::PAYLOAD_TOO_LARGE),
        Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
    };
    let Some(member) = state.0.members.authenticate(credential.as_ref()) else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if matches!(endpoint, Endpoint::Source) {
        let Ok(origin) = url::Url::parse(&state.0.origin.canonical) else {
            return rejection(StatusCode::FORBIDDEN);
        };
        let secure = origin.scheme() == "https"
            || match origin.host() {
                Some(url::Host::Ipv4(ip)) => ip.is_loopback(),
                Some(url::Host::Ipv6(ip)) => ip.is_loopback(),
                _ => false,
            };
        let Ok(access) = sources::Access::hosted(
            state.0.access.lab_id().as_str(),
            member.author.id.as_str(),
            secure,
        ) else {
            return rejection(StatusCode::FORBIDDEN);
        };
        return execute_source(
            state,
            bytes,
            permit,
            access,
            credential,
            member.author.id.as_str().to_owned(),
        )
        .await;
    }
    // Cancellation cannot release admission while native work is still running.
    // The same lease also follows encoded response bytes through transport frames.
    let work_permit = permit.clone();
    let result = tokio::task::spawn_blocking(move || {
        let _permit = work_permit;
        enum Decoded {
            Library(wire::RequestEnvelope),
            Reliable(sync::RequestEnvelope),
            Discussion(discussion::RequestEnvelope),
        }
        let decoded = match endpoint {
            Endpoint::Source => return Err(StatusCode::BAD_REQUEST),
            Endpoint::Discussion => Decoded::Discussion(
                discussion::decode_request(&bytes).map_err(|_| StatusCode::BAD_REQUEST)?,
            ),
            Endpoint::Library => {
                let request = wire::decode_request(&bytes).map_err(|_| StatusCode::BAD_REQUEST)?;
                if !lab_pinned && request.request.is_mutation() {
                    return Err(StatusCode::PRECONDITION_REQUIRED);
                }
                Decoded::Library(request)
            }
            Endpoint::Reliable => {
                // Validate the intended database in the borrowed frame prefix
                // before allocating a decoded archive or touching SQLite.
                let prefix = sync::request_prefix(&bytes).map_err(|_| StatusCode::BAD_REQUEST)?;
                if prefix.expected_lab != state.0.access.lab_id().as_str() {
                    return Err(StatusCode::PRECONDITION_FAILED);
                }
                let request = sync::decode_request(&bytes).map_err(|_| StatusCode::BAD_REQUEST)?;
                Decoded::Reliable(request)
            }
        };
        let mut db = state
            .0
            .database
            .lock()
            .map_err(|_| StatusCode::SERVICE_UNAVAILABLE)?;
        // Resolve identity after waiting for the database lock: membership may
        // have changed while this request's body was decoded or work was queued.
        let member = state
            .0
            .members
            .authenticate(credential.as_ref())
            .ok_or(StatusCode::UNAUTHORIZED)?;
        match &decoded {
            Decoded::Library(request) if !member.permits_library(&request.request) => {
                return Err(StatusCode::FORBIDDEN);
            }
            Decoded::Reliable(request) if !member.permits_sync(&request.request) => {
                return Err(StatusCode::FORBIDDEN);
            }
            _ => (),
        }
        match decoded {
            Decoded::Discussion(request) => {
                let access = db
                    .trusted_member_access(&state.0.access, member.author, member.role)
                    .map_err(|_| StatusCode::SERVICE_UNAVAILABLE)?;
                let response = host::discussion::dispatch(&mut db, &access, &request)
                    .map_err(|_| StatusCode::SERVICE_UNAVAILABLE)?;
                discussion::encode_response(&response).map_err(|_| StatusCode::SERVICE_UNAVAILABLE)
            }
            Decoded::Reliable(request) => {
                // The native adapter performs exact receipt lookup before a retry,
                // and fresh native/publication validation before any new mutation.
                // It exposes no checkpoint, SQL, local-scope or administration API.
                let response = sync::native::dispatch(&mut db, &state.0.access, &request).map_err(
                    |error| match error {
                        sync::native::DispatchError::WrongLab => StatusCode::PRECONDITION_FAILED,
                        _ => StatusCode::SERVICE_UNAVAILABLE,
                    },
                )?;
                sync::encode_response(&response).map_err(|_| StatusCode::SERVICE_UNAVAILABLE)
            }
            Decoded::Library(request) => {
                let payload = match &request.request {
                    wire::Request::ImportDocument { payload, .. }
                    | wire::Request::SaveRevision { payload, .. } => Some(payload),
                    _ => None,
                };
                let scope = payload
                    .map(|payload| host::document_publication_scope(&state.0.access, payload))
                    .transpose();
                // A failed publication review is dispatched without a scope so the host
                // returns its bounded typed failure, retaining request correlation.
                let scope = scope.ok().flatten().flatten();
                let response = host::dispatch(&mut db, &state.0.access, &request, scope.as_ref())
                    .map_err(|_| StatusCode::SERVICE_UNAVAILABLE)?;
                wire::encode_response(&response).map_err(|_| StatusCode::SERVICE_UNAVAILABLE)
            }
        }
    })
    .await;
    match result {
        Ok(Ok(bytes)) => leased_response(bytes, permit, endpoint.media_type()),
        Ok(Err(status)) => rejection(status),
        Err(_) => rejection(StatusCode::SERVICE_UNAVAILABLE),
    }
}
// Dropping an HTTP caller cancels provider work and its active nonce entry.
struct CancelSource(sources::Cancellation);
impl Drop for CancelSource {
    fn drop(&mut self) {
        self.0.cancel();
    }
}
async fn execute_source(
    state: ServerState,
    bytes: Bytes,
    permit: Arc<OwnedSemaphorePermit>,
    access: sources::Access,
    credential: Option<Credential>,
    expected_actor: String,
) -> Response {
    let request = match source_wire::decode_request(&bytes) {
        Ok(request) => request,
        Err(_) => return rejection(StatusCode::BAD_REQUEST),
    };
    let control = matches!(
        &request.operation,
        source_wire::Operation::Cancel { .. }
            | source_wire::Operation::DisposeCatalog { .. }
            | source_wire::Operation::DisconnectBenchling { .. }
    );
    let permit = if control {
        // Control replies retain the bounded small ingress slot, never a large
        // response slot. Four slow bodies/replies cannot grow this lane.
        permit
    } else {
        let Ok(heavy) = state.0.permits.clone().try_acquire_owned() else {
            return rejection(StatusCode::TOO_MANY_REQUESTS);
        };
        drop(permit);
        Arc::new(heavy)
    };
    let cancellation = CancelSource(sources::Cancellation::default());
    // The gateway also enforces its shorter provider deadline and retains its
    // own native admission until an already-running bounded parser finishes.
    let response = match tokio::time::timeout(
        Duration::from_secs(90),
        (state.0.source)(request, access, cancellation.0.clone()),
    )
    .await
    {
        Ok(response) => response,
        Err(_) => return rejection(StatusCode::GATEWAY_TIMEOUT),
    };
    if state
        .0
        .members
        .authenticate(credential.as_ref())
        .is_none_or(|member| member.author.id.as_str() != expected_actor)
    {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    let lease = permit.clone();
    let encoded = tokio::task::spawn_blocking(move || {
        let _lease = lease;
        let bytes = source_wire::encode_response(&response)?;
        if control && bytes.len() > 4096 {
            return Err(source_wire::WireError::TooLarge);
        }
        Ok(bytes)
    })
    .await;
    match encoded {
        Ok(Ok(bytes)) => leased_response(bytes, permit, sources::CONTENT_TYPE),
        _ => rejection(StatusCode::SERVICE_UNAVAILABLE),
    }
}
fn leased_response(
    bytes: Vec<u8>,
    permit: Arc<OwnedSemaphorePermit>,
    media: &'static str,
) -> Response {
    let leased = Bytes::from_owner(LeaseBytes {
        data: bytes,
        _lease: permit,
    });
    let mut response = Response::new(Body::from(leased));
    response
        .headers_mut()
        .insert(header::CONTENT_TYPE, HeaderValue::from_static(media));
    response
        .headers_mut()
        .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    response
}
// The lease belongs to the Bytes backing allocation, rather than just Body:
// Hyper can retain a data frame after polling/dropping its response Body. Clones
// and slices keep the owner alive until the final reference is released.
struct LeaseBytes {
    data: Vec<u8>,
    _lease: Arc<OwnedSemaphorePermit>,
}
impl AsRef<[u8]> for LeaseBytes {
    fn as_ref(&self) -> &[u8] {
        &self.data
    }
}
async fn static_asset(State(state): State<ServerState>, request: Request<Body>) -> Response {
    if request.method() != Method::GET && request.method() != Method::HEAD {
        return rejection(StatusCode::METHOD_NOT_ALLOWED);
    }
    let Some(path) = assets::asset_path(request.uri().path()) else {
        return rejection(StatusCode::NOT_FOUND);
    };
    let Some(asset) = state.0.assets.files.get(&path) else {
        return rejection(StatusCode::NOT_FOUND);
    };
    let encoded = asset
        .gzip
        .as_ref()
        .filter(|_| accepts_gzip(request.headers()));
    let (bytes, etag) = encoded
        .map(|(bytes, etag)| (bytes, etag.as_str()))
        .unwrap_or((&asset.bytes, asset.etag.as_str()));
    let unchanged = request
        .headers()
        .get(header::IF_NONE_MATCH)
        .is_some_and(|value| value.as_bytes() == etag.as_bytes());
    let mut response = Response::new(if unchanged || request.method() == Method::HEAD {
        Body::empty()
    } else {
        Body::from(bytes.clone())
    });
    if unchanged {
        *response.status_mut() = StatusCode::NOT_MODIFIED;
    } else {
        response.headers_mut().insert(
            header::CONTENT_LENGTH,
            HeaderValue::from(bytes.len() as u64),
        );
    }
    response
        .headers_mut()
        .insert(header::CONTENT_TYPE, HeaderValue::from_static(asset.mime));
    if let Ok(etag) = HeaderValue::from_str(etag) {
        response.headers_mut().insert(header::ETAG, etag);
    }
    response
        .headers_mut()
        .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-cache"));
    if asset.gzip.is_some() {
        response
            .headers_mut()
            .insert(header::VARY, HeaderValue::from_static("Accept-Encoding"));
    }
    if encoded.is_some() {
        response
            .headers_mut()
            .insert(header::CONTENT_ENCODING, HeaderValue::from_static("gzip"));
    }
    response
}
fn accepts_gzip(headers: &axum::http::HeaderMap) -> bool {
    let mut explicit = None;
    let mut wildcard = false;
    for value in headers.get_all(header::ACCEPT_ENCODING) {
        let Ok(value) = value.to_str() else {
            continue;
        };
        for item in value.split(',') {
            let mut parts = item.split(';');
            let coding = parts.next().unwrap_or_default().trim();
            let mut allowed = true;
            for parameter in parts {
                if let Some((name, value)) = parameter.trim().split_once('=') {
                    if name.trim().eq_ignore_ascii_case("q") {
                        allowed = value.trim().parse::<f32>().is_ok_and(|q| q > 0. && q <= 1.);
                    }
                }
            }
            if coding.eq_ignore_ascii_case("gzip") {
                explicit = Some(allowed);
            } else if coding == "*" {
                wildcard = allowed;
            }
        }
    }
    explicit.unwrap_or(wildcard)
}

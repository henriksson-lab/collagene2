//! Native OIDC authorization-code flow, adapted from the MIT-licensed `inlogg`
//! project in the user's shared Rust repositories. Its store/email identity code
//! is not copied: Collagene links registered users by verified issuer and subject.
use openidconnect::core::{CoreAuthenticationFlow, CoreClient, CoreProviderMetadata};
use openidconnect::{
    AccessTokenHash, AuthorizationCode, ClientId, ClientSecret, CsrfToken, EndpointMaybeSet,
    EndpointNotSet, EndpointSet, HttpRequest, HttpResponse, IssuerUrl, Nonce, OAuth2TokenResponse,
    PkceCodeChallenge, PkceCodeVerifier, RedirectUrl, TokenResponse,
};
use std::{
    collections::HashMap,
    sync::Mutex,
    time::{Duration, Instant, SystemTime, UNIX_EPOCH},
};

pub const LOGIN_TTL_SECONDS: u64 = 600;
pub const BINDING_COOKIE_PATH: &str = "/auth/oidc";
const MAX_PENDING: usize = 1024;
const MAX_PROVIDER_RESPONSE: usize = 1 << 20;
const MAX_CODE_BYTES: usize = 4096;
const CALLBACK_PATH: &str = "/auth/oidc/callback";

type Client = CoreClient<
    EndpointSet,
    EndpointNotSet,
    EndpointNotSet,
    EndpointNotSet,
    EndpointMaybeSet,
    EndpointMaybeSet,
>;

/// Operator configuration. Never serialize or format the client secret.
#[derive(Clone)]
pub struct Config {
    pub issuer: String,
    pub client_id: String,
    pub client_secret: Option<String>,
    pub redirect_url: String,
    /// Explicit local-provider development option; never permits public HTTP.
    pub allow_loopback_http: bool,
}
impl Config {
    pub fn validate(&self) -> Result<(), OidcError> {
        if self.issuer.len() > 2048
            || self.redirect_url.len() > 2048
            || self.client_id.trim().is_empty()
            || self.client_id.len() > 2048
            || self.client_id.chars().any(char::is_control)
            || self.client_secret.as_ref().is_some_and(|secret| {
                secret.is_empty() || secret.len() > 4096 || secret.chars().any(char::is_control)
            })
        {
            return Err(OidcError::Configuration(
                "invalid OIDC client configuration",
            ));
        }
        let issuer = endpoint(&self.issuer, self.allow_loopback_http)?;
        let callback = endpoint(&self.redirect_url, self.allow_loopback_http)?;
        if issuer.query().is_some()
            || callback.query().is_some()
            || callback.path() != CALLBACK_PATH
        {
            return Err(OidcError::Configuration(
                "invalid OIDC issuer or callback URL",
            ));
        }
        Ok(())
    }
}

/// Coarse errors intentionally omit URLs, provider bodies, tokens and secrets.
#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum OidcError {
    #[error("{0}")]
    Configuration(&'static str),
    #[error("could not discover the configured sign-in provider")]
    Discovery,
    #[error("the sign-in provider could not be reached")]
    Transport,
    #[error("the sign-in provider returned too much data")]
    ResponseTooLarge,
    #[error("too many sign-ins are in progress; try again shortly")]
    Busy,
    #[error("the sign-in service is unavailable")]
    Unavailable,
    #[error("this sign-in is unknown, expired or already used; start again")]
    UnknownState,
    #[error("the sign-in provider did not accept the authorization code")]
    Exchange,
    #[error("the sign-in provider's identity could not be verified")]
    InvalidToken,
    #[error("could not generate a secure sign-in token")]
    Entropy,
}

/// Only this verified immutable pair may be looked up in the account store.
#[derive(Clone, PartialEq, Eq)]
pub struct Identity {
    pub issuer: String,
    pub subject: String,
}

/// Send `url` only in Location and `browser_binding` only in a host-only HttpOnly
/// SameSite=Lax cookie. Neither value should appear in access/application logs.
pub struct AuthorizationRedirect {
    pub url: String,
    pub browser_binding: String,
}

struct Pending {
    verifier: PkceCodeVerifier,
    nonce: Nonce,
    binding_hash: blake3::Hash,
    started: Instant,
}

#[derive(Default)]
struct PendingFlows(Mutex<HashMap<String, Pending>>);
impl PendingFlows {
    fn park(&self, state: String, pending: Pending, now: Instant) -> Result<(), OidcError> {
        let mut flows = self.0.lock().map_err(|_| OidcError::Unavailable)?;
        flows.retain(|_, flow| now.duration_since(flow.started).as_secs() < LOGIN_TTL_SECONDS);
        if flows.len() >= MAX_PENDING {
            return Err(OidcError::Busy);
        }
        if flows.contains_key(&state) {
            return Err(OidcError::Entropy);
        }
        flows.insert(state, pending);
        Ok(())
    }

    fn take(&self, state: &str, binding: &str, now: Instant) -> Result<Pending, OidcError> {
        if !(32..=128).contains(&state.len())
            || !state
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
            || binding.len() != 64
            || !binding.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err(OidcError::UnknownState);
        }
        let mut flows = self.0.lock().map_err(|_| OidcError::Unavailable)?;
        flows.retain(|_, flow| now.duration_since(flow.started).as_secs() < LOGIN_TTL_SECONDS);
        let flow = flows.get(state).ok_or(OidcError::UnknownState)?;
        // blake3::Hash equality compares fixed-size digests in constant time.
        // A wrong browser cannot consume another browser's pending login.
        if flow.binding_hash != blake3::hash(binding.as_bytes()) {
            return Err(OidcError::UnknownState);
        }
        flows.remove(state).ok_or(OidcError::UnknownState)
    }
}

/// One configured provider and bounded, one-use in-memory login transactions.
/// Restarting the process discards incomplete logins, never registered accounts.
pub struct Provider {
    client: Client,
    http: openidconnect::reqwest::Client,
    config: Config,
    pending: PendingFlows,
}
impl Provider {
    pub async fn discover(config: Config) -> Result<Self, OidcError> {
        config.validate()?;
        let http = openidconnect::reqwest::ClientBuilder::new()
            .redirect(openidconnect::reqwest::redirect::Policy::none())
            .connect_timeout(Duration::from_secs(5))
            .timeout(Duration::from_secs(20))
            .build()
            .map_err(|_| OidcError::Unavailable)?;
        let client = discover_client(&config, &http).await?;
        Ok(Self {
            client,
            http,
            config,
            pending: PendingFlows::default(),
        })
    }

    pub fn issuer(&self) -> &str {
        &self.config.issuer
    }

    pub fn begin(&self) -> Result<AuthorizationRedirect, OidcError> {
        let (challenge, verifier) = PkceCodeChallenge::new_random_sha256();
        let state = CsrfToken::new(random_binding()?);
        let nonce = Nonce::new(random_binding()?);
        let (url, state, nonce) = self
            .client
            .authorize_url(
                CoreAuthenticationFlow::AuthorizationCode,
                move || state,
                move || nonce,
            )
            .set_pkce_challenge(challenge)
            .url();
        endpoint(url.as_str(), self.config.allow_loopback_http)?;
        let browser_binding = random_binding()?;
        let now = Instant::now();
        self.pending.park(
            state.secret().clone(),
            Pending {
                verifier,
                nonce,
                binding_hash: blake3::hash(browser_binding.as_bytes()),
                started: now,
            },
            now,
        )?;
        Ok(AuthorizationRedirect {
            url: url.to_string(),
            browser_binding,
        })
    }

    /// A provider error callback consumes its correctly browser-bound flow too.
    pub fn cancel(&self, state: &str, browser_binding: &str) -> Result<(), OidcError> {
        self.pending
            .take(state, browser_binding, Instant::now())
            .map(drop)
    }

    pub async fn complete(
        &self,
        state: &str,
        code: &str,
        browser_binding: &str,
    ) -> Result<Identity, OidcError> {
        // Atomically consume before any network work, including failed exchanges.
        let pending = self.pending.take(state, browser_binding, Instant::now())?;
        if code.is_empty() || code.len() > MAX_CODE_BYTES || code.chars().any(char::is_control) {
            return Err(OidcError::Exchange);
        }
        // Refresh discovery/JWKS for this login. The inlogg snapshot-only client
        // would otherwise reject rotated provider keys until the server restarts.
        let client = discover_client(&self.config, &self.http).await?;
        let http =
            |request| bounded_request(self.http.clone(), self.config.allow_loopback_http, request);
        let tokens = client
            .exchange_code(AuthorizationCode::new(code.to_owned()))
            .map_err(|_| OidcError::Exchange)?
            .set_pkce_verifier(pending.verifier)
            .request_async(&http)
            .await
            .map_err(|_| OidcError::Exchange)?;
        let token = tokens.id_token().ok_or(OidcError::InvalidToken)?;
        let verifier = client
            .id_token_verifier()
            .set_issue_time_verifier_fn(|issued| {
                let now = SystemTime::now()
                    .duration_since(UNIX_EPOCH)
                    .map_err(|_| "invalid clock".to_owned())?
                    .as_secs();
                if issued.timestamp() > i64::try_from(now).unwrap_or(i64::MAX).saturating_add(60) {
                    Err("invalid issue time".into())
                } else {
                    Ok(())
                }
            });
        // The library verifies signature/JWKS, issuer, audience, expiry and nonce.
        let claims = token
            .claims(&verifier, &pending.nonce)
            .map_err(|_| OidcError::InvalidToken)?;
        if let Some(expected_hash) = claims.access_token_hash() {
            let actual_hash = AccessTokenHash::from_token(
                tokens.access_token(),
                token.signing_alg().map_err(|_| OidcError::InvalidToken)?,
                token
                    .signing_key(&verifier)
                    .map_err(|_| OidcError::InvalidToken)?,
            )
            .map_err(|_| OidcError::InvalidToken)?;
            if actual_hash != *expected_hash {
                return Err(OidcError::InvalidToken);
            }
        }
        let issuer = claims.issuer().as_str();
        let subject = claims.subject().as_str();
        if issuer.len() > 2048
            || subject.is_empty()
            || subject.len() > 512
            || subject.chars().any(char::is_control)
        {
            return Err(OidcError::InvalidToken);
        }
        Ok(Identity {
            issuer: issuer.to_owned(),
            subject: subject.to_owned(),
        })
    }
}

fn endpoint(value: &str, allow_loopback_http: bool) -> Result<openidconnect::url::Url, OidcError> {
    if value.len() > 8192 || value.trim() != value || value.chars().any(char::is_control) {
        return Err(OidcError::Configuration("invalid OIDC endpoint URL"));
    }
    let url = openidconnect::url::Url::parse(value)
        .map_err(|_| OidcError::Configuration("invalid OIDC endpoint URL"))?;
    let loopback = match url.host() {
        Some(openidconnect::url::Host::Ipv4(address)) => address.is_loopback(),
        Some(openidconnect::url::Host::Ipv6(address)) => address.is_loopback(),
        Some(openidconnect::url::Host::Domain(host)) => host.eq_ignore_ascii_case("localhost"),
        None => false,
    };
    if url.host().is_none()
        || !url.username().is_empty()
        || url.password().is_some()
        || url.fragment().is_some()
        || !(url.scheme() == "https" || (allow_loopback_http && loopback && url.scheme() == "http"))
    {
        return Err(OidcError::Configuration(
            "OIDC endpoints require HTTPS (HTTP is limited to explicit loopback development)",
        ));
    }
    Ok(url)
}

async fn discover_client(
    config: &Config,
    http: &openidconnect::reqwest::Client,
) -> Result<Client, OidcError> {
    let request = |request| bounded_request(http.clone(), config.allow_loopback_http, request);
    let metadata = CoreProviderMetadata::discover_async(
        IssuerUrl::new(config.issuer.clone())
            .map_err(|_| OidcError::Configuration("invalid OIDC issuer"))?,
        &request,
    )
    .await
    .map_err(|_| OidcError::Discovery)?;
    let client = CoreClient::from_provider_metadata(
        metadata,
        ClientId::new(config.client_id.clone()),
        config.client_secret.clone().map(ClientSecret::new),
    )
    .set_redirect_uri(
        RedirectUrl::new(config.redirect_url.clone())
            .map_err(|_| OidcError::Configuration("invalid OIDC callback URL"))?,
    );
    // Validate the advertised browser endpoint before accepting configuration.
    let (url, _, _) = client
        .authorize_url(
            CoreAuthenticationFlow::AuthorizationCode,
            CsrfToken::new_random,
            Nonce::new_random,
        )
        .url();
    endpoint(url.as_str(), config.allow_loopback_http)?;
    Ok(client)
}

async fn bounded_request(
    client: openidconnect::reqwest::Client,
    allow_loopback_http: bool,
    request: HttpRequest,
) -> Result<HttpResponse, OidcError> {
    let (parts, body) = request.into_parts();
    let url = endpoint(&parts.uri.to_string(), allow_loopback_http)?;
    let mut response = client
        .request(parts.method, url)
        .headers(parts.headers)
        .body(body)
        .send()
        .await
        .map_err(|_| OidcError::Transport)?;
    if response
        .content_length()
        .is_some_and(|length| length > MAX_PROVIDER_RESPONSE as u64)
    {
        return Err(OidcError::ResponseTooLarge);
    }
    let status = response.status();
    let headers = response.headers().clone();
    let mut bytes = Vec::new();
    while let Some(chunk) = response.chunk().await.map_err(|_| OidcError::Transport)? {
        if chunk.len() > MAX_PROVIDER_RESPONSE - bytes.len() {
            return Err(OidcError::ResponseTooLarge);
        }
        bytes.extend_from_slice(&chunk);
    }
    let mut result = HttpResponse::new(bytes);
    *result.status_mut() = status;
    *result.headers_mut() = headers;
    Ok(result)
}

fn random_binding() -> Result<String, OidcError> {
    let mut bytes = [0; 32];
    getrandom::fill(&mut bytes).map_err(|_| OidcError::Entropy)?;
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut result = String::with_capacity(64);
    for byte in bytes {
        result.push(HEX[usize::from(byte >> 4)] as char);
        result.push(HEX[usize::from(byte & 15)] as char);
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> Config {
        Config {
            issuer: "https://identity.example/realm".into(),
            client_id: "collagene".into(),
            client_secret: None,
            redirect_url: "https://lab.example/auth/oidc/callback".into(),
            allow_loopback_http: false,
        }
    }

    fn pending(now: Instant, binding: &str) -> Pending {
        Pending {
            verifier: PkceCodeVerifier::new("a".repeat(43)),
            nonce: Nonce::new("fixed-test-nonce".into()),
            binding_hash: blake3::hash(binding.as_bytes()),
            started: now,
        }
    }

    #[test]
    fn browser_binding_expiry_and_atomic_single_use_are_required() {
        let flows = PendingFlows::default();
        let now = Instant::now();
        let state = "a".repeat(43);
        let binding = "1".repeat(64);
        flows
            .park(state.clone(), pending(now, &binding), now)
            .unwrap();
        assert!(matches!(
            flows.take(&state, &"2".repeat(64), now),
            Err(OidcError::UnknownState)
        ));
        assert!(flows.take(&state, &binding, now).is_ok());
        assert!(matches!(
            flows.take(&state, &binding, now),
            Err(OidcError::UnknownState)
        ));
        flows
            .park(state.clone(), pending(now, &binding), now)
            .unwrap();
        assert!(matches!(
            flows.take(
                &state,
                &binding,
                now + Duration::from_secs(LOGIN_TTL_SECONDS)
            ),
            Err(OidcError::UnknownState)
        ));
    }

    #[test]
    fn abandoned_flows_are_bounded_and_expired_capacity_is_reusable() {
        let flows = PendingFlows::default();
        let now = Instant::now();
        for index in 0..MAX_PENDING {
            flows
                .park(format!("{index:064x}"), pending(now, "binding"), now)
                .unwrap();
        }
        assert_eq!(
            flows.park("f".repeat(64), pending(now, "binding"), now),
            Err(OidcError::Busy)
        );
        let later = now + Duration::from_secs(LOGIN_TTL_SECONDS);
        assert!(
            flows
                .park("f".repeat(64), pending(later, "binding"), later)
                .is_ok()
        );
    }

    #[test]
    fn concurrent_callbacks_have_exactly_one_winner() {
        let flows = std::sync::Arc::new(PendingFlows::default());
        let now = Instant::now();
        let state = "a".repeat(64);
        let binding = "1".repeat(64);
        flows
            .park(state.clone(), pending(now, &binding), now)
            .unwrap();
        let barrier = std::sync::Arc::new(std::sync::Barrier::new(2));
        let threads = (0..2)
            .map(|_| {
                let (flows, barrier, state, binding) = (
                    flows.clone(),
                    barrier.clone(),
                    state.clone(),
                    binding.clone(),
                );
                std::thread::spawn(move || {
                    barrier.wait();
                    flows.take(&state, &binding, now).is_ok()
                })
            })
            .collect::<Vec<_>>();
        assert_eq!(
            threads
                .into_iter()
                .map(|thread| thread.join().unwrap())
                .filter(|won| *won)
                .count(),
            1
        );
    }

    #[test]
    fn authorization_request_uses_pkce_nonce_and_a_private_browser_binding() {
        let mut config = config();
        config.client_secret = Some("must-not-appear-in-authorization-url".into());
        let metadata: CoreProviderMetadata = serde_json::from_value(serde_json::json!({
            "issuer": config.issuer,
            "authorization_endpoint": "https://identity.example/authorize",
            "token_endpoint": "https://identity.example/token",
            "jwks_uri": "https://identity.example/jwks",
            "response_types_supported": ["code"],
            "subject_types_supported": ["public"],
            "id_token_signing_alg_values_supported": ["RS256"]
        }))
        .unwrap();
        let client = CoreClient::from_provider_metadata(
            metadata,
            ClientId::new(config.client_id.clone()),
            config.client_secret.clone().map(ClientSecret::new),
        )
        .set_redirect_uri(RedirectUrl::new(config.redirect_url.clone()).unwrap());
        let provider = Provider {
            client,
            http: openidconnect::reqwest::ClientBuilder::new()
                .build()
                .unwrap(),
            config,
            pending: PendingFlows::default(),
        };
        let started = provider.begin().unwrap();
        let url = openidconnect::url::Url::parse(&started.url).unwrap();
        let query = url.query_pairs().into_owned().collect::<HashMap<_, _>>();
        assert_eq!(query["response_type"], "code");
        assert_eq!(query["code_challenge_method"], "S256");
        assert_eq!(query["scope"], "openid");
        assert!(!started.url.contains("must-not-appear"));
        assert!(!started.url.contains(&started.browser_binding));
        assert_ne!(query["state"], query["nonce"]);
        let pending = provider
            .pending
            .take(&query["state"], &started.browser_binding, Instant::now())
            .unwrap();
        assert_eq!(pending.nonce.secret(), &query["nonce"]);
        assert_eq!(pending.verifier.secret().len(), 43);
        assert!(matches!(
            provider.cancel(&query["state"], &started.browser_binding),
            Err(OidcError::UnknownState)
        ));
    }

    #[test]
    fn configuration_rejects_public_http_credentials_and_callback_redirects() {
        assert!(config().validate().is_ok());
        for issuer in [
            "http://identity.example",
            "https://user:secret@identity.example",
            "https://identity.example/#fragment",
            "https://identity.example/?query",
        ] {
            let mut value = config();
            value.issuer = issuer.into();
            assert!(value.validate().is_err());
        }
        for redirect in [
            "https://lab.example/elsewhere",
            "https://lab.example/auth/oidc/callback?next=https://evil.example",
            "http://lab.example/auth/oidc/callback",
        ] {
            let mut value = config();
            value.redirect_url = redirect.into();
            assert!(value.validate().is_err());
        }
        let mut local = config();
        local.issuer = "http://127.0.0.1:19000/realm".into();
        local.redirect_url = "http://localhost:19001/auth/oidc/callback".into();
        assert!(local.validate().is_err());
        local.allow_loopback_http = true;
        assert!(local.validate().is_ok());
        local.issuer = "http://beagle:19000/realm".into();
        assert!(local.validate().is_err());
    }
}

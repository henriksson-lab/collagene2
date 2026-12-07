//! OpenAI's documented OSS authorization-code/PKCE flow; no Codex process.
use super::*;
use openidconnect::{
    ClientId, IssuerUrl, Nonce, PkceCodeChallenge,
    core::{CoreClient, CoreIdToken, CoreProviderMetadata},
};
use reqwest::{Client, Url};
use tokio::{
    io::{AsyncReadExt, AsyncWriteExt},
    net::TcpListener,
};

const ISSUER: &str = "https://auth.openai.com";
const RESOURCE: &str = "https://api.openai.com/v1";
const TOKEN: &str = "https://auth.openai.com/api/accounts/oauth/token";
const MAX_BODY: usize = 256 << 10;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Registration {
    pub id: String,
    pub label: String,
    client_id: String,
    subject: String,
    access_token: Option<String>,
    refresh_token: Option<String>,
    scopes: String,
    pub expires_at: u64,
}
impl Registration {
    pub fn connected(&self) -> bool {
        self.access_token.is_some() && self.refresh_token.is_some()
    }
    pub fn validate(&self) -> Result<(), String> {
        if !wire::valid_id(&self.id)
            || !self.id.starts_with("chatgpt-")
            || self.label.len() > 96
            || self.client_id.len() > 256
            || self.subject.len() > 256
            || self.scopes.len() > 4096
            || self
                .access_token
                .as_ref()
                .is_some_and(|s| s.is_empty() || s.len() > 16384)
            || self
                .refresh_token
                .as_ref()
                .is_some_and(|s| s.is_empty() || s.len() > 16384)
        {
            return Err("Invalid saved ChatGPT account.".into());
        }
        Ok(())
    }
    pub fn connection(&self) -> crate::Connection {
        crate::Connection {
            id: self.id.clone(),
            name: format!("ChatGPT · {}", self.label),
            kind: wire::ConnectionKind::ChatGpt,
            endpoint: RESOURCE.into(),
            default_model: String::new(),
            api_key: self.access_token.clone(),
            enabled: true,
        }
    }
    pub(super) fn same_session(&self, other: &Self) -> bool {
        self.id == other.id
            && self.client_id == other.client_id
            && self.subject == other.subject
            && self.access_token == other.access_token
            && self.refresh_token == other.refresh_token
            && self.scopes == other.scopes
            && self.expires_at == other.expires_at
    }
    pub(super) fn renew_tokens_from(&mut self, renewed: &Self) {
        self.access_token = renewed.access_token.clone();
        self.refresh_token = renewed.refresh_token.clone();
        self.scopes = renewed.scopes.clone();
        self.expires_at = renewed.expires_at;
    }
    pub(super) fn clear_tokens(&mut self) {
        self.access_token = None;
        self.refresh_token = None;
        self.expires_at = 0;
    }
    pub async fn refresh(&mut self) -> Result<(), String> {
        let token = self
            .refresh_token
            .as_ref()
            .ok_or("Sign in to ChatGPT again.")?;
        let value = post(
            TOKEN,
            &[
                ("grant_type", "refresh_token"),
                ("client_id", &self.client_id),
                ("refresh_token", token),
                ("resource", RESOURCE),
            ],
        )
        .await
        .map_err(|_| "ChatGPT access could not be renewed. Sign in again.")?;
        self.replace_tokens(&value, true)
    }
    fn replace_tokens(&mut self, value: &serde_json::Value, refresh: bool) -> Result<(), String> {
        let access = token_string(value, "access_token")?;
        let renewable = token_string(value, "refresh_token")?;
        if !value["token_type"]
            .as_str()
            .is_some_and(|s| s.eq_ignore_ascii_case("bearer"))
        {
            return Err("ChatGPT returned an invalid token type.".into());
        }
        let scope = value["scope"]
            .as_str()
            .or_else(|| refresh.then_some(self.scopes.as_str()))
            .ok_or("ChatGPT plan permission was not granted.")?;
        if scope.len() > 4096
            || !scope
                .split_whitespace()
                .any(|scope| scope == "chatgpt.tokens.use.direct")
        {
            return Err("Allow Collagene to use your ChatGPT plan when signing in.".into());
        }
        let lifetime = value["expires_in"]
            .as_u64()
            .filter(|v| *v > 0 && *v <= 86400)
            .ok_or("ChatGPT returned an invalid expiry.")?;
        let expires_at = now()?
            .checked_add(lifetime)
            .ok_or("Invalid system clock.")?;
        self.scopes = scope.into();
        self.access_token = Some(access);
        self.refresh_token = Some(renewable);
        self.expires_at = expires_at;
        Ok(())
    }
    pub async fn disconnect(&mut self) -> bool {
        let confirmed = if let Some(token) = &self.refresh_token {
            async {
                let metadata = get(&format!("{ISSUER}/.well-known/openid-configuration")).await?;
                let endpoint = metadata["revocation_endpoint"]
                    .as_str()
                    .ok_or("Missing revocation endpoint.")?;
                checked_auth_url(endpoint)?;
                let response = http()?
                    .post(endpoint)
                    .form(&[
                        ("token", token.as_str()),
                        ("token_type_hint", "refresh_token"),
                        ("client_id", self.client_id.as_str()),
                    ])
                    .send()
                    .await
                    .map_err(|_| "Could not revoke ChatGPT access.")?;
                if response.status() != reqwest::StatusCode::OK {
                    return Err("Could not revoke ChatGPT access.".into());
                }
                Ok::<_, String>(())
            }
            .await
            .is_ok()
        } else {
            true
        };
        self.clear_tokens();
        confirmed
    }
}
fn token_string(value: &serde_json::Value, key: &str) -> Result<String, String> {
    value[key]
        .as_str()
        .filter(|s| !s.is_empty() && s.len() <= 16384 && !s.chars().any(char::is_whitespace))
        .map(str::to_owned)
        .ok_or_else(|| "ChatGPT returned incomplete credentials.".into())
}
pub(super) fn now() -> Result<u64, String> {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .map_err(|_| "Invalid system clock.".into())
}
pub(super) fn random_id() -> Result<String, String> {
    let mut bytes = [0u8; 32];
    getrandom::fill(&mut bytes).map_err(|_| "Secure randomness is unavailable.")?;
    Ok(bytes.iter().map(|b| format!("{b:02x}")).collect())
}
fn http() -> Result<Client, String> {
    Client::builder()
        .https_only(true)
        .redirect(reqwest::redirect::Policy::none())
        .timeout(Duration::from_secs(20))
        .build()
        .map_err(|_| "Could not initialize ChatGPT sign-in.".into())
}
fn checked_auth_url(value: &str) -> Result<Url, String> {
    let url = Url::parse(value).map_err(|_| "Invalid ChatGPT endpoint.")?;
    if url.scheme() != "https"
        || url.host_str() != Some("auth.openai.com")
        || url.port_or_known_default() != Some(443)
        || !url.username().is_empty()
        || url.password().is_some()
    {
        return Err("Invalid ChatGPT endpoint.".into());
    }
    Ok(url)
}
async fn body(mut response: reqwest::Response) -> Result<Vec<u8>, String> {
    if !response.status().is_success() {
        return Err("ChatGPT rejected this sign-in request. Try signing in again.".into());
    }
    let mut bytes = Vec::new();
    while let Some(chunk) = response
        .chunk()
        .await
        .map_err(|_| "ChatGPT sign-in response was interrupted.")?
    {
        if chunk.len() > MAX_BODY - bytes.len() {
            return Err("ChatGPT sign-in response exceeded its limit.".into());
        }
        bytes.extend_from_slice(&chunk);
    }
    Ok(bytes)
}
async fn get(url: &str) -> Result<serde_json::Value, String> {
    let response = http()?
        .get(checked_auth_url(url)?)
        .send()
        .await
        .map_err(|_| "Could not reach ChatGPT sign-in.")?;
    serde_json::from_slice(&body(response).await?)
        .map_err(|_| "Invalid ChatGPT sign-in response.".into())
}
async fn post(url: &str, form: &[(&str, &str)]) -> Result<serde_json::Value, String> {
    let response = http()?
        .post(checked_auth_url(url)?)
        .form(form)
        .send()
        .await
        .map_err(|_| "Could not reach ChatGPT sign-in.")?;
    serde_json::from_slice(&body(response).await?)
        .map_err(|_| "Invalid ChatGPT sign-in response.".into())
}

pub(super) struct Flow {
    pub url: String,
    pub result: Arc<Mutex<Option<Result<Registration, String>>>>,
    pub cancellation: tokio::sync::watch::Sender<bool>,
}
pub(super) async fn begin(host_id: &str, selected: Option<&Registration>) -> Result<Flow, String> {
    let listener = TcpListener::bind((std::net::Ipv4Addr::LOCALHOST, 0))
        .await
        .map_err(|_| "Could not open the local ChatGPT sign-in callback.")?;
    let port = listener
        .local_addr()
        .map_err(|_| "Could not read the sign-in port.")?
        .port();
    let redirect = format!("http://127.0.0.1:{port}/auth/callback");
    let state = random_id()?;
    let nonce = Nonce::new(random_id()?);
    let (challenge, verifier) = PkceCodeChallenge::new_random_sha256();
    let client = selected
        .map(|r| r.client_id.as_str())
        .unwrap_or("dynamic_agent_client");
    let mut url = Url::parse(&format!("{ISSUER}/api/accounts/authorize"))
        .map_err(|_| "Invalid ChatGPT sign-in endpoint.")?;
    url.query_pairs_mut().extend_pairs([
        ("client_id", client),
        ("ext_agent_host_id", host_id),
        ("response_type", "code"),
        ("redirect_uri", &redirect),
        (
            "scope",
            "openid profile email offline_access resource.invoke chatgpt.tokens.use.direct",
        ),
        ("resource", RESOURCE),
        ("state", &state),
        ("nonce", nonce.secret()),
        ("code_challenge_method", "S256"),
        ("code_challenge", challenge.as_str()),
    ]);
    if selected.is_none() {
        url.query_pairs_mut()
            .append_pair("agent_name_hint", "Collagene");
    }
    let result = Arc::new(Mutex::new(None));
    let result_task = result.clone();
    let selected = selected.cloned();
    let (cancellation, mut cancelled) = tokio::sync::watch::channel(false);
    tokio::spawn(async move {
        let run = async {
            loop {
                let (mut socket, _) = listener
                    .accept()
                    .await
                    .map_err(|_| "ChatGPT callback stopped.")?;
                let mut bytes = Vec::new();
                let read = tokio::time::timeout(Duration::from_secs(5), async {
                    while bytes.len() < 16384 {
                        let mut buffer = [0; 1024];
                        let n = socket
                            .read(&mut buffer)
                            .await
                            .map_err(|_| "Could not read ChatGPT callback.")?;
                        if n == 0 {
                            break;
                        }
                        bytes.extend_from_slice(&buffer[..n]);
                        if bytes.windows(4).any(|s| s == b"\r\n\r\n") {
                            break;
                        }
                    }
                    Ok::<_, &str>(())
                })
                .await;
                let callback = if matches!(read, Ok(Ok(()))) {
                    callback(&bytes, &redirect, &state)
                } else {
                    Err("Invalid callback.")
                };
                let Ok((code, issued)) = callback else {
                    let _ = socket
                        .write_all(b"HTTP/1.1 400 Bad Request\r\nConnection: close\r\nContent-Length: 0\r\n\r\n")
                        .await;
                    continue;
                };
                let answer = if code.is_empty() {
                    Err("ChatGPT sign-in was cancelled.".into())
                } else {
                    complete(
                        &code,
                        issued.as_deref(),
                        &redirect,
                        verifier.secret(),
                        &nonce,
                        selected.as_ref(),
                    )
                    .await
                };
                let _ = socket
                    .write_all(
                        concat!(
                            "HTTP/1.1 200 OK\r\n",
                            "Content-Type: text/plain; charset=utf-8\r\n",
                            "Cache-Control: no-store\r\n",
                            "Content-Security-Policy: default-src 'none'\r\n",
                            "Connection: close\r\n\r\n",
                            "Return to Collagene to finish connecting your account."
                        )
                        .as_bytes(),
                    )
                    .await;
                return answer;
            }
        };
        let answer = tokio::select! {
            answer = tokio::time::timeout(Duration::from_secs(600), run) => {
                answer.unwrap_or_else(|_| Err("ChatGPT sign-in timed out.".into()))
            }
            _ = cancelled.changed() => Err("ChatGPT sign-in was cancelled.".into()),
        };
        if let Ok(mut result) = result_task.lock() {
            *result = Some(answer);
        }
    });
    Ok(Flow {
        url: url.to_string(),
        result,
        cancellation,
    })
}
fn callback(
    bytes: &[u8],
    redirect: &str,
    state: &str,
) -> Result<(String, Option<String>), &'static str> {
    let request = std::str::from_utf8(bytes).map_err(|_| "Invalid callback.")?;
    let first = request.lines().next().ok_or("Invalid callback.")?;
    let mut words = first.split_whitespace();
    if words.next() != Some("GET") {
        return Err("Invalid callback.");
    }
    let target = words.next().ok_or("Invalid callback.")?;
    if !target.starts_with("/auth/callback?") || target.len() > 8192 {
        return Err("Invalid callback.");
    }
    let mut url = Url::parse(redirect).map_err(|_| "Invalid callback.")?;
    url.set_query(target.split_once('?').map(|(_, q)| q));
    let query = url.query_pairs().collect::<Vec<_>>();
    let one = |key: &str| -> Result<Option<String>, &'static str> {
        let mut values = query
            .iter()
            .filter(|(k, _)| k == key)
            .map(|(_, v)| v.to_string());
        let first = values.next();
        if values.next().is_some() {
            return Err("Repeated callback parameter.");
        }
        Ok(first)
    };
    if one("state")?.as_deref() != Some(state) {
        return Err("Invalid callback state.");
    }
    if one("error")?.is_some() {
        return Ok((String::new(), None));
    }
    Ok((
        one("code")?
            .filter(|s| !s.is_empty())
            .ok_or("Missing callback code.")?,
        one("client_id")?,
    ))
}
async fn complete(
    code: &str,
    issued: Option<&str>,
    redirect: &str,
    verifier: &str,
    nonce: &Nonce,
    selected: Option<&Registration>,
) -> Result<Registration, String> {
    let client_id = match selected {
        Some(account) => {
            if issued.is_some_and(|id| id != account.client_id) {
                return Err("ChatGPT returned a different account registration.".into());
            }
            account.client_id.as_str()
        }
        None => issued
            .filter(|id| id.starts_with("oaiapp_") && id.len() <= 256)
            .ok_or("ChatGPT did not return an account registration.")?,
    };
    let tokens = post(
        TOKEN,
        &[
            ("grant_type", "authorization_code"),
            ("client_id", client_id),
            ("code", code),
            ("code_verifier", verifier),
            ("redirect_uri", redirect),
            ("resource", RESOURCE),
        ],
    )
    .await?;
    let id_token: CoreIdToken = token_string(&tokens, "id_token")?
        .parse()
        .map_err(|_| "Invalid ChatGPT identity token.")?;
    let http = |request: openidconnect::HttpRequest| async move {
        let result = async {
            let (parts, bytes) = request.into_parts();
            let response = http()?
                .request(parts.method, checked_auth_url(&parts.uri.to_string())?)
                .headers(parts.headers)
                .body(bytes)
                .send()
                .await
                .map_err(|_| "Could not verify ChatGPT identity.")?;
            let status = response.status();
            let headers = response.headers().clone();
            let bytes = body(response).await?;
            let mut response = openidconnect::HttpResponse::new(bytes);
            *response.status_mut() = status;
            *response.headers_mut() = headers;
            Ok::<_, String>(response)
        }
        .await;
        result.map_err(std::io::Error::other)
    };
    let metadata = CoreProviderMetadata::discover_async(
        IssuerUrl::new(ISSUER.into()).map_err(|_| "Invalid identity issuer.")?,
        &http,
    )
    .await
    .map_err(|_| "Could not verify ChatGPT identity.")?;
    let client =
        CoreClient::from_provider_metadata(metadata, ClientId::new(client_id.into()), None);
    let verifier = client
        .id_token_verifier()
        .set_issue_time_verifier_fn(|issued| {
            let now = now().map_err(|_| "Invalid clock".to_owned())?;
            if issued.timestamp() > i64::try_from(now).unwrap_or(i64::MAX).saturating_add(60) {
                Err("Invalid issue time".into())
            } else {
                Ok(())
            }
        });
    let claims = id_token
        .claims(&verifier, nonce)
        .map_err(|_| "ChatGPT identity validation failed.")?;
    if let Some(expected) = claims.access_token_hash() {
        let access = openidconnect::AccessToken::new(token_string(&tokens, "access_token")?);
        let actual = openidconnect::AccessTokenHash::from_token(
            &access,
            id_token
                .signing_alg()
                .map_err(|_| "Invalid token algorithm.")?,
            id_token
                .signing_key(&verifier)
                .map_err(|_| "Invalid token signing key.")?,
        )
        .map_err(|_| "Invalid access-token binding.")?;
        if actual != *expected {
            return Err("Invalid access-token binding.".into());
        }
    }
    let subject = claims.subject().as_str();
    if selected.is_some_and(|account| account.subject != subject) {
        return Err("Sign in with the selected ChatGPT account, or add another account.".into());
    }
    let id = selected.map(|r| r.id.clone()).unwrap_or_else(|| {
        format!(
            "chatgpt-{}",
            &blake3::hash(client_id.as_bytes()).to_hex()[..24]
        )
    });
    let mut label = claims
        .email()
        .map(|email| email.as_str())
        .unwrap_or("ChatGPT account")
        .chars()
        .filter(|c| !c.is_control())
        .take(160)
        .collect::<String>();
    while label.len() > 80 {
        label.pop();
    }
    let mut account = Registration {
        id,
        label: format!(
            "{label} · {}",
            &blake3::hash(client_id.as_bytes()).to_hex()[..6]
        ),
        client_id: client_id.into(),
        subject: subject.into(),
        access_token: None,
        refresh_token: None,
        scopes: String::new(),
        expires_at: 0,
    };
    account.replace_tokens(&tokens, false)?;
    account.validate()?;
    Ok(account)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn callback_is_bound_to_attempt_and_rejects_repeated_parameters() {
        let redirect = "http://127.0.0.1:1455/auth/callback";
        let parse = |target: &str| {
            callback(
                format!("GET {target} HTTP/1.1\r\nHost: 127.0.0.1:1455\r\n\r\n").as_bytes(),
                redirect,
                "expected",
            )
        };
        assert_eq!(
            parse("/auth/callback?state=expected&code=ok&client_id=oaiapp_123").unwrap(),
            ("ok".into(), Some("oaiapp_123".into()))
        );
        for target in [
            "/auth/callback?state=wrong&code=secret",
            "/auth/callback?state=expected&state=expected&code=ok",
            "/auth/callback?state=expected&code=ok&code=other",
            "https://evil.example/auth/callback?state=expected&code=ok",
            "/other?state=expected&code=ok",
        ] {
            assert!(parse(target).is_err());
        }
        assert!(
            parse("/auth/callback?state=expected&error=access_denied")
                .unwrap()
                .0
                .is_empty()
        );
    }
    #[test]
    fn token_rotation_is_atomic_and_requires_plan_permission() {
        let mut account = Registration {
            id: "chatgpt-test".into(),
            label: "Test".into(),
            client_id: "oaiapp_1".into(),
            subject: "subject".into(),
            access_token: Some("old".into()),
            refresh_token: Some("old-refresh".into()),
            scopes: "chatgpt.tokens.use.direct".into(),
            expires_at: 1,
        };
        let invalid = serde_json::json!({"access_token":"new","refresh_token":"new-refresh","token_type":"Bearer","scope":"openid","expires_in":3600});
        assert!(account.replace_tokens(&invalid, true).is_err());
        assert_eq!(account.access_token.as_deref(), Some("old"));
        assert_eq!(account.refresh_token.as_deref(), Some("old-refresh"));
        let valid = serde_json::json!({"access_token":"new","refresh_token":"new-refresh","token_type":"Bearer","expires_in":3600});
        account.replace_tokens(&valid, true).unwrap();
        assert_eq!(account.refresh_token.as_deref(), Some("new-refresh"));
        assert!(account.expires_at > now().unwrap());
        assert!(checked_auth_url("https://auth.openai.com.evil.example/token").is_err());
        assert!(checked_auth_url("http://auth.openai.com/token").is_err());
    }
}

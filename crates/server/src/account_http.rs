//! Same-origin binary account administration and first-party session cookies.
use super::*;
use crate::access::{Credential, SESSION_COOKIE};
use collagene_account_protocol as account;
use collagene_accounts::{Principal, oidc};
use std::{
    sync::Arc,
    time::{SystemTime, UNIX_EPOCH},
};

const BINDING_COOKIE: &str = "collagene_identity";
fn configuration(state: &ServerState) -> account::Config {
    account::Config {
        minimum_password_length: state.0.members.store().minimum_password_length(),
        development: state.0.members.is_development(),
        password_login: !state.0.members.is_development()
            && state
                .0
                .members
                .store()
                .authentication_settings()
                .is_ok_and(|settings| settings.password_login && !settings.sso_only),
        directory_login: state
            .0
            .directory_provider
            .as_ref()
            .filter(|_| {
                state
                    .0
                    .members
                    .store()
                    .authentication_settings()
                    .is_ok_and(|settings| !settings.sso_only)
            })
            .map(|directory| wire::Text::new(&directory.label).expect("validated directory label")),
        sso: state
            .0
            .identity_provider
            .as_ref()
            .map(|provider| account::SsoInfo {
                label: wire::Text::new(&provider.label).expect("validated provider label"),
                login_url: wire::Text::new(format!("{}/start", provider.provider.path()))
                    .expect("constant provider path"),
            }),
    }
}
fn administration(
    state: &ServerState,
    actor: Principal<'_>,
) -> collagene_accounts::Result<account::Response> {
    let store = state.0.members.store();
    let users = store.list_users(actor)?;
    let usage = state
        .0
        .database
        .lock()
        .map_err(|_| collagene_accounts::Error::Storage)?
        .usage(&state.0.access)
        .map_err(|_| collagene_accounts::Error::Storage)?;
    let config = configuration(state);
    Ok(account::Response::Administration(account::AdminView {
        settings: store.authentication_settings()?,
        usage: account::Usage {
            documents: usage.documents,
            folders: usage.folders,
            revisions: usage.revisions,
            archive_bytes: usage.archive_bytes,
            users: users.len() as u64,
            enabled_users: users.iter().filter(|user| user.enabled).count() as u64,
        },
        origin: wire::Text::new(&state.0.origin.canonical)
            .map_err(|_| collagene_accounts::Error::Storage)?,
        sso: config.sso,
        directory_login: config.directory_login,
        identity_links: wire::Rows::new(store.pending_identity_links(actor)?)
            .map_err(|_| collagene_accounts::Error::Storage)?,
    }))
}
fn external_login(
    store: &collagene_accounts::Store,
    identity: oidc::Identity,
    link: Option<&str>,
) -> collagene_accounts::Result<collagene_accounts::Login> {
    let identity = account::Identity {
        issuer: wire::Text::new(identity.issuer)
            .map_err(|_| collagene_accounts::Error::Unauthenticated)?,
        subject: wire::Text::new(identity.subject)
            .map_err(|_| collagene_accounts::Error::Unauthenticated)?,
    };
    if let Some(session) = link {
        store.self_link_identity(session, &identity)?;
    }
    match store.authenticate_identity(identity.issuer.as_str(), identity.subject.as_str()) {
        Ok(login) => Ok(login),
        Err(collagene_accounts::Error::Unauthenticated) => {
            store.request_identity_link(identity)?;
            Err(collagene_accounts::Error::Invalid(
                "Ask an administrator to link your sign-in.",
            ))
        }
        Err(error) => Err(error),
    }
}
fn failure(error: collagene_accounts::Error) -> account::Response {
    use collagene_accounts::Error;
    let code = match error {
        Error::Unauthenticated => account::ErrorCode::Unauthenticated,
        Error::Forbidden => account::ErrorCode::Forbidden,
        Error::Invalid(_) | Error::PasswordTooShort { .. } => account::ErrorCode::Invalid,
        Error::Conflict => account::ErrorCode::Conflict,
        Error::NotFound => account::ErrorCode::NotFound,
        Error::Limit(_) => account::ErrorCode::Limit,
        Error::Storage => account::ErrorCode::Unavailable,
    };
    account::Response::Failure {
        code,
        message: wire::Text::new(error.to_string()).expect("bounded account error"),
    }
}
fn cookie(name: &str, value: &str, path: &str, max_age: u64, secure: bool) -> HeaderValue {
    let secure = if secure { "; Secure" } else { "" };
    HeaderValue::from_str(&format!(
        "{name}={value}; Path={path}; Max-Age={max_age}; HttpOnly; SameSite=Lax{secure}"
    ))
    .expect("fixed cookie names and paths; validated hex secret")
}
fn session_cookie(state: &ServerState, login: &collagene_accounts::Login) -> HeaderValue {
    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(u64::MAX);
    cookie(
        SESSION_COOKIE,
        login.token.expose(),
        "/",
        login.expires_at.saturating_sub(now),
        state.0.origin.canonical.starts_with("https://"),
    )
}
fn expired_session_cookie(state: &ServerState) -> HeaderValue {
    cookie(
        SESSION_COOKIE,
        "",
        "/",
        0,
        state.0.origin.canonical.starts_with("https://"),
    )
}

pub(super) async fn request(State(state): State<ServerState>, request: Request<Body>) -> Response {
    let headers = request.headers();
    if !state.0.origin.accepts(headers) {
        return rejection(StatusCode::FORBIDDEN);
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
            .is_none_or(|value| value.as_bytes() != account::MEDIA_TYPE.as_bytes())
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
    if let Some(value) = headers.get(header::CONTENT_LENGTH) {
        let Ok(length) = value.to_str().unwrap_or("").parse::<usize>() else {
            return rejection(StatusCode::BAD_REQUEST);
        };
        if length > account::MAX_REQUEST_BYTES {
            return rejection(StatusCode::PAYLOAD_TOO_LARGE);
        }
    }
    // Existing browser credentials must not prevent public sign-in recovery.
    // Decide admission only after decoding the bounded operation below.
    let credential = Credential::from_headers(headers);
    let Ok(permit) = state.0.account_permits.clone().try_acquire_owned() else {
        return rejection(StatusCode::TOO_MANY_REQUESTS);
    };
    let bytes = match tokio::time::timeout(
        state.0.limits.body_timeout,
        to_bytes(request.into_body(), account::MAX_REQUEST_BYTES),
    )
    .await
    {
        Ok(Ok(bytes)) => bytes,
        Ok(Err(_)) => return rejection(StatusCode::PAYLOAD_TOO_LARGE),
        Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
    };
    let request = match account::decode_request(&bytes) {
        Ok(request) => request,
        Err(_) => return rejection(StatusCode::BAD_REQUEST),
    };
    let credential = match credential {
        Ok(credential) => credential,
        Err(_)
            if matches!(
                &request,
                account::Request::Config
                    | account::Request::Login { .. }
                    | account::Request::Session
                    | account::Request::Logout
            ) =>
        {
            None
        }
        Err(status) => return rejection(status),
    };
    let permit = Arc::new(permit);
    let work_permit = permit.clone();
    let job_state = state.clone();
    let work = tokio::task::spawn_blocking(move || {
        let _permit = work_permit;
        dispatch(&job_state, request, credential.as_ref())
    });
    let (reply, set_cookie) = match tokio::time::timeout(Duration::from_secs(30), work).await {
        Ok(Ok(value)) => value,
        _ => return rejection(StatusCode::SERVICE_UNAVAILABLE),
    };
    let bytes = match account::encode_response(&reply) {
        Ok(bytes) => bytes,
        Err(_) => return rejection(StatusCode::INTERNAL_SERVER_ERROR),
    };
    let mut response = leased_response(bytes, permit, account::MEDIA_TYPE);
    if let Some(cookie) = set_cookie {
        response.headers_mut().insert(header::SET_COOKIE, cookie);
    }
    response
}
fn dispatch(
    state: &ServerState,
    request: account::Request,
    credential: Option<&Credential>,
) -> (account::Response, Option<HeaderValue>) {
    if matches!(request, account::Request::Config) {
        return (account::Response::Config(configuration(state)), None);
    }
    let store = state.0.members.store();
    if let account::Request::Login { username, password } = request {
        let settings = match store.authentication_settings() {
            Ok(settings) => settings,
            Err(error) => return (failure(error), None),
        };
        let authenticated = if settings.sso_only {
            Err(collagene_accounts::Error::Forbidden)
        } else if let Some(directory) = &state.0.directory_provider {
            directory
                .provider
                .authenticate(username.as_str(), password.expose())
                .and_then(|identity| external_login(store, identity, None))
        } else {
            store.authenticate_password(username.as_str(), password.expose())
        };
        return match authenticated {
            Ok(login) => {
                if let Some(Credential::Session(previous)) = credential {
                    let _ = store.revoke_session(previous);
                }
                let cookie = session_cookie(state, &login);
                (
                    account::Response::SignedIn(account::Session {
                        user: login.user,
                        expires_at: login.expires_at,
                    }),
                    Some(cookie),
                )
            }
            Err(error) => (failure(error), None),
        };
    }
    if matches!(request, account::Request::Logout) {
        if let Some(Credential::Session(token)) = credential {
            let _ = store.revoke_session(token);
        }
        return (
            account::Response::SignedOut,
            Some(expired_session_cookie(state)),
        );
    }
    if matches!(request, account::Request::Session) {
        if state.0.members.is_development() {
            return (account::Response::Development, None);
        }
        let result = if let Some(Credential::Session(token)) = credential {
            store.authenticate_session(token)
        } else {
            Ok(None)
        };
        return match result {
            Ok(Some(session)) => (account::Response::SignedIn(session), None),
            // Polling is observational: a late signed-out reply must never
            // erase a cookie just issued by a concurrent login/SSO callback.
            Ok(None) => (account::Response::SignedOut, None),
            Err(error) => (failure(error), None),
        };
    }
    let Some(member) = state.0.members.authenticate(credential) else {
        return (failure(collagene_accounts::Error::Unauthenticated), None);
    };
    let principal = if state.0.members.is_development() {
        Principal::Development
    } else if member.role == collagene_lab_library::collaboration::Role::Maintainer {
        Principal::Account(member.author.id.as_str())
    } else {
        return (failure(collagene_accounts::Error::Forbidden), None);
    };
    let result: collagene_accounts::Result<account::Response> = (|| {
        Ok(match request {
            account::Request::Administration => return administration(state, principal),
            account::Request::UpdateSettings {
                expected_generation,
                password_login,
                sso_only,
            } => {
                if !password_login
                    && state.0.identity_provider.is_none()
                    && state.0.directory_provider.is_none()
                {
                    return Err(collagene_accounts::Error::Invalid(
                        "Configure institutional sign-in before disabling passwords.",
                    ));
                }
                if sso_only && state.0.identity_provider.is_none() {
                    return Err(collagene_accounts::Error::Invalid(
                        "SSO-only mode requires OIDC or SAML.",
                    ));
                }
                store.update_authentication_settings(
                    principal,
                    expected_generation,
                    password_login,
                    sso_only,
                )?;
                return administration(state, principal);
            }
            account::Request::ApproveIdentityLink {
                request_id,
                user_id,
                expected_generation,
            } => account::Response::User(store.approve_identity_link(
                principal,
                request_id.as_str(),
                user_id.as_str(),
                expected_generation,
            )?),
            account::Request::RejectIdentityLink { request_id } => {
                store.reject_identity_link(principal, request_id.as_str())?;
                return administration(state, principal);
            }
            account::Request::ListUsers => account::Response::Users(
                wire::Rows::new(store.list_users(principal)?)
                    .map_err(|_| collagene_accounts::Error::Storage)?,
            ),
            account::Request::CreateUser(request) => {
                account::Response::User(store.create_user(principal, &request)?)
            }
            account::Request::UpdateUser(request) => {
                account::Response::User(store.update_user(principal, &request)?)
            }
            account::Request::ResetPassword {
                user_id,
                expected_generation,
                password,
            } => account::Response::User(store.reset_password(
                principal,
                user_id.as_str(),
                expected_generation,
                password.expose(),
            )?),
            account::Request::LinkIdentity {
                user_id,
                expected_generation,
                identity,
            } => account::Response::User(store.link_identity(
                principal,
                user_id.as_str(),
                expected_generation,
                &identity,
            )?),
            account::Request::UnlinkIdentity {
                user_id,
                expected_generation,
                identity,
            } => account::Response::User(store.unlink_identity(
                principal,
                user_id.as_str(),
                expected_generation,
                &identity,
            )?),
            account::Request::IssueApiKey {
                user_id,
                expected_generation,
                label,
                expires_at,
            } => {
                let issued = store.issue_api_key(
                    principal,
                    user_id.as_str(),
                    expected_generation,
                    label.as_str(),
                    expires_at,
                )?;
                account::Response::ApiKeyIssued {
                    user: issued.user,
                    key: issued.key,
                }
            }
            account::Request::RevokeApiKey {
                user_id,
                expected_generation,
                key_id,
            } => account::Response::User(store.revoke_api_key(
                principal,
                user_id.as_str(),
                expected_generation,
                key_id.as_str(),
            )?),
            _ => {
                return Err(collagene_accounts::Error::Invalid(
                    "Unsupported account action.",
                ));
            }
        })
    })();
    (result.unwrap_or_else(failure), None)
}

pub(super) async fn sso_start(
    State(state): State<ServerState>,
    request: Request<Body>,
) -> Response {
    if !state.0.origin.accepts(request.headers()) {
        return rejection(StatusCode::FORBIDDEN);
    }
    let self_link = match request.uri().query() {
        None => false,
        Some("link=1") => true,
        Some(_) => return rejection(StatusCode::BAD_REQUEST),
    };
    let Some(configured) = &state.0.identity_provider else {
        return rejection(StatusCode::NOT_FOUND);
    };
    if request.uri().path() != format!("{}/start", configured.provider.path()) {
        return rejection(StatusCode::NOT_FOUND);
    }
    let link_session = if self_link {
        let Ok(Some(Credential::Session(token))) = Credential::from_headers(request.headers())
        else {
            return rejection(StatusCode::UNAUTHORIZED);
        };
        if !state
            .0
            .members
            .store()
            .authenticate_session(&token)
            .is_ok_and(|session| session.is_some())
        {
            return rejection(StatusCode::UNAUTHORIZED);
        }
        Some(token)
    } else {
        None
    };
    let redirect = match configured.provider.begin() {
        Ok(value) => value,
        Err(_) => return rejection(StatusCode::SERVICE_UNAVAILABLE),
    };
    if let Some(session) = link_session {
        if configured
            .remember_link(&redirect.browser_binding, session)
            .is_err()
        {
            return rejection(StatusCode::SERVICE_UNAVAILABLE);
        }
    }
    let mut response = redirect_response(&redirect.url);
    response.headers_mut().insert(
        header::SET_COOKIE,
        cookie(
            BINDING_COOKIE,
            &redirect.browser_binding,
            configured.provider.path(),
            oidc::LOGIN_TTL_SECONDS,
            state.0.origin.canonical.starts_with("https://"),
        ),
    );
    if matches!(
        configured.provider,
        crate::identity::BrowserProvider::Saml(_)
    ) {
        if let Some(value) = response
            .headers()
            .get(header::SET_COOKIE)
            .and_then(|v| v.to_str().ok())
            .map(|value| value.replace("SameSite=Lax", "SameSite=None"))
        {
            response.headers_mut().insert(
                header::SET_COOKIE,
                HeaderValue::from_str(&value).expect("fixed identity cookie"),
            );
        }
    }
    response
}
fn redirect_response(location: &str) -> Response {
    let mut response = StatusCode::SEE_OTHER.into_response();
    match HeaderValue::from_str(location) {
        Ok(location) => {
            response.headers_mut().insert(header::LOCATION, location);
            response
        }
        Err(_) => rejection(StatusCode::INTERNAL_SERVER_ERROR),
    }
}
fn binding_cookie(headers: &HeaderMap) -> Option<String> {
    let mut binding = None;
    for value in headers.get_all(header::COOKIE) {
        for field in value.to_str().ok()?.split(';') {
            let Some((name, value)) = field.trim().split_once('=') else {
                continue;
            };
            if name == BINDING_COOKIE {
                if binding.is_some()
                    || value.len() != 64
                    || !value.bytes().all(|byte| byte.is_ascii_hexdigit())
                {
                    return None;
                }
                binding = Some(value.to_owned());
            }
        }
    }
    binding
}
pub(super) async fn sso_callback(
    State(state): State<ServerState>,
    request: Request<Body>,
) -> Response {
    let Some(provider) = &state.0.identity_provider else {
        return rejection(StatusCode::NOT_FOUND);
    };
    let saml = matches!(provider.provider, crate::identity::BrowserProvider::Saml(_));
    if request.uri().path() != format!("{}/callback", provider.provider.path()) {
        return rejection(StatusCode::NOT_FOUND);
    }
    // SAML IdPs submit cross-origin forms. Their Origin is not a lab authority;
    // the exact host, pending browser cookie and signed assertion are required.
    let mut headers = request.headers().clone();
    if saml {
        headers.remove(header::ORIGIN);
    }
    if !state.0.origin.accepts(&headers) {
        return rejection(StatusCode::FORBIDDEN);
    }
    let failure = || {
        (StatusCode::UNAUTHORIZED,[(header::CONTENT_TYPE,"text/html; charset=utf-8")],"<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>Sign-in failed</title><p>Sign-in could not be completed. Close this window and try again.</p></html>").into_response()
    };
    let Some(binding) = binding_cookie(request.headers()) else {
        return failure();
    };
    let values = if saml {
        if request.uri().query().is_some()
            || request
                .headers()
                .get(header::CONTENT_TYPE)
                .and_then(|v| v.to_str().ok())
                .and_then(|v| v.split(';').next())
                != Some("application/x-www-form-urlencoded")
        {
            return failure();
        }
        let body = match tokio::time::timeout(
            state.0.limits.body_timeout,
            to_bytes(
                request.into_body(),
                collagene_accounts::saml::MAX_RESPONSE_BYTES + 8192,
            ),
        )
        .await
        {
            Ok(Ok(bytes)) => bytes,
            _ => return failure(),
        };
        body.to_vec()
    } else {
        match request.uri().query() {
            Some(query) if query.len() <= 8192 => query.as_bytes().to_vec(),
            _ => return failure(),
        }
    };
    let mut fields = std::collections::BTreeMap::new();
    for (key, value) in url::form_urlencoded::parse(&values) {
        if fields
            .insert(key.into_owned(), value.into_owned())
            .is_some()
        {
            return failure();
        }
    }
    if fields.contains_key("error") {
        if let Some(value) = fields.get("state") {
            provider.provider.cancel(value, &binding);
        }
        return failure();
    }
    let (Some(state_value), Some(proof)) = (
        fields.get(if saml { "RelayState" } else { "state" }),
        fields.get(if saml { "SAMLResponse" } else { "code" }),
    ) else {
        return failure();
    };
    let Ok(permit) = state.0.account_permits.clone().try_acquire_owned() else {
        return rejection(StatusCode::SERVICE_UNAVAILABLE);
    };
    let permit = Arc::new(permit);
    let identity = match provider
        .provider
        .complete(state_value, proof, &binding, permit.clone())
        .await
    {
        Ok(identity) => identity,
        Err(_) => return failure(),
    };
    let link = match provider.take_link(&binding) {
        Ok(link) => link,
        Err(_) => return failure(),
    };
    let store = state.0.members.store().clone();
    let result = tokio::task::spawn_blocking(move || {
        let _permit = permit;
        external_login(&store, identity, link.as_deref())
    })
    .await;
    let mut response = match result {
        Ok(Ok(login)) => {
            let mut response = redirect_response("/auth/oidc/complete");
            response
                .headers_mut()
                .append(header::SET_COOKIE, session_cookie(&state, &login));
            response
        }
        Ok(Err(collagene_accounts::Error::Invalid(
            "Ask an administrator to link your sign-in.",
        ))) => redirect_response("/auth/identity/pending"),
        _ => failure(),
    };
    response.headers_mut().append(
        header::SET_COOKIE,
        cookie(
            BINDING_COOKIE,
            "",
            provider.provider.path(),
            0,
            state.0.origin.canonical.starts_with("https://"),
        ),
    );
    response
}
pub(super) async fn identity_pending() -> Response {
    ([(header::CONTENT_TYPE,"text/html; charset=utf-8")],"<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>Account approval</title><p>Ask an administrator to link this sign-in to your registered account.</p></html>").into_response()
}
pub(super) async fn saml_metadata(State(state): State<ServerState>) -> Response {
    match &state.0.identity_provider {
        Some(provider) => match &provider.provider {
            crate::identity::BrowserProvider::Saml(provider) => (
                [(header::CONTENT_TYPE, "application/samlmetadata+xml")],
                provider.metadata(),
            )
                .into_response(),
            _ => rejection(StatusCode::NOT_FOUND),
        },
        None => rejection(StatusCode::NOT_FOUND),
    }
}

pub(super) async fn sso_complete() -> Response {
    ([(header::CONTENT_TYPE,"text/html; charset=utf-8")],r#"<!doctype html><html lang="en"><meta charset="utf-8"><title>Signed in</title><p>Signed in. You may close this window.</p></html>"#).into_response()
}

//! Same-origin binary account administration and first-party session cookies.
use super::*;
use crate::access::{Credential, SESSION_COOKIE};
use collagene_account_protocol as account;
use collagene_accounts::{Principal, oidc};
use std::{
    sync::Arc,
    time::{SystemTime, UNIX_EPOCH},
};

pub(crate) struct IdentityProvider {
    pub provider: Arc<oidc::Provider>,
    pub label: String,
}
const BINDING_COOKIE: &str = "collagene_oidc";

fn configuration(state: &ServerState) -> account::Config {
    account::Config {
        development: state.0.members.is_development(),
        password_login: !state.0.members.is_development(),
        sso: state
            .0
            .identity_provider
            .as_ref()
            .map(|provider| account::SsoInfo {
                label: wire::Text::new(&provider.label).expect("validated identity-provider label"),
                login_url: wire::Text::new("/auth/oidc/start").expect("constant login path"),
            }),
    }
}
fn failure(error: collagene_accounts::Error) -> account::Response {
    use collagene_accounts::Error;
    let code = match error {
        Error::Unauthenticated => account::ErrorCode::Unauthenticated,
        Error::Forbidden => account::ErrorCode::Forbidden,
        Error::Invalid(_) => account::ErrorCode::Invalid,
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
        return match store.authenticate_password(username.as_str(), password.expose()) {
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
    if request.uri().query().is_some() {
        return rejection(StatusCode::BAD_REQUEST);
    }
    let Some(configured) = &state.0.identity_provider else {
        return rejection(StatusCode::NOT_FOUND);
    };
    let redirect = match configured.provider.begin() {
        Ok(value) => value,
        Err(_) => return rejection(StatusCode::SERVICE_UNAVAILABLE),
    };
    let mut response = redirect_response(&redirect.url);
    response.headers_mut().insert(
        header::SET_COOKIE,
        cookie(
            BINDING_COOKIE,
            &redirect.browser_binding,
            oidc::BINDING_COOKIE_PATH,
            oidc::LOGIN_TTL_SECONDS,
            state.0.origin.canonical.starts_with("https://"),
        ),
    );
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
    if !state.0.origin.accepts(request.headers()) {
        return rejection(StatusCode::FORBIDDEN);
    }
    let mut response = (StatusCode::UNAUTHORIZED, [(header::CONTENT_TYPE, "text/html; charset=utf-8")], r#"<!doctype html><html lang="en"><meta charset="utf-8"><title>Sign-in failed</title><p>Sign-in could not be completed. Close this window and try again.</p></html>"#).into_response();
    response.headers_mut().append(
        header::SET_COOKIE,
        cookie(
            BINDING_COOKIE,
            "",
            oidc::BINDING_COOKIE_PATH,
            0,
            state.0.origin.canonical.starts_with("https://"),
        ),
    );
    let Some(provider) = &state.0.identity_provider else {
        return response;
    };
    let Some(binding) = binding_cookie(request.headers()) else {
        return response;
    };
    let Some(query) = request.uri().query() else {
        return response;
    };
    if query.len() > 8192 {
        return response;
    }
    let mut values = std::collections::BTreeMap::new();
    for (name, value) in url::form_urlencoded::parse(query.as_bytes()) {
        if values
            .insert(name.into_owned(), value.into_owned())
            .is_some()
        {
            return response;
        }
    }
    if values.contains_key("error") {
        if let Some(state_value) = values.get("state") {
            let _ = provider.provider.cancel(state_value, &binding);
        }
        return response;
    }
    let (Some(state_value), Some(code)) = (values.get("state"), values.get("code")) else {
        return response;
    };
    let Ok(permit) = state.0.account_permits.clone().try_acquire_owned() else {
        *response.status_mut() = StatusCode::SERVICE_UNAVAILABLE;
        return response;
    };
    let permit = Arc::new(permit);
    let identity = match provider
        .provider
        .complete(state_value, code, &binding)
        .await
    {
        Ok(identity) => identity,
        Err(_) => return response,
    };
    let store = state.0.members.store().clone();
    let work_permit = permit.clone();
    let login = match tokio::task::spawn_blocking(move || {
        let _permit = work_permit;
        store.authenticate_identity(&identity.issuer, &identity.subject)
    })
    .await
    {
        Ok(Ok(login)) => login,
        _ => return response,
    };
    let session_cookie = session_cookie(&state, &login);
    *response.status_mut() = StatusCode::SEE_OTHER;
    response.headers_mut().insert(
        header::LOCATION,
        HeaderValue::from_static("/auth/oidc/complete"),
    );
    response
        .headers_mut()
        .append(header::SET_COOKIE, session_cookie);
    response
}

pub(super) async fn sso_complete() -> Response {
    ([(header::CONTENT_TYPE,"text/html; charset=utf-8")],r#"<!doctype html><html lang="en"><meta charset="utf-8"><title>Signed in</title><p>Signed in. You may close this window.</p></html>"#).into_response()
}

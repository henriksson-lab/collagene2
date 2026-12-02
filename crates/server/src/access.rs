//! One current account authority for browser cookies and account-owned API keys.
use axum::http::{HeaderMap, HeaderValue, StatusCode, header};
use collagene_accounts::Store;
use collagene_lab_library::collaboration::{ActorId, Author, Role};
pub const SESSION_COOKIE: &str = "collagene_session";

#[derive(Clone)]
pub(crate) enum Credential {
    Bearer(HeaderValue),
    Session(String),
}
impl Credential {
    pub(crate) fn from_headers(
        headers: &HeaderMap,
    ) -> std::result::Result<Option<Self>, StatusCode> {
        let mut bearer = headers.get_all(header::AUTHORIZATION).iter();
        let authorization = bearer.next().cloned();
        if bearer.next().is_some() {
            return Err(StatusCode::UNAUTHORIZED);
        }
        let mut session = None;
        for value in headers.get_all(header::COOKIE) {
            let value = value.to_str().map_err(|_| StatusCode::UNAUTHORIZED)?;
            for field in value.split(';') {
                let Some((name, value)) = field.trim().split_once('=') else {
                    continue;
                };
                if name == SESSION_COOKIE {
                    if session.is_some()
                        || value.len() != 64
                        || !value.bytes().all(|b| b.is_ascii_hexdigit())
                    {
                        return Err(StatusCode::UNAUTHORIZED);
                    }
                    session = Some(value.to_owned());
                }
            }
        }
        match (authorization, session) {
            (Some(_), Some(_)) => Err(StatusCode::UNAUTHORIZED),
            (Some(value), None) => Ok(Some(Self::Bearer(value))),
            (None, Some(value)) => Ok(Some(Self::Session(value))),
            (None, None) => Ok(None),
        }
    }
}

#[derive(Debug, Clone)]
pub struct AuthenticatedMember {
    pub author: Author,
    pub role: Role,
}
impl AuthenticatedMember {
    pub fn permits_library(&self, request: &collagene_library_protocol::Request) -> bool {
        self.role != Role::Reader || !request.is_mutation()
    }
    pub fn permits_sync(&self, request: &collagene_library_sync::Request) -> bool {
        self.role != Role::Reader
            || matches!(request, collagene_library_sync::Request::Lookup { .. })
    }
}

#[derive(Clone)]
pub struct AccessControl {
    store: Store,
    development: bool,
}
impl AccessControl {
    pub fn new(store: Store) -> Self {
        Self {
            store,
            development: false,
        }
    }
    pub fn development(store: Store) -> Self {
        Self {
            store,
            development: true,
        }
    }
    pub fn is_development(&self) -> bool {
        self.development
    }
    pub(crate) fn store(&self) -> &Store {
        &self.store
    }
    pub(crate) fn user(&self, credential: Option<&Credential>) -> Option<collagene_accounts::User> {
        match credential? {
            Credential::Bearer(value) => self.store.authenticate_bearer(value.as_bytes()),
            Credential::Session(value) => self
                .store
                .authenticate_session(value)
                .ok()
                .flatten()
                .map(|session| session.user),
        }
    }
    pub(crate) fn authenticate(
        &self,
        credential: Option<&Credential>,
    ) -> Option<AuthenticatedMember> {
        if self.development {
            return Some(AuthenticatedMember {
                author: Author::new(
                    ActorId::parse("development").expect("constant development actor"),
                    "Development",
                )
                .expect("constant development author"),
                role: Role::Maintainer,
            });
        }
        let user = self.user(credential)?;
        let role = match user.role {
            collagene_accounts::Role::Reader => Role::Reader,
            collagene_accounts::Role::Contributor => Role::Contributor,
            collagene_accounts::Role::Administrator => Role::Maintainer,
        };
        Some(AuthenticatedMember {
            author: Author::new(
                ActorId::parse(user.id.as_str()).ok()?,
                user.display_name.into_string(),
            )
            .ok()?,
            role,
        })
    }
    pub(crate) fn credential(
        &self,
        headers: &HeaderMap,
    ) -> std::result::Result<Option<Credential>, StatusCode> {
        let credential = Credential::from_headers(headers)?;
        self.authenticate(credential.as_ref())
            .ok_or(StatusCode::UNAUTHORIZED)?;
        Ok(credential)
    }
    pub(crate) fn contains_actor(&self, actor: &str) -> bool {
        if self.development {
            return actor == "development";
        }
        self.store.enabled_user(actor).ok().flatten().is_some()
    }
}

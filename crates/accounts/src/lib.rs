//! Native account authority. Password hashes and credential digests never leave
//! this owner; administration rechecks the actor inside each write transaction.
mod credentials;
pub mod ldap;
pub mod oidc;
pub mod saml;
mod store;

pub use collagene_account_protocol::{ApiKey, CreateUser, Identity, Role, UpdateUser, User};
pub use credentials::{IssuedApiKey, Login, SESSION_LIFETIME_SECONDS, SessionCredential};
pub use store::Store;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("Username or password was not accepted.")]
    Unauthenticated,
    #[error("Administrator access is required.")]
    Forbidden,
    #[error("{0}")]
    Invalid(&'static str),
    #[error("Use a password of at least {minimum} characters.")]
    PasswordTooShort { minimum: usize },
    #[error("The account changed. Refresh and try again.")]
    Conflict,
    #[error("Account or credential not found.")]
    NotFound,
    #[error("{0}")]
    Limit(&'static str),
    #[error("Account storage is unavailable.")]
    Storage,
}
pub type Result<T> = std::result::Result<T, Error>;
impl From<rusqlite::Error> for Error {
    fn from(_: rusqlite::Error) -> Self {
        Self::Storage
    }
}
/// Constructed by the trusted host, never deserialized from a client request.
#[derive(Clone, Copy)]
pub enum Principal<'a> {
    Development,
    Account(&'a str),
}

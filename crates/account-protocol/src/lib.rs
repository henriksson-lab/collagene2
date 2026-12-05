//! Account messages contain no scientific data. Passwords and one-time API keys
//! deliberately have no Debug implementation; browser session tokens stay native.
use collagene_library_protocol::{Rows, Text};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

pub const PATH: &str = "/api/accounts/v1";
pub const MEDIA_TYPE: &str = "application/vnd.collagene.accounts+postcard";
pub const MAX_REQUEST_BYTES: usize = 8192;
// Covers 256 users at every admitted identity/API-key bound.
pub const MAX_RESPONSE_BYTES: usize = 16 * 1024 * 1024;
pub const DEFAULT_MINIMUM_PASSWORD_LENGTH: usize = 9;
pub const MAX_USERS: usize = 256;
pub const MAX_IDENTITIES: usize = 16;
pub const MAX_API_KEYS: usize = 32;
const REQUEST_MAGIC: &[u8] = b"CG2ACCOUNTQ\x03";
const RESPONSE_MAGIC: &[u8] = b"CG2ACCOUNTR\x03";

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("account message exceeds its size limit")]
    TooLarge,
    #[error("unsupported account message encoding")]
    Version,
    #[error("invalid account message")]
    Invalid,
}

#[derive(Clone)]
pub struct Secret(Text<1024>);
impl Secret {
    pub fn new(value: impl AsRef<str>) -> Result<Self, Error> {
        Text::new(value).map(Self).map_err(|_| Error::TooLarge)
    }
    pub fn expose(&self) -> &str {
        self.0.as_str()
    }
}
impl Serialize for Secret {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.0.serialize(serializer)
    }
}
impl<'de> Deserialize<'de> for Secret {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        Text::deserialize(deserializer).map(Self)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Role {
    Reader,
    Contributor,
    Administrator,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Identity {
    pub issuer: Text<2048>,
    pub subject: Text<512>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ApiKey {
    pub id: Text<64>,
    pub label: Text<128>,
    pub created_at: u64,
    pub expires_at: Option<u64>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct User {
    pub id: Text<64>,
    pub username: Text<64>,
    pub display_name: Text<256>,
    pub role: Role,
    pub enabled: bool,
    pub generation: u64,
    pub has_password: bool,
    pub identities: Rows<Identity, MAX_IDENTITIES>,
    pub api_keys: Rows<ApiKey, MAX_API_KEYS>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Session {
    pub user: User,
    pub expires_at: u64,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SsoInfo {
    pub label: Text<128>,
    pub login_url: Text<2048>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Config {
    pub minimum_password_length: usize,
    pub development: bool,
    pub password_login: bool,
    pub directory_login: Option<Text<128>>,
    pub sso: Option<SsoInfo>,
}

/// Safe, persistent live settings. Provider endpoints, certificates, paths and
/// secrets remain trusted operator configuration rather than browser inputs.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdminSettings {
    pub generation: u64,
    pub password_login: bool,
    pub sso_only: bool,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Usage {
    pub documents: u64,
    pub folders: u64,
    pub revisions: u64,
    pub archive_bytes: u64,
    pub users: u64,
    pub enabled_users: u64,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PendingIdentityLink {
    pub id: Text<64>,
    pub identity: Identity,
    pub created_at: u64,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdminView {
    pub settings: AdminSettings,
    pub usage: Usage,
    pub origin: Text<2048>,
    pub sso: Option<SsoInfo>,
    pub directory_login: Option<Text<128>>,
    pub identity_links: Rows<PendingIdentityLink, MAX_USERS>,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CreateUser {
    pub username: Text<64>,
    pub display_name: Text<256>,
    pub password: Option<Secret>,
    pub role: Role,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UpdateUser {
    pub user_id: Text<64>,
    pub expected_generation: u64,
    pub display_name: Text<256>,
    pub role: Role,
    pub enabled: bool,
}

#[derive(Clone, Serialize, Deserialize)]
pub enum Request {
    Config,
    Login {
        username: Text<64>,
        password: Secret,
    },
    Session,
    Logout,
    ListUsers,
    Administration,
    UpdateSettings {
        expected_generation: u64,
        password_login: bool,
        sso_only: bool,
    },
    ApproveIdentityLink {
        request_id: Text<64>,
        user_id: Text<64>,
        expected_generation: u64,
    },
    RejectIdentityLink {
        request_id: Text<64>,
    },
    CreateUser(CreateUser),
    UpdateUser(UpdateUser),
    ResetPassword {
        user_id: Text<64>,
        expected_generation: u64,
        password: Secret,
    },
    LinkIdentity {
        user_id: Text<64>,
        expected_generation: u64,
        identity: Identity,
    },
    UnlinkIdentity {
        user_id: Text<64>,
        expected_generation: u64,
        identity: Identity,
    },
    IssueApiKey {
        user_id: Text<64>,
        expected_generation: u64,
        label: Text<128>,
        expires_at: Option<u64>,
    },
    RevokeApiKey {
        user_id: Text<64>,
        expected_generation: u64,
        key_id: Text<64>,
    },
}
impl Request {
    pub fn requires_administrator(&self) -> bool {
        !matches!(
            self,
            Self::Config | Self::Login { .. } | Self::Session | Self::Logout
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ErrorCode {
    Unauthenticated,
    Forbidden,
    Invalid,
    Conflict,
    NotFound,
    Limit,
    Unavailable,
}
#[derive(Clone, Serialize, Deserialize)]
pub enum Response {
    Config(Config),
    Administration(AdminView),
    Development,
    SignedIn(Session),
    SignedOut,
    Users(Rows<User, MAX_USERS>),
    User(User),
    ApiKeyIssued { user: User, key: Secret },
    Failure { code: ErrorCode, message: Text<256> },
}

pub fn encode_request(request: &Request) -> Result<Vec<u8>, Error> {
    encode(request, REQUEST_MAGIC, MAX_REQUEST_BYTES)
}
pub fn decode_request(bytes: &[u8]) -> Result<Request, Error> {
    decode(bytes, REQUEST_MAGIC, MAX_REQUEST_BYTES)
}
pub fn encode_response(response: &Response) -> Result<Vec<u8>, Error> {
    encode(response, RESPONSE_MAGIC, MAX_RESPONSE_BYTES)
}
pub fn decode_response(bytes: &[u8]) -> Result<Response, Error> {
    decode(bytes, RESPONSE_MAGIC, MAX_RESPONSE_BYTES)
}
fn encode<T: Serialize>(value: &T, magic: &[u8], limit: usize) -> Result<Vec<u8>, Error> {
    let payload = postcard::to_allocvec(value).map_err(|_| Error::Invalid)?;
    if payload.len() > limit.saturating_sub(magic.len()) {
        return Err(Error::TooLarge);
    }
    let mut result = Vec::with_capacity(magic.len() + payload.len());
    result.extend_from_slice(magic);
    result.extend_from_slice(&payload);
    Ok(result)
}
fn decode<T: for<'de> Deserialize<'de>>(
    bytes: &[u8],
    magic: &[u8],
    limit: usize,
) -> Result<T, Error> {
    if bytes.len() > limit {
        return Err(Error::TooLarge);
    }
    let payload = bytes.strip_prefix(magic).ok_or(Error::Version)?;
    let (value, rest) = postcard::take_from_bytes(payload).map_err(|_| Error::Invalid)?;
    if !rest.is_empty() {
        return Err(Error::Invalid);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn current_frames_reject_versions_trailing_data_and_oversized_secrets() {
        let frame = encode_request(&Request::Session).unwrap();
        assert!(matches!(decode_request(&frame).unwrap(), Request::Session));
        let mut bad = frame.clone();
        bad[REQUEST_MAGIC.len() - 1] = 0;
        assert!(matches!(decode_request(&bad), Err(Error::Version)));
        let mut extra = frame;
        extra.push(0);
        assert!(matches!(decode_request(&extra), Err(Error::Invalid)));
        assert!(Secret::new("x".repeat(1025)).is_err());
        let response = encode_response(&Response::SignedOut).unwrap();
        assert!(matches!(decode_request(&response), Err(Error::Version)));
        assert!(matches!(
            decode_response(&response).unwrap(),
            Response::SignedOut
        ));
    }
}

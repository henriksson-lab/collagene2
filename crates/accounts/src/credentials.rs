use crate::{Error, Result};
use collagene_account_protocol::{Secret, User};
use std::time::{SystemTime, UNIX_EPOCH};

pub const SESSION_LIFETIME_SECONDS: u64 = 8 * 60 * 60;
/// A native-only browser credential. It is not serializable or printable.
pub struct SessionCredential(String);
impl SessionCredential {
    pub fn expose(&self) -> &str {
        &self.0
    }
    pub(crate) fn new() -> Result<Self> {
        random_hex(32).map(Self)
    }
}
pub struct Login {
    pub user: User,
    pub token: SessionCredential,
    pub expires_at: u64,
}
pub struct IssuedApiKey {
    pub user: User,
    pub key: Secret,
}
pub(crate) fn random_hex(bytes: usize) -> Result<String> {
    let mut random = vec![0u8; bytes];
    getrandom::fill(&mut random).map_err(|_| Error::Storage)?;
    Ok(random.iter().map(|byte| format!("{byte:02x}")).collect())
}
pub(crate) fn digest(token: &str) -> Option<[u8; 32]> {
    if token.len() != 64 || !token.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return None;
    }
    let mut hash = blake3::Hasher::new();
    hash.update(b"collagene-account-credential-1\0");
    hash.update(token.as_bytes());
    Some(*hash.finalize().as_bytes())
}
pub(crate) fn now() -> Result<u64> {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|time| time.as_secs())
        .map_err(|_| Error::Storage)
}

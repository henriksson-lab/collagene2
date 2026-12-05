mod institution;
use crate::credentials::{SESSION_LIFETIME_SECONDS, digest, now, random_hex};
use crate::{
    Error, Identity, IssuedApiKey, Login, Principal, Result, Role, SessionCredential, User,
};
use argon2::{Argon2, PasswordHash, PasswordHasher, PasswordVerifier, password_hash::SaltString};
use collagene_account_protocol::Role::Administrator;
use collagene_account_protocol::{
    ApiKey, CreateUser, MAX_API_KEYS, MAX_IDENTITIES, MAX_USERS, Secret, Session, UpdateUser,
};
use collagene_library_protocol::{Rows, Text};
use rusqlite::{Connection, OptionalExtension, Transaction, TransactionBehavior, params};
use std::{
    path::Path,
    sync::{
        Arc, Mutex, MutexGuard,
        atomic::{AtomicUsize, Ordering},
    },
    time::Duration,
};

const SESSION: i64 = 0;
const API_KEY: i64 = 1;
const MAX_SESSIONS_PER_USER: i64 = 64;

#[derive(Clone)]
pub struct Store(Arc<Inner>);
struct Inner {
    database: Mutex<Connection>,
    dummy_password_hash: String,
    minimum_password_length: AtomicUsize,
    institution: institution::Institution,
}
impl Store {
    pub fn open(path: &Path) -> Result<Self> {
        match std::fs::symlink_metadata(path) {
            Ok(metadata) => {
                if !metadata.is_file() || metadata.file_type().is_symlink() {
                    return Err(Error::Invalid("Account database must be a regular file."));
                }
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt;
                    if metadata.permissions().mode() & 0o077 != 0 {
                        return Err(Error::Invalid(
                            "Account database must have owner-only permissions.",
                        ));
                    }
                }
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                let mut options = std::fs::OpenOptions::new();
                options.write(true).create_new(true);
                #[cfg(unix)]
                {
                    use std::os::unix::fs::OpenOptionsExt;
                    options.mode(0o600);
                }
                options.open(path).map_err(|_| Error::Storage)?;
            }
            Err(_) => return Err(Error::Storage),
        }
        Self::from_connection(Connection::open(path)?, Some(path))
    }
    pub fn open_in_memory() -> Result<Self> {
        Self::from_connection(Connection::open_in_memory()?, None)
    }
    fn from_connection(database: Connection, account_path: Option<&Path>) -> Result<Self> {
        database.busy_timeout(Duration::from_secs(5))?;
        database.pragma_update(None, "foreign_keys", "ON")?;
        let version: i64 = database.pragma_query_value(None, "user_version", |row| row.get(0))?;
        if version == 0 {
            let tables: i64 = database.query_row("SELECT count(*) FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'", [], |row|row.get(0))?;
            if tables != 0 {
                return Err(Error::Invalid("Unsupported account database version."));
            }
            database.execute_batch("BEGIN IMMEDIATE;
                CREATE TABLE account (
                    id TEXT PRIMARY KEY, username TEXT NOT NULL UNIQUE,
                    display_name TEXT NOT NULL, role INTEGER NOT NULL CHECK(role IN (0,1,2)),
                    enabled INTEGER NOT NULL CHECK(enabled IN (0,1)), password_hash TEXT,
                    generation INTEGER NOT NULL CHECK(generation>0));
                CREATE TABLE identity (
                    issuer TEXT NOT NULL, subject TEXT NOT NULL,
                    user_id TEXT NOT NULL REFERENCES account(id), PRIMARY KEY(issuer,subject));
                CREATE TABLE credential (
                    digest BLOB PRIMARY KEY CHECK(length(digest)=32),
                    user_id TEXT NOT NULL REFERENCES account(id), kind INTEGER NOT NULL CHECK(kind IN (0,1)),
                    id TEXT NOT NULL UNIQUE, label TEXT NOT NULL, created_at INTEGER NOT NULL,
                    expires_at INTEGER);
                CREATE INDEX credential_user ON credential(user_id,kind);
                PRAGMA user_version=1; COMMIT;")?;
        } else if version != 1 {
            return Err(Error::Invalid("Unsupported account database version."));
        }
        let dummy_password_hash = hash_password(&random_hex(32)?)?;
        Ok(Self(Arc::new(Inner {
            database: Mutex::new(database),
            dummy_password_hash,
            minimum_password_length: AtomicUsize::new(
                collagene_account_protocol::DEFAULT_MINIMUM_PASSWORD_LENGTH,
            ),
            institution: institution::Institution::open(account_path)?,
        })))
    }
    /// Configure before accepting requests; this policy belongs to the host configuration.
    pub fn configure_minimum_password_length(&self, minimum: usize) -> Result<()> {
        if !(1..=1024).contains(&minimum) {
            return Err(Error::Invalid(
                "Minimum password length must be between 1 and 1,024 characters.",
            ));
        }
        self.0
            .minimum_password_length
            .store(minimum, Ordering::Relaxed);
        Ok(())
    }
    pub fn minimum_password_length(&self) -> usize {
        self.0.minimum_password_length.load(Ordering::Relaxed)
    }
    fn validate_password(&self, value: &str) -> Result<()> {
        if value.len() > 1024 {
            return Err(Error::Invalid("Passwords may contain at most 1,024 bytes."));
        }
        let minimum = self.minimum_password_length();
        if value.chars().count() < minimum {
            return Err(Error::PasswordTooShort { minimum });
        }
        Ok(())
    }
    fn database(&self) -> Result<MutexGuard<'_, Connection>> {
        self.0.database.lock().map_err(|_| Error::Storage)
    }
    pub fn bootstrap_administrator(
        &self,
        username: &str,
        display_name: &str,
        password: &str,
    ) -> Result<User> {
        self.validate_password(password)?;
        let password_hash = hash_password(password)?;
        let username = normalize_username(username)?;
        validate_display_name(display_name)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let count: i64 =
            transaction.query_row("SELECT count(*) FROM account", [], |row| row.get(0))?;
        if count != 0 {
            return Err(Error::Conflict);
        }
        let id = format!("acct-{}", random_hex(16)?);
        transaction.execute(
            "INSERT INTO account(id,username,display_name,role,enabled,password_hash,generation)
                VALUES(?1,?2,?3,2,1,?4,1)",
            params![id, username, display_name.trim(), password_hash],
        )?;
        let user = read_user(&transaction, &id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn authenticate_password(&self, username: &str, password: &str) -> Result<Login> {
        let settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        if !settings.password_login || settings.sso_only {
            return Err(Error::Forbidden);
        }
        // Even unknown/disabled accounts execute the same password verification.
        let normalized = normalize_username(username).ok();
        let row: Option<(String, Option<String>, bool, u64)> = {
            let database = self.database()?;
            if let Some(username) = normalized {
                database
                    .query_row(
                        "SELECT id,password_hash,enabled,generation FROM account WHERE username=?1",
                        [username],
                        |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?, row.get(3)?)),
                    )
                    .optional()?
            } else {
                None
            }
        };
        let hash = row
            .as_ref()
            .and_then(|row| row.1.as_deref())
            .unwrap_or(&self.0.dummy_password_hash);
        let parsed = PasswordHash::new(hash).map_err(|_| Error::Storage)?;
        let valid = password.len() <= 1024
            && Argon2::default()
                .verify_password(password.as_bytes(), &parsed)
                .is_ok();
        let Some((id, Some(previous_hash), true, generation)) = row else {
            return Err(Error::Unauthenticated);
        };
        if !valid {
            return Err(Error::Unauthenticated);
        }
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let unchanged: bool = transaction.query_row(
            "SELECT EXISTS(SELECT 1 FROM account WHERE id=?1 AND enabled=1 AND generation=?2 AND
                password_hash=?3)",
            params![id, generation, previous_hash],
            |row| row.get(0),
        )?;
        if !unchanged {
            return Err(Error::Unauthenticated);
        }
        let login = issue_session(&transaction, &id)?;
        transaction.commit()?;
        Ok(login)
    }
    pub fn authenticate_identity(&self, issuer: &str, subject: &str) -> Result<Login> {
        validate_identity_values(issuer, subject)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let id: Option<String> = transaction
            .query_row(
                "SELECT a.id FROM account a JOIN identity i ON i.user_id=a.id WHERE i.issuer=?1 AND
                i.subject=?2 AND a.enabled=1",
                params![issuer, subject],
                |row| row.get(0),
            )
            .optional()?;
        let login = issue_session(&transaction, &id.ok_or(Error::Unauthenticated)?)?;
        transaction.commit()?;
        Ok(login)
    }
    pub fn authenticate_session(&self, token: &str) -> Result<Option<Session>> {
        self.authenticate_credential(token, SESSION)
    }
    /// External/native API credentials are a different kind from browser cookies.
    pub fn authenticate_bearer(&self, authorization: &[u8]) -> Option<User> {
        let value = std::str::from_utf8(authorization.strip_prefix(b"Bearer ")?).ok()?;
        self.authenticate_credential(value, API_KEY)
            .ok()
            .flatten()
            .map(|session| session.user)
    }
    fn authenticate_credential(&self, token: &str, kind: i64) -> Result<Option<Session>> {
        let Some(digest) = digest(token) else {
            return Ok(None);
        };
        let timestamp = now()?;
        let database = self.database()?;
        let found: Option<(String, Option<u64>)> = database
            .query_row(
                "SELECT c.user_id,c.expires_at FROM credential c
             JOIN account a ON a.id=c.user_id
             WHERE c.digest=?1 AND c.kind=?2 AND a.enabled=1
             AND (c.expires_at IS NULL OR c.expires_at>?3)",
                params![digest.as_slice(), kind, timestamp],
                |row| Ok((row.get(0)?, row.get(1)?)),
            )
            .optional()?;
        let Some((id, expires_at)) = found else {
            return Ok(None);
        };
        let user = read_user(&database, &id)?.ok_or(Error::Storage)?;
        Ok(Some(Session {
            user,
            expires_at: expires_at.unwrap_or(u64::MAX),
        }))
    }
    pub fn enabled_user(&self, user_id: &str) -> Result<Option<User>> {
        let database = self.database()?;
        Ok(read_user(&database, user_id)?.filter(|user| user.enabled))
    }
    pub fn revoke_session(&self, token: &str) -> Result<()> {
        if let Some(digest) = digest(token) {
            self.database()?.execute(
                "DELETE FROM credential WHERE digest=?1 AND kind=0",
                [digest.as_slice()],
            )?;
        }
        Ok(())
    }
    pub fn list_users(&self, actor: Principal<'_>) -> Result<Vec<User>> {
        let database = self.database()?;
        require_administrator(&database, actor)?;
        let ids = database
            .prepare("SELECT id FROM account ORDER BY username LIMIT 257")?
            .query_map([], |row| row.get::<_, String>(0))?
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if ids.len() > MAX_USERS {
            return Err(Error::Storage);
        }
        ids.into_iter()
            .map(|id| read_user(&database, &id)?.ok_or(Error::Storage))
            .collect()
    }
    pub fn create_user(&self, actor: Principal<'_>, request: &CreateUser) -> Result<User> {
        let username = normalize_username(request.username.as_str())?;
        validate_display_name(request.display_name.as_str())?;
        let password_hash = request
            .password
            .as_ref()
            .map(|password| {
                self.validate_password(password.expose())?;
                hash_password(password.expose())
            })
            .transpose()?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        let count: usize =
            transaction.query_row("SELECT count(*) FROM account", [], |row| row.get(0))?;
        if count >= MAX_USERS {
            return Err(Error::Limit("Account limit reached."));
        }
        if count == 0 && request.role != Administrator {
            return Err(Error::Invalid(
                "The first account must be an administrator.",
            ));
        }
        let exists: bool = transaction.query_row(
            "SELECT EXISTS(SELECT 1 FROM account WHERE username=?1)",
            [&username],
            |row| row.get(0),
        )?;
        if exists {
            return Err(Error::Conflict);
        }
        let id = format!("acct-{}", random_hex(16)?);
        transaction.execute(
            "INSERT INTO account(id,username,display_name,role,enabled,password_hash,generation)
                VALUES(?1,?2,?3,?4,1,?5,1)",
            params![
                id,
                username,
                request.display_name.trim(),
                role_number(request.role),
                password_hash
            ],
        )?;
        let user = read_user(&transaction, &id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn update_user(&self, actor: Principal<'_>, request: &UpdateUser) -> Result<User> {
        validate_display_name(request.display_name.as_str())?;
        let settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        let previous = expected_user(
            &transaction,
            request.user_id.as_str(),
            request.expected_generation,
        )?;
        if previous.enabled
            && previous.role == Administrator
            && (!request.enabled || request.role != Administrator)
        {
            require_another_administrator(&transaction, request.user_id.as_str())?;
        }
        let revoke = previous.role != request.role || previous.enabled != request.enabled;
        transaction.execute("UPDATE account SET display_name=?2,role=?3,enabled=?4,generation=generation+1 WHERE id=?1",params![request.user_id.as_str(),request.display_name.trim(),role_number(request.role),request.enabled])?;
        if revoke {
            transaction.execute(
                "DELETE FROM credential WHERE user_id=?1",
                [request.user_id.as_str()],
            )?;
        }
        let user = read_user(&transaction, request.user_id.as_str())?.ok_or(Error::Storage)?;
        self.require_administrator_login(&transaction, &settings)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn reset_password(
        &self,
        actor: Principal<'_>,
        user_id: &str,
        expected_generation: u64,
        password: &str,
    ) -> Result<User> {
        self.validate_password(password)?;
        let hash = hash_password(password)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        expected_user(&transaction, user_id, expected_generation)?;
        transaction.execute(
            "UPDATE account SET password_hash=?2,generation=generation+1 WHERE id=?1",
            params![user_id, hash],
        )?;
        transaction.execute("DELETE FROM credential WHERE user_id=?1", [user_id])?;
        let user = read_user(&transaction, user_id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn link_identity(
        &self,
        actor: Principal<'_>,
        user_id: &str,
        expected_generation: u64,
        identity: &Identity,
    ) -> Result<User> {
        validate_identity_values(identity.issuer.as_str(), identity.subject.as_str())?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        let previous = expected_user(&transaction, user_id, expected_generation)?;
        if previous.identities.len() >= MAX_IDENTITIES {
            return Err(Error::Limit("SSO identity limit reached."));
        }
        let exists: bool = transaction.query_row(
            "SELECT EXISTS(SELECT 1 FROM identity WHERE issuer=?1 AND subject=?2)",
            params![identity.issuer.as_str(), identity.subject.as_str()],
            |row| row.get(0),
        )?;
        if exists {
            return Err(Error::Conflict);
        }
        transaction.execute(
            "INSERT INTO identity(issuer,subject,user_id) VALUES(?1,?2,?3)",
            params![identity.issuer.as_str(), identity.subject.as_str(), user_id],
        )?;
        bump(&transaction, user_id)?;
        let user = read_user(&transaction, user_id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn unlink_identity(
        &self,
        actor: Principal<'_>,
        user_id: &str,
        expected_generation: u64,
        identity: &Identity,
    ) -> Result<User> {
        validate_identity_values(identity.issuer.as_str(), identity.subject.as_str())?;
        let settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        let previous = expected_user(&transaction, user_id, expected_generation)?;
        if previous.enabled
            && previous.role == Administrator
            && !previous.has_password
            && previous.identities.len() <= 1
        {
            require_another_administrator(&transaction, user_id)?;
        }
        let changed = transaction.execute(
            "DELETE FROM identity WHERE issuer=?1 AND subject=?2 AND user_id=?3",
            params![identity.issuer.as_str(), identity.subject.as_str(), user_id],
        )?;
        if changed == 0 {
            return Err(Error::NotFound);
        }
        transaction.execute("DELETE FROM credential WHERE user_id=?1", [user_id])?;
        bump(&transaction, user_id)?;
        let user = read_user(&transaction, user_id)?.ok_or(Error::Storage)?;
        self.require_administrator_login(&transaction, &settings)?;
        transaction.commit()?;
        Ok(user)
    }
    pub fn issue_api_key(
        &self,
        actor: Principal<'_>,
        user_id: &str,
        expected_generation: u64,
        label: &str,
        expires_at: Option<u64>,
    ) -> Result<IssuedApiKey> {
        if label.trim().is_empty() || label.len() > 128 || label.chars().any(char::is_control) {
            return Err(Error::Invalid(
                "Enter an API key label of at most 128 bytes.",
            ));
        }
        let timestamp = now()?;
        if expires_at.is_some_and(|expiry| expiry <= timestamp || expiry > i64::MAX as u64) {
            return Err(Error::Invalid("API key expiry must be in the future."));
        }
        let token = random_hex(32)?;
        let token_digest = digest(&token).ok_or(Error::Storage)?;
        let id = format!("key-{}", random_hex(16)?);
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        let previous = expected_user(&transaction, user_id, expected_generation)?;
        if !previous.enabled {
            return Err(Error::Invalid(
                "Enable the account before issuing an API key.",
            ));
        }
        if previous.api_keys.len() >= MAX_API_KEYS {
            return Err(Error::Limit("API key limit reached."));
        }
        transaction.execute(
            "INSERT INTO credential(digest,user_id,kind,id,label,created_at,expires_at)
                VALUES(?1,?2,1,?3,?4,?5,?6)",
            params![
                token_digest.as_slice(),
                user_id,
                id,
                label.trim(),
                timestamp,
                expires_at
            ],
        )?;
        bump(&transaction, user_id)?;
        let user = read_user(&transaction, user_id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(IssuedApiKey {
            user,
            key: Secret::new(token).map_err(|_| Error::Storage)?,
        })
    }
    pub fn revoke_api_key(
        &self,
        actor: Principal<'_>,
        user_id: &str,
        expected_generation: u64,
        key_id: &str,
    ) -> Result<User> {
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        require_administrator(&transaction, actor)?;
        expected_user(&transaction, user_id, expected_generation)?;
        if transaction.execute(
            "DELETE FROM credential WHERE user_id=?1 AND kind=1 AND id=?2",
            params![user_id, key_id],
        )? == 0
        {
            return Err(Error::NotFound);
        }
        bump(&transaction, user_id)?;
        let user = read_user(&transaction, user_id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
}

fn normalize_username(username: &str) -> Result<String> {
    let value = username.trim();
    if value.is_empty()
        || value.len() > 64
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"-_.@".contains(&byte))
    {
        return Err(Error::Invalid(
            "Use 1–64 letters, digits, dot, dash, underscore or @ for the username.",
        ));
    }
    Ok(value.to_ascii_lowercase())
}
fn validate_display_name(value: &str) -> Result<()> {
    if value.trim().is_empty() || value.len() > 256 || value.chars().any(char::is_control) {
        return Err(Error::Invalid("Enter a display name of at most 256 bytes."));
    }
    Ok(())
}
fn hash_password(password: &str) -> Result<String> {
    let mut salt = [0u8; 16];
    getrandom::fill(&mut salt).map_err(|_| Error::Storage)?;
    let salt = SaltString::encode_b64(&salt).map_err(|_| Error::Storage)?;
    Argon2::default()
        .hash_password(password.as_bytes(), &salt)
        .map(|hash| hash.to_string())
        .map_err(|_| Error::Storage)
}
fn validate_identity_values(issuer: &str, subject: &str) -> Result<()> {
    if issuer.len() > 2048
        || subject.is_empty()
        || subject.len() > 512
        || issuer.chars().any(char::is_control)
        || subject.chars().any(char::is_control)
    {
        return Err(Error::Invalid("Invalid SSO issuer or subject."));
    }
    if let Some(entity) = issuer.strip_prefix("saml:") {
        let parsed = url::Url::parse(entity)
            .map_err(|_| Error::Invalid("Invalid SAML entity identifier."))?;
        if entity.is_empty()
            || entity.chars().any(char::is_whitespace)
            || !matches!(parsed.scheme(), "https" | "http" | "urn")
            || parsed.fragment().is_some()
        {
            return Err(Error::Invalid("Invalid SAML entity identifier."));
        }
        return Ok(());
    }
    let url = url::Url::parse(issuer).map_err(|_| Error::Invalid("Invalid SSO issuer URL."))?;
    let loopback = match url.host() {
        Some(url::Host::Domain(host)) => host.eq_ignore_ascii_case("localhost"),
        Some(url::Host::Ipv4(ip)) => ip.is_loopback(),
        Some(url::Host::Ipv6(ip)) => ip.is_loopback(),
        None => false,
    };
    if (!matches!(url.scheme(), "https" | "ldaps") && !(url.scheme() == "http" && loopback))
        || url.host_str().is_none()
        || !url.username().is_empty()
        || url.password().is_some()
        || url.query().is_some()
        || url.fragment().is_some()
    {
        return Err(Error::Invalid(
            "Identity issuer must use HTTPS, LDAPS or a configured SAML entity namespace.",
        ));
    }
    Ok(())
}
fn role_number(role: Role) -> i64 {
    match role {
        Role::Reader => 0,
        Role::Contributor => 1,
        Role::Administrator => 2,
    }
}
fn read_role(value: i64) -> Result<Role> {
    match value {
        0 => Ok(Role::Reader),
        1 => Ok(Role::Contributor),
        2 => Ok(Role::Administrator),
        _ => Err(Error::Storage),
    }
}
fn require_administrator(database: &Connection, actor: Principal<'_>) -> Result<()> {
    match actor {
        Principal::Development => Ok(()),
        Principal::Account(id) => {
            let allowed: bool = database.query_row(
                "SELECT EXISTS(SELECT 1 FROM account WHERE id=?1 AND enabled=1 AND role=2)",
                [id],
                |row| row.get(0),
            )?;
            if allowed {
                Ok(())
            } else {
                Err(Error::Forbidden)
            }
        }
    }
}
fn require_another_administrator(database: &Connection, user_id: &str) -> Result<()> {
    let another: bool = database.query_row(
        "SELECT EXISTS(SELECT 1 FROM account a WHERE a.id<>?1 AND a.enabled=1 AND a.role=2
         AND (a.password_hash IS NOT NULL OR EXISTS(
             SELECT 1 FROM identity i WHERE i.user_id=a.id)))",
        [user_id],
        |row| row.get(0),
    )?;
    if !another {
        return Err(Error::Invalid(
            "Keep at least one enabled administrator with a password or SSO identity.",
        ));
    }
    Ok(())
}
fn expected_user(database: &Connection, user_id: &str, generation: u64) -> Result<User> {
    let user = read_user(database, user_id)?.ok_or(Error::NotFound)?;
    if user.generation != generation {
        return Err(Error::Conflict);
    }
    if user.generation >= i64::MAX as u64 {
        return Err(Error::Limit("Account revision limit reached."));
    }
    Ok(user)
}
fn bump(database: &Connection, user_id: &str) -> Result<()> {
    database.execute(
        "UPDATE account SET generation=generation+1 WHERE id=?1",
        [user_id],
    )?;
    Ok(())
}
fn read_user(database: &Connection, user_id: &str) -> Result<Option<User>> {
    let row: Option<(String, String, String, i64, bool, u64, bool)> = database
        .query_row(
            "SELECT id,username,display_name,role,enabled,generation,password_hash IS NOT NULL FROM
                account WHERE id=?1",
            [user_id],
            |row| {
                Ok((
                    row.get(0)?,
                    row.get(1)?,
                    row.get(2)?,
                    row.get(3)?,
                    row.get(4)?,
                    row.get(5)?,
                    row.get(6)?,
                ))
            },
        )
        .optional()?;
    let Some((id, username, display_name, role, enabled, generation, has_password)) = row else {
        return Ok(None);
    };
    let identities = database
        .prepare(
            "SELECT issuer,subject FROM identity WHERE user_id=?1 ORDER BY issuer,subject LIMIT 17",
        )?
        .query_map([user_id], |row| {
            Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?))
        })?
        .map(|row| {
            let (issuer, subject) = row?;
            Ok(Identity {
                issuer: Text::new(issuer).map_err(|_| Error::Storage)?,
                subject: Text::new(subject).map_err(|_| Error::Storage)?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let api_keys = database
        .prepare(
            "SELECT id,label,created_at,expires_at FROM credential WHERE user_id=?1 AND kind=1
                ORDER BY created_at,id LIMIT 33",
        )?
        .query_map([user_id], |row| {
            Ok((
                row.get::<_, String>(0)?,
                row.get::<_, String>(1)?,
                row.get::<_, u64>(2)?,
                row.get::<_, Option<u64>>(3)?,
            ))
        })?
        .map(|row| {
            let (id, label, created_at, expires_at) = row?;
            Ok(ApiKey {
                id: Text::new(id).map_err(|_| Error::Storage)?,
                label: Text::new(label).map_err(|_| Error::Storage)?,
                created_at,
                expires_at,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Some(User {
        id: Text::new(id).map_err(|_| Error::Storage)?,
        username: Text::new(username).map_err(|_| Error::Storage)?,
        display_name: Text::new(display_name).map_err(|_| Error::Storage)?,
        role: read_role(role)?,
        enabled,
        generation,
        has_password,
        identities: Rows::new(identities).map_err(|_| Error::Storage)?,
        api_keys: Rows::new(api_keys).map_err(|_| Error::Storage)?,
    }))
}
fn issue_session(transaction: &Transaction<'_>, user_id: &str) -> Result<Login> {
    let timestamp = now()?;
    let expires_at = timestamp
        .checked_add(SESSION_LIFETIME_SECONDS)
        .ok_or(Error::Storage)?;
    transaction.execute(
        "DELETE FROM credential WHERE kind=0 AND expires_at<=?1",
        [timestamp],
    )?;
    let count: i64 = transaction.query_row(
        "SELECT count(*) FROM credential WHERE user_id=?1 AND kind=0",
        [user_id],
        |row| row.get(0),
    )?;
    if count >= MAX_SESSIONS_PER_USER {
        transaction.execute(
            "DELETE FROM credential WHERE digest IN (SELECT digest FROM credential WHERE user_id=?1
                AND kind=0 ORDER BY created_at,id LIMIT ?2)",
            params![user_id, count - MAX_SESSIONS_PER_USER + 1],
        )?;
    }
    let token = SessionCredential::new()?;
    let token_digest = digest(token.expose()).ok_or(Error::Storage)?;
    let id = format!("session-{}", random_hex(16)?);
    transaction.execute(
        "INSERT INTO credential(digest,user_id,kind,id,label,created_at,expires_at)
                VALUES(?1,?2,0,?3,'',?4,?5)",
        params![token_digest.as_slice(), user_id, id, timestamp, expires_at],
    )?;
    let user = read_user(transaction, user_id)?.ok_or(Error::Storage)?;
    Ok(Login {
        user,
        token,
        expires_at,
    })
}

#[cfg(test)]
mod tests;

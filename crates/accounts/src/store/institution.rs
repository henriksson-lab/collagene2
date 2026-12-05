//! Persistent local-login policy and verified institutional identity linking.
use super::*;
use collagene_account_protocol::{AdminSettings, PendingIdentityLink};
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs,
    io::{Read, Write},
    path::PathBuf,
};
const LINK_SECONDS: u64 = 600;
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct SettingsFile {
    version: u16,
    generation: u64,
    pub(super) password_login: bool,
    pub(super) sso_only: bool,
}
pub(super) struct Institution {
    pub(super) settings: Mutex<SettingsFile>,
    path: Option<PathBuf>,
    issuer: Mutex<Option<String>>,
    pending: Mutex<BTreeMap<String, PendingIdentityLink>>,
}
impl Institution {
    pub(super) fn open(account_path: Option<&Path>) -> Result<Self> {
        let path = account_path.map(|path| path.with_extension("authentication.json"));
        let metadata = if let Some(path) = &path {
            match fs::symlink_metadata(path) {
                Ok(metadata) => Some(metadata),
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
                Err(_) => return Err(Error::Storage),
            }
        } else {
            None
        };
        let settings = if let (Some(path), Some(metadata)) = (path.as_ref(), metadata) {
            if !metadata.is_file() || metadata.file_type().is_symlink() || metadata.len() > 8192 {
                return Err(Error::Invalid(
                    "Authentication settings must be a bounded regular file.",
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                if metadata.permissions().mode() & 0o077 != 0 {
                    return Err(Error::Invalid(
                        "Authentication settings must be owner-only.",
                    ));
                }
            }
            let mut bytes = Vec::new();
            fs::File::open(path)
                .map_err(|_| Error::Storage)?
                .take(8193)
                .read_to_end(&mut bytes)
                .map_err(|_| Error::Storage)?;
            if bytes.len() > 8192 {
                return Err(Error::Storage);
            }
            let settings: SettingsFile = serde_json::from_slice(&bytes)
                .map_err(|_| Error::Invalid("Unsupported authentication settings."))?;
            if settings.version != 1 || settings.generation == 0 {
                return Err(Error::Invalid("Unsupported authentication settings."));
            }
            settings
        } else {
            SettingsFile {
                version: 1,
                generation: 1,
                password_login: true,
                sso_only: false,
            }
        };
        Ok(Self {
            settings: Mutex::new(settings),
            path,
            issuer: Mutex::new(None),
            pending: Mutex::new(BTreeMap::new()),
        })
    }
    fn save(&self, settings: &SettingsFile) -> Result<()> {
        let Some(path) = &self.path else {
            return Ok(());
        };
        let temporary = path.with_extension(format!("tmp-{}", random_hex(16)?));
        let result = (|| {
            let mut options = fs::OpenOptions::new();
            options.write(true).create_new(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::OpenOptionsExt;
                options.mode(0o600);
            }
            let mut file = options.open(&temporary).map_err(|_| Error::Storage)?;
            serde_json::to_writer(&mut file, settings).map_err(|_| Error::Storage)?;
            file.write_all(b"\n").map_err(|_| Error::Storage)?;
            file.sync_all().map_err(|_| Error::Storage)?;
            fs::rename(&temporary, path).map_err(|_| Error::Storage)?;
            #[cfg(unix)]
            {
                let parent = path
                    .parent()
                    .filter(|path| !path.as_os_str().is_empty())
                    .unwrap_or(Path::new("."));
                fs::File::open(parent)
                    .and_then(|directory| directory.sync_all())
                    .map_err(|_| Error::Storage)?;
            }
            Ok(())
        })();
        if result.is_err() {
            let _ = fs::remove_file(&temporary);
        }
        result
    }
}
impl Store {
    pub fn authentication_settings(&self) -> Result<AdminSettings> {
        let settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        Ok(AdminSettings {
            generation: settings.generation,
            password_login: settings.password_login,
            sso_only: settings.sso_only,
        })
    }
    pub fn update_authentication_settings(
        &self,
        actor: Principal<'_>,
        expected: u64,
        password_login: bool,
        sso_only: bool,
    ) -> Result<AdminSettings> {
        let mut settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        let database = self.database()?;
        require_administrator(&database, actor)?;
        if settings.generation != expected {
            return Err(Error::Conflict);
        }
        let next = SettingsFile {
            version: 1,
            generation: settings.generation.checked_add(1).ok_or(Error::Storage)?,
            password_login,
            sso_only,
        };
        require_administrator_login(
            &database,
            &next,
            self.0
                .institution
                .issuer
                .lock()
                .map_err(|_| Error::Storage)?
                .as_deref(),
        )?;
        if let Err(error) = self.0.institution.save(&next) {
            // A failed directory sync leaves rename durability uncertain. Keep
            // the stricter combination until a successful write or native reload;
            // never admit a local/directory login because a relaxation half-saved.
            settings.password_login &= next.password_login;
            settings.sso_only |= next.sso_only;
            settings.generation = next.generation;
            return Err(error);
        }
        *settings = next;
        Ok(AdminSettings {
            generation: settings.generation,
            password_login,
            sso_only,
        })
    }
    pub fn configure_identity_issuer(&self, issuer: &str) -> Result<()> {
        validate_identity_values(issuer, "configuration")?;
        *self
            .0
            .institution
            .issuer
            .lock()
            .map_err(|_| Error::Storage)? = Some(issuer.to_owned());
        Ok(())
    }
    pub(super) fn require_administrator_login(
        &self,
        database: &Connection,
        settings: &SettingsFile,
    ) -> Result<()> {
        require_administrator_login(
            database,
            settings,
            self.0
                .institution
                .issuer
                .lock()
                .map_err(|_| Error::Storage)?
                .as_deref(),
        )
    }
    pub fn validate_sign_in_policy(&self) -> Result<()> {
        let settings = self
            .0
            .institution
            .settings
            .lock()
            .map_err(|_| Error::Storage)?;
        let database = self.database()?;
        self.require_administrator_login(&database, &settings)
    }
    pub fn pending_identity_links(&self, actor: Principal<'_>) -> Result<Vec<PendingIdentityLink>> {
        {
            let database = self.database()?;
            require_administrator(&database, actor)?;
        }
        let mut pending = self
            .0
            .institution
            .pending
            .lock()
            .map_err(|_| Error::Storage)?;
        let now = now()?;
        pending.retain(|_, entry| entry.created_at.saturating_add(LINK_SECONDS) > now);
        Ok(pending.values().cloned().collect())
    }
    /// Called only with the verified output of the configured identity provider.
    pub fn request_identity_link(&self, identity: Identity) -> Result<()> {
        validate_identity_values(identity.issuer.as_str(), identity.subject.as_str())?;
        let mut pending = self
            .0
            .institution
            .pending
            .lock()
            .map_err(|_| Error::Storage)?;
        let now = now()?;
        pending.retain(|_, entry| entry.created_at.saturating_add(LINK_SECONDS) > now);
        if pending.values().any(|entry| entry.identity == identity) {
            return Ok(());
        }
        if pending.len() >= MAX_USERS {
            return Err(Error::Limit("Pending identity limit reached."));
        }
        let id = random_hex(16)?;
        pending.insert(
            id.clone(),
            PendingIdentityLink {
                id: Text::new(id).map_err(|_| Error::Storage)?,
                identity,
                created_at: now,
            },
        );
        Ok(())
    }
    pub fn approve_identity_link(
        &self,
        actor: Principal<'_>,
        request_id: &str,
        user_id: &str,
        expected_generation: u64,
    ) -> Result<User> {
        let mut pending = self
            .0
            .institution
            .pending
            .lock()
            .map_err(|_| Error::Storage)?;
        let entry = pending.get(request_id).ok_or(Error::NotFound)?;
        if entry.created_at.saturating_add(LINK_SECONDS) <= now()? {
            pending.remove(request_id);
            return Err(Error::NotFound);
        }
        let user = self.link_identity(actor, user_id, expected_generation, &entry.identity)?;
        pending.remove(request_id);
        Ok(user)
    }
    pub fn reject_identity_link(&self, actor: Principal<'_>, request_id: &str) -> Result<()> {
        {
            let database = self.database()?;
            require_administrator(&database, actor)?;
        }
        self.0
            .institution
            .pending
            .lock()
            .map_err(|_| Error::Storage)?
            .remove(request_id)
            .ok_or(Error::NotFound)?;
        Ok(())
    }
    /// A current first-party session authorizes linking only that same account.
    /// The callback supplies a verified provider identity, never an email match.
    pub fn self_link_identity(&self, session_token: &str, identity: &Identity) -> Result<User> {
        validate_identity_values(identity.issuer.as_str(), identity.subject.as_str())?;
        let digest = digest(session_token).ok_or(Error::Unauthenticated)?;
        let mut database = self.database()?;
        let transaction = database.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let user_id: Option<String> = transaction
            .query_row(
                "SELECT c.user_id
                 FROM credential c JOIN account a ON a.id=c.user_id
                 WHERE c.digest=?1 AND c.kind=0 AND a.enabled=1 AND c.expires_at>?2",
                params![digest.as_slice(), now()?],
                |row| row.get(0),
            )
            .optional()?;
        let user_id = user_id.ok_or(Error::Unauthenticated)?;
        let previous = read_user(&transaction, &user_id)?.ok_or(Error::Unauthenticated)?;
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
        bump(&transaction, &user_id)?;
        let user = read_user(&transaction, &user_id)?.ok_or(Error::Storage)?;
        transaction.commit()?;
        Ok(user)
    }
}

fn require_administrator_login(
    database: &Connection,
    settings: &SettingsFile,
    issuer: Option<&str>,
) -> Result<()> {
    if settings.password_login && !settings.sso_only {
        return Ok(());
    }
    let issuer = issuer.ok_or(Error::Invalid(
        "Configure institutional sign-in before disabling passwords.",
    ))?;
    if settings.sso_only && issuer.starts_with("ldaps:") {
        return Err(Error::Invalid("SSO-only mode requires OIDC or SAML."));
    }
    let viable: bool = database.query_row(
        "SELECT EXISTS(
            SELECT 1 FROM account a JOIN identity i ON i.user_id=a.id
            WHERE a.enabled=1 AND a.role=2 AND i.issuer=?1
         )",
        [issuer],
        |row| row.get(0),
    )?;
    if !viable {
        return Err(Error::Invalid(
            "Keep an enabled administrator linked to the configured identity provider.",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn identity(subject: &str) -> Identity {
        Identity {
            issuer: Text::new("https://identity.example/").unwrap(),
            subject: Text::new(subject).unwrap(),
        }
    }
    fn store() -> (Store, User) {
        let store = Store::open_in_memory().unwrap();
        let admin = store
            .bootstrap_administrator("admin", "Administrator", "A long fixture password")
            .unwrap();
        store
            .configure_identity_issuer("https://identity.example/")
            .unwrap();
        (store, admin)
    }
    #[test]
    fn sso_only_blocks_native_passwords_and_preserves_a_usable_administrator() {
        let (store, admin) = store();
        let initial = store.authentication_settings().unwrap();
        assert!(
            store
                .update_authentication_settings(
                    Principal::Account(admin.id.as_str()),
                    initial.generation,
                    true,
                    true
                )
                .is_err()
        );
        let linked = store
            .link_identity(
                Principal::Account(admin.id.as_str()),
                admin.id.as_str(),
                admin.generation,
                &identity("persistent-admin"),
            )
            .unwrap();
        let settings = store
            .update_authentication_settings(
                Principal::Account(admin.id.as_str()),
                initial.generation,
                true,
                true,
            )
            .unwrap();
        assert!(settings.sso_only);
        assert!(matches!(
            store.authenticate_password("admin", "A long fixture password"),
            Err(Error::Forbidden)
        ));
        assert!(
            store
                .authenticate_identity("https://identity.example/", "persistent-admin")
                .is_ok()
        );
        assert!(
            store
                .unlink_identity(
                    Principal::Account(admin.id.as_str()),
                    admin.id.as_str(),
                    linked.generation,
                    &identity("persistent-admin")
                )
                .is_err()
        );
        assert_eq!(
            store
                .enabled_user(admin.id.as_str())
                .unwrap()
                .unwrap()
                .identities
                .len(),
            1
        );
        assert!(
            store
                .update_user(
                    Principal::Account(admin.id.as_str()),
                    &UpdateUser {
                        user_id: admin.id.clone(),
                        expected_generation: linked.generation,
                        display_name: admin.display_name,
                        role: Role::Contributor,
                        enabled: true
                    }
                )
                .is_err()
        );
    }
    #[test]
    fn verified_identity_approval_requires_an_administrator_and_does_not_create_users_or_roles() {
        let (store, admin) = store();
        let contributor = store
            .create_user(
                Principal::Account(admin.id.as_str()),
                &CreateUser {
                    username: Text::new("scientist").unwrap(),
                    display_name: Text::new("Scientist").unwrap(),
                    password: None,
                    role: Role::Contributor,
                },
            )
            .unwrap();
        store
            .request_identity_link(identity("verified-scientist"))
            .unwrap();
        assert_eq!(
            store
                .list_users(Principal::Account(admin.id.as_str()))
                .unwrap()
                .len(),
            2
        );
        assert!(
            store
                .pending_identity_links(Principal::Account(contributor.id.as_str()))
                .is_err()
        );
        let request = store
            .pending_identity_links(Principal::Account(admin.id.as_str()))
            .unwrap()
            .remove(0);
        assert!(
            store
                .approve_identity_link(
                    Principal::Account(contributor.id.as_str()),
                    request.id.as_str(),
                    contributor.id.as_str(),
                    contributor.generation
                )
                .is_err()
        );
        let linked = store
            .approve_identity_link(
                Principal::Account(admin.id.as_str()),
                request.id.as_str(),
                contributor.id.as_str(),
                contributor.generation,
            )
            .unwrap();
        assert_eq!(linked.role, Role::Contributor);
        assert!(
            store
                .pending_identity_links(Principal::Account(admin.id.as_str()))
                .unwrap()
                .is_empty()
        );
        assert!(
            store
                .authenticate_identity("https://identity.example/", "verified-scientist")
                .is_ok()
        );
    }
    #[test]
    fn self_link_requires_a_current_session_and_cannot_take_another_accounts_identity() {
        let (store, admin) = store();
        let login = store
            .authenticate_password("admin", "A long fixture password")
            .unwrap();
        let linked = store
            .self_link_identity(login.token.expose(), &identity("self-linked"))
            .unwrap();
        assert_eq!(linked.id, admin.id);
        assert!(
            store
                .self_link_identity(login.token.expose(), &identity("self-linked"))
                .is_err()
        );
        store.revoke_session(login.token.expose()).unwrap();
        assert!(
            store
                .self_link_identity(login.token.expose(), &identity("other-identity"))
                .is_err()
        );
        assert_eq!(
            store
                .enabled_user(admin.id.as_str())
                .unwrap()
                .unwrap()
                .identities
                .len(),
            1
        );
    }
    #[test]
    fn authentication_policy_is_persistent_cas_bound_and_rejects_superseded_files() {
        let root =
            std::env::temp_dir().join(format!("collagene-auth-policy-{}", random_hex(16).unwrap()));
        std::fs::create_dir(&root).unwrap();
        let path = root.join("accounts.sqlite");
        {
            let store = Store::open(&path).unwrap();
            let admin = store
                .bootstrap_administrator("admin", "Administrator", "A long fixture password")
                .unwrap();
            store
                .configure_identity_issuer("https://identity.example/")
                .unwrap();
            store
                .link_identity(
                    Principal::Development,
                    admin.id.as_str(),
                    admin.generation,
                    &identity("persistent-admin"),
                )
                .unwrap();
            let first = store.authentication_settings().unwrap();
            store
                .update_authentication_settings(
                    Principal::Development,
                    first.generation,
                    false,
                    true,
                )
                .unwrap();
            assert!(matches!(
                store.update_authentication_settings(
                    Principal::Development,
                    first.generation,
                    true,
                    false
                ),
                Err(Error::Conflict)
            ));
        }
        {
            let store = Store::open(&path).unwrap();
            assert!(store.authentication_settings().unwrap().sso_only);
            assert!(matches!(
                store.authenticate_password("admin", "A long fixture password"),
                Err(Error::Forbidden)
            ));
        }
        let settings_path = path.with_extension("authentication.json");
        let mut settings: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&settings_path).unwrap()).unwrap();
        settings["version"] = 0.into();
        std::fs::write(&settings_path, serde_json::to_vec(&settings).unwrap()).unwrap();
        assert!(Store::open(&path).is_err());
        std::fs::remove_dir_all(root).unwrap();
    }
    #[test]
    fn failed_policy_persistence_keeps_the_stricter_native_login_policy() {
        let root = std::env::temp_dir().join(format!(
            "collagene-auth-policy-failure-{}",
            random_hex(16).unwrap()
        ));
        std::fs::create_dir(&root).unwrap();
        let path = root.join("accounts.sqlite");
        let store = Store::open(&path).unwrap();
        let admin = store
            .bootstrap_administrator("admin", "Administrator", "A long fixture password")
            .unwrap();
        store
            .configure_identity_issuer("https://identity.example/")
            .unwrap();
        store
            .link_identity(
                Principal::Development,
                admin.id.as_str(),
                admin.generation,
                &identity("persistent-admin"),
            )
            .unwrap();
        // A directory at the destination makes replacement fail deterministically,
        // without relying on process UID or filesystem permission behavior.
        std::fs::create_dir(path.with_extension("authentication.json")).unwrap();
        let initial = store.authentication_settings().unwrap();
        assert!(matches!(
            store.update_authentication_settings(
                Principal::Development,
                initial.generation,
                false,
                true
            ),
            Err(Error::Storage)
        ));
        let retained = store.authentication_settings().unwrap();
        assert!(!retained.password_login && retained.sso_only);
        assert!(matches!(
            store.authenticate_password("admin", "A long fixture password"),
            Err(Error::Forbidden)
        ));
        drop(store);
        std::fs::remove_dir_all(root).unwrap();
    }
    #[cfg(unix)]
    #[test]
    fn dangling_authentication_settings_symlinks_never_select_default_password_policy() {
        let root = std::env::temp_dir().join(format!(
            "collagene-auth-policy-link-{}",
            random_hex(16).unwrap()
        ));
        std::fs::create_dir(&root).unwrap();
        let path = root.join("accounts.sqlite");
        std::os::unix::fs::symlink(
            root.join("missing-settings.json"),
            path.with_extension("authentication.json"),
        )
        .unwrap();
        assert!(Store::open(&path).is_err());
        std::fs::remove_dir_all(root).unwrap();
    }
}

//! Account-owned API connections and renewable ChatGPT sessions.
mod oauth;
use crate::{Config, ConfigStore, Host};
use collagene_chat_protocol as wire;
use oauth::Registration;
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};

#[derive(Clone)]
pub struct Personal {
    inner: Arc<Inner>,
}
struct Inner {
    store: Arc<ConfigStore>,
    edits: Mutex<BTreeMap<String, Arc<tokio::sync::Mutex<()>>>>,
    host_gate: Mutex<()>,
    pending: Mutex<BTreeMap<String, Pending>>,
    revisions: Mutex<BTreeMap<String, Arc<std::sync::atomic::AtomicU64>>>,
    runtimes: Mutex<BTreeMap<String, CachedRuntime>>,
    rotations: Arc<Rotations>,
}
struct CachedRuntime {
    fingerprint: blake3::Hash,
    shared_revision: u64,
    personal_revision: u64,
    host: Host,
}
/// A selected provider can renew its own credential without owning the runtime cache.
/// Keeping only these fields avoids a Personal -> Host -> Personal ownership cycle.
#[derive(Clone)]
pub(crate) struct Credentials {
    store: Arc<ConfigStore>,
    owner: String,
    gate: Arc<tokio::sync::Mutex<()>>,
    revision: Arc<std::sync::atomic::AtomicU64>,
    expected_revision: u64,
    rotations: Arc<Rotations>,
}
#[derive(Default)]
struct Rotations {
    gates: Mutex<BTreeMap<String, std::sync::Weak<tokio::sync::Mutex<()>>>>,
}
impl Rotations {
    fn name(owner: &str, id: &str) -> String {
        let mut hash = blake3::Hasher::new();
        hash.update(owner.as_bytes());
        hash.update(b"\0");
        hash.update(id.as_bytes());
        format!("ai-chatgpt-rotation-{}.lock", hash.finalize().to_hex())
    }
    fn gate(&self, name: &str) -> Result<Arc<tokio::sync::Mutex<()>>, String> {
        let mut gates = self
            .gates
            .lock()
            .map_err(|_| "ChatGPT rotation is unavailable.")?;
        gates.retain(|_, gate| gate.strong_count() > 0);
        if let Some(gate) = gates.get(name).and_then(std::sync::Weak::upgrade) {
            return Ok(gate);
        }
        let gate = Arc::new(tokio::sync::Mutex::new(()));
        gates.insert(name.into(), Arc::downgrade(&gate));
        Ok(gate)
    }
}
impl Credentials {
    fn current(&self) -> Result<(), String> {
        if self.revision.load(std::sync::atomic::Ordering::SeqCst) != self.expected_revision {
            return Err("AI connection changed. Send the question again.".into());
        }
        Ok(())
    }
    pub async fn connection(&self, id: &str) -> Result<crate::Connection, String> {
        let credentials = self.clone();
        let id = id.to_owned();
        // A dropped chat/model request must not abandon an already-issued rotating
        // refresh token before the native owner can persist its replacement.
        tokio::spawn(async move {
            credentials
                .resolve(
                    id,
                    |mut account| async move {
                        let renewed = account.refresh().await.is_ok();
                        (account, renewed)
                    },
                    |mut account| async move {
                        account.disconnect().await;
                    },
                )
                .await
        })
        .await
        .map_err(|_| "ChatGPT credential renewal stopped.".to_owned())?
    }
    async fn resolve<F, R, V, W>(
        &self,
        id: String,
        renew: F,
        revoke: V,
    ) -> Result<crate::Connection, String>
    where
        F: FnOnce(Registration) -> R,
        R: std::future::Future<Output = (Registration, bool)>,
        V: FnOnce(Registration) -> W,
        W: std::future::Future<Output = ()>,
    {
        self.current()?;
        let name = Rotations::name(&self.owner, &id);
        let rotation = self.rotations.gate(&name)?.lock_owned().await;
        let _rotation = self
            .store
            .access(move |store| {
                // Release the file lock before admitting the next in-process rotation.
                Ok((store.wait_lock(&name)?, rotation))
            })
            .await?;
        let profile = Profile::open(
            self.store.clone(),
            self.gate.clone(),
            self.owner.clone(),
            true,
        )
        .await?;
        let credentials = self.clone();
        let before = profile
            .access(move |profile| {
                credentials.current()?;
                if !profile.saved.config.enabled {
                    return Err("Personal AI connections are disabled.".into());
                }
                profile
                    .saved
                    .accounts
                    .iter()
                    .find(|account| account.id == id && account.connected())
                    .cloned()
                    .ok_or_else(|| "Sign in to ChatGPT again.".into())
            })
            .await?;
        if before.expires_at > oauth::now()?.saturating_add(90) {
            return Ok(before.connection());
        }
        // Only this registration's rotation ownership spans the network request.
        let (candidate, renewed) = renew(before.clone()).await;
        let profile = Profile::open(
            self.store.clone(),
            self.gate.clone(),
            self.owner.clone(),
            true,
        )
        .await?;
        let credentials = self.clone();
        let refreshed = candidate.clone();
        let connection = profile
            .access(move |profile| {
                let mut saved = profile.saved;
                let Some(index) = saved
                    .accounts
                    .iter()
                    .position(|account| account.same_session(&before))
                else {
                    return Ok(None);
                };
                if renewed {
                    saved.accounts[index].renew_tokens_from(&refreshed);
                    saved.save(&profile.store)?;
                }
                credentials.current()?;
                if !saved.config.enabled {
                    return Err("Personal AI connections are disabled.".into());
                }
                if saved.accounts[index].expires_at <= oauth::now()? {
                    return Err("ChatGPT access could not be renewed. Sign in again.".into());
                }
                Ok(Some(saved.accounts[index].connection()))
            })
            .await?;
        if let Some(connection) = connection {
            return Ok(connection);
        }
        // Sign-out/removal/reconnection won the race. Never reinstall the old
        // registration; revoke a newly issued orphaned session outside profile locks.
        if renewed {
            revoke(candidate).await;
        }
        Err("ChatGPT account changed during renewal. Send the question again.".into())
    }
}

struct Pending {
    owner: String,
    started: Instant,
    result: Arc<Mutex<Option<Result<Registration, String>>>>,
    cancellation: tokio::sync::watch::Sender<bool>,
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Saved {
    version: u16,
    owner: String,
    config: Config,
    accounts: Vec<Registration>,
}
impl Saved {
    fn filename(owner: &str) -> Result<String, String> {
        if owner.is_empty() || owner.len() > 128 || owner.chars().any(char::is_control) {
            return Err("Invalid AI account.".into());
        }
        Ok(format!(
            "ai-personal-{}.json",
            blake3::hash(owner.as_bytes()).to_hex()
        ))
    }
    fn validate(&self) -> Result<(), String> {
        if self.version != 1 {
            return Err("Unsupported personal AI settings.".into());
        }
        Self::filename(&self.owner)?;
        self.config.validate()?;
        if self
            .config
            .connections
            .iter()
            .any(|connection| wire::personal_connection_id(&connection.id).is_none())
        {
            return Err("Personal connection name is too long.".into());
        }
        if self.accounts.len() > wire::MAX_CHATGPT_ACCOUNTS {
            return Err("Too many ChatGPT accounts. Remove a saved account first.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        for account in &self.accounts {
            account.validate()?;
            if !ids.insert(&account.id) {
                return Err("ChatGPT account IDs must be unique.".into());
            }
        }
        Ok(())
    }
    fn load(store: &ConfigStore, owner: &str) -> Result<Self, String> {
        let Some(bytes) = store.read_bytes(&Saved::filename(owner)?, 128 << 10)? else {
            return Ok(Self {
                version: 1,
                owner: owner.into(),
                config: Config {
                    connections: vec![],
                    default_connection: None,
                    enabled: true,
                },
                accounts: vec![],
            });
        };
        let saved: Self =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid personal AI settings.")?;
        if saved.owner != owner {
            return Err("Personal AI settings belong to another account.".into());
        }
        saved.validate()?;
        Ok(saved)
    }
    fn save(&self, store: &ConfigStore) -> Result<(), String> {
        self.validate()?;
        let bytes =
            serde_json::to_vec(self).map_err(|_| "Could not encode personal AI settings.")?;
        if bytes.len() > 128 << 10 {
            return Err("Personal AI settings exceed their limit.".into());
        }
        store.write_bytes(&Self::filename(&self.owner)?, &bytes)
    }
    fn install(&mut self, account: Registration) -> Result<(), String> {
        let mut candidate = self.clone();
        if let Some(saved) = candidate
            .accounts
            .iter_mut()
            .find(|saved| saved.id == account.id)
        {
            *saved = account;
        } else {
            candidate.accounts.push(account);
        }
        candidate.validate()?;
        *self = candidate;
        Ok(())
    }
}
/// One owned profile transaction. Its locks stay with actual native I/O even
/// when the HTTP/model future stops awaiting its result.
struct Profile {
    saved: Saved,
    store: Arc<ConfigStore>,
    // Fields drop in declaration order: release the file before the edit gate.
    _file: std::fs::File,
    _edit: tokio::sync::OwnedMutexGuard<()>,
}
impl Profile {
    async fn open(
        store: Arc<ConfigStore>,
        gate: Arc<tokio::sync::Mutex<()>>,
        owner: String,
        wait: bool,
    ) -> Result<Self, String> {
        let filename = format!("{}.lock", Saved::filename(&owner)?);
        let edit = gate.lock_owned().await;
        store
            .clone()
            .access(move |io| {
                let file = if wait {
                    io.wait_lock(&filename)?
                } else {
                    io.lock(&filename)?
                };
                let saved = Saved::load(io, &owner)?;
                Ok(Self {
                    saved,
                    store,
                    _edit: edit,
                    _file: file,
                })
            })
            .await
    }
    async fn access<T: Send + 'static>(
        self,
        action: impl FnOnce(Self) -> Result<T, String> + Send + 'static,
    ) -> Result<T, String> {
        self.store.clone().access(move |_| action(self)).await
    }
}
impl Personal {
    pub fn new(store: Arc<ConfigStore>) -> Self {
        Self {
            inner: Arc::new(Inner {
                store,
                edits: Mutex::new(BTreeMap::new()),
                host_gate: Mutex::new(()),
                pending: Mutex::new(BTreeMap::new()),
                revisions: Mutex::new(BTreeMap::new()),
                runtimes: Mutex::new(BTreeMap::new()),
                rotations: Arc::new(Rotations::default()),
            }),
        }
    }
    fn settings(saved: &Saved, local: bool, notice: Option<String>) -> wire::Response {
        wire::Response::PersonalSettings(wire::PersonalSettings {
            connections: saved.config.settings(),
            accounts: saved
                .accounts
                .iter()
                .map(|account| wire::ChatGptAccount {
                    id: account.id.clone(),
                    label: account.label.clone(),
                    connected: account.connected(),
                })
                .collect(),
            local_sign_in: local,
            notice,
        })
    }
    /// The caller supplies its authenticated account, never an identity from a request body.
    pub async fn host(
        &self,
        base: &Host,
        owner: &str,
        custom_endpoints: bool,
    ) -> Result<Host, String> {
        let gate = self.owner_gate(owner)?;
        let profile =
            Profile::open(self.inner.store.clone(), gate.clone(), owner.into(), false).await?;
        let personal = self.clone();
        let base = base.clone();
        let owner = owner.to_owned();
        profile
            .access(move |profile| {
                let owner = owner.as_str();
                let saved = profile.saved;
                if saved.config.connections.is_empty() && saved.accounts.is_empty() {
                    return Ok(base.clone());
                }
                let (mut config, shared_revision) = base.configuration_snapshot()?;
                let mut owned = std::collections::BTreeSet::new();
                if saved.config.enabled {
                    if let Some(id) = &saved.config.default_connection {
                        config.default_connection = wire::personal_connection_id(id);
                    }
                    for mut connection in saved.config.connections {
                        if !custom_endpoints
                            && !config
                                .permits_personal_connection(connection.kind, &connection.endpoint)
                        {
                            connection.enabled = false;
                        }
                        connection.id = wire::personal_connection_id(&connection.id)
                            .ok_or("Invalid personal connection ID.")?;
                        owned.insert(connection.id.clone());
                        config.connections.push(connection);
                    }
                    for account in saved.accounts.iter().filter(|account| account.connected()) {
                        let connection = account.connection();
                        owned.insert(connection.id.clone());
                        config.connections.push(connection);
                    }
                }
                config.validate_effective()?;
                let fingerprint = blake3::hash(
                    &serde_json::to_vec(&config).map_err(|_| "Could not identify AI settings.")?,
                );
                let revision = personal.revision(owner)?;
                let personal_revision = revision.load(std::sync::atomic::Ordering::SeqCst);
                let mut runtimes = personal
                    .inner
                    .runtimes
                    .lock()
                    .map_err(|_| "AI runtimes are unavailable.")?;
                if let Some(cached) = runtimes.get(owner).filter(|cached| {
                    cached.fingerprint == fingerprint
                        && cached.shared_revision == shared_revision
                        && cached.personal_revision == personal_revision
                        && Arc::ptr_eq(&cached.host.permits, &base.permits)
                }) {
                    return Ok(cached.host.clone());
                }
                let credentials = Credentials {
                    store: personal.inner.store.clone(),
                    owner: owner.into(),
                    gate: gate.clone(),
                    revision: revision.clone(),
                    expected_revision: personal_revision,
                    rotations: personal.inner.rotations.clone(),
                };
                let validity = base
                    .validity_for(shared_revision)?
                    .with_revision(revision, personal_revision);
                let host = base.with_configuration(config, owned, credentials, validity)?;
                runtimes.insert(
                    owner.into(),
                    CachedRuntime {
                        fingerprint,
                        shared_revision,
                        personal_revision,
                        host: host.clone(),
                    },
                );
                Ok(host)
            })
            .await
    }

    pub async fn request(
        &self,
        request: &wire::Request,
        owner: &str,
        local: bool,
    ) -> Option<wire::Response> {
        if !matches!(
            request,
            wire::Request::PersonalSettings
                | wire::Request::ConfigurePersonal { .. }
                | wire::Request::StartChatGpt { .. }
                | wire::Request::PollChatGpt { .. }
                | wire::Request::CancelChatGpt { .. }
                | wire::Request::DisconnectChatGpt { .. }
                | wire::Request::RemoveChatGpt { .. }
        ) {
            return None;
        }
        let result = self.dispatch(request, owner, local).await;
        Some(result.unwrap_or_else(|message| wire::Response::Failed { message }))
    }
    async fn dispatch(
        &self,
        request: &wire::Request,
        owner: &str,
        local: bool,
    ) -> Result<wire::Response, String> {
        if let wire::Request::DisconnectChatGpt { account }
        | wire::Request::RemoveChatGpt { account } = request
        {
            let personal = self.clone();
            let owner = owner.to_owned();
            let account = account.clone();
            let remove = matches!(request, wire::Request::RemoveChatGpt { .. });
            // The complete local commit plus remote revocation owns its lifecycle,
            // including cancellation while the storage worker is committing.
            return tokio::spawn(async move {
                personal
                    .disconnect(
                        &owner,
                        &account,
                        local,
                        remove,
                        |mut registration| async move { registration.disconnect().await },
                    )
                    .await
            })
            .await
            .map_err(|_| "ChatGPT sign-out stopped.".to_owned())?;
        }
        if let wire::Request::StartChatGpt { account } = request {
            return self.start_sign_in(owner, account.clone(), local).await;
        }
        let profile = Profile::open(
            self.inner.store.clone(),
            self.owner_gate(owner)?,
            owner.into(),
            false,
        )
        .await?;
        let personal = self.clone();
        let owner = owner.to_owned();
        let request = request.clone();
        profile
            .access(move |profile| {
                let owner = owner.as_str();
                let mut saved = profile.saved;
                match &request {
                    wire::Request::PersonalSettings => {}
                    wire::Request::ConfigurePersonal {
                        connections,
                        default_connection,
                        enabled,
                    } => {
                        if connections.iter().any(|connection| {
                            wire::personal_connection_id(&connection.id).is_none()
                        }) {
                            return Err("Personal connection name is too long.".into());
                        }
                        saved.config = saved.config.updated(
                            connections.clone(),
                            default_connection.clone(),
                            *enabled,
                        )?;
                        saved.save(&personal.inner.store)?;
                        personal.changed(owner)?;
                    }
                    wire::Request::PollChatGpt { attempt } => {
                        let result = {
                            let mut flows = personal
                                .inner
                                .pending
                                .lock()
                                .map_err(|_| "Sign-in registry is unavailable.")?;
                            let flow = flows
                                .get(attempt)
                                .filter(|flow| flow.owner == owner)
                                .ok_or("Sign-in attempt is unavailable.")?;
                            if flow.started.elapsed() >= Duration::from_secs(600) {
                                flows.remove(attempt);
                                return Err("Sign-in timed out. Try again.".into());
                            }
                            let result = flow
                                .result
                                .lock()
                                .map_err(|_| "Sign-in result is unavailable.")?
                                .take();
                            if result.is_none() && flow.started.elapsed() < Duration::from_secs(600)
                            {
                                return Ok(wire::Response::ChatGptPending);
                            }
                            flows.remove(attempt);
                            result.ok_or("Sign-in timed out. Try again.")??
                        };
                        saved.install(result)?;
                        saved.save(&personal.inner.store)?;
                        personal.changed(owner)?;
                    }
                    wire::Request::CancelChatGpt { attempt } => {
                        let mut flows = personal
                            .inner
                            .pending
                            .lock()
                            .map_err(|_| "Sign-in registry is unavailable.")?;
                        if flows.get(attempt).is_some_and(|flow| flow.owner == owner) {
                            if let Some(flow) = flows.remove(attempt) {
                                let _ = flow.cancellation.send(true);
                            }
                        }
                    }
                    _ => return Err("Unsupported personal AI request.".into()),
                }
                Ok(Self::settings(&saved, local, None))
            })
            .await
    }
    async fn start_sign_in(
        &self,
        owner: &str,
        account: Option<String>,
        local: bool,
    ) -> Result<wire::Response, String> {
        if !local {
            return Err("Connect ChatGPT in Collagene desktop or a local installation. API keys work on this server.".into());
        }
        let profile = Profile::open(
            self.inner.store.clone(),
            self.owner_gate(owner)?,
            owner.into(),
            false,
        )
        .await?;
        let personal = self.clone();
        let (profile, host_id, selected) = profile
            .access(move |profile| {
                let selected = account
                    .as_ref()
                    .map(|id| {
                        profile
                            .saved
                            .accounts
                            .iter()
                            .find(|saved| &saved.id == id)
                            .cloned()
                            .ok_or("ChatGPT account is unavailable.")
                    })
                    .transpose()?;
                if selected.is_none() && profile.saved.accounts.len() >= wire::MAX_CHATGPT_ACCOUNTS
                {
                    return Err("Remove a saved ChatGPT account first.".into());
                }
                let host_id = personal.host_id()?;
                Ok((profile, host_id, selected))
            })
            .await?;
        // Retain the same profile ownership as before while registration begins.
        // All filesystem work has finished on the storage worker.
        let _profile = profile;
        let flow = oauth::begin(&host_id, selected.as_ref()).await?;
        let id = oauth::random_id()?;
        let mut pending = self
            .inner
            .pending
            .lock()
            .map_err(|_| "Sign-in registry is unavailable.")?;
        pending.retain(|_, flow| flow.started.elapsed() < Duration::from_secs(600));
        if pending.len() >= 16 {
            return Err("Too many sign-in attempts. Cancel an earlier attempt.".into());
        }
        pending.insert(
            id.clone(),
            Pending {
                owner: owner.into(),
                started: Instant::now(),
                result: flow.result,
                cancellation: flow.cancellation,
            },
        );
        Ok(wire::Response::ChatGptSignIn {
            attempt: id,
            url: flow.url,
        })
    }
    async fn disconnect<F, R>(
        &self,
        owner: &str,
        account: &str,
        local: bool,
        remove: bool,
        revoke: F,
    ) -> Result<wire::Response, String>
    where
        F: FnOnce(Registration) -> R,
        R: std::future::Future<Output = bool>,
    {
        let profile = Profile::open(
            self.inner.store.clone(),
            self.owner_gate(owner)?,
            owner.into(),
            true,
        )
        .await?;
        let personal = self.clone();
        let account = account.to_owned();
        let owner_snapshot = owner.to_owned();
        let registration = profile
            .access(move |profile| {
                let owner = owner_snapshot.as_str();
                let mut saved = profile.saved;
                let index = saved
                    .accounts
                    .iter()
                    .position(|saved| saved.id == account)
                    .ok_or("ChatGPT account is unavailable.")?;
                let registration = saved.accounts[index].clone();
                {
                    let mut pending = personal
                        .inner
                        .pending
                        .lock()
                        .map_err(|_| "Sign-in registry is unavailable.")?;
                    pending.retain(|_, flow| {
                        if flow.owner == owner {
                            let _ = flow.cancellation.send(true);
                            false
                        } else {
                            true
                        }
                    });
                }
                // Commit the user's local decision before any revocation request.
                // A concurrent renewal compares against this disconnected state.
                personal.changed(owner)?;
                if remove {
                    saved.accounts.remove(index);
                } else {
                    saved.accounts[index].clear_tokens();
                }
                saved.save(&profile.store)?;
                Ok(registration)
            })
            .await?;
        let confirmed = revoke(registration).await;
        let notice = (!confirmed).then(|| "Signed out locally. Remote revocation was not confirmed; disconnect Collagene in ChatGPT settings.".into());
        let profile = Profile::open(
            self.inner.store.clone(),
            self.owner_gate(owner)?,
            owner.into(),
            true,
        )
        .await?;
        // Return a concurrent settings edit's current profile, never an old snapshot.
        profile
            .access(move |profile| Ok(Self::settings(&profile.saved, local, notice)))
            .await
    }
    fn owner_gate(&self, owner: &str) -> Result<Arc<tokio::sync::Mutex<()>>, String> {
        Saved::filename(owner)?;
        let mut edits = self
            .inner
            .edits
            .lock()
            .map_err(|_| "AI account gate is unavailable.")?;
        Ok(edits
            .entry(owner.into())
            .or_insert_with(|| Arc::new(tokio::sync::Mutex::new(())))
            .clone())
    }
    fn revision(&self, owner: &str) -> Result<Arc<std::sync::atomic::AtomicU64>, String> {
        let mut revisions = self
            .inner
            .revisions
            .lock()
            .map_err(|_| "AI account revision is unavailable.")?;
        Ok(revisions
            .entry(owner.into())
            .or_insert_with(|| Arc::new(std::sync::atomic::AtomicU64::new(0)))
            .clone())
    }
    fn changed(&self, owner: &str) -> Result<(), String> {
        self.revision(owner)?
            .fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        Ok(())
    }
    fn host_id(&self) -> Result<String, String> {
        let _guard = self
            .inner
            .host_gate
            .lock()
            .map_err(|_| "Host identity is unavailable.")?;
        let _file = self.inner.store.lock("chatgpt-host.lock")?;
        if let Some(bytes) = self.inner.store.read_bytes("chatgpt-host", 128)? {
            let id = std::str::from_utf8(&bytes)
                .map_err(|_| "Invalid ChatGPT host identity.")?
                .trim();
            if !id.starts_with("urn:uuid:") || id.len() != 45 {
                return Err("Invalid ChatGPT host identity.".into());
            }
            return Ok(id.into());
        }
        let mut bytes = [0u8; 16];
        getrandom::fill(&mut bytes).map_err(|_| "Secure randomness is unavailable.")?;
        bytes[6] = (bytes[6] & 15) | 64;
        bytes[8] = (bytes[8] & 63) | 128;
        let hex = bytes.iter().map(|b| format!("{b:02x}")).collect::<String>();
        let id = format!(
            "urn:uuid:{}-{}-{}-{}-{}",
            &hex[..8],
            &hex[8..12],
            &hex[12..16],
            &hex[16..20],
            &hex[20..]
        );
        self.inner
            .store
            .write_bytes("chatgpt-host", id.as_bytes())?;
        Ok(id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    struct Root(std::path::PathBuf);
    impl Drop for Root {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    fn personal() -> (Root, Personal) {
        let root = Root(std::env::temp_dir().join(format!(
            "collagene-personal-{}",
            oauth::random_id().unwrap()
        )));
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(&root.0).unwrap();
        let personal = Personal::new(Arc::new(ConfigStore::open(&root.0).unwrap()));
        (root, personal)
    }
    #[tokio::test(flavor = "current_thread")]
    async fn cancelled_profile_io_retains_its_gate_until_the_file_operation_finishes() {
        let (_root, personal) = personal();
        let gate = personal.owner_gate("alice").unwrap();
        let filename = format!("{}.lock", Saved::filename("alice").unwrap());
        let file = personal.inner.store.lock(&filename).unwrap();
        let (release, blocked) = std::sync::mpsc::channel();
        let file_owner = std::thread::spawn(move || {
            // Bounded watchdog also lets the test fail cleanly if I/O blocks
            // the runtime thread instead of entering a storage worker.
            let _ = blocked.recv_timeout(Duration::from_secs(5));
            drop(file);
        });
        let store = personal.inner.store.clone();
        let edit_gate = gate.clone();
        let (started, waiting) = tokio::sync::oneshot::channel();
        let beginning = Instant::now();
        let task = tokio::spawn(async move {
            let _ = started.send(());
            Profile::open(store, edit_gate, "alice".into(), true).await
        });
        tokio::time::timeout(Duration::from_secs(2), waiting)
            .await
            .unwrap()
            .unwrap();
        tokio::time::sleep(Duration::from_millis(1)).await;
        assert!(
            beginning.elapsed() < Duration::from_secs(2),
            "profile I/O blocked the runtime heartbeat"
        );
        task.abort();
        assert!(matches!(task.await, Err(error) if error.is_cancelled()));
        assert!(
            gate.clone().try_lock_owned().is_err(),
            "cancelled I/O released its profile gate early"
        );
        release.send(()).unwrap();
        let guard = tokio::time::timeout(Duration::from_secs(2), gate.lock_owned())
            .await
            .unwrap();
        assert!(personal.inner.store.lock(&filename).is_ok());
        drop(guard);
        file_owner.join().unwrap();
    }
    #[tokio::test]
    async fn personal_keys_are_account_scoped_and_never_replace_lab_configuration() {
        let (_root, personal) = personal();
        fn require_send<T: Send>(_: T) {}
        require_send(personal.request(&wire::Request::PersonalSettings, "alice", true));
        let base = Host::new(Config {
            connections: vec![],
            default_connection: None,
            enabled: true,
        })
        .unwrap();
        let request = wire::Request::ConfigurePersonal {
            connections: vec![wire::ConnectionInput {
                id: "own".into(),
                name: "OpenAI".into(),
                kind: wire::ConnectionKind::OpenAi,
                endpoint: "https://api.openai.com/v1".into(),
                default_model: String::new(),
                api_key: Some("private-test-key".into()),
                clear_api_key: false,
                enabled: true,
            }],
            default_connection: Some("own".into()),
            enabled: true,
        };
        let reply = personal.request(&request, "alice", true).await.unwrap();
        assert!(matches!(reply, wire::Response::PersonalSettings(_)));
        assert!(
            !serde_json::to_string(&reply)
                .unwrap()
                .contains("private-test-key")
        );
        let alice = personal.host(&base, "alice", true).await.unwrap();
        assert_eq!(alice.configuration().connections[0].id, "personal-own");
        assert_eq!(
            alice.configuration().connections[0].api_key.as_deref(),
            Some("private-test-key")
        );
        assert!(
            personal
                .host(&base, "bob", true)
                .await
                .unwrap()
                .configuration()
                .connections
                .is_empty()
        );
        assert!(base.configuration().connections.is_empty());
        let revision = personal.revision("alice").unwrap();
        let old = revision.load(std::sync::atomic::Ordering::SeqCst);
        personal.changed("alice").unwrap();
        assert!(revision.load(std::sync::atomic::Ordering::SeqCst) > old);
        let lock = personal.inner.store.lock("exclusive-test.lock").unwrap();
        assert!(personal.inner.store.lock("exclusive-test.lock").is_err());
        drop(lock);
        assert!(personal.inner.store.lock("exclusive-test.lock").is_ok());
        let first = personal.host_id().unwrap();
        assert_eq!(personal.host_id().unwrap(), first);
    }
    #[tokio::test]
    async fn remote_signin_is_explicit_and_pending_results_cannot_cross_accounts() {
        let (_root, personal) = personal();
        assert!(matches!(
            personal
                .request(
                    &wire::Request::StartChatGpt { account: None },
                    "alice",
                    false
                )
                .await
                .unwrap(),
            wire::Response::Failed { .. }
        ));
        let (cancellation, _) = tokio::sync::watch::channel(false);
        personal.inner.pending.lock().unwrap().insert(
            "attempt".into(),
            Pending {
                owner: "alice".into(),
                started: Instant::now(),
                result: Arc::new(Mutex::new(Some(Err("only-alice".into())))),
                cancellation,
            },
        );
        let response = personal
            .request(
                &wire::Request::PollChatGpt {
                    attempt: "attempt".into(),
                },
                "bob",
                true,
            )
            .await
            .unwrap();
        assert!(
            !serde_json::to_string(&response)
                .unwrap()
                .contains("only-alice")
        );
        assert!(
            personal
                .inner
                .pending
                .lock()
                .unwrap()
                .contains_key("attempt")
        );
        let response = personal
            .request(
                &wire::Request::PollChatGpt {
                    attempt: "attempt".into(),
                },
                "alice",
                true,
            )
            .await
            .unwrap();
        assert!(
            serde_json::to_string(&response)
                .unwrap()
                .contains("only-alice")
        );
    }
    fn registration(index: usize, connected: bool, expires_at: u64) -> Registration {
        serde_json::from_value(serde_json::json!({
            "id": format!("chatgpt-fixture-{index}"),
            "label": format!("Account {index}"),
            "client_id": format!("oaiapp_fixture_{index}"),
            "subject": format!("subject-{index}"),
            "access_token": connected.then_some("fixture-access"),
            "refresh_token": connected.then_some("fixture-refresh"),
            "scopes": "chatgpt.tokens.use.direct",
            "expires_at": expires_at,
        }))
        .unwrap()
    }
    fn complete(personal: &Personal, owner: &str, attempt: &str, account: Registration) {
        let (cancellation, _) = tokio::sync::watch::channel(false);
        personal.inner.pending.lock().unwrap().insert(
            attempt.into(),
            Pending {
                owner: owner.into(),
                started: Instant::now(),
                result: Arc::new(Mutex::new(Some(Ok(account)))),
                cancellation,
            },
        );
    }
    #[tokio::test]
    async fn concurrent_completions_preserve_capacity_and_removal_frees_a_slot() {
        let (_root, personal) = personal();
        let mut saved = Saved::load(&personal.inner.store, "alice").unwrap();
        saved.accounts = (0..wire::MAX_CHATGPT_ACCOUNTS - 1)
            .map(|index| registration(index, false, 0))
            .collect();
        saved.save(&personal.inner.store).unwrap();
        complete(&personal, "alice", "first", registration(7, false, 0));
        complete(&personal, "alice", "second", registration(8, false, 0));
        let first = wire::Request::PollChatGpt {
            attempt: "first".into(),
        };
        let second = wire::Request::PollChatGpt {
            attempt: "second".into(),
        };
        let (first, second) = tokio::join!(
            personal.request(&first, "alice", true),
            personal.request(&second, "alice", true),
        );
        let accepted = [first, second]
            .iter()
            .filter(|reply| matches!(reply, Some(wire::Response::PersonalSettings(_))))
            .count();
        assert_eq!(accepted, 1);
        let saved = Saved::load(&personal.inner.store, "alice").unwrap();
        assert_eq!(saved.accounts.len(), wire::MAX_CHATGPT_ACCOUNTS);
        let original = personal
            .inner
            .store
            .read_bytes(&Saved::filename("alice").unwrap(), 128 << 10)
            .unwrap();
        let mut invalid = saved.clone();
        invalid.accounts.push(registration(99, false, 0));
        assert!(invalid.save(&personal.inner.store).is_err());
        assert_eq!(
            personal
                .inner
                .store
                .read_bytes(&Saved::filename("alice").unwrap(), 128 << 10)
                .unwrap(),
            original
        );

        // Reconnecting an existing registration remains possible at capacity.
        complete(
            &personal,
            "alice",
            "reconnect",
            registration(0, true, u64::MAX),
        );
        let response = personal
            .request(
                &wire::Request::PollChatGpt {
                    attempt: "reconnect".into(),
                },
                "alice",
                true,
            )
            .await;
        assert!(matches!(
            response,
            Some(wire::Response::PersonalSettings(_))
        ));
        assert_eq!(
            Saved::load(&personal.inner.store, "alice")
                .unwrap()
                .accounts
                .len(),
            wire::MAX_CHATGPT_ACCOUNTS
        );
        let response = personal
            .request(
                &wire::Request::DisconnectChatGpt {
                    account: "chatgpt-fixture-1".into(),
                },
                "alice",
                true,
            )
            .await;
        assert!(
            matches!(response, Some(wire::Response::PersonalSettings(settings)) if settings.accounts.len() == wire::MAX_CHATGPT_ACCOUNTS)
        );
        let response = personal
            .request(
                &wire::Request::RemoveChatGpt {
                    account: "chatgpt-fixture-1".into(),
                },
                "alice",
                true,
            )
            .await;
        assert!(
            matches!(response, Some(wire::Response::PersonalSettings(settings)) if settings.accounts.len() == wire::MAX_CHATGPT_ACCOUNTS - 1)
        );
        complete(
            &personal,
            "alice",
            "replacement",
            registration(99, false, 0),
        );
        let response = personal
            .request(
                &wire::Request::PollChatGpt {
                    attempt: "replacement".into(),
                },
                "alice",
                true,
            )
            .await;
        assert!(
            matches!(response, Some(wire::Response::PersonalSettings(settings)) if settings.accounts.len() == wire::MAX_CHATGPT_ACCOUNTS)
        );
    }
    fn local_connection(id: &str, endpoint: &str) -> crate::Connection {
        crate::Connection {
            id: id.into(),
            name: id.into(),
            kind: wire::ConnectionKind::OpenAiCompatible,
            endpoint: endpoint.into(),
            default_model: "local-model".into(),
            api_key: None,
            enabled: true,
        }
    }
    #[tokio::test]
    async fn maximum_mixed_roster_has_bounded_unique_owned_connections() {
        let (_root, personal) = personal();
        let endpoint = "http://127.0.0.1:8000/v1";
        let base = Host::new(Config {
            connections: (0..wire::MAX_CONNECTIONS)
                .map(|i| local_connection(&format!("shared-{i}"), endpoint))
                .collect(),
            default_connection: Some("shared-0".into()),
            enabled: true,
        })
        .unwrap();
        let mut saved = Saved::load(&personal.inner.store, "alice").unwrap();
        saved.config.connections = (0..wire::MAX_CONNECTIONS)
            .map(|i| local_connection(&format!("api-{i}"), endpoint))
            .collect();
        saved.config.default_connection = Some("api-0".into());
        saved.accounts = (0..wire::MAX_CHATGPT_ACCOUNTS)
            .map(|i| registration(i, true, u64::MAX))
            .collect();
        saved.save(&personal.inner.store).unwrap();
        let host = personal.host(&base, "alice", true).await.unwrap();
        let settings = host.settings();
        assert_eq!(settings.connections.len(), wire::MAX_EFFECTIVE_CONNECTIONS);
        assert_eq!(
            settings.default_connection.as_deref(),
            Some("personal-api-0")
        );
        let encoded = wire::encode_response(&wire::Response::Settings(settings.clone())).unwrap();
        assert_eq!(
            wire::decode_response(&encoded).unwrap(),
            wire::Response::Settings(settings)
        );
        assert!(host.is_personal_connection("personal-api-0"));
        assert!(host.is_personal_connection("chatgpt-fixture-0"));
        assert!(!host.is_personal_connection("shared-0"));
        assert!(!host.is_personal_connection("personal-missing"));
        assert!(!base.is_personal_connection("personal-api-0"));
        for reserved in ["personal-api-0", "chatgpt-fixture-0"] {
            let config = Config {
                connections: vec![local_connection(reserved, endpoint)],
                default_connection: None,
                enabled: true,
            };
            assert!(Host::new(config.clone()).is_err());
            assert!(personal.inner.store.save(&config).is_err());
        }
    }
    type HeldChat = (
        tokio::sync::oneshot::Sender<()>,
        std::sync::mpsc::Receiver<()>,
    );
    struct ModelServer {
        endpoint: String,
        requests: Arc<std::sync::atomic::AtomicUsize>,
        chats: Arc<std::sync::atomic::AtomicUsize>,
        held_chat: Arc<Mutex<Option<HeldChat>>>,
        stop: Arc<std::sync::atomic::AtomicBool>,
        thread: Option<std::thread::JoinHandle<()>>,
    }
    impl ModelServer {
        fn new() -> Self {
            use std::{
                io::{Read, Write},
                net::TcpListener,
            };
            let listener = TcpListener::bind("127.0.0.1:0").unwrap();
            listener.set_nonblocking(true).unwrap();
            let endpoint = format!("http://{}/v1", listener.local_addr().unwrap());
            let requests = Arc::new(std::sync::atomic::AtomicUsize::new(0));
            let chats = Arc::new(std::sync::atomic::AtomicUsize::new(0));
            let held_chat = Arc::new(Mutex::new(None::<HeldChat>));
            let thread_chats = chats.clone();
            let thread_held = held_chat.clone();
            let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
            let thread_requests = requests.clone();
            let thread_stop = stop.clone();
            let thread = std::thread::spawn(move || {
                while !thread_stop.load(std::sync::atomic::Ordering::SeqCst) {
                    let (mut socket, _) = match listener.accept() {
                        Ok(socket) => socket,
                        Err(error) if error.kind() == std::io::ErrorKind::WouldBlock => {
                            std::thread::sleep(Duration::from_millis(5));
                            continue;
                        }
                        Err(error) => panic!("model fixture failed: {error}"),
                    };
                    // Accepted socket modes differ by platform; fixture I/O is blocking.
                    socket.set_nonblocking(false).unwrap();
                    socket
                        .set_read_timeout(Some(Duration::from_secs(5)))
                        .unwrap();
                    socket
                        .set_write_timeout(Some(Duration::from_secs(5)))
                        .unwrap();
                    let mut request = Vec::new();
                    while !request.windows(4).any(|bytes| bytes == b"\r\n\r\n") {
                        let mut buffer = [0; 1024];
                        let count = socket.read(&mut buffer).unwrap();
                        assert!(count > 0 && request.len() + count <= 16384);
                        request.extend_from_slice(&buffer[..count]);
                    }
                    let header_end = request
                        .windows(4)
                        .position(|bytes| bytes == b"\r\n\r\n")
                        .unwrap()
                        + 4;
                    let headers = std::str::from_utf8(&request[..header_end]).unwrap();
                    let length = headers
                        .lines()
                        .find_map(|line| {
                            let (key, value) = line.split_once(':')?;
                            key.eq_ignore_ascii_case("content-length")
                                .then(|| value.trim().parse::<usize>().unwrap())
                        })
                        .unwrap_or(0);
                    assert!(length <= 512 * 1024);
                    while request.len() < header_end + length {
                        let mut buffer = [0; 8192];
                        let count = socket.read(&mut buffer).unwrap();
                        assert!(count > 0);
                        request.extend_from_slice(&buffer[..count]);
                    }
                    let body = if request.starts_with(b"GET /v1/models ") {
                        thread_requests.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                        r#"{"data":[{"id":"local-model"}]}"#
                    } else {
                        assert!(request.starts_with(b"POST /v1/chat/completions "));
                        thread_chats.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                        let held = thread_held.lock().unwrap().take();
                        if let Some((started, release)) = held {
                            let _ = started.send(());
                            if release.recv_timeout(Duration::from_secs(5)).is_err() {
                                break;
                            }
                        }
                        r#"{"choices":[{"finish_reason":"stop","message":{"role":"assistant","content":"Local response."}}]}"#
                    };
                    write!(socket, "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}", body.len(), body).unwrap();
                }
            });
            Self {
                endpoint,
                requests,
                chats,
                held_chat,
                stop,
                thread: Some(thread),
            }
        }
        fn count(&self) -> usize {
            self.requests.load(std::sync::atomic::Ordering::SeqCst)
        }
        fn chat_count(&self) -> usize {
            self.chats.load(std::sync::atomic::Ordering::SeqCst)
        }
        fn hold_next_chat(
            &self,
        ) -> (
            tokio::sync::oneshot::Receiver<()>,
            std::sync::mpsc::Sender<()>,
        ) {
            let (started, waiting) = tokio::sync::oneshot::channel();
            let (release, held) = std::sync::mpsc::channel();
            assert!(
                self.held_chat
                    .lock()
                    .unwrap()
                    .replace((started, held))
                    .is_none()
            );
            (waiting, release)
        }
    }
    impl Drop for ModelServer {
        fn drop(&mut self) {
            self.stop.store(true, std::sync::atomic::Ordering::SeqCst);
            let result = self.thread.take().unwrap().join();
            // Preserve a worker failure, but never mask the test's original
            // failure with a second panic from teardown.
            if !std::thread::panicking() {
                if let Err(panic) = result {
                    std::panic::resume_unwind(panic);
                }
            }
        }
    }
    #[tokio::test]
    async fn personal_runtime_reuses_discovery_isolates_owners_and_ignores_unused_expired_accounts()
    {
        let (_root, personal) = personal();
        let server = ModelServer::new();
        let base_config = Config {
            connections: vec![],
            default_connection: None,
            enabled: true,
        };
        let base = Host::new(base_config.clone()).unwrap();
        for owner in ["alice", "bob"] {
            let mut saved = Saved::load(&personal.inner.store, owner).unwrap();
            saved.config.connections = vec![local_connection("local", &server.endpoint)];
            // This token would require a real remote renewal if unrelated accounts were touched.
            saved.accounts = vec![registration(0, true, 0)];
            saved.save(&personal.inner.store).unwrap();
        }
        let choice = wire::ModelChoice {
            connection_id: "personal-local".into(),
            model: "local-model".into(),
        };
        let first =
            tokio::time::timeout(Duration::from_secs(2), personal.host(&base, "alice", true))
                .await
                .unwrap()
                .unwrap();
        first.selected_provider(&choice, 256).await.unwrap();
        let second = personal.host(&base, "alice", true).await.unwrap();
        assert!(Arc::ptr_eq(&first.models, &second.models));
        assert!(Arc::ptr_eq(&first.permits, &second.permits));
        second.selected_provider(&choice, 256).await.unwrap();
        assert_eq!(server.count(), 1);
        let bob = personal.host(&base, "bob", true).await.unwrap();
        assert!(!Arc::ptr_eq(&first.models, &bob.models));
        bob.selected_provider(&choice, 256).await.unwrap();
        assert_eq!(server.count(), 2);

        personal.changed("alice").unwrap();
        let revised = personal.host(&base, "alice", true).await.unwrap();
        assert!(!Arc::ptr_eq(&first.models, &revised.models));
        revised.selected_provider(&choice, 256).await.unwrap();
        assert_eq!(server.count(), 3);
        base.replace_config(base_config).unwrap();
        let shared_revised = personal.host(&base, "alice", true).await.unwrap();
        assert!(!Arc::ptr_eq(&revised.models, &shared_revised.models));
        shared_revised
            .selected_provider(&choice, 256)
            .await
            .unwrap();
        assert_eq!(server.count(), 4);
        let restricted = personal.host(&base, "alice", false).await.unwrap();
        assert!(restricted.selected_provider(&choice, 256).await.is_err());
        assert_eq!(server.count(), 4);
    }
    async fn shared_chat_hosts(
        personal: &Personal,
        server: &ModelServer,
        effective: bool,
    ) -> (Host, Host) {
        let base = Host::new(Config {
            connections: vec![local_connection("shared", &server.endpoint)],
            default_connection: Some("shared".into()),
            enabled: true,
        })
        .unwrap();
        let active = if effective {
            let mut saved = Saved::load(&personal.inner.store, "alice").unwrap();
            saved.config.connections = vec![local_connection("own", &server.endpoint)];
            saved.save(&personal.inner.store).unwrap();
            personal.host(&base, "alice", true).await.unwrap()
        } else {
            base.clone()
        };
        (base, active)
    }
    #[tokio::test]
    async fn shared_changes_stop_later_provider_rounds_but_settings_reads_preserve_them() {
        use serde_json::json;
        for effective in [false, true] {
            for change in ["disable-ai", "disable-provider", "remove", "retarget"] {
                let (_root, personal) = personal();
                let server = ModelServer::new();
                let (base, active) = shared_chat_hosts(&personal, &server, effective).await;
                let choice = wire::ModelChoice {
                    connection_id: "shared".into(),
                    model: "local-model".into(),
                };
                let provider = active.selected_provider(&choice, 256).await.unwrap();
                let (started, release) = server.hold_next_chat();
                let first = tokio::spawn(async move {
                    let answer = provider
                        .chat(
                            &[json!({"role":"user","content":"Inspect my plasmid."})],
                            &[],
                        )
                        .await;
                    (provider, answer)
                });
                tokio::time::timeout(Duration::from_secs(2), started)
                    .await
                    .unwrap()
                    .unwrap();
                // Reading either owner's settings does not invalidate this round.
                let _ = base.settings();
                let _ = active.settings();
                assert!(matches!(
                    personal
                        .request(&wire::Request::PersonalSettings, "alice", true)
                        .await,
                    Some(wire::Response::PersonalSettings(_))
                ));
                if effective {
                    let cached = personal.host(&base, "alice", true).await.unwrap();
                    assert!(Arc::ptr_eq(&active.models, &cached.models));
                }
                release.send(()).unwrap();
                let (provider, answer) = tokio::time::timeout(Duration::from_secs(2), first)
                    .await
                    .unwrap()
                    .unwrap();
                assert!(
                    answer.is_ok(),
                    "a settings read interrupted the first round: {answer:?}"
                );
                let mut next = base.configuration();
                match change {
                    "disable-ai" => next.enabled = false,
                    "disable-provider" => next.connections[0].enabled = false,
                    "remove" => {
                        next.connections.clear();
                        next.default_connection = None;
                    }
                    "retarget" => next.connections[0].endpoint = "http://127.0.0.1:9/v1".into(),
                    _ => unreachable!(),
                }
                base.replace_config(next).unwrap();
                let stopped = provider
                    .chat(&[json!({"role":"user","content":"Here is newly inspected sequence data."})], &[])
                    .await
                    .unwrap_err();
                assert!(stopped.contains("changed"), "{change}: {stopped}");
                assert_eq!(
                    server.chat_count(),
                    1,
                    "retired endpoint received another round"
                );
                if effective {
                    assert!(
                        active.selected_provider(&choice, 256).await.is_err(),
                        "a cached effective host must not mint another provider after a shared edit"
                    );
                }
            }
        }
    }
    #[tokio::test]
    async fn shared_changes_discard_an_inflight_response_for_base_and_effective_hosts() {
        use serde_json::json;
        for effective in [false, true] {
            let (_root, personal) = personal();
            let server = ModelServer::new();
            let (base, active) = shared_chat_hosts(&personal, &server, effective).await;
            let provider = active
                .selected_provider(
                    &wire::ModelChoice {
                        connection_id: "shared".into(),
                        model: "local-model".into(),
                    },
                    256,
                )
                .await
                .unwrap();
            let (started, release) = server.hold_next_chat();
            let first = tokio::spawn(async move {
                provider
                    .chat(
                        &[json!({"role":"user","content":"Inspect my plasmid."})],
                        &[],
                    )
                    .await
            });
            tokio::time::timeout(Duration::from_secs(2), started)
                .await
                .unwrap()
                .unwrap();
            let mut disabled = base.configuration();
            disabled.enabled = false;
            base.replace_config(disabled).unwrap();
            release.send(()).unwrap();
            let answer = tokio::time::timeout(Duration::from_secs(2), first)
                .await
                .unwrap()
                .unwrap();
            assert!(answer.unwrap_err().contains("changed"));
            assert_eq!(server.chat_count(), 1);
        }
    }
    fn renewed(mut registration: Registration, label: &str) -> Registration {
        let mut value = serde_json::to_value(&registration).unwrap();
        value["access_token"] = serde_json::json!(format!("{label}-access"));
        value["refresh_token"] = serde_json::json!(format!("{label}-refresh"));
        value["expires_at"] = serde_json::json!(u64::MAX);
        registration = serde_json::from_value(value).unwrap();
        registration
    }

    fn empty_host() -> Host {
        Host::new(Config {
            connections: vec![],
            default_connection: None,
            enabled: true,
        })
        .unwrap()
    }

    #[tokio::test]
    async fn pending_renewal_allows_settings_local_chat_and_preserves_concurrent_edits() {
        let (_root, personal) = personal();
        let server = ModelServer::new();
        let base = empty_host();
        let mut saved = Saved::load(&personal.inner.store, "alice").unwrap();
        saved.accounts = vec![registration(0, true, 0)];
        saved.config.connections = vec![local_connection("local", &server.endpoint)];
        saved.save(&personal.inner.store).unwrap();
        let credentials = personal
            .host(&base, "alice", true)
            .await
            .unwrap()
            .credentials
            .unwrap();
        let (entered, waiting) = tokio::sync::oneshot::channel();
        let (release, paused) = tokio::sync::oneshot::channel();
        let renewal = tokio::spawn(async move {
            credentials
                .resolve(
                    "chatgpt-fixture-0".into(),
                    |account| async move {
                        entered.send(()).unwrap();
                        paused.await.unwrap();
                        (renewed(account, "rotated"), true)
                    },
                    |_| async { panic!("a still-current session must not be revoked") },
                )
                .await
        });
        waiting.await.unwrap();
        let response = tokio::time::timeout(Duration::from_secs(5), async {
            let settings = personal
                .request(&wire::Request::PersonalSettings, "alice", true)
                .await;
            assert!(matches!(
                settings,
                Some(wire::Response::PersonalSettings(_))
            ));
            let host = personal.host(&base, "alice", true).await.unwrap();
            host.chat(
                collagene_model::Molecule::dna(
                    "Local fixture",
                    "ACGT",
                    collagene_model::Topology::Circular,
                )
                .unwrap(),
                vec![],
                None,
                None,
                vec![wire::Message {
                    role: wire::Role::User,
                    content: "What is DNA?".into(),
                }],
                wire::ModelChoice {
                    connection_id: "personal-local".into(),
                    model: "local-model".into(),
                },
                wire::DEFAULT_PLANNING_INSTRUCTION.into(),
                Arc::new(|_| {}),
                Arc::new(|_| {}),
            )
            .await
        })
        .await
        .expect("unrelated local chat/settings waited for remote credential renewal");
        assert!(
            matches!(response, wire::Response::Answer { message, .. } if message == "Local response.")
        );
        let edit = wire::Request::ConfigurePersonal {
            connections: vec![wire::ConnectionInput {
                id: "local".into(),
                name: "Renamed while refreshing".into(),
                kind: wire::ConnectionKind::OpenAiCompatible,
                endpoint: server.endpoint.clone(),
                default_model: "local-model".into(),
                api_key: None,
                clear_api_key: false,
                enabled: true,
            }],
            default_connection: Some("local".into()),
            enabled: true,
        };
        assert!(matches!(
            personal.request(&edit, "alice", true).await,
            Some(wire::Response::PersonalSettings(_))
        ));
        release.send(()).unwrap();
        assert!(
            renewal.await.unwrap().is_err(),
            "the old caller's configuration revision is stale"
        );
        let saved = Saved::load(&personal.inner.store, "alice").unwrap();
        assert_eq!(saved.config.connections[0].name, "Renamed while refreshing");
        assert_eq!(saved.config.default_connection.as_deref(), Some("local"));
        assert_eq!(
            saved.accounts[0].connection().api_key.as_deref(),
            Some("rotated-access")
        );
    }

    #[tokio::test]
    async fn delayed_refresh_cannot_resurrect_signed_out_removed_or_reconnected_accounts() {
        for remove in [false, true] {
            let (_root, personal) = personal();
            let base = empty_host();
            let mut saved = Saved::load(&personal.inner.store, "alice").unwrap();
            saved.accounts = vec![registration(0, true, 0)];
            saved.save(&personal.inner.store).unwrap();
            let credentials = personal
                .host(&base, "alice", true)
                .await
                .unwrap()
                .credentials
                .unwrap();
            let (entered, waiting) = tokio::sync::oneshot::channel();
            let (release, paused) = tokio::sync::oneshot::channel();
            let revoked = Arc::new(std::sync::atomic::AtomicBool::new(false));
            let orphan_revoked = revoked.clone();
            let renewal = tokio::spawn(async move {
                credentials
                    .resolve(
                        "chatgpt-fixture-0".into(),
                        |account| async move {
                            entered.send(()).unwrap();
                            paused.await.unwrap();
                            (renewed(account, "obsolete-renewal"), true)
                        },
                        move |_| async move {
                            orphan_revoked.store(true, std::sync::atomic::Ordering::SeqCst);
                        },
                    )
                    .await
            });
            waiting.await.unwrap();
            let disconnect_owner = personal.clone();
            let (revoking, revocation_started) = tokio::sync::oneshot::channel();
            let (finish_revoke, revoke_paused) = tokio::sync::oneshot::channel();
            let disconnect = tokio::spawn(async move {
                disconnect_owner
                    .disconnect("alice", "chatgpt-fixture-0", true, remove, |_| async move {
                        revoking.send(()).unwrap();
                        revoke_paused.await.unwrap();
                        true
                    })
                    .await
            });
            tokio::time::timeout(Duration::from_secs(5), revocation_started)
                .await
                .expect("local sign-out waited for in-flight renewal")
                .unwrap();
            let saved = Saved::load(&personal.inner.store, "alice").unwrap();
            assert_eq!(saved.accounts.len(), usize::from(!remove));
            assert!(saved.accounts.iter().all(|account| !account.connected()));
            let response = tokio::time::timeout(
                Duration::from_secs(5),
                personal.request(&wire::Request::PersonalSettings, "alice", true),
            )
            .await
            .expect("settings waited for remote revocation");
            assert!(matches!(
                response,
                Some(wire::Response::PersonalSettings(_))
            ));
            complete(
                &personal,
                "alice",
                "new-login",
                renewed(registration(0, true, 0), "new-login"),
            );
            assert!(matches!(
                personal
                    .request(
                        &wire::Request::PollChatGpt {
                            attempt: "new-login".into()
                        },
                        "alice",
                        true
                    )
                    .await,
                Some(wire::Response::PersonalSettings(_))
            ));
            release.send(()).unwrap();
            assert!(renewal.await.unwrap().is_err());
            assert!(revoked.load(std::sync::atomic::Ordering::SeqCst));
            let saved = Saved::load(&personal.inner.store, "alice").unwrap();
            assert_eq!(saved.accounts.len(), 1);
            assert_eq!(
                saved.accounts[0].connection().api_key.as_deref(),
                Some("new-login-access")
            );
            finish_revoke.send(()).unwrap();
            let reply = disconnect.await.unwrap().unwrap();
            assert!(
                matches!(reply, wire::Response::PersonalSettings(settings) if settings.accounts[0].connected)
            );
        }
    }

    #[tokio::test]
    async fn native_owners_share_rotation_lock_and_reuse_committed_token() {
        let (root, first) = personal();
        let second = Personal::new(Arc::new(ConfigStore::open(&root.0).unwrap()));
        let base = empty_host();
        let mut saved = Saved::load(&first.inner.store, "alice").unwrap();
        saved.accounts = vec![registration(0, true, 0)];
        saved.save(&first.inner.store).unwrap();
        let a = first
            .host(&base, "alice", true)
            .await
            .unwrap()
            .credentials
            .unwrap();
        let b = second
            .host(&base, "alice", true)
            .await
            .unwrap()
            .credentials
            .unwrap();
        let (entered, waiting) = tokio::sync::oneshot::channel();
        let (release, paused) = tokio::sync::oneshot::channel();
        let rotation = tokio::spawn(async move {
            a.resolve(
                "chatgpt-fixture-0".into(),
                |account| async move {
                    entered.send(()).unwrap();
                    paused.await.unwrap();
                    (renewed(account, "one-rotation"), true)
                },
                |_| async { panic!("valid rotation must not be revoked") },
            )
            .await
        });
        waiting.await.unwrap();
        let duplicate = tokio::spawn(async move {
            b.resolve(
                "chatgpt-fixture-0".into(),
                |_| async { panic!("committed rotation must be reused") },
                |_| async {},
            )
            .await
        });
        let settings = tokio::time::timeout(
            Duration::from_secs(5),
            second.request(&wire::Request::PersonalSettings, "alice", true),
        )
        .await
        .expect("another process's rotation blocked settings");
        assert!(matches!(
            settings,
            Some(wire::Response::PersonalSettings(_))
        ));
        release.send(()).unwrap();
        assert_eq!(
            rotation.await.unwrap().unwrap().api_key.as_deref(),
            Some("one-rotation-access")
        );
        assert_eq!(
            duplicate.await.unwrap().unwrap().api_key.as_deref(),
            Some("one-rotation-access")
        );
    }
}

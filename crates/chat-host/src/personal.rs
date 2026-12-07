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
}

struct Pending {
    owner: String,
    started: Instant,
    result: Arc<Mutex<Option<Result<Registration, String>>>>,
    cancellation: tokio::sync::watch::Sender<bool>,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Saved {
    version: u16,
    owner: String,
    config: Config,
    accounts: Vec<Registration>,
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
            }),
        }
    }
    fn filename(owner: &str) -> Result<String, String> {
        if owner.is_empty() || owner.len() > 128 || owner.chars().any(char::is_control) {
            return Err("Invalid AI account.".into());
        }
        Ok(format!(
            "ai-personal-{}.json",
            blake3::hash(owner.as_bytes()).to_hex()
        ))
    }
    fn load(&self, owner: &str) -> Result<Saved, String> {
        let Some(bytes) = self
            .inner
            .store
            .read_bytes(&Self::filename(owner)?, 128 << 10)?
        else {
            return Ok(Saved {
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
        let saved: Saved =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid personal AI settings.")?;
        if saved.version != 1 || saved.owner != owner {
            return Err("Unsupported personal AI settings.".into());
        }
        saved.config.validate()?;
        if saved.accounts.len() > 8 {
            return Err("Too many ChatGPT accounts.".into());
        }
        for account in &saved.accounts {
            account.validate()?;
        }
        Ok(saved)
    }
    fn save(&self, saved: &Saved) -> Result<(), String> {
        let bytes =
            serde_json::to_vec(saved).map_err(|_| "Could not encode personal AI settings.")?;
        if bytes.len() > 128 << 10 {
            return Err("Personal AI settings exceed their limit.".into());
        }
        self.inner
            .store
            .write_bytes(&Self::filename(&saved.owner)?, &bytes)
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
        let _edit = gate.lock().await;
        let _file = self
            .inner
            .store
            .lock(&format!("{}.lock", Self::filename(owner)?))?;
        let mut saved = self.load(owner)?;
        if saved.config.connections.is_empty() && saved.accounts.is_empty() {
            return Ok(base.clone());
        }
        let mut changed = false;
        let mut unavailable = std::collections::BTreeSet::new();
        for account in &mut saved.accounts {
            if account.connected() && account.expires_at <= oauth::now()?.saturating_add(90) {
                if account.refresh().await.is_ok() {
                    changed = true;
                } else if account.expires_at <= oauth::now()? {
                    unavailable.insert(account.id.clone());
                }
            }
        }
        if changed {
            self.save(&saved)?;
        }
        let mut config = base.configuration();
        if saved.config.enabled {
            if let Some(id) = &saved.config.default_connection {
                config.default_connection = Some(format!("personal-{id}"));
            }
            for mut connection in saved.config.connections {
                if !custom_endpoints
                    && !config.permits_personal_connection(connection.kind, &connection.endpoint)
                {
                    connection.enabled = false;
                }
                connection.id = format!("personal-{}", connection.id);
                config.connections.push(connection);
            }
            for account in saved.accounts.iter().filter(|account| account.connected()) {
                let mut connection = account.connection();
                if unavailable.contains(&account.id) {
                    connection.api_key = None;
                }
                config.connections.push(connection);
            }
        }
        let mut host = base.with_configuration(config)?;
        let revision = self.revision(owner)?;
        host.validity = Some((
            revision.clone(),
            revision.load(std::sync::atomic::Ordering::SeqCst),
        ));
        Ok(host)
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
        let gate = self.owner_gate(owner)?;
        let _edit = gate.lock().await;
        let _file = self
            .inner
            .store
            .lock(&format!("{}.lock", Self::filename(owner)?))?;
        let mut saved = self.load(owner)?;
        let mut notice = None;
        match request {
            wire::Request::PersonalSettings => {}
            wire::Request::ConfigurePersonal {
                connections,
                default_connection,
                enabled,
            } => {
                if connections
                    .iter()
                    .any(|connection| connection.id.len() > 48)
                {
                    return Err("Personal connection name is too long.".into());
                }
                saved.config = saved.config.updated(
                    connections.clone(),
                    default_connection.clone(),
                    *enabled,
                )?;
                self.save(&saved)?;
                self.changed(owner)?;
            }
            wire::Request::StartChatGpt { account } => {
                if !local {
                    return Err("Connect ChatGPT in Collagene desktop or a local installation. API keys work on this server.".into());
                }
                let selected = account
                    .as_ref()
                    .map(|id| {
                        saved
                            .accounts
                            .iter()
                            .find(|account| &account.id == id)
                            .ok_or("ChatGPT account is unavailable.")
                    })
                    .transpose()?;
                if selected.is_none() && saved.accounts.len() >= 8 {
                    return Err("Remove a saved ChatGPT account first.".into());
                }
                let host_id = self.host_id()?;
                let flow = oauth::begin(&host_id, selected).await?;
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
                return Ok(wire::Response::ChatGptSignIn {
                    attempt: id,
                    url: flow.url,
                });
            }
            wire::Request::PollChatGpt { attempt } => {
                let result = {
                    let mut flows = self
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
                    if result.is_none() && flow.started.elapsed() < Duration::from_secs(600) {
                        return Ok(wire::Response::ChatGptPending);
                    }
                    flows.remove(attempt);
                    result.ok_or("Sign-in timed out. Try again.")??
                };
                if let Some(account) = saved.accounts.iter_mut().find(|a| a.id == result.id) {
                    *account = result;
                } else {
                    saved.accounts.push(result);
                }
                self.save(&saved)?;
                self.changed(owner)?;
            }
            wire::Request::CancelChatGpt { attempt } => {
                let mut flows = self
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
            wire::Request::DisconnectChatGpt { account } => {
                self.changed(owner)?;
                {
                    let mut pending = self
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
                let account = saved
                    .accounts
                    .iter_mut()
                    .find(|a| &a.id == account)
                    .ok_or("ChatGPT account is unavailable.")?;
                if !account.disconnect().await {
                    notice=Some("Signed out locally. Remote revocation was not confirmed; disconnect Collagene in ChatGPT settings.".into());
                }
                self.save(&saved)?;
                self.changed(owner)?;
            }
            _ => return Err("Unsupported personal AI request.".into()),
        }
        Ok(Self::settings(&saved, local, notice))
    }
    fn owner_gate(&self, owner: &str) -> Result<Arc<tokio::sync::Mutex<()>>, String> {
        Self::filename(owner)?;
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
}

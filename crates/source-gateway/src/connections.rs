//! Session-only source credentials scoped to an identity authenticated by the
//! owning host. A dialog nonce and a wire connection handle never grant access.
use crate::{Cancellation, wire};
use collagene_sources::{SourceError, benchling};
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};

const MAX_CONNECTIONS: usize = 32;
const LIFETIME: Duration = Duration::from_secs(15 * 60);
type Principal = [u8; 32];
/// Trusted native context, never deserialized from a request. The owning host
/// must authenticate the member/window before constructing this value.
#[derive(Clone, Copy)]
pub struct Access {
    principal: Principal,
    secure_transport: bool,
}
impl Access {
    pub fn hosted(lab: &str, actor: &str, secure_transport: bool) -> Result<Self, SourceError> {
        if [lab, actor].iter().any(|value| {
            value.is_empty() || value.len() > 512 || value.chars().any(char::is_control)
        }) {
            return Err(SourceError::InvalidConfig);
        }
        let mut hash = blake3::Hasher::new();
        hash.update(b"collagene-source-member-1\0");
        for value in [lab, actor] {
            hash.update(&(value.len() as u64).to_le_bytes());
            hash.update(value.as_bytes());
        }
        Ok(Self {
            principal: *hash.finalize().as_bytes(),
            secure_transport,
        })
    }
    pub fn desktop(private_host_scope: [u8; 32]) -> Result<Self, SourceError> {
        if private_host_scope == [0; 32] {
            return Err(SourceError::InvalidConfig);
        }
        Ok(Self {
            principal: *blake3::keyed_hash(&private_host_scope, b"collagene-source-desktop-1")
                .as_bytes(),
            secure_transport: true,
        })
    }
    pub(crate) fn client_owner(self, client: &[u8; 32]) -> [u8; 32] {
        *blake3::keyed_hash(&self.principal, client).as_bytes()
    }
    fn principal(self) -> Result<Principal, wire::Failure> {
        if !self.secure_transport {
            return Err(forbidden());
        }
        Ok(self.principal)
    }
}
fn forbidden() -> wire::Failure {
    wire::Failure::new(
        wire::ErrorCode::Forbidden,
        "Benchling requires an authenticated member over HTTPS or the trusted desktop/loopback application.",
    )
}
fn missing() -> wire::Failure {
    wire::Failure::new(
        wire::ErrorCode::Forbidden,
        "The Benchling connection is unavailable or expired. Connect again.",
    )
}
struct Entry {
    handle: [u8; 32],
    expires: Instant,
    client: Arc<benchling::SequenceClient>,
    revoked: Cancellation,
}
impl Drop for Entry {
    fn drop(&mut self) {
        self.revoked.cancel();
    }
}
#[derive(Default)]
struct State {
    entries: BTreeMap<Principal, Entry>,
    cleanup_running: bool,
}
#[derive(Clone, Default)]
pub(crate) struct Connections(Arc<Mutex<State>>);
pub(crate) struct Read {
    pub client: Arc<benchling::SequenceClient>,
    pub revoked: Cancellation,
}
impl Connections {
    pub fn connect(
        &self,
        access: Option<Access>,
        origin: &str,
        mut credential: wire::BenchlingCredential,
    ) -> Result<wire::BenchlingConnection, wire::Failure> {
        let principal = access.ok_or_else(forbidden)?.principal()?;
        tokio::runtime::Handle::try_current().map_err(|_| super::service::internal())?;
        let credential = match &mut credential {
            wire::BenchlingCredential::ApiKey(value) => {
                benchling::Credential::ApiKey(std::mem::take(value))
            }
            wire::BenchlingCredential::AccessToken(value) => {
                benchling::Credential::AccessToken(std::mem::take(value))
            }
        };
        let client = Arc::new(benchling::SequenceClient::new(origin, credential).map_err(|_| {
            wire::Failure::new(wire::ErrorCode::InvalidRequest, "Use an exact HTTPS Benchling tenant origin and a valid API key or access token.")
        })?);
        let mut handle = [0; 32];
        getrandom::fill(&mut handle).map_err(|_| super::service::internal())?;
        let summary = wire::BenchlingConnection {
            handle,
            tenant_origin: client.origin().into(),
            expires_in_seconds: LIFETIME.as_secs(),
        };
        let mut state = self.0.lock().map_err(|_| super::service::internal())?;
        state
            .entries
            .retain(|_, entry| entry.expires > Instant::now());
        if !state.entries.contains_key(&principal) && state.entries.len() >= MAX_CONNECTIONS {
            return Err(wire::Failure::new(
                wire::ErrorCode::Busy,
                "Connection capacity is in use. Disconnect an unused source or wait for expiry.",
            ));
        }
        state.entries.insert(
            principal,
            Entry {
                handle,
                expires: Instant::now() + LIFETIME,
                client,
                revoked: Cancellation::default(),
            },
        );
        let start = !state.cleanup_running;
        state.cleanup_running = true;
        drop(state);
        if start {
            self.start_cleanup();
        }
        Ok(summary)
    }
    pub fn read(&self, access: Option<Access>, handle: [u8; 32]) -> Result<Read, wire::Failure> {
        let principal = access.ok_or_else(forbidden)?.principal()?;
        let mut state = self.0.lock().map_err(|_| super::service::internal())?;
        state
            .entries
            .retain(|_, entry| entry.expires > Instant::now());
        let entry = state
            .entries
            .get(&principal)
            .filter(|entry| entry.handle == handle)
            .ok_or_else(missing)?;
        Ok(Read {
            client: entry.client.clone(),
            revoked: entry.revoked.clone(),
        })
    }
    pub fn disconnect(
        &self,
        access: Option<Access>,
        handle: [u8; 32],
    ) -> Result<bool, wire::Failure> {
        let principal = access.ok_or_else(forbidden)?.principal()?;
        let mut state = self.0.lock().map_err(|_| super::service::internal())?;
        let found = state
            .entries
            .get(&principal)
            .is_some_and(|entry| entry.handle == handle);
        if found {
            state.entries.remove(&principal);
        }
        Ok(found)
    }
    fn start_cleanup(&self) {
        let weak = Arc::downgrade(&self.0);
        tokio::spawn(async move {
            loop {
                let deadline = {
                    let Some(state) = weak.upgrade() else {
                        return;
                    };
                    let Ok(mut state) = state.lock() else {
                        return;
                    };
                    state
                        .entries
                        .retain(|_, entry| entry.expires > Instant::now());
                    match state.entries.values().map(|entry| entry.expires).min() {
                        Some(deadline) => deadline,
                        None => {
                            state.cleanup_running = false;
                            return;
                        }
                    }
                };
                // All entries have one fixed lifetime. New/replacement entries
                // cannot expire before the earliest already scheduled deadline.
                tokio::time::sleep_until(tokio::time::Instant::from_std(deadline)).await;
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test]
    async fn credentials_follow_authenticated_principal_not_public_nonce_or_handle() {
        let connections = Connections::default();
        let alice = Access::hosted("lab", "alice", true).unwrap();
        let bob = Access::hosted("lab", "bob", true).unwrap();
        let credential = || wire::BenchlingCredential::ApiKey("independent-test-key".into());
        assert!(
            connections
                .connect(None, "https://team.benchling.com", credential())
                .is_err()
        );
        let insecure = Access::hosted("lab", "alice", false).unwrap();
        assert!(
            connections
                .connect(Some(insecure), "https://team.benchling.com", credential())
                .is_err()
        );
        let first = connections
            .connect(Some(alice), "https://team.benchling.com", credential())
            .unwrap();
        assert!(connections.read(Some(bob), first.handle).is_err());
        assert!(!connections.disconnect(Some(bob), first.handle).unwrap());
        let active = connections.read(Some(alice), first.handle).unwrap();
        let next = connections
            .connect(Some(alice), "https://another.benchling.com", credential())
            .unwrap();
        assert!(active.revoked.is_cancelled());
        assert!(connections.read(Some(alice), first.handle).is_err());
        assert!(connections.disconnect(Some(alice), next.handle).unwrap());
        assert!(connections.read(Some(alice), next.handle).is_err());
        assert_ne!(alice.client_owner(&[1; 32]), bob.client_owner(&[1; 32]));
    }
}

#[cfg(test)]
mod limit_tests {
    use super::*;
    #[tokio::test]
    async fn connection_capacity_and_expiry_revoke_retained_authority() {
        let connections = Connections::default();
        let credential = || wire::BenchlingCredential::AccessToken("synthetic-token".into());
        for index in 0..MAX_CONNECTIONS {
            let actor = Access::hosted("lab", &format!("actor-{index}"), true).unwrap();
            connections
                .connect(Some(actor), "https://team.benchling.com", credential())
                .unwrap();
        }
        let extra = Access::hosted("lab", "extra", true).unwrap();
        assert_eq!(
            connections
                .connect(Some(extra), "https://team.benchling.com", credential())
                .unwrap_err()
                .code,
            wire::ErrorCode::Busy
        );
        let actor = Access::hosted("lab", "actor-0", true).unwrap();
        let replacement = connections
            .connect(Some(actor), "https://team.benchling.com", credential())
            .unwrap();
        let read = connections.read(Some(actor), replacement.handle).unwrap();
        connections
            .0
            .lock()
            .unwrap()
            .entries
            .get_mut(&actor.principal)
            .unwrap()
            .expires = Instant::now();
        assert!(connections.read(Some(actor), replacement.handle).is_err());
        assert!(read.revoked.is_cancelled());
        connections
            .connect(Some(extra), "https://team.benchling.com", credential())
            .unwrap();
    }
}

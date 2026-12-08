//! Configured identity providers and browser-bound self-link intentions.
use collagene_accounts::{Error, Result, oidc};
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};
#[derive(Clone)]
pub(crate) enum BrowserProvider {
    Oidc(Arc<oidc::Provider>),
    Saml(Arc<collagene_accounts::saml::Provider>),
}
impl BrowserProvider {
    pub(crate) fn path(&self) -> &'static str {
        match self {
            Self::Oidc(_) => "/auth/oidc",
            Self::Saml(_) => "/auth/saml",
        }
    }
    pub(crate) fn begin(&self) -> Result<oidc::AuthorizationRedirect> {
        match self {
            Self::Oidc(provider) => provider.begin().map_err(|_| Error::Unauthenticated),
            Self::Saml(provider) => provider.begin().map_err(|_| Error::Unauthenticated),
        }
    }
    pub(crate) async fn complete(
        &self,
        state: &str,
        proof: &str,
        binding: &str,
        lease: Arc<tokio::sync::OwnedSemaphorePermit>,
    ) -> Result<oidc::Identity> {
        match self {
            Self::Oidc(provider) => {
                let _lease = lease;
                provider
                    .complete(state, proof, binding)
                    .await
                    .map_err(|_| Error::Unauthenticated)
            }
            Self::Saml(provider) => {
                let provider = provider.clone();
                let state = state.to_owned();
                let proof = proof.to_owned();
                let binding = binding.to_owned();
                Self::complete_saml(lease, move || provider.complete(&state, &proof, &binding))
                    .await
            }
        }
    }
    /// Dropping an HTTP caller cannot release admission while native signature
    /// verification still owns the non-preemptible work.
    async fn complete_saml(
        lease: Arc<tokio::sync::OwnedSemaphorePermit>,
        verify: impl FnOnce() -> std::result::Result<oidc::Identity, oidc::OidcError> + Send + 'static,
    ) -> Result<oidc::Identity> {
        tokio::task::spawn_blocking(move || {
            let _lease = lease;
            verify().map_err(|_| Error::Unauthenticated)
        })
        .await
        .map_err(|_| Error::Storage)?
    }
    pub(crate) fn cancel(&self, state: &str, binding: &str) {
        if let Self::Oidc(provider) = self {
            let _ = provider.cancel(state, binding);
        }
    }
}
pub(crate) struct IdentityProvider {
    pub provider: BrowserProvider,
    pub label: String,
    links: Mutex<BTreeMap<String, (Instant, String)>>,
}
impl IdentityProvider {
    pub(crate) fn new(provider: BrowserProvider, label: String) -> Self {
        Self {
            provider,
            label,
            links: Mutex::new(BTreeMap::new()),
        }
    }
    pub(crate) fn remember_link(&self, binding: &str, session: String) -> Result<()> {
        let mut links = self.links.lock().map_err(|_| Error::Storage)?;
        links.retain(|_, (created, _)| created.elapsed() < Duration::from_secs(600));
        if links.len() >= 256 {
            return Err(Error::Limit("Pending identity limit reached."));
        }
        links.insert(binding.to_owned(), (Instant::now(), session));
        Ok(())
    }
    pub(crate) fn take_link(&self, binding: &str) -> Result<Option<String>> {
        let mut links = self.links.lock().map_err(|_| Error::Storage)?;
        links.retain(|_, (created, _)| created.elapsed() < Duration::from_secs(600));
        Ok(links.remove(binding).map(|(_, session)| session))
    }
}
pub(crate) struct DirectoryProvider {
    pub provider: collagene_accounts::ldap::Provider,
    pub label: String,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[tokio::test(flavor = "current_thread")]
    async fn cancelled_saml_verification_retains_admission_until_native_completion() {
        let gate = Arc::new(tokio::sync::Semaphore::new(1));
        let lease = Arc::new(gate.clone().acquire_owned().await.unwrap());
        let (started, waiting) = tokio::sync::oneshot::channel();
        let (release, blocked) = std::sync::mpsc::channel();
        let task = tokio::spawn(async move {
            BrowserProvider::complete_saml(lease, move || {
                let _ = started.send(());
                blocked.recv_timeout(Duration::from_secs(5)).unwrap();
                Err(oidc::OidcError::InvalidToken)
            })
            .await
        });
        tokio::time::timeout(Duration::from_secs(2), waiting)
            .await
            .unwrap()
            .unwrap();
        // The only runtime thread remains responsive while native work waits.
        tokio::time::timeout(
            Duration::from_secs(1),
            tokio::time::sleep(Duration::from_millis(1)),
        )
        .await
        .unwrap();
        task.abort();
        assert!(matches!(task.await, Err(error) if error.is_cancelled()));
        assert!(gate.clone().try_acquire_owned().is_err());
        release.send(()).unwrap();
        let permit = tokio::time::timeout(Duration::from_secs(2), gate.acquire_owned())
            .await
            .unwrap()
            .unwrap();
        drop(permit);
    }
}

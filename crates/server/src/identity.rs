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
    ) -> Result<oidc::Identity> {
        match self {
            Self::Oidc(provider) => provider
                .complete(state, proof, binding)
                .await
                .map_err(|_| Error::Unauthenticated),
            Self::Saml(provider) => {
                let provider = provider.clone();
                let state = state.to_owned();
                let proof = proof.to_owned();
                let binding = binding.to_owned();
                tokio::task::spawn_blocking(move || provider.complete(&state, &proof, &binding))
                    .await
                    .map_err(|_| Error::Storage)?
                    .map_err(|_| Error::Unauthenticated)
            }
        }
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

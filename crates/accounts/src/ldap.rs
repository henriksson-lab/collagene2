//! TLS-only LDAP/Active Directory authentication with stable linked identities.
//! Directory membership never creates an account or grants a Collagene role.
use crate::{Error, Result, oidc};
use ldap3::{LdapConn, LdapConnSettings, Scope, SearchEntry, SearchOptions};
use std::time::Duration;

pub struct Config {
    pub url: String,
    pub search_base: String,
    pub username_attribute: String,
    /// `entryUUID` for LDAP or `objectGUID` for Active Directory.
    pub identity_attribute: String,
    pub service_bind_dn: Option<String>,
    pub service_bind_password: Option<String>,
}
pub struct Provider {
    config: Config,
    issuer: String,
}
impl Provider {
    pub fn new(config: Config) -> Result<Self> {
        let parsed =
            url::Url::parse(&config.url).map_err(|_| Error::Invalid("Invalid directory URL."))?;
        if parsed.scheme() != "ldaps"
            || parsed.host_str().is_none()
            || !parsed.username().is_empty()
            || parsed.password().is_some()
            || parsed.query().is_some()
            || parsed.fragment().is_some()
            || !matches!(parsed.path(), "" | "/")
        {
            return Err(Error::Invalid(
                "Directory login requires an LDAPS server URL without credentials or a search path.",
            ));
        }
        if config.url.len() > 2048
            || config.search_base.is_empty()
            || config.search_base.len() > 2048
            || config.search_base.chars().any(char::is_control)
            || !matches!(
                config.username_attribute.as_str(),
                "uid" | "sAMAccountName" | "userPrincipalName"
            )
            || !matches!(
                config.identity_attribute.as_str(),
                "entryUUID" | "objectGUID"
            )
            || config.service_bind_dn.is_some() != config.service_bind_password.is_some()
            || config.service_bind_dn.as_ref().is_some_and(|dn| {
                dn.is_empty() || dn.len() > 2048 || dn.chars().any(char::is_control)
            })
            || config
                .service_bind_password
                .as_ref()
                .is_some_and(|password| password.is_empty() || password.len() > 4096)
        {
            return Err(Error::Invalid(
                "Invalid directory search or stable-identity configuration.",
            ));
        }
        let issuer = parsed.to_string();
        Ok(Self { config, issuer })
    }
    pub fn issuer(&self) -> &str {
        &self.issuer
    }
    pub fn authenticate(&self, username: &str, password: &str) -> Result<oidc::Identity> {
        // Empty LDAP passwords can authorize anonymous bind and must never login.
        if username.is_empty()
            || username.len() > 64
            || password.is_empty()
            || password.len() > 1024
            || username.chars().any(char::is_control)
        {
            return Err(Error::Unauthenticated);
        }
        let settings = LdapConnSettings::new().set_conn_timeout(Duration::from_secs(10));
        let mut connection = LdapConn::with_settings(settings, &self.config.url)
            .map_err(|_| Error::Unauthenticated)?;
        connection.with_timeout(Duration::from_secs(10));
        let result = (|| {
            if let (Some(dn), Some(password)) = (
                &self.config.service_bind_dn,
                &self.config.service_bind_password,
            ) {
                connection
                    .simple_bind(dn, password)
                    .and_then(|result| result.success())
                    .map_err(|_| Error::Unauthenticated)?;
            }
            let filter = format!(
                "({}={})",
                self.config.username_attribute,
                ldap3::ldap_escape(username)
            );
            connection.with_search_options(SearchOptions::new().sizelimit(2).timelimit(10));
            let (mut entries, _) = connection
                .search(
                    &self.config.search_base,
                    Scope::Subtree,
                    &filter,
                    vec!["1.1"],
                )
                .and_then(|result| result.success())
                .map_err(|_| Error::Unauthenticated)?;
            if entries.len() != 1 {
                return Err(Error::Unauthenticated);
            }
            let raw = entries.remove(0);
            let entry = std::panic::catch_unwind(move || SearchEntry::construct(raw))
                .map_err(|_| Error::Unauthenticated)?;
            if entry.dn.is_empty() || entry.dn.len() > 2048 {
                return Err(Error::Unauthenticated);
            }
            connection
                .simple_bind(&entry.dn, password)
                .and_then(|result| result.success())
                .map_err(|_| Error::Unauthenticated)?;
            connection.with_search_options(SearchOptions::new().sizelimit(1).timelimit(10));
            let (mut entries, _) = connection
                .search(
                    &entry.dn,
                    Scope::Base,
                    "(objectClass=*)",
                    vec![self.config.identity_attribute.as_str()],
                )
                .and_then(|result| result.success())
                .map_err(|_| Error::Unauthenticated)?;
            if entries.len() != 1 {
                return Err(Error::Unauthenticated);
            }
            let raw = entries.remove(0);
            let identity = std::panic::catch_unwind(move || SearchEntry::construct(raw))
                .map_err(|_| Error::Unauthenticated)?;
            let subject = stable_subject(&identity, &self.config.identity_attribute)?;
            Ok(oidc::Identity {
                issuer: self.issuer.clone(),
                subject,
            })
        })();
        let _ = connection.unbind();
        result
    }
}
fn stable_subject(entry: &SearchEntry, attribute: &str) -> Result<String> {
    if attribute == "entryUUID" {
        let values = entry
            .attrs
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(attribute))
            .map(|(_, value)| value)
            .ok_or(Error::Unauthenticated)?;
        if values.len() != 1
            || values[0].len() != 36
            || !values[0].bytes().enumerate().all(|(i, b)| {
                if matches!(i, 8 | 13 | 18 | 23) {
                    b == b'-'
                } else {
                    b.is_ascii_hexdigit()
                }
            })
        {
            return Err(Error::Unauthenticated);
        }
        return Ok(format!("entryUUID:{}", values[0].to_ascii_lowercase()));
    }
    let binary = entry
        .bin_attrs
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case(attribute))
        .map(|(_, values)| values);
    let text = entry
        .attrs
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case(attribute))
        .map(|(_, values)| values);
    let bytes = match (binary, text) {
        (Some(values), None) if values.len() == 1 => values[0].as_slice(),
        (None, Some(values)) if values.len() == 1 => values[0].as_bytes(),
        _ => return Err(Error::Unauthenticated),
    };
    if bytes.len() != 16 {
        return Err(Error::Unauthenticated);
    }
    Ok(format!(
        "objectGUID:{}",
        bytes.iter().map(|b| format!("{b:02x}")).collect::<String>()
    ))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn directory_configuration_requires_tls_and_stable_entry_identity() {
        let make = |url: &str| Config {
            url: url.into(),
            search_base: "dc=example".into(),
            username_attribute: "uid".into(),
            identity_attribute: "entryUUID".into(),
            service_bind_dn: None,
            service_bind_password: None,
        };
        for url in [
            "ldap://directory.example",
            "ldaps://user:secret@directory.example",
            "ldaps://directory.example/search",
        ] {
            assert!(Provider::new(make(url)).is_err());
        }
        let provider = Provider::new(make("ldaps://directory.example")).unwrap();
        assert!(provider.authenticate("registered", "").is_err());
        let mut entry = SearchEntry {
            dn: "uid=alice,dc=example".into(),
            attrs: Default::default(),
            bin_attrs: Default::default(),
        };
        assert!(stable_subject(&entry, "entryUUID").is_err());
        entry.attrs.insert(
            "entryUUID".into(),
            vec!["12345678-9ABC-1234-ABCD-123456789ABC".into()],
        );
        assert_eq!(
            stable_subject(&entry, "entryUUID").unwrap(),
            "entryUUID:12345678-9abc-1234-abcd-123456789abc"
        );
    }
}

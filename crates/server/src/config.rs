//! File-owned server settings. Disabling authentication remains an explicit CLI action.
use collagene_server::{Error, Result};
use serde::Deserialize;
use std::{
    io::Read,
    net::SocketAddr,
    path::{Path, PathBuf},
};

const MAX_CONFIG_BYTES: usize = 64 * 1024;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct ServerConfig {
    pub storage_root: PathBuf,
    pub lab_id: String,
    pub assets: PathBuf,
    pub bind: SocketAddr,
    pub origin: String,
    pub max_concurrent: Option<usize>,
    pub max_lab_bytes: Option<u64>,
    pub mcp_storage_root: Option<PathBuf>,
    pub oidc: Option<OidcConfig>,
    pub saml: Option<SamlConfig>,
    pub ldap: Option<LdapConfig>,
    pub minimum_password_length: Option<usize>,
    pub password_login: Option<bool>,
    pub sso_only: Option<bool>,
    pub chat: Option<ChatConfig>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct ChatConfig {
    pub connections: Vec<ChatConnectionConfig>,
    pub default_connection: Option<String>,
    pub enabled: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct ChatConnectionConfig {
    pub id: String,
    pub name: String,
    pub kind: collagene_chat_protocol::ConnectionKind,
    pub endpoint: String,
    pub default_model: String,
    pub key_file: Option<PathBuf>,
    pub enabled: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct OidcConfig {
    pub issuer: String,
    pub client_id: String,
    pub client_secret_file: Option<PathBuf>,
    pub label: Option<String>,
    #[serde(default)]
    pub allow_loopback_http: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct SamlConfig {
    pub idp_entity_id: String,
    pub metadata_file: PathBuf,
    pub metadata_signing_certificate_file: PathBuf,
    pub label: Option<String>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct LdapConfig {
    pub url: String,
    pub search_base: String,
    pub username_attribute: String,
    pub identity_attribute: String,
    pub service_bind_dn: Option<String>,
    pub service_bind_password_file: Option<PathBuf>,
    pub label: Option<String>,
}

impl ServerConfig {
    pub fn load(path: &Path) -> Result<Self> {
        let path = path.canonicalize()?;
        let mut file = std::fs::File::open(&path)?;
        let metadata = file.metadata()?;
        if !metadata.is_file() || metadata.len() > MAX_CONFIG_BYTES as u64 {
            return Err(Error::Configuration(
                "server configuration must be a regular JSON file up to 64 KiB",
            ));
        }
        let mut bytes = Vec::new();
        Read::by_ref(&mut file)
            .take(MAX_CONFIG_BYTES as u64 + 1)
            .read_to_end(&mut bytes)?;
        Self::parse(&bytes, path.parent().expect("canonical file has a parent"))
    }

    fn parse(bytes: &[u8], directory: &Path) -> Result<Self> {
        if bytes.len() > MAX_CONFIG_BYTES {
            return Err(Error::Configuration("server configuration exceeds 64 KiB"));
        }
        let mut config: Self = serde_json::from_slice(bytes)
            .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))?;
        if config
            .minimum_password_length
            .is_some_and(|minimum| !(1..=1024).contains(&minimum))
        {
            return Err(Error::Configuration(
                "minimum_password_length must be between 1 and 1024",
            ));
        }
        if config.bind.port() == 0 {
            return Err(Error::Configuration("serve requires a fixed port"));
        }
        let resolve = |path: &mut PathBuf| -> Result<()> {
            if path.as_os_str().is_empty() {
                return Err(Error::Configuration("configured paths must not be empty"));
            }
            if path.is_relative() {
                *path = directory.join(&*path);
            }
            Ok(())
        };
        resolve(&mut config.storage_root)?;
        resolve(&mut config.assets)?;
        if let Some(path) = &mut config.mcp_storage_root {
            resolve(path)?;
        }
        if let Some(chat) = &mut config.chat {
            if chat.connections.len() > collagene_chat_protocol::MAX_CONNECTIONS {
                return Err(Error::Configuration(
                    "at most eight AI connections may be configured",
                ));
            }
            for connection in &mut chat.connections {
                if let Some(path) = &mut connection.key_file {
                    resolve(path)?;
                }
            }
        }
        if let Some(path) = config
            .oidc
            .as_mut()
            .and_then(|oidc| oidc.client_secret_file.as_mut())
        {
            resolve(path)?;
        }
        if usize::from(config.oidc.is_some())
            + usize::from(config.saml.is_some())
            + usize::from(config.ldap.is_some())
            > 1
        {
            return Err(Error::Configuration(
                "choose OIDC, SAML or LDAP as the institutional provider",
            ));
        }
        if config.sso_only == Some(true) && config.oidc.is_none() && config.saml.is_none() {
            return Err(Error::Configuration("SSO-only mode requires OIDC or SAML"));
        }
        if config.password_login == Some(false)
            && config.oidc.is_none()
            && config.saml.is_none()
            && config.ldap.is_none()
        {
            return Err(Error::Configuration(
                "password login can only be disabled with institutional authentication configured",
            ));
        }
        if let Some(saml) = &mut config.saml {
            resolve(&mut saml.metadata_file)?;
            resolve(&mut saml.metadata_signing_certificate_file)?;
        }
        if let Some(path) = config
            .ldap
            .as_mut()
            .and_then(|ldap| ldap.service_bind_password_file.as_mut())
        {
            resolve(path)?;
        }
        Ok(config)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings() -> serde_json::Value {
        serde_json::json!({
            "storage_root": "database", "lab_id": "example", "assets": "dist",
            "bind": "0.0.0.0:8082", "origin": "http://lab.example:8082"
        })
    }

    #[test]
    fn paths_belong_to_the_configuration_directory() {
        let mut json = settings();
        json["mcp_storage_root"] = "safe".into();
        json["oidc"] = serde_json::json!({
            "issuer": "https://identity.example", "client_id": "collagene",
            "client_secret_file": "oidc-secret"
        });
        json["chat"] = serde_json::json!({
            "enabled":true,"default_connection":"scilifelab","connections":[{
                "id":"scilifelab","name":"SciLifeLab","kind":"SciLifeLab",
                "endpoint":"https://openllm.scilifelab.se/api","default_model":"Qwen3-235B-A22B",
                "key_file":"private-ai-key","enabled":true
            }]
        });
        let base = std::env::temp_dir().join("config-location");
        let config = ServerConfig::parse(&serde_json::to_vec(&json).unwrap(), &base).unwrap();
        assert_eq!(config.storage_root, base.join("database"));
        assert_eq!(config.assets, base.join("dist"));
        assert_eq!(config.mcp_storage_root, Some(base.join("safe")));
        let oidc = config.oidc.unwrap();
        assert_eq!(oidc.client_secret_file, Some(base.join("oidc-secret")));
        assert!(!oidc.allow_loopback_http);
        assert_eq!(
            config.chat.unwrap().connections.remove(0).key_file,
            Some(base.join("private-ai-key"))
        );
    }

    #[test]
    fn authentication_cannot_be_disabled_by_json_or_misspelled_settings() {
        for field in [
            "development_no_auth",
            "development-no-auth",
            "no_auth",
            "originn",
        ] {
            let mut json = settings();
            json[field] = true.into();
            assert!(
                ServerConfig::parse(&serde_json::to_vec(&json).unwrap(), Path::new(".")).is_err()
            );
        }
        let duplicate = br#"{"storage_root":"db","lab_id":"lab","assets":"dist","bind":"127.0.0.1:8082","origin":"http://localhost:8082","origin":"http://other:8082"}"#;
        assert!(ServerConfig::parse(duplicate, Path::new(".")).is_err());
    }

    #[test]
    fn required_address_fields_and_file_bounds_are_enforced() {
        for field in ["storage_root", "lab_id", "assets", "bind", "origin"] {
            let mut json = settings();
            json.as_object_mut().unwrap().remove(field);
            assert!(
                ServerConfig::parse(&serde_json::to_vec(&json).unwrap(), Path::new(".")).is_err()
            );
        }
        for field in ["storage_root", "assets", "mcp_storage_root"] {
            let mut json = settings();
            json[field] = "".into();
            assert!(
                ServerConfig::parse(&serde_json::to_vec(&json).unwrap(), Path::new(".")).is_err()
            );
        }
        let mut json = settings();
        json["bind"] = "127.0.0.1:0".into();
        assert!(ServerConfig::parse(&serde_json::to_vec(&json).unwrap(), Path::new(".")).is_err());
        assert!(ServerConfig::parse(&vec![b' '; MAX_CONFIG_BYTES + 1], Path::new(".")).is_err());
    }
}

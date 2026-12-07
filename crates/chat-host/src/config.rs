use crate::provider::Provider;
use collagene_chat_protocol::{ConnectionInput, ConnectionKind, ConnectionSettings, Settings};
use serde::{Deserialize, Serialize};
use std::{io::Read, path::PathBuf};

pub const DEFAULT_ENDPOINT: &str = "https://openllm.scilifelab.se/api";
pub const DEFAULT_MODEL: &str = "Qwen3-235B-A22B";

// No Debug: saved connections own their provider credentials.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Connection {
    pub id: String,
    pub name: String,
    pub kind: ConnectionKind,
    pub endpoint: String,
    pub default_model: String,
    pub api_key: Option<String>,
    pub enabled: bool,
}
impl Connection {
    pub fn settings(&self) -> ConnectionSettings {
        ConnectionSettings {
            id: self.id.clone(),
            name: self.name.clone(),
            kind: self.kind,
            endpoint: self.endpoint.clone(),
            default_model: self.default_model.clone(),
            has_api_key: self.api_key.is_some(),
            enabled: self.enabled,
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        ConnectionInput {
            id: self.id.clone(),
            name: self.name.clone(),
            kind: self.kind,
            endpoint: self.endpoint.clone(),
            default_model: self.default_model.clone(),
            api_key: if self.kind == ConnectionKind::ChatGpt {
                None
            } else {
                self.api_key.clone()
            },
            clear_api_key: false,
            enabled: self.enabled,
        }
        .validate()
        .map_err(|_| "Invalid AI connection settings.".to_owned())?;
        if self.kind == ConnectionKind::ChatGpt
            && self.api_key.as_ref().is_some_and(|s| {
                s.is_empty() || s.len() > 16384 || s.chars().any(char::is_whitespace)
            })
        {
            return Err("Invalid ChatGPT credential.".into());
        }
        Provider::validate_endpoint(self.kind, &self.endpoint)?;
        Ok(())
    }
}
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Config {
    pub connections: Vec<Connection>,
    pub default_connection: Option<String>,
    pub enabled: bool,
}
impl Default for Config {
    fn default() -> Self {
        Self::scilifelab(DEFAULT_ENDPOINT.into(), DEFAULT_MODEL.into(), None, true)
    }
}
impl Config {
    /// Personal credentials must not grant an ordinary lab member new network reach.
    pub fn permits_personal_connection(&self, kind: ConnectionKind, endpoint: &str) -> bool {
        kind != ConnectionKind::OpenAiCompatible
            || self.connections.iter().any(|connection| {
                connection.enabled
                    && connection.kind == kind
                    && connection.endpoint.trim_end_matches('/') == endpoint.trim_end_matches('/')
            })
    }
    pub fn scilifelab(
        endpoint: String,
        model: String,
        api_key: Option<String>,
        enabled: bool,
    ) -> Self {
        Self {
            connections: vec![Connection {
                id: "scilifelab".into(),
                name: "SciLifeLab".into(),
                kind: ConnectionKind::SciLifeLab,
                endpoint,
                default_model: model,
                api_key,
                enabled: true,
            }],
            default_connection: Some("scilifelab".into()),
            enabled,
        }
    }
    pub fn from_environment() -> Result<Self, String> {
        let endpoint =
            std::env::var("SCILIFELAB_BASE_URL").unwrap_or_else(|_| DEFAULT_ENDPOINT.into());
        let model = std::env::var("SCILIFELAB_MODEL").unwrap_or_else(|_| DEFAULT_MODEL.into());
        let api_key = match std::env::var("SCILIFELAB_API_KEY") {
            Ok(value) if !value.trim().is_empty() => Some(value.trim().to_owned()),
            _ => match std::env::var_os("HOME") {
                Some(home) => {
                    let path = PathBuf::from(home).join("scilifelab_api.txt");
                    match std::fs::File::open(path) {
                        Ok(file) => {
                            let mut value = String::new();
                            file.take(8193)
                                .read_to_string(&mut value)
                                .map_err(|_| "Could not read the private AI key file.")?;
                            if value.len() > 8192 {
                                return Err("The AI key file exceeds its size limit.".into());
                            }
                            let value = value.trim();
                            if value.is_empty() {
                                None
                            } else {
                                Some(value.to_owned())
                            }
                        }
                        Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
                        Err(_) => return Err("Could not read the private AI key file.".into()),
                    }
                }
                None => None,
            },
        };
        let config = Self::scilifelab(endpoint, model, api_key, true);
        config.validate()?;
        Ok(config)
    }
    pub fn validate(&self) -> Result<(), String> {
        self.validate_roster(collagene_chat_protocol::MAX_CONNECTIONS)?;
        if self
            .connections
            .iter()
            .any(|connection| collagene_chat_protocol::reserved_connection_id(&connection.id))
        {
            return Err("AI connection ID uses a reserved namespace.".into());
        }
        Ok(())
    }
    pub(crate) fn validate_effective(&self) -> Result<(), String> {
        self.validate_roster(collagene_chat_protocol::MAX_EFFECTIVE_CONNECTIONS)
    }
    fn validate_roster(&self, maximum: usize) -> Result<(), String> {
        if self.connections.len() > maximum {
            return Err("Too many AI connections.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        for connection in &self.connections {
            connection.validate()?;
            if !ids.insert(&connection.id) {
                return Err("AI connection IDs must be unique.".into());
            }
        }
        if self
            .default_connection
            .as_ref()
            .is_some_and(|id| !ids.contains(id))
        {
            return Err("Choose an existing default AI connection.".into());
        }
        Ok(())
    }
    pub fn updated(
        &self,
        inputs: Vec<ConnectionInput>,
        default_connection: Option<String>,
        enabled: bool,
    ) -> Result<Self, String> {
        let mut connections = Vec::new();
        for input in inputs {
            if input.kind == ConnectionKind::ChatGpt {
                return Err("Use Continue with ChatGPT to connect this account.".into());
            }
            input
                .validate()
                .map_err(|_| "Invalid AI connection settings.".to_owned())?;
            let saved_key = if input.clear_api_key {
                None
            } else {
                self.connections
                    .iter()
                    .find(|saved| {
                        saved.id == input.id
                            && saved.endpoint == input.endpoint
                            && saved.kind == input.kind
                    })
                    .and_then(|saved| saved.api_key.clone())
            };
            connections.push(Connection {
                id: input.id,
                name: input.name,
                kind: input.kind,
                endpoint: input.endpoint,
                default_model: input.default_model,
                api_key: input.api_key.or(saved_key),
                enabled: input.enabled,
            });
        }
        let result = Self {
            connections,
            default_connection,
            enabled,
        };
        result.validate()?;
        Ok(result)
    }
    pub fn settings(&self) -> Settings {
        Settings {
            connections: self.connections.iter().map(Connection::settings).collect(),
            default_connection: self.default_connection.clone(),
            enabled: self.enabled,
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn input(connection: &Connection) -> ConnectionInput {
        ConnectionInput {
            id: connection.id.clone(),
            name: connection.name.clone(),
            kind: connection.kind,
            endpoint: connection.endpoint.clone(),
            default_model: connection.default_model.clone(),
            api_key: None,
            clear_api_key: false,
            enabled: true,
        }
    }
    #[test]
    fn keys_are_scoped_to_the_same_connection_and_can_be_cleared() {
        let config = Config::scilifelab(
            DEFAULT_ENDPOINT.into(),
            DEFAULT_MODEL.into(),
            Some("private-key".into()),
            true,
        );
        assert_eq!(
            config
                .updated(
                    vec![input(&config.connections[0])],
                    Some("scilifelab".into()),
                    true
                )
                .unwrap()
                .connections[0]
                .api_key
                .as_deref(),
            Some("private-key")
        );
        let mut changed = input(&config.connections[0]);
        changed.kind = ConnectionKind::OpenAiCompatible;
        changed.endpoint = "http://127.0.0.1:8080/v1".into();
        assert!(
            config
                .updated(vec![changed], None, true)
                .unwrap()
                .connections[0]
                .api_key
                .is_none()
        );
        let mut cleared = input(&config.connections[0]);
        cleared.clear_api_key = true;
        assert!(
            config
                .updated(vec![cleared], None, true)
                .unwrap()
                .connections[0]
                .api_key
                .is_none()
        );
        assert!(
            config
                .updated(vec![], None, true)
                .unwrap()
                .connections
                .is_empty()
        );
    }
}

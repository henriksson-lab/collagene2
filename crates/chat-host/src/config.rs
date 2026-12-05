use crate::provider::Provider;
use collagene_chat_protocol::Settings;
use serde::{Deserialize, Serialize};
use std::{io::Read, path::PathBuf};

pub const DEFAULT_ENDPOINT: &str = "https://openllm.scilifelab.se/api";
pub const DEFAULT_MODEL: &str = "Qwen3-235B-A22B";

// No Debug: this native configuration owns the provider credential.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Config {
    pub endpoint: String,
    pub model: String,
    pub api_key: Option<String>,
    pub enabled: bool,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            endpoint: DEFAULT_ENDPOINT.into(),
            model: DEFAULT_MODEL.into(),
            api_key: None,
            enabled: true,
        }
    }
}
impl Config {
    pub fn from_environment() -> Result<Self, String> {
        let mut config = Self::default();
        if let Ok(value) = std::env::var("SCILIFELAB_BASE_URL") {
            config.endpoint = value;
        }
        if let Ok(value) = std::env::var("SCILIFELAB_MODEL") {
            config.model = value;
        }
        config.api_key = match std::env::var("SCILIFELAB_API_KEY") {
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
        config.validate()?;
        Ok(config)
    }
    pub fn validate(&self) -> Result<(), String> {
        if self.endpoint.len() > 2048 || self.endpoint.trim() != self.endpoint {
            return Err("Invalid AI endpoint.".into());
        }
        Provider::validate_endpoint(&self.endpoint)?;
        if self.model.is_empty()
            || self.model.len() > 256
            || self.model.trim() != self.model
            || self.model.chars().any(char::is_control)
        {
            return Err("Enter a model ID of at most 256 characters.".into());
        }
        if self.api_key.as_ref().is_some_and(|key| {
            key.is_empty() || key.len() > 8192 || key.chars().any(char::is_whitespace)
        }) {
            return Err("The AI API key is empty or malformed.".into());
        }
        Ok(())
    }
    pub fn settings(&self) -> Settings {
        Settings {
            endpoint: self.endpoint.clone(),
            model: self.model.clone(),
            configured: self.api_key.is_some(),
            enabled: self.enabled,
        }
    }
}

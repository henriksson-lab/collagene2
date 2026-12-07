//! Public connection descriptions never contain saved provider credentials.
use super::*;

pub const MAX_CONNECTIONS: usize = 8;
pub const MAX_MODELS: usize = 128;
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ConnectionKind {
    SciLifeLab,
    OpenAiCompatible,
    OpenAi,
    Anthropic,
    ChatGpt,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectionSettings {
    #[serde(deserialize_with = "id_text")]
    pub id: String,
    #[serde(deserialize_with = "name_text")]
    pub name: String,
    pub kind: ConnectionKind,
    #[serde(deserialize_with = "endpoint_text")]
    pub endpoint: String,
    #[serde(deserialize_with = "model_text")]
    pub default_model: String,
    pub has_api_key: bool,
    pub enabled: bool,
}
// Deliberately no Debug: pending replacement credentials are private.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectionInput {
    #[serde(deserialize_with = "id_text")]
    pub id: String,
    #[serde(deserialize_with = "name_text")]
    pub name: String,
    pub kind: ConnectionKind,
    #[serde(deserialize_with = "endpoint_text")]
    pub endpoint: String,
    #[serde(deserialize_with = "model_text")]
    pub default_model: String,
    #[serde(deserialize_with = "key_text")]
    pub api_key: Option<String>,
    pub clear_api_key: bool,
    pub enabled: bool,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    #[serde(deserialize_with = "connection_rows")]
    pub connections: Vec<ConnectionSettings>,
    #[serde(deserialize_with = "optional_id_text")]
    pub default_connection: Option<String>,
    pub enabled: bool,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelChoice {
    #[serde(deserialize_with = "id_text")]
    pub connection_id: String,
    #[serde(deserialize_with = "model_text")]
    pub model: String,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectionModels {
    #[serde(deserialize_with = "id_text")]
    pub connection_id: String,
    #[serde(deserialize_with = "model_rows")]
    pub models: Vec<String>,
    #[serde(deserialize_with = "optional_message_text")]
    pub error: Option<String>,
}
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelCatalog {
    #[serde(deserialize_with = "catalog_rows")]
    pub connections: Vec<ConnectionModels>,
}
pub fn valid_id(value: &str) -> bool {
    !value.is_empty()
        && value.len() <= 64
        && value
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'-' | b'_'))
}
pub fn valid_model(value: &str) -> bool {
    !value.is_empty()
        && value.len() <= 256
        && value.trim() == value
        && !value.chars().any(char::is_control)
}
impl ModelChoice {
    pub fn validate(&self) -> Result<(), Error> {
        if valid_id(&self.connection_id) && valid_model(&self.model) {
            Ok(())
        } else {
            Err(Error::Invalid)
        }
    }
}
impl ConnectionInput {
    pub fn validate(&self) -> Result<(), Error> {
        if !valid_id(&self.id)
            || self.name.trim().is_empty()
            || self.name.len() > 128
            || self.name.chars().any(char::is_control)
            || self.endpoint.len() > 2048
            || self.endpoint.trim() != self.endpoint
            || (!self.default_model.is_empty() && !valid_model(&self.default_model))
            || self.api_key.as_ref().is_some_and(|key| {
                key.is_empty() || key.len() > 8192 || key.chars().any(char::is_whitespace)
            })
            || (self.clear_api_key && self.api_key.is_some())
        {
            return Err(Error::Invalid);
        }
        Ok(())
    }
}
pub(crate) fn validate_connections(
    connections: &[ConnectionInput],
    default: &Option<String>,
) -> Result<(), Error> {
    if connections.len() > MAX_CONNECTIONS {
        return Err(Error::TooLarge);
    }
    let mut ids = std::collections::BTreeSet::new();
    for connection in connections {
        connection.validate()?;
        if !ids.insert(&connection.id) {
            return Err(Error::Invalid);
        }
    }
    if default
        .as_ref()
        .is_some_and(|id| !valid_id(id) || !ids.contains(id))
    {
        return Err(Error::Invalid);
    }
    Ok(())
}
impl Settings {
    pub(crate) fn validate(&self) -> Result<(), Error> {
        let connections = self
            .connections
            .iter()
            .map(|c| ConnectionInput {
                id: c.id.clone(),
                name: c.name.clone(),
                kind: c.kind,
                endpoint: c.endpoint.clone(),
                default_model: c.default_model.clone(),
                api_key: None,
                clear_api_key: false,
                enabled: c.enabled,
            })
            .collect::<Vec<_>>();
        validate_connections(&connections, &self.default_connection)
    }
}
impl ModelCatalog {
    pub(crate) fn validate(&self) -> Result<(), Error> {
        if self.connections.len() > MAX_CONNECTIONS {
            return Err(Error::TooLarge);
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut count = 0;
        for connection in &self.connections {
            if !valid_id(&connection.connection_id)
                || !ids.insert(&connection.connection_id)
                || connection
                    .error
                    .as_ref()
                    .is_some_and(|e| e.len() > MAX_MESSAGE_BYTES)
            {
                return Err(Error::Invalid);
            }
            let mut models = std::collections::BTreeSet::new();
            for model in &connection.models {
                if !valid_model(model) || !models.insert(model) {
                    return Err(Error::Invalid);
                }
            }
            count += connection.models.len();
        }
        if count > MAX_MODELS {
            Err(Error::TooLarge)
        } else {
            Ok(())
        }
    }
}
pub(crate) fn id_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 64>(d)
}
fn name_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 128>(d)
}
pub(crate) fn optional_id_text<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Option<String>, D::Error> {
    #[derive(Deserialize)]
    struct Id(#[serde(deserialize_with = "id_text")] String);
    Ok(Option::<Id>::deserialize(d)?.map(|v| v.0))
}
fn optional_message_text<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Option<String>, D::Error> {
    #[derive(Deserialize)]
    struct Text(#[serde(deserialize_with = "message_text")] String);
    Ok(Option::<Text>::deserialize(d)?.map(|v| v.0))
}
fn connection_rows<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Vec<ConnectionSettings>, D::Error> {
    bounded_rows::<D, ConnectionSettings, MAX_CONNECTIONS>(d)
}
pub(crate) fn input_rows<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Vec<ConnectionInput>, D::Error> {
    bounded_rows::<D, ConnectionInput, MAX_CONNECTIONS>(d)
}
fn catalog_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<ConnectionModels>, D::Error> {
    bounded_rows::<D, ConnectionModels, MAX_CONNECTIONS>(d)
}
fn model_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<String>, D::Error> {
    #[derive(Deserialize)]
    struct Model(#[serde(deserialize_with = "model_text")] String);
    Ok(bounded_rows::<D, Model, MAX_MODELS>(d)?
        .into_iter()
        .map(|v| v.0)
        .collect())
}

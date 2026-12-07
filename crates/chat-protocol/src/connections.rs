//! Public connection descriptions never contain saved provider credentials.
use super::*;

/// Editable connections per lab or personal API settings.
pub const MAX_CONNECTIONS: usize = 8;
pub const MAX_CHATGPT_ACCOUNTS: usize = 8;
/// One effective roster combines lab, personal API, and ChatGPT registrations.
pub const MAX_EFFECTIVE_CONNECTIONS: usize = 2 * MAX_CONNECTIONS + MAX_CHATGPT_ACCOUNTS;
pub const MAX_PERSONAL_ID_BYTES: usize = 48;
pub const MAX_MODELS: usize = 128;
pub const MAX_CATALOG_MODELS: usize = MAX_EFFECTIVE_CONNECTIONS * MAX_MODELS;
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
/// Reserved namespaces are created only by the native effective-roster owner.
pub fn reserved_connection_id(value: &str) -> bool {
    value.starts_with("personal-") || value.starts_with("chatgpt-")
}
pub fn personal_connection_id(local: &str) -> Option<String> {
    (valid_id(local) && local.len() <= MAX_PERSONAL_ID_BYTES).then(|| format!("personal-{local}"))
}
pub fn personal_local_id(effective: &str) -> Option<&str> {
    effective
        .strip_prefix("personal-")
        .filter(|local| valid_id(local) && local.len() <= MAX_PERSONAL_ID_BYTES)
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
    validate_roster(connections, default, MAX_CONNECTIONS)
}
fn validate_roster(
    connections: &[ConnectionInput],
    default: &Option<String>,
    maximum: usize,
) -> Result<(), Error> {
    if connections.len() > maximum {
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
        validate_roster(
            &connections,
            &self.default_connection,
            MAX_EFFECTIVE_CONNECTIONS,
        )
    }
}
impl ModelCatalog {
    pub(crate) fn validate(&self) -> Result<(), Error> {
        if self.connections.len() > MAX_EFFECTIVE_CONNECTIONS {
            return Err(Error::TooLarge);
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut count = 0;
        for connection in &self.connections {
            if connection.models.len() > MAX_MODELS {
                return Err(Error::TooLarge);
            }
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
        if count > MAX_CATALOG_MODELS {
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
    bounded_rows::<D, ConnectionSettings, MAX_EFFECTIVE_CONNECTIONS>(d)
}
pub(crate) fn input_rows<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<Vec<ConnectionInput>, D::Error> {
    bounded_rows::<D, ConnectionInput, MAX_CONNECTIONS>(d)
}
fn catalog_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<ConnectionModels>, D::Error> {
    bounded_rows::<D, ConnectionModels, MAX_EFFECTIVE_CONNECTIONS>(d)
}
fn model_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<String>, D::Error> {
    #[derive(Deserialize)]
    struct Model(#[serde(deserialize_with = "model_text")] String);
    Ok(bounded_rows::<D, Model, MAX_MODELS>(d)?
        .into_iter()
        .map(|v| v.0)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn editable_and_effective_rosters_have_distinct_wire_bounds() {
        let connections = (0..MAX_EFFECTIVE_CONNECTIONS)
            .map(|index| ConnectionSettings {
                id: format!("connection-{index}"),
                name: format!("Connection {index}"),
                kind: ConnectionKind::OpenAiCompatible,
                endpoint: "http://127.0.0.1:8000/v1".into(),
                default_model: "local-model".into(),
                has_api_key: false,
                enabled: true,
            })
            .collect::<Vec<_>>();
        let settings = Settings {
            connections: connections.clone(),
            default_connection: Some(connections[0].id.clone()),
            enabled: true,
        };
        let response = Response::Settings(settings);
        assert_eq!(
            decode_response(&encode_response(&response).unwrap()).unwrap(),
            response
        );
        let mut too_many = connections;
        let mut extra = too_many[0].clone();
        extra.id = "extra".into();
        too_many.push(extra);
        assert!(
            encode_response(&Response::Settings(Settings {
                connections: too_many,
                default_connection: None,
                enabled: true,
            }))
            .is_err()
        );

        let catalog = ModelCatalog {
            connections: (0..MAX_EFFECTIVE_CONNECTIONS)
                .map(|index| ConnectionModels {
                    connection_id: format!("connection-{index}"),
                    models: (0..MAX_MODELS)
                        .map(|model| format!("model-{model}"))
                        .collect(),
                    error: None,
                })
                .collect(),
        };
        let response = Response::Models(catalog);
        assert_eq!(
            decode_response(&encode_response(&response).unwrap()).unwrap(),
            response
        );
        assert_eq!(
            personal_connection_id("own").as_deref(),
            Some("personal-own")
        );
        assert_eq!(personal_local_id("personal-own"), Some("own"));
        assert_eq!(personal_local_id("chatgpt-own"), None);
        assert!(personal_connection_id(&"x".repeat(MAX_PERSONAL_ID_BYTES + 1)).is_none());
        let remove = Request::RemoveChatGpt {
            account: "chatgpt-account".into(),
        };
        assert!(
            matches!(decode_request(&encode_request(&remove).unwrap()).unwrap(), Request::RemoveChatGpt { account } if account == "chatgpt-account")
        );
    }
}

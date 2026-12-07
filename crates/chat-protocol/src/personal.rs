use super::*;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ChatGptAccount {
    #[serde(deserialize_with = "connections::id_text")]
    pub id: String,
    #[serde(deserialize_with = "model_text")]
    pub label: String,
    pub connected: bool,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PersonalSettings {
    pub connections: Settings,
    #[serde(deserialize_with = "accounts")]
    pub accounts: Vec<ChatGptAccount>,
    pub local_sign_in: bool,
    pub notice: Option<String>,
}
fn accounts<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<ChatGptAccount>, D::Error> {
    bounded_rows::<D, ChatGptAccount, MAX_CHATGPT_ACCOUNTS>(d)
}

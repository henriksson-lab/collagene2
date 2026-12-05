//! Native SciLifeLab HTTP boundary. Credentials never enter the browser or model context.
use reqwest::{
    Client, Url,
    header::{AUTHORIZATION, HeaderMap, HeaderValue},
};
use serde_json::{Value, json};
use std::time::Duration;

const MAX_RESPONSE: usize = 2 * 1024 * 1024;

pub struct Provider {
    http: Client,
    base: String,
    pub model: String,
    max_tokens: u32,
}
impl Provider {
    pub fn from_environment(model: String, max_tokens: u32) -> Result<Self, String> {
        let config = crate::Config::from_environment()?;
        let key = config
            .api_key
            .ok_or("Configure SCILIFELAB_API_KEY or the existing private key file.")?;
        Self::new(config.endpoint, model, key, max_tokens)
    }
    pub fn validate_endpoint(base: &str) -> Result<(), String> {
        let url = Url::parse(base).map_err(|_| "Invalid SciLifeLab endpoint")?;
        if url.scheme() != "https"
            || !matches!(
                url.host_str(),
                Some("openllm.scilifelab.se" | "open-llm.scilifelab.se")
            )
            || url.port_or_known_default() != Some(443)
            || !url.username().is_empty()
            || url.password().is_some()
            || url.query().is_some()
            || url.fragment().is_some()
            || url.path().trim_end_matches('/') != "/api"
        {
            return Err("Use the HTTPS SciLifeLab /api endpoint.".into());
        }
        Ok(())
    }
    pub fn new(base: String, model: String, key: String, max_tokens: u32) -> Result<Self, String> {
        Self::validate_endpoint(&base)?;
        if key.is_empty() || key.len() > 8192 || key.chars().any(char::is_whitespace) {
            return Err("The API key is empty or malformed.".into());
        }
        let mut authorization = HeaderValue::from_str(&format!("Bearer {key}"))
            .map_err(|_| "The API key is malformed.")?;
        authorization.set_sensitive(true);
        let mut headers = HeaderMap::new();
        headers.insert(AUTHORIZATION, authorization);
        let http = Client::builder()
            .default_headers(headers)
            .https_only(true)
            .redirect(reqwest::redirect::Policy::none())
            .timeout(Duration::from_secs(90))
            .build()
            .map_err(|_| "Could not initialize the AI connection.")?;
        Ok(Self {
            http,
            base: base.trim_end_matches('/').into(),
            model,
            max_tokens,
        })
    }
    pub fn configuration(&self) -> Value {
        json!({"endpoint":self.base,"model":self.model,"temperature":0.0,"max_tokens":self.max_tokens,"timeout_seconds":90})
    }
    async fn decode(&self, mut response: reqwest::Response) -> Result<Value, String> {
        if !response.status().is_success() {
            let message = match response.status().as_u16() {
                401 | 403 => "The AI provider rejected the API key. Check Settings → AI.",
                429 => "The AI service is busy. Try again shortly.",
                400 | 404 | 422 => {
                    "The AI service could not accept this request. Check the model in Settings → AI."
                }
                300..=399 => "The AI endpoint redirected the request. Check Settings → AI.",
                _ => "The AI service is unavailable. Try again shortly.",
            };
            return Err(message.into());
        }
        if response
            .content_length()
            .is_some_and(|size| size > MAX_RESPONSE as u64)
        {
            return Err("The AI response was too large. Try a more focused question.".into());
        }
        let mut bytes = Vec::new();
        while let Some(chunk) = response
            .chunk()
            .await
            .map_err(|_| "Could not reach the AI service.")?
        {
            if bytes.len().saturating_add(chunk.len()) > MAX_RESPONSE {
                return Err("The AI response was too large. Try a more focused question.".into());
            }
            bytes.extend_from_slice(&chunk);
        }
        serde_json::from_slice(&bytes)
            .map_err(|_| "The AI service returned an unreadable response. Try again.".into())
    }
    pub async fn models(&self) -> Result<Value, String> {
        let response = self
            .http
            .get(format!("{}/models", self.base))
            .send()
            .await
            .map_err(|_| "Could not reach the AI service.")?;
        let value = self.decode(response).await?;
        Ok(
            json!({"models":value["data"].as_array().into_iter().flatten().filter_map(|row|row["id"].as_str()).collect::<Vec<_>>()}),
        )
    }
    pub async fn chat(&self, messages: &[Value], tools: &[Value]) -> Result<Value, String> {
        let tools: Vec<_> = tools.iter().map(|tool| json!({
            "type":"function", "function": {
                "name":tool["name"],"description":tool["description"],"parameters":tool["inputSchema"]
            }
        })).collect();
        let request = json!({"model":self.model,"messages":messages,"tools":tools,
            "tool_choice":"auto","temperature":0.0,"max_tokens":self.max_tokens,"stream":false});
        if serde_json::to_vec(&request)
            .map_err(|_| "Could not prepare the AI request.")?
            .len()
            > 512 * 1024
        {
            return Err("The AI request exceeds its context budget.".into());
        }
        let response = self
            .http
            .post(format!("{}/chat/completions", self.base))
            .json(&request)
            .send()
            .await
            .map_err(|_| "Could not reach the AI service.")?;
        self.decode(response).await
    }
}

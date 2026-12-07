//! Native OpenAI-compatible HTTP boundary. Credentials stay scoped to one connection.
use crate::{Connection, TraceEvent, TraceObserver};
use collagene_chat_protocol::ConnectionKind;
use reqwest::{
    Client, Url,
    header::{AUTHORIZATION, HeaderMap, HeaderValue},
};
use serde_json::{Value, json};
use std::{
    sync::atomic::{AtomicBool, AtomicU64, Ordering},
    time::Duration,
};

mod anthropic;
mod responses;

const MAX_RESPONSE: usize = 2 * 1024 * 1024;

pub struct Provider {
    http: Client,
    kind: ConnectionKind,
    base: String,
    pub model: String,
    max_tokens: u32,
    on_trace: Option<TraceObserver>,
    next_call: AtomicU64,
    secrets: Vec<String>,
    validity: crate::validity::Validity,
    authorization_rejected: AtomicBool,
}
impl Provider {
    pub fn from_environment(model: String, max_tokens: u32) -> Result<Self, String> {
        let config = crate::Config::from_environment()?;
        let connection = config
            .connections
            .iter()
            .find(|c| Some(&c.id) == config.default_connection.as_ref())
            .ok_or("No default AI connection is configured.")?;
        Self::new(connection, model, max_tokens)
    }
    pub fn validate_endpoint(kind: ConnectionKind, base: &str) -> Result<(), String> {
        let url = Url::parse(base).map_err(|_| "Invalid AI endpoint.")?;
        if !matches!(url.scheme(), "https" | "http")
            || url.host_str().is_none()
            || !url.username().is_empty()
            || url.password().is_some()
            || url.query().is_some()
            || url.fragment().is_some()
        {
            return Err("Enter an HTTP or HTTPS API URL without credentials or a query.".into());
        }
        if matches!(
            kind,
            ConnectionKind::OpenAi | ConnectionKind::ChatGpt | ConnectionKind::Anthropic
        ) {
            let expected = if kind == ConnectionKind::Anthropic {
                "https://api.anthropic.com/v1"
            } else {
                "https://api.openai.com/v1"
            };
            if base.trim_end_matches('/') != expected {
                return Err("Use the official provider API endpoint.".into());
            }
        } else if kind == ConnectionKind::SciLifeLab {
            if url.scheme() != "https"
                || !matches!(
                    url.host_str(),
                    Some("openllm.scilifelab.se" | "open-llm.scilifelab.se")
                )
                || url.port_or_known_default() != Some(443)
                || url.path().trim_end_matches('/') != "/api"
            {
                return Err("Use the HTTPS SciLifeLab /api endpoint.".into());
            }
        } else if url.scheme() == "http" {
            let host = url.host_str().unwrap_or("").trim_matches(['[', ']']);
            let private = match host.parse::<std::net::IpAddr>() {
                Ok(std::net::IpAddr::V4(ip)) => ip.is_loopback() || ip.is_private(),
                Ok(std::net::IpAddr::V6(ip)) => ip.is_loopback() || ip.is_unique_local(),
                Err(_) => {
                    host == "localhost"
                        || host.ends_with(".localhost")
                        || host.ends_with(".local")
                        || (!host.contains('.') && !host.is_empty())
                }
            };
            if !private {
                return Err("Use HTTPS for remote AI servers, or HTTP on localhost or a private network address.".into());
            }
        }
        Ok(())
    }
    pub fn new(connection: &Connection, model: String, max_tokens: u32) -> Result<Self, String> {
        connection.validate()?;
        if connection.kind != ConnectionKind::OpenAiCompatible && connection.api_key.is_none() {
            return Err(if connection.kind == ConnectionKind::ChatGpt {
                "Sign in to ChatGPT again."
            } else {
                "Enter this provider’s API key in AI settings."
            }
            .into());
        }
        let headers = connection_headers(connection)?;
        let builder = Client::builder()
            .default_headers(headers)
            .https_only(connection.endpoint.starts_with("https://"))
            .redirect(reqwest::redirect::Policy::none())
            .timeout(Duration::from_secs(90));
        // Local/LAN HTTP inference must not leave the local network via an
        // inherited environment proxy, including when a local API key is used.
        let builder = if connection.endpoint.starts_with("http://") {
            builder.no_proxy()
        } else {
            builder
        };
        let http = builder
            .build()
            .map_err(|_| "Could not initialize the AI connection.")?;
        Ok(Self {
            http,
            kind: connection.kind,
            base: connection.endpoint.trim_end_matches('/').into(),
            model,
            max_tokens,
            on_trace: None,
            next_call: AtomicU64::new(0),
            secrets: connection.api_key.iter().cloned().collect(),
            validity: crate::validity::Validity::default(),
            authorization_rejected: AtomicBool::new(false),
        })
    }
    pub(crate) fn with_validity(mut self, validity: crate::validity::Validity) -> Self {
        self.validity = validity;
        self
    }
    pub(crate) fn current(&self) -> Result<(), String> {
        self.validity.current()?;
        if self.authorization_rejected.load(Ordering::SeqCst) {
            return Err("The AI provider rejected the API key. Check Settings → AI.".into());
        }
        Ok(())
    }
    pub fn configuration(&self) -> Value {
        json!({"endpoint":self.base,"model":self.model,"temperature":0.0,"max_tokens":self.max_tokens,"timeout_seconds":90})
    }
    pub fn with_trace(mut self, on_trace: TraceObserver) -> Self {
        self.on_trace = Some(on_trace);
        self
    }
    fn trace(&self, kind: &str, mut payload: Value) {
        redact(&mut payload, &self.secrets);
        if let Some(observer) = &self.on_trace {
            observer(TraceEvent::new(kind, payload));
        }
    }
    async fn decode(
        &self,
        mut response: reqwest::Response,
        call_id: Option<u64>,
    ) -> Result<Value, String> {
        let status = response.status();
        if matches!(status.as_u16(), 401 | 403) {
            self.authorization_rejected.store(true, Ordering::SeqCst);
        }
        if response
            .content_length()
            .is_some_and(|size| size > MAX_RESPONSE as u64)
        {
            if let Some(call_id) = call_id {
                self.trace("wire_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response exceeds its byte limit.","limit":MAX_RESPONSE}));
            }
            return Err("The AI response was too large. Try a more focused question.".into());
        }
        let mut bytes = Vec::new();
        loop {
            let chunk = match response.chunk().await {
                Ok(Some(chunk)) => chunk,
                Ok(None) => break,
                Err(error) => {
                    if let Some(call_id) = call_id {
                        self.trace("wire_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"Interrupted AI response body.","timeout":error.is_timeout(),"body_complete":false,"raw_body":String::from_utf8_lossy(&bytes)}));
                    }
                    return Err("Could not read the AI response.".into());
                }
            };
            if bytes.len().saturating_add(chunk.len()) > MAX_RESPONSE {
                if let Some(call_id) = call_id {
                    self.trace("wire_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response exceeds its byte limit.","limit":MAX_RESPONSE,"body_complete":false,"raw_body":String::from_utf8_lossy(&bytes)}));
                }
                return Err("The AI response was too large. Try a more focused question.".into());
            }
            bytes.extend_from_slice(&chunk);
        }
        let parsed = serde_json::from_slice::<Value>(&bytes);
        if let Some(call_id) = call_id {
            match &parsed {
                Ok(value)=>self.trace("wire_response",json!({"call_id":call_id,"response":value})),
                Err(_)=>self.trace("wire_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response is not valid JSON.","body_complete":true,"raw_body":String::from_utf8_lossy(&bytes)})),
            }
        }
        if !status.is_success() {
            let message = match status.as_u16() {
                401 | 403 => "The AI provider rejected the API key. Check Settings → AI.",
                429 => "The AI service is busy. Try again shortly.",
                400 | 404 | 422 => {
                    "The AI service could not accept this request. Check the model in Settings → AI."
                }
                300..=399 => "The AI endpoint redirected the request. Check Settings → AI.",
                _ => "The AI service is unavailable. Try again shortly.",
            };
            if let Some(call_id) = call_id {
                self.trace(
                    "wire_error",
                    json!({"call_id":call_id,"status":status.as_u16(),"message":message}),
                );
            }
            return Err(message.into());
        }
        parsed.map_err(|_| "The AI service returned an unreadable response. Try again.".into())
    }
    pub async fn models(&self) -> Result<Vec<String>, String> {
        self.current()?;
        let mut request = self.http.get(format!("{}/models", self.base));
        if self.kind == ConnectionKind::Anthropic {
            request = request.query(&[("limit", 128)]);
        }
        let response = request
            .timeout(Duration::from_secs(8))
            .send()
            .await
            .map_err(|_| "Could not load models from this connection.")?;
        let value = self.decode(response, None).await?;
        self.current()?;
        if self.kind == ConnectionKind::ChatGpt {
            return responses::model_ids(&value);
        }
        if self.kind == ConnectionKind::OpenAi {
            let mut rows = value["data"]
                .as_array()
                .ok_or("OpenAI returned an invalid model list.")?
                .iter()
                .filter(|row| {
                    let id = row["id"].as_str().unwrap_or("");
                    (id.starts_with("gpt-")
                        || id.starts_with("chatgpt-")
                        || id.starts_with("o1")
                        || id.starts_with("o3")
                        || id.starts_with("o4"))
                        && !["audio", "realtime", "image", "transcribe", "tts"]
                            .iter()
                            .any(|part| id.contains(part))
                })
                .cloned()
                .collect::<Vec<_>>();
            rows.sort_by_key(|row| std::cmp::Reverse(row["created"].as_u64().unwrap_or(0)));
            rows.truncate(collagene_chat_protocol::MAX_MODELS);
            return Self::model_ids(&json!({"data":rows}));
        }
        Self::model_ids(&value)
    }
    fn model_ids(value: &Value) -> Result<Vec<String>, String> {
        let rows = value["data"]
            .as_array()
            .ok_or("The AI server returned an invalid model list.")?;
        if rows.len() > collagene_chat_protocol::MAX_MODELS {
            return Err("The AI server advertised too many models.".into());
        }
        let mut models = std::collections::BTreeSet::new();
        for row in rows {
            let id = row["id"]
                .as_str()
                .filter(|id| collagene_chat_protocol::valid_model(id))
                .ok_or("The AI server returned an invalid model ID.")?;
            models.insert(id.to_owned());
        }
        Ok(models.into_iter().collect())
    }
    pub async fn test_tools(&self) -> Result<bool, String> {
        let marker = "collagene-connection-check";
        let tools = vec![
            json!({"name":"collagene_connection_check","description":"Check the Collagene tool connection.","inputSchema":{"type":"object","properties":{"marker":{"type":"string"}},"required":["marker"],"additionalProperties":false}}),
        ];
        let mut messages = vec![
            json!({"role":"user","content":format!("Call collagene_connection_check with marker {marker}. After the result, reply with that marker only.")}),
        ];
        let response = self.chat(&messages, &tools).await?;
        let assistant = &response["message"];
        let Some(calls) = assistant["tool_calls"].as_array() else {
            return Ok(false);
        };
        if calls.len() != 1 {
            return Ok(false);
        }
        let call = &calls[0];
        let args = call["function"]["arguments"]
            .as_str()
            .and_then(|v| serde_json::from_str::<Value>(v).ok());
        if call["function"]["name"].as_str() != Some("collagene_connection_check")
            || args.as_ref().and_then(|v| v["marker"].as_str()) != Some(marker)
        {
            return Ok(false);
        }
        let id = call["id"]
            .as_str()
            .filter(|id| !id.is_empty())
            .ok_or("The AI server returned an invalid tool call.")?;
        messages.push(assistant.clone());
        messages.push(json!({"role":"tool","tool_call_id":id,"content":marker}));
        let response = self.chat(&messages, &[]).await?;
        Ok(response["message"]["content"]
            .as_str()
            .is_some_and(|text| text.contains(marker)))
    }
    pub async fn chat(&self, messages: &[Value], tools: &[Value]) -> Result<Value, String> {
        self.current()?;
        let call_id = self.next_call.fetch_add(1, Ordering::Relaxed) + 1;
        let request = json!({"model":self.model,"messages":messages.iter().map(transcript_message).collect::<Vec<_>>(),"tools":tools.iter().map(|tool|json!({"type":"function","function":{"name":tool["name"],"description":tool["description"],"parameters":tool["inputSchema"]}})).collect::<Vec<_>>()});
        self.trace(
            "provider_request",
            json!({"format":1,"call_id":call_id,"endpoint":self.base,"request":request}),
        );
        let result = self
            .chat_inner(messages, tools, call_id)
            .await
            .and_then(|response| {
                self.current()?;
                Ok(response)
            });
        match &result {
            Ok(response) => {
                let mut recorded = response.clone();
                recorded["message"] = transcript_message(&response["message"]);
                self.trace(
                    "provider_response",
                    json!({"format":1,"call_id":call_id,"response":recorded}),
                );
            }
            Err(message) => self.trace(
                "provider_error",
                json!({"call_id":call_id,"message":message}),
            ),
        }
        result
    }
    async fn chat_inner(
        &self,
        messages: &[Value],
        tools: &[Value],
        call_id: u64,
    ) -> Result<Value, String> {
        if matches!(self.kind, ConnectionKind::OpenAi | ConnectionKind::ChatGpt) {
            return self.responses(messages, tools, call_id).await;
        }
        if self.kind == ConnectionKind::Anthropic {
            return self.anthropic(messages, tools, call_id).await;
        }
        let tools: Vec<_> = tools.iter().map(|tool| json!({
            "type":"function", "function": {
                "name":tool["name"],"description":tool["description"],"parameters":tool["inputSchema"]
            }
        })).collect();
        let mut request = json!({"model":self.model,"messages":messages,"temperature":0.0,"max_tokens":self.max_tokens,"stream":false});
        if !tools.is_empty() {
            request["tools"] = json!(tools);
            request["tool_choice"] = json!("auto");
        }
        if serde_json::to_vec(&request)
            .map_err(|_| "Could not prepare the AI request.")?
            .len()
            > 512 * 1024
        {
            return Err("The AI request exceeds its context budget.".into());
        }
        self.trace(
            "wire_request",
            json!({"call_id":call_id,"endpoint":self.base,"request":request}),
        );
        let response = match self
            .http
            .post(format!("{}/chat/completions", self.base))
            .json(&request)
            .send()
            .await
        {
            Ok(response) => response,
            Err(error) => {
                self.trace("wire_error",json!({"call_id":call_id,"message":"Could not reach the AI service.","timeout":error.is_timeout(),"connection_error":error.is_connect()}));
                return Err("Could not reach the AI service.".into());
            }
        };
        let value = self.decode(response, Some(call_id)).await?;
        value["choices"]
            .as_array()
            .and_then(|rows| rows.first())
            .cloned()
            .ok_or_else(|| "The AI service returned no answer.".into())
    }
}

fn transcript_message(message: &Value) -> Value {
    let mut result = serde_json::Map::new();
    for key in ["role", "content", "tool_calls", "tool_call_id", "name"] {
        if let Some(value) = message.get(key) {
            if key == "tool_calls"
                && (value.is_null() || value.as_array().is_some_and(Vec::is_empty))
            {
                continue;
            }
            result.insert(key.into(), value.clone());
        }
    }
    Value::Object(result)
}

fn connection_headers(connection: &Connection) -> Result<HeaderMap, String> {
    let mut headers = HeaderMap::new();
    if let Some(key) = &connection.api_key {
        let mut authorization = HeaderValue::from_str(&format!("Bearer {key}"))
            .map_err(|_| "The API key is malformed.")?;
        authorization.set_sensitive(true);
        if connection.kind == ConnectionKind::Anthropic {
            let mut key = HeaderValue::from_str(key).map_err(|_| "The API key is malformed.")?;
            key.set_sensitive(true);
            headers.insert("x-api-key", key);
            headers.insert("anthropic-version", HeaderValue::from_static("2023-06-01"));
        } else {
            headers.insert(AUTHORIZATION, authorization);
        }
    }
    Ok(headers)
}

fn redact(value: &mut Value, secrets: &[String]) {
    match value {
        Value::String(text) => {
            for secret in secrets {
                if !secret.is_empty() {
                    *text = text.replace(secret, "[redacted]");
                }
            }
        }
        Value::Array(rows) => {
            for row in rows {
                redact(row, secrets)
            }
        }
        Value::Object(fields) => {
            for value in fields.values_mut() {
                redact(value, secrets)
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn trace_scrubs_credentials_and_retired_accounts_stop_calls() {
        let mut value = serde_json::json!({"error":{"message":"invalid secret-token"},"raw_body":"secret-token"});
        super::redact(&mut value, &["secret-token".into()]);
        assert!(!value.to_string().contains("secret-token"));
        let connection = crate::Connection {
            id: "openai".into(),
            name: "OpenAI".into(),
            kind: collagene_chat_protocol::ConnectionKind::OpenAi,
            endpoint: "https://api.openai.com/v1".into(),
            default_model: String::new(),
            api_key: Some("secret-token".into()),
            enabled: true,
        };
        let revision = std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0));
        let provider = super::Provider::new(&connection, "test".into(), 256)
            .unwrap()
            .with_validity(crate::validity::Validity::default().with_revision(revision.clone(), 0));
        assert!(provider.current().is_ok());
        revision.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        assert!(provider.current().is_err());
        assert!(
            super::Provider::validate_endpoint(connection.kind, "https://evil.example/v1").is_err()
        );
    }
    use super::*;
    #[test]
    fn empty_model_lists_are_valid_and_malformed_ids_are_rejected() {
        assert_eq!(
            Provider::model_ids(&json!({"data":[]})).unwrap(),
            Vec::<String>::new()
        );
        assert!(Provider::model_ids(&json!({"data":[{"id":"bad\nmodel"}]})).is_err());
        assert!(Provider::model_ids(&json!({})).is_err());
    }
    #[test]
    fn endpoint_types_separate_scilifelab_credentials_from_local_servers() {
        assert!(
            Provider::validate_endpoint(ConnectionKind::SciLifeLab, "http://127.0.0.1:8000/v1")
                .is_err()
        );
        assert!(
            Provider::validate_endpoint(
                ConnectionKind::OpenAiCompatible,
                "http://127.0.0.1:8000/v1"
            )
            .is_ok()
        );
        assert!(
            Provider::validate_endpoint(
                ConnectionKind::OpenAiCompatible,
                "http://10.2.3.4:8000/v1"
            )
            .is_ok()
        );
        assert!(
            Provider::validate_endpoint(
                ConnectionKind::OpenAiCompatible,
                "http://169.254.169.254/latest"
            )
            .is_err()
        );
        assert!(
            Provider::validate_endpoint(
                ConnectionKind::OpenAiCompatible,
                "https://example.org/v1?secret=yes"
            )
            .is_err()
        );
    }
    #[tokio::test]
    async fn authorization_status_revokes_delivery_even_with_an_unreadable_body() {
        use std::{
            io::{Read, Write},
            net::TcpListener,
        };
        for status in [401, 403] {
            let server = TcpListener::bind("127.0.0.1:0").unwrap();
            let endpoint = format!("http://{}/v1", server.local_addr().unwrap());
            let worker = std::thread::spawn(move || {
                let (mut socket, _) = server.accept().unwrap();
                socket
                    .set_read_timeout(Some(Duration::from_secs(5)))
                    .unwrap();
                let mut bytes = [0; 4096];
                assert!(socket.read(&mut bytes).unwrap() > 0);
                write!(
                    socket,
                    "HTTP/1.1 {status} Denied\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                    MAX_RESPONSE + 1
                )
                .unwrap();
            });
            let connection = Connection {
                id: "local".into(),
                name: "Local".into(),
                kind: ConnectionKind::OpenAiCompatible,
                endpoint: endpoint.clone(),
                default_model: String::new(),
                api_key: None,
                enabled: true,
            };
            let provider = Provider::new(&connection, "test".into(), 256).unwrap();
            let response = provider.http.get(endpoint).send().await.unwrap();
            assert!(provider.decode(response, None).await.is_err());
            assert!(provider.current().is_err());
            assert!(provider.chat(&[], &[]).await.is_err());
            worker.join().unwrap();
        }
    }

    #[tokio::test]
    async fn local_discovery_and_tool_roundtrip_work_without_an_api_key() {
        use std::{
            io::{Read, Write},
            net::TcpListener,
        };
        let server = TcpListener::bind("127.0.0.1:0").unwrap();
        let endpoint = format!("http://{}/v1", server.local_addr().unwrap());
        let worker = std::thread::spawn(move || {
            let responses = [
                json!({"data":[{"id":"local-test"}]}),
                json!({"choices":[{"message":{"role":"assistant","content":null,"tool_calls":[{"id":"check-1","type":"function","function":{"name":"collagene_connection_check","arguments":"{\"marker\":\"collagene-connection-check\"}"}}]}}]}),
                json!({"choices":[{"message":{"role":"assistant","content":"collagene-connection-check"}}]}),
            ];
            let mut observed_requests = Vec::new();
            for (index, response) in responses.into_iter().enumerate() {
                let (mut socket, _) = server.accept().unwrap();
                socket
                    .set_read_timeout(Some(Duration::from_secs(5)))
                    .unwrap();
                let mut bytes = Vec::new();
                let mut buffer = [0; 4096];
                loop {
                    let n = socket.read(&mut buffer).unwrap();
                    assert!(n > 0);
                    bytes.extend_from_slice(&buffer[..n]);
                    if let Some(end) = bytes.windows(4).position(|w| w == b"\r\n\r\n") {
                        let headers = String::from_utf8_lossy(&bytes[..end]).to_ascii_lowercase();
                        assert!(!headers.contains("authorization:"));
                        let length = headers
                            .lines()
                            .find_map(|line| {
                                line.strip_prefix("content-length:")
                                    .map(|v| v.trim().parse::<usize>().unwrap())
                            })
                            .unwrap_or(0);
                        if bytes.len() >= end + 4 + length {
                            if index == 0 {
                                assert!(headers.starts_with("get /v1/models "));
                            } else {
                                assert!(headers.starts_with("post /v1/chat/completions "));
                                let request: Value =
                                    serde_json::from_slice(&bytes[end + 4..]).unwrap();
                                observed_requests.push(request.clone());
                                assert_eq!(request["model"], "local-test");
                                if index == 1 {
                                    assert!(request["tools"].is_array())
                                } else {
                                    assert!(request.get("tools").is_none());
                                    assert_eq!(request["messages"][2]["role"], "tool");
                                }
                            }
                            break;
                        }
                    }
                }
                let body = response.to_string();
                write!(socket,"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",body.len(),body).unwrap();
            }
            observed_requests
        });
        let connection = Connection {
            id: "local".into(),
            name: "Local".into(),
            kind: ConnectionKind::OpenAiCompatible,
            endpoint,
            default_model: String::new(),
            api_key: None,
            enabled: true,
        };
        let events = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let capture = events.clone();
        let provider = Provider::new(&connection, "local-test".into(), 256)
            .unwrap()
            .with_trace(std::sync::Arc::new(move |event| {
                capture.lock().unwrap().push(event)
            }));
        assert_eq!(provider.models().await.unwrap(), vec!["local-test"]);
        assert!(provider.test_tools().await.unwrap());
        let observed_requests = worker.join().unwrap();
        let all_events = events.lock().unwrap();
        let events = all_events
            .iter()
            .filter(|event| event.kind.starts_with("wire_"))
            .collect::<Vec<_>>();
        assert_eq!(
            events
                .iter()
                .map(|event| event.kind.as_str())
                .collect::<Vec<_>>(),
            vec![
                "wire_request",
                "wire_response",
                "wire_request",
                "wire_response"
            ]
        );
        for (index, request) in observed_requests.iter().enumerate() {
            assert_eq!(events[index * 2].payload["call_id"], index + 1);
            assert_eq!(events[index * 2 + 1].payload["call_id"], index + 1);
            assert_eq!(&events[index * 2].payload["request"], request);
            assert_eq!(events[index * 2].payload["endpoint"], connection.endpoint);
            assert!(events[index * 2 + 1].payload["response"]["choices"].is_array());
        }
        assert!(
            !serde_json::to_string(&*events)
                .unwrap()
                .contains("authorization")
        );
    }
}

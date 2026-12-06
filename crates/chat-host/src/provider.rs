//! Native OpenAI-compatible HTTP boundary. Credentials stay scoped to one connection.
use crate::{Connection, TraceEvent, TraceObserver};
use collagene_chat_protocol::ConnectionKind;
use reqwest::{
    Client, Url,
    header::{AUTHORIZATION, HeaderMap, HeaderValue},
};
use serde_json::{Value, json};
use std::{
    sync::atomic::{AtomicU64, Ordering},
    time::Duration,
};

const MAX_RESPONSE: usize = 2 * 1024 * 1024;

pub struct Provider {
    http: Client,
    base: String,
    pub model: String,
    max_tokens: u32,
    on_trace: Option<TraceObserver>,
    next_call: AtomicU64,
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
        if kind == ConnectionKind::SciLifeLab {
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
        if connection.kind == ConnectionKind::SciLifeLab && connection.api_key.is_none() {
            return Err("Set the SciLifeLab API key in AI settings.".into());
        }
        let mut headers = HeaderMap::new();
        if let Some(key) = &connection.api_key {
            let mut authorization = HeaderValue::from_str(&format!("Bearer {key}"))
                .map_err(|_| "The API key is malformed.")?;
            authorization.set_sensitive(true);
            headers.insert(AUTHORIZATION, authorization);
        }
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
            base: connection.endpoint.trim_end_matches('/').into(),
            model,
            max_tokens,
            on_trace: None,
            next_call: AtomicU64::new(0),
        })
    }
    pub fn configuration(&self) -> Value {
        json!({"endpoint":self.base,"model":self.model,"temperature":0.0,"max_tokens":self.max_tokens,"timeout_seconds":90})
    }
    pub fn with_trace(mut self, on_trace: TraceObserver) -> Self {
        self.on_trace = Some(on_trace);
        self
    }
    fn trace(&self, kind: &str, payload: Value) {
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
        if response
            .content_length()
            .is_some_and(|size| size > MAX_RESPONSE as u64)
        {
            if let Some(call_id) = call_id {
                self.trace("provider_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response exceeds its byte limit.","limit":MAX_RESPONSE}));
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
                        self.trace("provider_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"Interrupted AI response body.","timeout":error.is_timeout(),"body_complete":false,"raw_body":bytes}));
                    }
                    return Err("Could not read the AI response.".into());
                }
            };
            if bytes.len().saturating_add(chunk.len()) > MAX_RESPONSE {
                if let Some(call_id) = call_id {
                    self.trace("provider_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response exceeds its byte limit.","limit":MAX_RESPONSE,"body_complete":false,"raw_body":bytes}));
                }
                return Err("The AI response was too large. Try a more focused question.".into());
            }
            bytes.extend_from_slice(&chunk);
        }
        let parsed = serde_json::from_slice::<Value>(&bytes);
        if let Some(call_id) = call_id {
            match &parsed {
                Ok(value)=>self.trace("provider_response",json!({"call_id":call_id,"response":value})),
                Err(_)=>self.trace("provider_error",json!({"call_id":call_id,"status":status.as_u16(),"message":"AI response is not valid JSON.","body_complete":true,"raw_body":bytes})),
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
                    "provider_error",
                    json!({"call_id":call_id,"status":status.as_u16(),"message":message}),
                );
            }
            return Err(message.into());
        }
        parsed.map_err(|_| "The AI service returned an unreadable response. Try again.".into())
    }
    pub async fn models(&self) -> Result<Vec<String>, String> {
        let response = self
            .http
            .get(format!("{}/models", self.base))
            .timeout(Duration::from_secs(8))
            .send()
            .await
            .map_err(|_| "Could not load models from this connection.")?;
        Self::model_ids(&self.decode(response, None).await?)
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
        let assistant = &response["choices"][0]["message"];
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
        Ok(response["choices"][0]["message"]["content"]
            .as_str()
            .is_some_and(|text| text.contains(marker)))
    }
    pub async fn chat(&self, messages: &[Value], tools: &[Value]) -> Result<Value, String> {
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
        let call_id = self.next_call.fetch_add(1, Ordering::Relaxed) + 1;
        self.trace(
            "provider_request",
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
                self.trace("provider_error",json!({"call_id":call_id,"message":"Could not reach the AI service.","timeout":error.is_timeout(),"connection_error":error.is_connect()}));
                return Err("Could not reach the AI service.".into());
            }
        };
        self.decode(response, Some(call_id)).await
    }
}

#[cfg(test)]
mod tests {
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
        let events = events.lock().unwrap();
        assert_eq!(
            events
                .iter()
                .map(|event| event.kind.as_str())
                .collect::<Vec<_>>(),
            vec![
                "provider_request",
                "provider_response",
                "provider_request",
                "provider_response"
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

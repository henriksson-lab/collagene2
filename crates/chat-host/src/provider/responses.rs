use super::*;

pub(super) fn model_ids(value: &Value) -> Result<Vec<String>, String> {
    let rows = value["models"]
        .as_array()
        .ok_or("OpenAI returned an invalid account model list.")?;
    let mut ids = Vec::new();
    for row in rows.iter().filter(|row| row["visibility"] == "list") {
        let id = row["slug"]
            .as_str()
            .filter(|id| collagene_chat_protocol::valid_model(id))
            .ok_or("OpenAI returned an invalid model name.")?;
        ids.push(id.to_owned());
        if ids.len() > collagene_chat_protocol::MAX_MODELS {
            return Err("This account advertises too many models.".into());
        }
    }
    Ok(ids)
}
impl Provider {
    pub(super) fn admit_request(&self, request: &Value) -> Result<(), String> {
        if serde_json::to_vec(request)
            .map_err(|_| "Could not prepare AI request.")?
            .len()
            > 512 * 1024
        {
            return Err("The AI request exceeds its context budget.".into());
        }
        Ok(())
    }
    pub(super) async fn responses(
        &self,
        history: &[Value],
        tools: &[Value],
        call_id: u64,
    ) -> Result<Value, String> {
        let mut input = Vec::new();
        for message in history {
            let role = message["role"]
                .as_str()
                .ok_or("Invalid conversation role.")?;
            if role == "tool" {
                input.push(json!({"type":"function_call_output","call_id":message["tool_call_id"],"output":message["content"]}));
            } else if let Some(items) = message["provider_data"].as_array() {
                input.extend(items.clone());
            } else {
                let role = if role == "system" { "developer" } else { role };
                input.push(json!({"role":role,"content":message["content"]}));
            }
        }
        let mut request = json!({"model":self.model,"input":input,"store":false,"stream":true,"include":["reasoning.encrypted_content"]});
        if self.kind == ConnectionKind::OpenAi {
            request["max_output_tokens"] = json!(self.max_tokens);
        }
        if !tools.is_empty() {
            let functions = tools
                .iter()
                .map(|tool| {
                    json!({
                        "type": "function",
                        "name": tool["name"],
                        "description": tool["description"],
                        "parameters": tool["inputSchema"],
                        "strict": false
                    })
                })
                .collect::<Vec<_>>();
            request["tools"] = if self.kind == ConnectionKind::ChatGpt {
                json!([{"type":"namespace","name":"collagene","description":"Inspect source plasmids and design verified cloning workflows.","tools":functions}])
            } else {
                json!(functions)
            };
        }
        self.admit_request(&request)?;
        self.trace(
            "wire_request",
            json!({"call_id":call_id,"endpoint":self.base,"request":request}),
        );
        let response = self
            .http
            .post(format!("{}/responses", self.base))
            .json(&request)
            .send()
            .await
            .map_err(|_| "Could not reach OpenAI.")?;
        if !response.status().is_success() {
            self.decode(response, Some(call_id)).await?;
            return Err("OpenAI rejected the request.".into());
        }
        let value = self.response_stream(response).await?;
        self.trace("wire_response", json!({"call_id":call_id,"response":value}));
        normalize(&value)
    }
    async fn response_stream(&self, mut response: reqwest::Response) -> Result<Value, String> {
        let mut pending = Vec::new();
        let mut total = 0usize;
        while let Some(chunk) = response
            .chunk()
            .await
            .map_err(|_| "OpenAI response was interrupted.")?
        {
            total = total
                .checked_add(chunk.len())
                .ok_or("OpenAI response exceeds its limit.")?;
            if total > MAX_RESPONSE {
                return Err("OpenAI response exceeds its limit.".into());
            }
            pending.extend_from_slice(&chunk);
            while let Some(end) = pending.iter().position(|byte| *byte == b'\n') {
                let line = pending.drain(..=end).collect::<Vec<_>>();
                let Some(data) = line.strip_prefix(b"data: ") else {
                    continue;
                };
                let data = std::str::from_utf8(data)
                    .map_err(|_| "Invalid OpenAI stream.")?
                    .trim();
                if data == "[DONE]" {
                    continue;
                }
                let event: Value =
                    serde_json::from_str(data).map_err(|_| "Invalid OpenAI stream event.")?;
                match event["type"].as_str() {
                    Some("response.completed") => return Ok(event["response"].clone()),
                    Some("response.incomplete") => {
                        return Err("OpenAI stopped before completing the response.".into());
                    }
                    Some("response.failed" | "error") => return Err(stream_error(&event)),
                    _ => {}
                }
            }
        }
        Err("OpenAI response ended before completion.".into())
    }
}
fn stream_error(event: &Value) -> String {
    let code = event["response"]["error"]["code"]
        .as_str()
        .or_else(|| event["code"].as_str());
    match code {
        Some(
            "subscription_sharing_usage_limit_exceeded" | "subscription_sharing_usage_unavailable",
        ) => "Your ChatGPT plan is unavailable or has reached its limit. Check ChatGPT usage settings. No API billing was used.",
        _ => "OpenAI could not complete this request. Check the selected model and account.",
    }
    .into()
}
fn normalize(value: &Value) -> Result<Value, String> {
    let output = value["output"]
        .as_array()
        .ok_or("OpenAI returned no output.")?;
    let mut text = Vec::new();
    let mut calls = Vec::new();
    for item in output {
        match item["type"].as_str() {
            Some("message") => {
                if let Some(content) = item["content"].as_array() {
                    for block in content {
                        if block["type"] == "output_text" {
                            text.push(block["text"].as_str().unwrap_or(""));
                        }
                    }
                }
            }
            Some("function_call") => calls.push(json!({
                "id": item["call_id"],
                "type": "function",
                "function": {"name": item["name"], "arguments": item["arguments"]}
            })),
            _ => {}
        }
    }
    Ok(
        json!({"finish_reason":"stop","message":{"role":"assistant","content":text.join("\n"),"tool_calls":calls,"provider_data":output}}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reasoning_and_tool_identity_survive_normalization() {
        let output = json!([{"type":"reasoning","id":"rs_1","encrypted_content":"opaque"},{"type":"function_call","namespace":"collagene","call_id":"call_1","name":"plan_construct","arguments":"{}"}]);
        let normalized = normalize(&json!({"output":output})).unwrap();
        assert_eq!(normalized["message"]["tool_calls"][0]["id"], "call_1");
        assert_eq!(normalized["message"]["provider_data"], output);
        assert!(
            stream_error(
                &json!({"response":{"error":{"code":"subscription_sharing_usage_limit_exceeded"}}})
            )
            .contains("No API billing")
        );
        assert_eq!(model_ids(&json!({"models":[{"slug":"shown","visibility":"list"},{"slug":"hidden","visibility":"hide"}]})).unwrap(),vec!["shown"]);
    }
    #[tokio::test]
    async fn subscription_requests_use_namespace_and_require_terminal_completion() {
        use std::{
            io::{Read, Write},
            net::TcpListener,
        };
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let endpoint = format!("http://{}", listener.local_addr().unwrap());
        let server = std::thread::spawn(move || {
            for terminal in [true, false] {
                let (mut socket, _) = listener.accept().unwrap();
                let mut bytes = Vec::new();
                let mut b = [0; 4096];
                let header_end;
                loop {
                    let n = socket.read(&mut b).unwrap();
                    assert!(n > 0);
                    bytes.extend_from_slice(&b[..n]);
                    if let Some(index) = bytes.windows(4).position(|w| w == b"\r\n\r\n") {
                        header_end = index + 4;
                        break;
                    }
                }
                let headers = String::from_utf8_lossy(&bytes[..header_end]);
                let size: usize = headers
                    .lines()
                    .find_map(|line| {
                        line.to_lowercase()
                            .strip_prefix("content-length:")
                            .map(|v| v.trim().parse().unwrap())
                    })
                    .unwrap();
                while bytes.len() < header_end + size {
                    let n = socket.read(&mut b).unwrap();
                    assert!(n > 0);
                    bytes.extend_from_slice(&b[..n]);
                }
                let request: Value =
                    serde_json::from_slice(&bytes[header_end..header_end + size]).unwrap();
                assert_eq!(request["store"], false);
                assert_eq!(request["stream"], true);
                assert!(request.get("max_output_tokens").is_none());
                assert!(request.get("temperature").is_none());
                assert_eq!(request["tools"][0]["type"], "namespace");
                assert_eq!(request["input"][0]["role"], "developer");
                let body = if terminal {
                    "data: {\"type\":\"response.completed\",\"response\":{\"output\":[{\"type\":\"message\",\"content\":[{\"type\":\"output_text\",\"text\":\"done\"}]}]}}\n\n"
                } else {
                    "data: {\"type\":\"response.output_text.delta\",\"delta\":\"unfinished\"}\n\n"
                };
                write!(socket,"HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",body.len()).unwrap();
            }
        });
        let provider = Provider {
            http: Client::builder().no_proxy().build().unwrap(),
            base: endpoint,
            kind: ConnectionKind::ChatGpt,
            model: "test".into(),
            max_tokens: 256,
            on_trace: None,
            next_call: AtomicU64::new(0),
            secrets: vec![],
            validity: crate::validity::Validity::default(),
            authorization_rejected: AtomicBool::new(false),
        };
        let history = vec![json!({"role":"system","content":"inspect"})];
        let tools =
            vec![json!({"name":"inspect","description":"Inspect","inputSchema":{"type":"object"}})];
        assert_eq!(
            provider.chat(&history, &tools).await.unwrap()["message"]["content"],
            "done"
        );
        assert!(provider.chat(&history, &tools).await.is_err());
        server.join().unwrap();
    }
}

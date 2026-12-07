use super::*;

impl Provider {
    pub(super) async fn anthropic(
        &self,
        history: &[Value],
        tools: &[Value],
        call_id: u64,
    ) -> Result<Value, String> {
        let fingerprint =
            blake3::hash(&serde_json::to_vec(tools).map_err(|_| "Invalid tool schemas.")?)
                .to_hex()
                .to_string();
        let cutoff = history
            .iter()
            .enumerate()
            .filter(|(_, message)| {
                message["provider_data"]["tools_fingerprint"]
                    .as_str()
                    .is_some_and(|previous| previous != fingerprint)
            })
            .map(|(index, _)| index + 1)
            .max()
            .unwrap_or(0);
        let mut system = Vec::new();
        let mut messages: Vec<Value> = Vec::new();
        for (index, message) in history.iter().enumerate() {
            let role = message["role"]
                .as_str()
                .ok_or("Invalid conversation role.")?;
            if matches!(role, "system" | "developer") {
                system.push(json!({"type":"text","text":message["content"]}));
                continue;
            }
            let (role, content) = if role == "tool" {
                (
                    "user",
                    vec![
                        json!({"type":"tool_result","tool_use_id":message["tool_call_id"],"content":message["content"]}),
                    ],
                )
            } else if let Some(blocks) = message["provider_data"]["blocks"].as_array() {
                let mut blocks = blocks.clone();
                if index < cutoff {
                    blocks.retain(|block| {
                        !matches!(
                            block["type"].as_str(),
                            Some("thinking" | "redacted_thinking")
                        )
                    });
                }
                ("assistant", blocks)
            } else {
                (role, vec![json!({"type":"text","text":message["content"]})])
            };
            if let Some(last) = messages.last_mut().filter(|last| last["role"] == role) {
                last["content"]
                    .as_array_mut()
                    .ok_or("Invalid conversation blocks.")?
                    .extend(content);
            } else {
                messages.push(json!({"role":role,"content":content}));
            }
        }
        let mut request = json!({"model":self.model,"max_tokens":self.max_tokens,"system":system,"messages":messages});
        if system.is_empty() {
            request
                .as_object_mut()
                .expect("request object")
                .remove("system");
        }
        if tools.is_empty() {
            request["tool_choice"] = json!({"type":"none"});
        }
        if !tools.is_empty() {
            let definitions = tools
                .iter()
                .map(|tool| {
                    json!({
                        "name": tool["name"],
                        "description": tool["description"],
                        "input_schema": tool["inputSchema"]
                    })
                })
                .collect::<Vec<_>>();
            request["tools"] = json!(definitions);
        }
        self.admit_request(&request)?;
        self.trace(
            "wire_request",
            json!({"call_id":call_id,"endpoint":self.base,"request":request}),
        );
        let response = self
            .http
            .post(format!("{}/messages", self.base))
            .json(&request)
            .send()
            .await
            .map_err(|_| "Could not reach Anthropic.")?;
        let value = self.decode(response, Some(call_id)).await?;
        let blocks = value["content"]
            .as_array()
            .ok_or("Anthropic returned no message.")?;
        let text = blocks
            .iter()
            .filter(|block| block["type"] == "text")
            .filter_map(|block| block["text"].as_str())
            .collect::<Vec<_>>()
            .join("\n");
        let calls = blocks
            .iter()
            .filter(|block| block["type"] == "tool_use")
            .map(|block| {
                json!({
                    "id": block["id"],
                    "type": "function",
                    "function": {"name": block["name"], "arguments": block["input"].to_string()}
                })
            })
            .collect::<Vec<_>>();
        Ok(
            json!({"finish_reason":if value["stop_reason"]=="max_tokens" {"length"}else{"stop"},"message":{"role":"assistant","content":text,"tool_calls":calls,"provider_data":{"blocks":blocks,"tools_fingerprint":fingerprint}}}),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[tokio::test]
    async fn anthropic_headers_blocks_and_tool_results_make_a_real_round_trip() {
        use std::{
            io::{Read, Write},
            net::TcpListener,
        };
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let endpoint = format!("http://{}", listener.local_addr().unwrap());
        let connection = Connection {
            id: "anthropic".into(),
            name: "Anthropic".into(),
            kind: ConnectionKind::Anthropic,
            endpoint: "https://api.anthropic.com/v1".into(),
            default_model: String::new(),
            api_key: Some("private-anthropic-key".into()),
            enabled: true,
        };
        let headers = super::super::connection_headers(&connection).unwrap();
        assert!(headers["x-api-key"].is_sensitive());
        assert!(!headers.contains_key(AUTHORIZATION));
        let blocks = json!([{"type":"thinking","thinking":"bounded thought","signature":"signature"},{"type":"tool_use","id":"tool_1","name":"collagene_connection_check","input":{"marker":"collagene-connection-check"}}]);
        let expected = json!([blocks[1].clone()]);
        let server = std::thread::spawn(move || {
            for turn in 0..2 {
                let (mut socket, _) = listener.accept().unwrap();
                socket
                    .set_read_timeout(Some(Duration::from_secs(5)))
                    .unwrap();
                let mut bytes = Vec::new();
                let mut buffer = [0; 4096];
                let header_end;
                loop {
                    let n = socket.read(&mut buffer).unwrap();
                    assert!(n > 0);
                    bytes.extend_from_slice(&buffer[..n]);
                    if let Some(index) = bytes.windows(4).position(|w| w == b"\r\n\r\n") {
                        header_end = index + 4;
                        break;
                    }
                }
                let headers = String::from_utf8_lossy(&bytes[..header_end]).to_lowercase();
                assert!(headers.starts_with("post /messages "));
                assert!(headers.contains("x-api-key: private-anthropic-key"));
                assert!(!headers.contains("authorization:"));
                let size: usize = headers
                    .lines()
                    .find_map(|line| {
                        line.strip_prefix("content-length:")
                            .map(|v| v.trim().parse().unwrap())
                    })
                    .unwrap();
                while bytes.len() < header_end + size {
                    let n = socket.read(&mut buffer).unwrap();
                    assert!(n > 0);
                    bytes.extend_from_slice(&buffer[..n]);
                }
                let request: Value =
                    serde_json::from_slice(&bytes[header_end..header_end + size]).unwrap();
                assert!(request.get("system").is_none());
                if turn == 0 {
                    assert!(request["tools"][0]["input_schema"].is_object());
                } else {
                    assert_eq!(request["messages"][1]["content"], expected);
                    assert_eq!(
                        request["messages"][2]["content"][0]["tool_use_id"],
                        "tool_1"
                    );
                }
                let response = if turn == 0 {
                    json!({"content":blocks,"stop_reason":"tool_use"})
                } else {
                    json!({"content":[{"type":"text","text":"collagene-connection-check"}],"stop_reason":"end_turn"})
                };
                let body = response.to_string();
                write!(socket,"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",body.len()).unwrap();
            }
        });
        let provider = Provider {
            http: Client::builder()
                .no_proxy()
                .default_headers(headers)
                .timeout(Duration::from_secs(5))
                .build()
                .unwrap(),
            base: endpoint,
            kind: ConnectionKind::Anthropic,
            model: "test".into(),
            max_tokens: 256,
            on_trace: None,
            next_call: AtomicU64::new(0),
            secrets: vec!["private-anthropic-key".into()],
            validity: crate::validity::Validity::default(),
            authorization_rejected: AtomicBool::new(false),
        };
        assert!(provider.test_tools().await.unwrap());
        server.join().unwrap();
    }
}

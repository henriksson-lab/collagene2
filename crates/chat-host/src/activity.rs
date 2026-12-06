//! Bounded, readable tool details. Provider credentials and reasoning are never events.
use serde_json::Value;

pub(crate) fn details(value: &Value) -> String {
    fn walk(value: &Value, path: &str, depth: usize, output: &mut String) {
        if output.len() >= collagene_chat_protocol::MAX_TOOL_DETAIL_BYTES || depth > 6 {
            return;
        }
        match value {
            Value::Object(fields) => {
                for (key, value) in fields {
                    let lower = key.to_ascii_lowercase();
                    if ["password", "token", "api_key", "authorization", "secret"]
                        .iter()
                        .any(|secret| lower.contains(secret))
                    {
                        continue;
                    }
                    let key = key.replace('_', " ");
                    let label = if path.is_empty() {
                        key
                    } else {
                        format!("{path} › {key}")
                    };
                    walk(value, &label, depth + 1, output);
                }
            }
            Value::Array(values) => {
                for (index, value) in values.iter().take(32).enumerate() {
                    walk(value, &format!("{path} {}", index + 1), depth + 1, output);
                }
            }
            Value::String(text) => {
                if let Ok(nested) = serde_json::from_str::<Value>(text) {
                    if nested.is_object() || nested.is_array() {
                        walk(&nested, path, depth + 1, output);
                        return;
                    }
                }
                if text.trim_start().starts_with(['{', '[']) {
                    output.push_str(&format!(
                        "{path}: Structured result excerpt ({} bytes)\n",
                        text.len()
                    ));
                } else {
                    output.push_str(&format!("{path}: {text}\n"));
                }
            }
            Value::Null => {}
            other => output.push_str(&format!("{path}: {other}\n")),
        }
    }
    let mut output = String::new();
    walk(value, "", 0, &mut output);
    let limit = collagene_chat_protocol::MAX_TOOL_DETAIL_BYTES;
    if output.len() > limit {
        let mut end = limit - "…".len();
        while !output.is_char_boundary(end) {
            end -= 1;
        }
        output.truncate(end);
        output.push('…');
    }
    output.trim().to_owned()
}
#[cfg(test)]
mod tests {
    #[test]
    fn details_are_bounded_and_do_not_display_credentials_or_nested_json() {
        let text = super::details(
            &serde_json::json!({"api_key":"hidden","text":"{\"protein_length\":12}","warnings":["x".repeat(8000)]}),
        );
        assert!(!text.contains("hidden"));
        assert!(text.contains("protein length: 12"));
        assert!(text.len() <= 4096);
    }
}

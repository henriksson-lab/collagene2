//! Bounded, readable tool details. Provider credentials and reasoning are never events.
use serde_json::Value;

const TRUNCATED: &str = "\n… Details truncated.";
struct Details {
    text: String,
    truncated: bool,
    exhausted: bool,
}
impl Details {
    fn full(&self) -> bool {
        self.exhausted
            || self.text.len() >= collagene_chat_protocol::MAX_TOOL_DETAIL_BYTES - TRUNCATED.len()
    }
    fn line(&mut self, line: &str) {
        let room = (collagene_chat_protocol::MAX_TOOL_DETAIL_BYTES - TRUNCATED.len())
            .saturating_sub(self.text.len());
        if line.len() + 1 <= room {
            self.text.push_str(line);
            self.text.push('\n');
            return;
        }
        self.truncated = true;
        self.exhausted = true;
        let mut end = room.min(line.len());
        while !line.is_char_boundary(end) {
            end -= 1;
        }
        if let Some(word_end) = line[..end].rfind(char::is_whitespace) {
            if word_end > end / 2 {
                end = word_end;
            }
        }
        self.text.push_str(line[..end].trim_end());
    }
    fn finish(mut self) -> String {
        self.text.truncate(self.text.trim_end().len());
        if self.truncated {
            self.text.push_str(TRUNCATED);
        }
        self.text
    }
}

pub(crate) fn details(value: &Value) -> String {
    let mut output = Details {
        text: String::new(),
        truncated: false,
        exhausted: false,
    };
    if let (Some(category), Some(tools)) = (value["category"].as_str(), value["tools"].as_array()) {
        if value["available_on"] == "next_model_request"
            && tools.iter().all(|tool| tool["name"].is_string())
        {
            output.line(&format!("Category: {category}"));
            output.line(&format!("Available tools ({}):", tools.len()));
            for tool in tools.iter().take(32) {
                if output.full() {
                    output.truncated = true;
                    break;
                }
                output.line(&format!("• {}", tool["name"].as_str().unwrap_or_default()));
            }
            output.truncated |= tools.len() > 32;
            return output.finish();
        }
    }
    walk(value, "", 0, &mut output);
    output.finish()
}

fn walk(value: &Value, path: &str, depth: usize, output: &mut Details) {
    if output.full() || depth > 6 {
        output.truncated = true;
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
            output.truncated |= values.len() > 32;
        }
        Value::String(text) => {
            if let Ok(nested) = serde_json::from_str::<Value>(text) {
                if nested.is_object() || nested.is_array() {
                    walk(&nested, path, depth + 1, output);
                    return;
                }
            }
            if text.trim_start().starts_with(['{', '[']) {
                output.line(&format!(
                    "{path}: Structured result excerpt ({} bytes)",
                    text.len()
                ));
            } else {
                output.line(&format!("{path}: {text}"));
            }
        }
        Value::Null => {}
        other => output.line(&format!("{path}: {other}")),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    #[test]
    fn details_are_bounded_and_do_not_display_credentials_or_nested_json() {
        let text = details(
            &json!({"api_key":"hidden","text":"{\"protein_length\":12}","warnings":["x".repeat(8000)]}),
        );
        assert!(!text.contains("hidden"));
        assert!(text.contains("protein length: 12"));
        assert!(text.len() <= collagene_chat_protocol::MAX_TOOL_DETAIL_BYTES);
        assert!(text.ends_with(TRUNCATED));
    }
    #[test]
    fn discovery_lists_names_instead_of_context_description_excerpts() {
        let result = json!({
            "category":"translation","available_on":"next_model_request",
            "replaces_previous_category":true,
            "tools":[{"name":"view_tracks","description":"Upstream context excerpt ends mid-word t"},
                     {"name":"translate_cds","description":"Other context description"}]
        });
        assert_eq!(
            details(&result),
            "Category: translation\nAvailable tools (2):\n• view_tracks\n• translate_cds"
        );
    }
    #[test]
    fn omitted_array_items_and_nested_values_are_marked() {
        let rows = details(&json!({"positions":vec![1;33]}));
        assert!(rows.contains("positions 32: 1"));
        assert!(!rows.contains("positions 33:"));
        assert!(rows.ends_with(TRUNCATED));
        let nested = details(&json!({"a":{"b":{"c":{"d":{"e":{"f":{"g":"omitted"}}}}}}}));
        assert!(nested.ends_with(TRUNCATED));
        assert!(!nested.contains("omitted"));
    }
}

//! Native audit events retain model context before the compact UI projection.
//! Observers own persistence and bounds; provider credentials and headers are not events.
use serde::Serialize;
use serde_json::Value;
use std::sync::Arc;

// No Debug: traces can contain the complete private source and conversation.
#[derive(Clone, Serialize)]
pub struct TraceEvent {
    pub kind: String,
    pub payload: Value,
}
impl TraceEvent {
    pub fn new(kind: impl Into<String>, payload: Value) -> Self {
        Self {
            kind: kind.into(),
            payload,
        }
    }
}
pub type TraceObserver = Arc<dyn Fn(TraceEvent) + Send + Sync>;

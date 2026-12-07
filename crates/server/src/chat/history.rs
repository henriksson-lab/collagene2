//! Server-only trace ownership. Recorder failures do not change chat answers.
use super::*;
use collagene_chat_history::{QueuedTurn, Writer};
use std::sync::atomic::{AtomicBool, Ordering};

pub(super) struct History {
    writer: Option<Writer>,
    warned: Arc<AtomicBool>,
}
impl History {
    pub fn disabled() -> Self {
        Self {
            writer: None,
            warned: Arc::new(AtomicBool::new(false)),
        }
    }
    pub fn open(root: &Path) -> Self {
        let opened = Writer::open(root);
        match opened {
            Ok(writer) => Self {
                writer: Some(writer),
                warned: Arc::new(AtomicBool::new(false)),
            },
            Err(error) => {
                eprintln!("AI history unavailable: {error}");
                Self {
                    writer: None,
                    warned: Arc::new(AtomicBool::new(true)),
                }
            }
        }
    }
    pub fn begin(
        &self,
        owner: &str,
        conversation: &str,
        metadata: serde_json::Value,
    ) -> Option<QueuedTurn> {
        let writer = self.writer.as_ref()?;
        match writer.begin(owner, conversation, metadata) {
            Ok(turn) => Some(turn),
            Err(error) => {
                self.warn(&error.to_string());
                None
            }
        }
    }
    fn warn(&self, message: &str) {
        if !self.warned.swap(true, Ordering::Relaxed) {
            eprintln!("AI history recording incomplete: {message}");
        }
    }
    pub fn event(&self, turn: &QueuedTurn, kind: &str, payload: serde_json::Value) {
        if let Err(error) = turn.event(kind, payload) {
            self.warn(&error.to_string());
        }
    }
    pub async fn finish(&self, turn: &QueuedTurn, status: collagene_chat_history::Status) {
        turn.finish(status);
        if let Some(writer) = &self.writer {
            // A response can await its recording barrier without occupying an
            // async worker with SQLite work. Failure never replaces the answer;
            // the native writer continues repairing pending terminal records.
            match tokio::time::timeout(Duration::from_secs(2), writer.flush()).await {
                Ok(Ok(())) => {}
                Ok(Err(error)) => self.warn(&error.to_string()),
                Err(_) => self.warn("History flush is still pending."),
            }
        }
    }

    #[cfg(test)]
    pub async fn flush_for_test(&self) {
        if let Some(writer) = &self.writer {
            tokio::time::timeout(Duration::from_secs(60), writer.flush())
                .await
                .expect("history writer did not finish")
                .expect("history writer failed");
        }
    }
}

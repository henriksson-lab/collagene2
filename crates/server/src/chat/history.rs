//! Server-only trace ownership. Recorder failures do not change chat answers.
use super::*;
use collagene_chat_history::{Store, Turn};
use std::sync::atomic::{AtomicBool, Ordering};

pub(super) struct History {
    store: Option<Store>,
    warned: Arc<AtomicBool>,
}
impl History {
    pub fn disabled() -> Self {
        Self {
            store: None,
            warned: Arc::new(AtomicBool::new(false)),
        }
    }
    pub fn open(root: &Path) -> Self {
        let opened = Store::open(root).and_then(|store| {
            store.recover_interrupted()?;
            Ok(store)
        });
        match opened {
            Ok(store) => Self {
                store: Some(store),
                warned: Arc::new(AtomicBool::new(false)),
            },
            Err(error) => {
                eprintln!("AI history unavailable: {error}");
                Self {
                    store: None,
                    warned: Arc::new(AtomicBool::new(true)),
                }
            }
        }
    }
    pub fn begin(
        &self,
        owner: &str,
        conversation: &str,
        metadata: &serde_json::Value,
    ) -> Option<Turn> {
        let store = self.store.as_ref()?;
        match store.begin_turn(owner, conversation, metadata) {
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
    pub fn event(&self, turn: &Turn, kind: &str, payload: &serde_json::Value) {
        if let Err(error) = turn.event(kind, payload) {
            self.warn(&error.to_string());
        }
    }
    pub fn finish(&self, turn: &Turn, status: collagene_chat_history::Status) {
        if let Err(error) = turn.finish(status) {
            self.warn(&error.to_string());
        }
    }
}

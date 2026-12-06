//! Private diagnostic chat traces. Scientific records and credentials live elsewhere.
pub mod cli;
mod export;
mod storage;
mod writer;
pub use export::{ExportFormat, ExportReport, export_story};
pub use storage::{Filter, Pruned, Status, Store, Story, Turn};
pub use writer::{QueuedTurn, Writer};
pub const MAX_EVENT_BYTES: usize = 16 << 20;
pub const MAX_TURN_BYTES: usize = 64 << 20;
pub const MAX_DATABASE_BYTES: usize = 1 << 30;
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{0}")]
    Invalid(&'static str),
    #[error("AI history limit reached: {0}")]
    Limit(&'static str),
    #[error("AI history storage failed: {0}")]
    Sql(#[from] rusqlite::Error),
    #[error("AI history file failed: {0}")]
    Io(#[from] std::io::Error),
    #[error("AI history JSON failed: {0}")]
    Json(#[from] serde_json::Error),
}
pub type Result<T> = std::result::Result<T, Error>;
pub(crate) fn json(value: &serde_json::Value, maximum: usize) -> Result<String> {
    struct Bounded {
        bytes: Vec<u8>,
        maximum: usize,
    }
    impl std::io::Write for Bounded {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            if bytes.len() > self.maximum.saturating_sub(self.bytes.len()) {
                return Err(std::io::Error::other(
                    "AI history payload exceeds its bound",
                ));
            }
            self.bytes.extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut output = Bounded {
        bytes: Vec::new(),
        maximum,
    };
    serde_json::to_writer(&mut output, value)?;
    String::from_utf8(output.bytes).map_err(|_| Error::Invalid("Invalid history text"))
}
#[cfg(test)]
mod tests;

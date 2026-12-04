//! Reviewed, bounded sequence-file batches. Private parser results are the only
//! apply authority; imported history never becomes native material evidence.
#[cfg(not(target_arch = "wasm32"))]
mod application;
mod model;
mod session;
use crate::encoding::bounded_json;
use collagene_model::Error;
pub use model::*;
use serde::Serialize;
#[cfg(not(target_arch = "wasm32"))]
pub use session::Session;
pub use session::preflight;
pub const ENGINE: &str = "sequence-migration-2";
pub const MAX_ENTRIES: usize = 1000;
pub const MAX_JOB_BYTES: usize = 64 << 20;
pub const MAX_REPORT_BYTES: usize = 4 << 20;
pub const RECEIPT_KIND: &str = "sequence-migration-v2";
fn bad(reason: &str) -> Error {
    Error::Format(format!("Sequence import: {reason}"))
}
fn hash(value: &impl Serialize) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE, value))
}
fn token(value: &str, maximum: usize) -> bool {
    !value.trim().is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

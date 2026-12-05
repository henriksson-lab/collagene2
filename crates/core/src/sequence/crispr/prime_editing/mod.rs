//! Source-bound pegRNA geometry under one explicit H840A hypothesis.
//! This owner does not establish physical nicking, reverse transcription or repair.
mod assessment;
mod export;
mod model;
mod profile;
mod source;
#[cfg(test)]
mod tests;
pub use assessment::{assess, revision};
use collagene_model::Error;
#[cfg(not(target_arch = "wasm32"))]
pub use export::export;
pub use export::export_revision;
pub use model::*;
pub use profile::profiles;
pub const ENGINE_VERSION: &str = "prime-guide-1";
pub const MAX_REQUEST_BYTES: usize = 1024 * 1024;
pub const MAX_REPORT_BYTES: usize = 4 * 1024 * 1024;
pub const MAX_RNA_BASES: usize = 8192;
pub const MAX_WORK: usize = 20_000_000;
pub const STATEMENT: &str = "Conditional pegRNA sequence geometry only. The H840A nick, PBS pairing and RTT-encoded edited sequence are declared reference-design hypotheses. This does not establish actual nicking, RNA activity, reverse-transcription products, physical donor/repair, editing efficiency, specificity or experimental success. No PE3 secondary nick is modeled.";
fn bad(reason: &str) -> Error {
    Error::Unsupported(format!("prime guide: {reason}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
struct Work {
    used: usize,
    maximum: usize,
}
impl Work {
    fn new(maximum: usize) -> Self {
        Self { used: 0, maximum }
    }
    fn take(&mut self) -> Result<(), Error> {
        self.used = self
            .used
            .checked_add(1)
            .filter(|used| *used <= self.maximum)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
}

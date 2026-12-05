//! Explicit sourced repeat/spacer arrays, without a processing/editing certificate.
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
pub use source::preflight;
pub const ENGINE_VERSION: &str = "crispr-array-1";
pub const MAX_REQUEST_BYTES: usize = 1024 * 1024;
pub const MAX_REPORT_BYTES: usize = 4 * 1024 * 1024;
pub const MAX_GUIDES: usize = 64;
pub const MAX_SOURCE_BASES: usize = 20_000_000;
pub const MAX_SOURCE_BYTES: usize = 16 * 1024 * 1024;
pub const STATEMENT: &str = "Conditional ordered CRISPR repeat/spacer sequence design. The exact AsCpf1 array-1 architecture is a published processing hypothesis, not proof of RNA production, processing products, simultaneous targeting, abundance, nuclease activity, specificity, repair or editing success. No promoter, terminator, expression vector or physical stock is inferred.";
fn bad(reason: &str) -> Error {
    Error::Unsupported(format!("CRISPR array: {reason}"))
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

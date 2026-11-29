//! Exact finite codon-mixture designs, never frequency or amplification models.
mod assessment;
mod coverage;
mod export;
mod model;
mod source;
pub use assessment::{assess, revision};
use collagene_model::Error;
pub use export::{ExportFormat, Exported, export, export_revision};
pub use model::*;
pub const ENGINE_VERSION: &str = "codon-library-1";
pub const MAX_REQUEST_BYTES: usize = 256 << 10;
pub const MAX_REPORT_BYTES: usize = 8 << 20;
pub const MAX_POSITIONS: usize = 20;
pub const MAX_OLIGOS: usize = 512;
pub const STATEMENT: &str = "Exact finite sequence sets under an explicitly declared coding path, ordinary genetic code and independent per-position scheme choices. Counts apply to independent codon sites of the designed oligo window, with unchanged background required concrete. They describe distinct DNA and positionwise residue signatures, retaining stop tokens; they are not full-length protein products. Pool overlaps are counted once for distinct coverage. Stop/off-target counts refer only to selected codon sites; untouched background, terminal-stop, initiation or recoding biology is not assessed. No uniform-mixture, sampling, expression, amplification, synthesis-balance or experimental-success assumption is made. Oligos are source-bound sequence designs, not proven PCR annealing domains or physical products.";
fn bad(message: &str) -> Error {
    Error::Format(format!("codon library: {message}"))
}
#[cfg(test)]
mod tests;

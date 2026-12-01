//! Declared protein sequence intent and source-bound coding handoff.
//! This compiler grants no physical material, expression or modification authority.
mod assessment;
mod contract;
mod export;
mod model;
mod opening;
#[cfg(test)]
mod tests;

use crate::documents::workspace::Workspace;
use collagene_model::Error;
pub use export::{ExportFormat, Exported, export_revision};
pub use model::*;
pub use opening::OutputSelection;

pub const ENGINE_VERSION: &str = "protein-design-1";
pub const MAX_REQUEST_BYTES: usize = 256 << 10;
pub const MAX_REPORT_BYTES: usize = 16 << 20;
pub const STATEMENT: &str = "Declared protein sequence intent from explicit retained source intervals and literal amino-acid linkers. Source annotation projections remain documentary; introduced linkers have no source-residue ancestry. Coding candidates use ordinary translation and pinned observed host codon preferences, not expression, folding, promoter strength, physical assembly, chemical modifications or experimental success. Search and constraint completeness remain those of each native codon report.";

pub fn preflight(workspace: &Workspace, request: &Request) -> Result<(), Error> {
    contract::bind(workspace, request).map(|_| ())
}
pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    let bound = contract::bind(workspace, request)?;
    contract::context(workspace, request, &bound)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn compile(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    assessment::compile(workspace, request)
}
fn bad(message: &str) -> Error {
    Error::Unsupported(format!("protein design: {message}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn text(value: &str, maximum: usize) -> bool {
    !value.trim().is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
fn amino_acids(value: &str) -> bool {
    !value.is_empty() && value.bytes().all(|b| b"ACDEFGHIKLMNPQRSTVWY".contains(&b))
}

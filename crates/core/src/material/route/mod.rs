//! Bounded documentary recipe dependencies rooted in an explicit saved selection.
//! No replay, event-parent incorporation inference, physical stock or new plan.
use crate::{
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::{
        capsule,
        lineage::{self, EventBinding},
        run::MaterialSelection,
    },
};
use collagene_model::Error;
mod model;
pub use model::*;
mod index;
mod projection;
pub const ENGINE_VERSION: &str = "assembly-documentary-route-2";
pub const MAX_REPORT_BYTES: usize = 4 << 20;
pub const STATEMENT: &str = "Documentary dependency projection of the explicitly selected retained native recipe. Recorded assessments are historical; no fresh reconstruction or current material availability was assessed. Edges identify actual declared computation/source operands, not per-base incorporation, experimental success, purification, toolkit level or global assembly optimality. Original-reference operands stop at their exact selected event; history parents and equal DNA do not add material ancestry. Limits make completeness unknown beyond the explicit frontier.";
fn bad(message: &str) -> Error {
    Error::Format(format!("Assembly route: {message}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
}
pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    request.validate(workspace)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        lineage::workspace_receipt_fingerprint(workspace)?,
        request,
    ))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn project(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    workspace.validate()?;
    let context = revision(workspace, request)?;
    // The current native owner closes and attests the exact selected recipe. It
    // does not create tracked material or perform reconstruction.
    let mut origins =
        capsule::documentary_origins(workspace, std::slice::from_ref(&request.root), &[])?
            .materials;
    let origin = origins
        .pop()
        .ok_or_else(|| bad("selected documentary origin missing"))?;
    let mut index = index::Index::new(workspace)?;
    capsule::visit_documentary(&origin, &mut index)?;
    projection::project(
        index,
        request,
        context,
        lineage::workspace_receipt_fingerprint(workspace)?,
    )
}
#[cfg(test)]
mod tests;

/// Exact streamed size of compact route facts, before retaining another item.
pub(super) fn serialized_size(
    value: &impl serde::Serialize,
    maximum: usize,
) -> Result<usize, Error> {
    struct Count {
        used: usize,
        maximum: usize,
    }
    impl std::io::Write for Count {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.used = self
                .used
                .checked_add(bytes.len())
                .filter(|n| *n <= self.maximum)
                .ok_or_else(|| std::io::Error::other("route evidence admission"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Count { used: 0, maximum };
    serde_json::to_writer(&mut count, value).map_err(|_| Error::TooLarge)?;
    Ok(count.used)
}

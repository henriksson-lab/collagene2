//! Connected supplied-pool advice with opt-in reference energies, never experimental authority.
mod assessment;
mod energy;
pub use energy::{
    StructureEdgeKind, StructureEdgeState, StructureResult, StructureReview, StructureSettings,
    StructureUnavailable, StructureUnsupported, structure_edge_kind,
};
mod model;
#[cfg(not(target_arch = "wasm32"))]
pub use assessment::assess;
pub use assessment::revision;
pub use model::*;
#[cfg(test)]
mod tests;

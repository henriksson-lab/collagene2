//! Experimental screening hypotheses against explicit named products/mixtures.
//! This owner predicts ideal size signatures, never gel migration or success.
mod assessment;
mod model;
#[cfg(not(target_arch = "wasm32"))]
pub use assessment::assess;
pub use assessment::revision;
pub use model::*;
#[cfg(test)]
mod tests;

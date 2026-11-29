//! Typed staged digestion declarations and guarded ordinary whole-plan review.
#[cfg(target_arch = "wasm32")]
mod fields;
mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(crate) use view::{StagedDigestEditor, evidence};

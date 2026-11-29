//! Explicit reaction-quantity drafts and presentation of native exact arithmetic.
pub(crate) mod model;
#[cfg(target_arch = "wasm32")]
pub(super) mod results;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

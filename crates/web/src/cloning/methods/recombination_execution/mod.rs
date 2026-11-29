//! One explicit execution choice shared by BP/LR setup owners.
pub(crate) mod model;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

pub(crate) mod parents;

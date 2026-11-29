//! Explicit joint placement review in the existing plan editor.
pub(crate) mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(crate) use view::JointFusionEditor;
#[cfg(test)]
mod tests;

//! Live reaction authoring over the existing canonical candidate plan.
mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(crate) use view::GoldenGateStepEditor;

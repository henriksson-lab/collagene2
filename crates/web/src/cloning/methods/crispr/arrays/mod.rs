//! Ordered source-bound array design; native owner supplies all geometry.
mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(super) use view::ArraysPanel;
#[cfg(test)]
mod tests;

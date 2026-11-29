//! Thin event-guarded access to native prime-guide geometry.
mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(super) use view::PrimeEditingPanel;
#[cfg(test)]
mod tests;

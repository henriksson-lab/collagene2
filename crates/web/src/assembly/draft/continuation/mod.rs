//! Saved native products become explicit inputs of an ordinary next assembly.
pub(crate) mod model;
#[cfg(test)]
mod tests;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

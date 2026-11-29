//! A bounded documentary route, never a new plan or material-availability badge.
#[cfg(target_arch = "wasm32")]
mod details;
pub(crate) mod model;
#[cfg(test)]
mod tests;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

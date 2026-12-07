//! Reviewed sequence migration and its mounted request lifetime.
#[cfg(target_arch = "wasm32")]
mod library;
pub(crate) mod owner;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

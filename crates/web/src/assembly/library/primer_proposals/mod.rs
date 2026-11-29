//! Explicit library-wide primer proposals; application edits only local declarations.
#[cfg(target_arch = "wasm32")]
pub(crate) mod details;
pub(crate) mod model;
#[cfg(test)]
mod tests;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

//! sources ownership boundary.
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod identity;

#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod array_references;

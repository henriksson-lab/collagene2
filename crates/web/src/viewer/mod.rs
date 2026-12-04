//! viewer ownership boundary.
pub(crate) mod alignment;
pub(crate) mod map;
pub(crate) mod sequence;

#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod primer_annotations;

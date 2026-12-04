//! Sequence-first PCR mutagenesis. The edited reference is independent of PCR.
#[cfg(any(target_arch = "wasm32", test))]
mod model;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

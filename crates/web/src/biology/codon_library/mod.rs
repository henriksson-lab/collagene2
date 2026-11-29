//! Source-bound finite codon-mixture design in the existing codon panel.
mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(crate) use view::CodonLibraryPanel;
#[cfg(test)]
mod tests;

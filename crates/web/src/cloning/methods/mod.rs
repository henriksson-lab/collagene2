//! cloning / methods ownership boundary.
#[cfg(target_arch = "wasm32")]
pub(crate) mod checked_cloning;
#[cfg(target_arch = "wasm32")]
pub(crate) mod crispr;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod domestication_form;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod domestication_review;
#[cfg(target_arch = "wasm32")]
pub(crate) mod domestication_view;
#[cfg(target_arch = "wasm32")]
pub(crate) mod multisite;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod multisite_form;
#[cfg(target_arch = "wasm32")]
pub(crate) mod mutagenesis;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod mutation_review;
#[cfg(target_arch = "wasm32")]
pub(crate) mod recombination;
#[cfg(target_arch = "wasm32")]
pub(crate) mod topo_actions_view;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod topo_graph_model;
#[cfg(target_arch = "wasm32")]
pub(crate) mod topo_graph_view;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod topo_preparation;
#[cfg(target_arch = "wasm32")]
pub(crate) mod topo_view;
#[cfg(target_arch = "wasm32")]
pub(crate) mod workspace_panels;

#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod recombination_execution;

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "crispr/prime_editing/mod.rs"]
mod prime_editing_tests;

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "crispr/arrays/mod.rs"]
mod array_design_tests;

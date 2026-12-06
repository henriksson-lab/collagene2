//! Cloning workflow documents; scientific operations remain native.
#[cfg(target_arch = "wasm32")]
mod design_view;
#[cfg(any(target_arch = "wasm32", test))]
mod linear_map;
#[cfg(any(target_arch = "wasm32", test))]
mod protocol_model;
#[cfg(target_arch = "wasm32")]
mod protocol_view;
#[cfg(target_arch = "wasm32")]
mod steps_view;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

#[cfg(target_arch = "wasm32")]
mod annealing_view;
#[cfg(target_arch = "wasm32")]
mod ligation_view;
#[cfg(target_arch = "wasm32")]
mod method_view;
#[cfg(target_arch = "wasm32")]
mod recombination_view;

#[cfg(target_arch = "wasm32")]
mod enzyme_view;

#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod primers;
#[cfg(target_arch = "wasm32")]
mod stage_editor;
#[cfg(any(target_arch = "wasm32", test))]
mod topo;

#[cfg(target_arch = "wasm32")]
pub(crate) mod products;

#[cfg(any(target_arch = "wasm32", test))]
mod readiness;
#[cfg(target_arch = "wasm32")]
mod reagents;
#[cfg(target_arch = "wasm32")]
mod review_view;

#[cfg(any(target_arch = "wasm32", test))]
mod admission;

#[cfg(any(target_arch = "wasm32", test))]
mod collection;

#[cfg(any(target_arch = "wasm32", test))]
mod analysis;

#[cfg(any(target_arch = "wasm32", test))]
mod imports;

//! Additive cloning-workflow prototype; native operations remain owned by core.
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
mod mutagenesis_view;
#[cfg(target_arch = "wasm32")]
mod recombination_view;

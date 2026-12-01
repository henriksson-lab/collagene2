//! Additive cloning-workflow prototype; native operations remain owned by core.
#[cfg(target_arch = "wasm32")]
mod design_view;
#[cfg(any(target_arch = "wasm32", test))]
mod linear_map;
#[cfg(target_arch = "wasm32")]
mod steps_view;
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

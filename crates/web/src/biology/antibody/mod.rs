//! biology / antibody ownership boundary.
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod alignment_antibody_model;
#[cfg(target_arch = "wasm32")]
pub(crate) mod alignment_antibody_view;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod alignment_tracks;
#[cfg(target_arch = "wasm32")]
pub(crate) mod alignment_tracks_view;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod antibody_model;
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) mod antibody_overlay;
#[cfg(target_arch = "wasm32")]
pub(crate) mod antibody_overlay_draw;
#[cfg(target_arch = "wasm32")]
pub(crate) mod antibody_view;
#[cfg(target_arch = "wasm32")]
pub(crate) mod candidate_tracks;
#[cfg(target_arch = "wasm32")]
pub(crate) mod reference_controls;
#[cfg(target_arch = "wasm32")]
pub(crate) mod track_exports;

#[cfg(target_arch = "wasm32")]
pub(crate) mod linked_translation;

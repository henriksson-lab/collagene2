pub(super) mod model;
#[cfg(target_arch = "wasm32")]
mod view;
#[cfg(target_arch = "wasm32")]
pub(crate) use view::ProteinDesignSection;
#[cfg(test)]
mod tests;

pub(crate) use model::WorkspaceIdentity;

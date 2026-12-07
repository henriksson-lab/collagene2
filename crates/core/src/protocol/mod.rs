//! Versioned bounded binary messages and validated document serialization.
pub mod bindings;
pub mod document;
pub mod envelope;
#[cfg(not(target_arch = "wasm32"))]
pub mod execution;
pub mod request;
pub mod response;
pub mod schema;
#[cfg(not(target_arch = "wasm32"))]
pub mod session;
mod validation;

use collagene_model::{Error, Molecule};
use document::NativeDocument;
pub fn validate_document(mol: &Molecule) -> Result<(), Error> {
    collagene_model::bounds::annotation_edit_preflight(&[mol])?;
    mol.validate()?;
    crate::formats::original::source::binding(mol)?;
    envelope::payload_size(mol, crate::formats::sequence::MAX_IMPORT_BYTES)?;
    Ok(())
}
pub fn save_document(mol: &Molecule) -> Result<Vec<u8>, Error> {
    NativeDocument::save(mol, &Default::default())
}
pub fn load_document(bytes: &[u8]) -> Result<Molecule, Error> {
    Ok(NativeDocument::load(bytes)?.molecule)
}

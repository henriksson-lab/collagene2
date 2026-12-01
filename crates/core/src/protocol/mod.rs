//! Versioned bounded binary messages and validated document serialization.
pub mod bindings;
pub mod envelope;
#[cfg(not(target_arch = "wasm32"))]
pub mod execution;
pub mod request;
pub mod response;
pub mod schema;
#[cfg(not(target_arch = "wasm32"))]
pub mod session;
mod validation;

use self::envelope::{decode, encode};
use collagene_model::{Error, Molecule};
pub fn save_document(mol: &Molecule) -> Result<Vec<u8>, Error> {
    collagene_model::bounds::annotation_edit_preflight(&[mol])?;
    mol.validate()?;
    encode(b"CG2\0", mol)
}
pub fn load_document(bytes: &[u8]) -> Result<Molecule, Error> {
    let mol: Molecule = decode(b"CG2\0", bytes)?;
    mol.validate()?;
    Ok(mol)
}

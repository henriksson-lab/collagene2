//! Current standalone native document package, including its required immutable sources.
use super::envelope::{decode, encode};
use crate::formats::original::source::{self, Files};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NativeDocument {
    pub molecule: Molecule,
    #[serde(deserialize_with = "source::deserialize")]
    pub sources: Files,
}
impl NativeDocument {
    pub fn load(bytes: &[u8]) -> Result<Self, Error> {
        let document: Self = decode(b"CG2\0", bytes)?;
        document.molecule.validate()?;
        source::validate(&document.sources)?;
        let selected = source::required(&document.molecule, &document.sources)?;
        if selected.len() != document.sources.len() {
            return Err(Error::Format(
                "native document contains unrelated original files".into(),
            ));
        }
        Ok(document)
    }
    pub fn save(molecule: &Molecule, sources: &Files) -> Result<Vec<u8>, Error> {
        super::validate_document(molecule)?;
        #[derive(Serialize)]
        struct Borrowed<'a> {
            molecule: &'a Molecule,
            sources: std::collections::BTreeMap<
                &'a str,
                &'a crate::documents::workspace::WorkspaceAttachment,
            >,
        }
        encode(
            b"CG2\0",
            &Borrowed {
                molecule,
                sources: source::required(molecule, sources)?,
            },
        )
    }
}

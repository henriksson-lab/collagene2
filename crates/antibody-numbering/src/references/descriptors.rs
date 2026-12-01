//! Compact immutable catalogue for selectors, request admission and display.
//! Full reference sequences and scientific corpus validation belong to the native engine.
use super::{CorpusPin, CorpusSummary};
use crate::{Error, Result};
use std::{collections::BTreeSet, sync::OnceLock};

const MAX_DESCRIPTOR_BYTES: usize = 64 * 1024;
static CATALOGUE: OnceLock<Vec<CorpusSummary>> = OnceLock::new();
fn parse(bytes: &[u8]) -> Result<Vec<CorpusSummary>> {
    (|| -> std::result::Result<Vec<CorpusSummary>, ()> {
        if bytes.len() > MAX_DESCRIPTOR_BYTES {
            return Err(());
        }
        let values: Vec<CorpusSummary> = serde_json::from_slice(bytes).map_err(|_| ())?;
        if values.len() != 12 {
            return Err(());
        }
        let mut ids = BTreeSet::new();
        for value in &values {
            value.pin.validate().map_err(|_| ())?;
            if !ids.insert(&value.pin.id)
                || value.taxonomy.scientific_name.len() > 256
                || value.taxonomy.taxonomy_id.len() > 96
                || value.cohort.len() > 2048
                || value.scope.len() > 2048
                || value.license.len() > 512
                || value.license_url.len() > 1024
                || value.loci.is_empty()
                || value.loci.len() > 7
                || value
                    .loci
                    .iter()
                    .enumerate()
                    .any(|(i, locus)| value.loci[..i].contains(locus))
                || value.v_records > 1024
                || value.j_records > 256
            {
                return Err(());
            }
        }
        Ok(values)
    })()
    .map_err(|_| Error::Invalid("reference descriptor metadata"))
}
/// Install one immutable native metadata snapshot before mounting client controls.
pub fn install_descriptors(bytes: &[u8]) -> Result<()> {
    let values = parse(bytes)?;
    if let Err(proposed) = CATALOGUE.set(values) {
        if CATALOGUE.get() != Some(&proposed) {
            return Err(Error::Binding);
        }
    }
    Ok(())
}
#[cfg(not(target_arch = "wasm32"))]
pub fn descriptor_bytes() -> Result<Vec<u8>> {
    let values = super::installed()?;
    let bytes = serde_json::to_vec(&values)
        .map_err(|_| Error::Invalid("reference descriptor serialization"))?;
    parse(&bytes)?;
    Ok(bytes)
}
fn catalogue() -> Result<&'static [CorpusSummary]> {
    #[cfg(not(target_arch = "wasm32"))]
    if CATALOGUE.get().is_none() {
        install_descriptors(&descriptor_bytes()?)?;
    }
    CATALOGUE
        .get()
        .map(Vec::as_slice)
        .ok_or(Error::Invalid("reference metadata is not initialized"))
}

/// Small display records only. Regenerate with the native
/// `export_reference_descriptors` example whenever installed corpora change.
pub fn installed() -> Result<Vec<CorpusSummary>> {
    Ok(catalogue()?.to_vec())
}
pub fn by_id(id: &str) -> Result<&'static CorpusSummary> {
    catalogue()?
        .iter()
        .find(|value| value.pin.id == id)
        .ok_or(Error::Invalid("unsupported installed reference corpus"))
}
pub fn summary(pin: &CorpusPin) -> Result<&'static CorpusSummary> {
    pin.validate()?;
    let value = by_id(&pin.id)?;
    if value.pin != *pin {
        return Err(Error::Binding);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn compact_descriptors_match_every_native_corpus_exactly() {
        let native = super::super::installed().unwrap();
        assert_eq!(native.len(), catalogue().unwrap().len());
        for full in native {
            assert_eq!(summary(&full.pin).unwrap(), &full);
        }
        let retained = include_bytes!("../../data/reference-descriptors.json");
        assert_eq!(parse(retained).unwrap(), super::super::installed().unwrap());
        let bytes = descriptor_bytes().unwrap();
        install_descriptors(&bytes).unwrap();
        assert!(parse(b"[]").is_err());
        assert!(bytes.len() < 32 * 1024);
    }
    #[test]
    fn modified_pins_and_unknown_ids_are_rejected() {
        let mut pin = by_id(super::super::HUMAN_IG_ID).unwrap().pin.clone();
        pin.content_hash = if pin.content_hash.starts_with('0') {
            "1".repeat(64)
        } else {
            "0".repeat(64)
        };
        assert!(summary(&pin).is_err());
        assert!(by_id("uninstalled-corpus").is_err());
    }
}

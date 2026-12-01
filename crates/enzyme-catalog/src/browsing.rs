//! Source-pinned selector metadata. Full formulation evidence stays with native execution.
use crate::{Catalog, Condition, Enzyme, Error, Source, hosts::HostPreset};
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeSet,
    sync::{Arc, OnceLock},
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceLink {
    pub id: String,
    pub publisher: String,
    pub url: String,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct HeatInstruction {
    pub temperature_milli_c: i32,
    pub minutes: u32,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SequentialChoice {
    pub vendor: String,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct FormulationChoice {
    pub id: String,
    pub enzyme: String,
    pub name: String,
    pub vendor: String,
    pub product_code: String,
    pub buffers: Vec<String>,
    pub activity_contexts: Vec<String>,
    pub temperature_contexts: Vec<String>,
    pub heat_inactivation: Vec<HeatInstruction>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Descriptor {
    pub edition: String,
    pub content_hash: String,
    pub enzymes: Vec<Enzyme>,
    pub formulations: Vec<FormulationChoice>,
    pub hosts: Vec<HostPreset>,
    pub sources: Vec<SourceLink>,
    pub host_sources: Vec<Source>,
    pub sequential_guidance: Vec<SequentialChoice>,
}
impl Descriptor {
    /// Native curation only: generate the browser catalogue from the validated
    /// full edition, retaining its exact source pin rather than inventing a
    /// trimmed scientific catalogue with a different identity.
    pub fn from_catalog(catalogue: &Catalog) -> Self {
        let edition = catalogue.edition();
        let host_ids = edition
            .hosts
            .iter()
            .flat_map(|host| {
                host.citations
                    .iter()
                    .map(|citation| citation.source.as_str())
            })
            .collect::<BTreeSet<_>>();
        Self {
            edition: edition.edition.clone(),
            content_hash: catalogue.content_hash().into(),
            enzymes: edition.enzymes.clone(),
            formulations: edition
                .formulations
                .iter()
                .map(|form| {
                    let mut buffers = BTreeSet::new();
                    let mut activity = BTreeSet::new();
                    let mut temperature = BTreeSet::new();
                    for fact in &form.evidence {
                        match &fact.condition {
                            Condition::BufferActivity { buffer, .. } => {
                                buffers.insert(buffer.clone());
                                activity.insert(fact.context.clone());
                            }
                            Condition::IncubationTemperature => {
                                temperature.insert(fact.context.clone());
                            }
                            _ => (),
                        }
                    }
                    FormulationChoice {
                        id: form.id.clone(),
                        enzyme: form.enzyme.clone(),
                        name: form.name.clone(),
                        vendor: form.vendor.clone(),
                        product_code: form.product_code.clone(),
                        buffers: buffers.into_iter().collect(),
                        activity_contexts: activity.into_iter().collect(),
                        temperature_contexts: temperature.into_iter().collect(),
                        heat_inactivation: form
                            .setup
                            .iter()
                            .flat_map(|setup| setup.heat_inactivation.iter())
                            .map(|instruction| HeatInstruction {
                                temperature_milli_c: instruction.temperature_milli_c,
                                minutes: instruction.minutes,
                            })
                            .collect(),
                    }
                })
                .collect(),
            hosts: edition.hosts.clone(),
            sequential_guidance: edition
                .sequential_guidance
                .iter()
                .map(|guide| SequentialChoice {
                    vendor: guide.vendor.clone(),
                })
                .collect(),
            sources: edition
                .sources
                .iter()
                .map(|source| SourceLink {
                    id: source.id.clone(),
                    publisher: source.publisher.clone(),
                    url: source.url.clone(),
                })
                .collect(),
            host_sources: edition
                .sources
                .iter()
                .filter(|source| host_ids.contains(source.id.as_str()))
                .cloned()
                .collect(),
        }
    }
    fn validate(&self) -> Result<(), Error> {
        if self.edition.is_empty()
            || self.edition.len() > 128
            || !crate::hex(&self.content_hash)
            || self.enzymes.is_empty()
            || self.enzymes.len() > 1024
            || self.formulations.len() > 1024
            || self.sources.len() > crate::MAX_SOURCES
            || self.hosts.len() > crate::hosts::MAX_HOSTS
        {
            return crate::fail("invalid browsing catalogue bounds");
        }
        if self.sequential_guidance.len() > 128
            || self
                .sequential_guidance
                .iter()
                .any(|guide| guide.vendor.is_empty() || guide.vendor.len() > 128)
        {
            return crate::fail("invalid sequential selector metadata");
        }
        let mut ids = BTreeSet::new();
        for enzyme in &self.enzymes {
            enzyme
                .mechanism
                .validate()
                .map_err(|error| Error(error.to_string()))?;
            if !ids.insert(&enzyme.id)
                || enzyme.id.is_empty()
                || enzyme.id.len() > 96
                || enzyme.name.len() > 128
                || enzyme.recognition.len() > 64
            {
                return crate::fail("invalid browsing enzyme metadata");
            }
        }
        let mut forms = BTreeSet::new();
        for form in &self.formulations {
            if !forms.insert(&form.id)
                || form.id.is_empty()
                || form.id.len() > 96
                || !ids.contains(&form.enzyme)
                || form.name.len() > 256
                || form.vendor.len() > 128
                || form.product_code.len() > 128
                || form.heat_inactivation.len() > 8
                || form.heat_inactivation.iter().any(|instruction| {
                    !(0..=100_000).contains(&instruction.temperature_milli_c)
                        || !(1..=100_800).contains(&instruction.minutes)
                })
                || [
                    &form.buffers,
                    &form.activity_contexts,
                    &form.temperature_contexts,
                ]
                .iter()
                .any(|items| items.len() > 64 || items.iter().any(|item| item.len() > 256))
            {
                return crate::fail("invalid browsing formulation metadata");
            }
        }
        for host in &self.hosts {
            host.validate()?;
        }
        Ok(())
    }
}
#[derive(Debug, Clone)]
pub struct BrowsingCatalog {
    data: Arc<Descriptor>,
}
static CURRENT: OnceLock<BrowsingCatalog> = OnceLock::new();
fn parse(bytes: &[u8]) -> Result<BrowsingCatalog, Error> {
    if bytes.len() > 512 * 1024 {
        return crate::fail("browsing catalogue byte bound");
    }
    let data: Descriptor =
        serde_json::from_slice(bytes).map_err(|error| Error(error.to_string()))?;
    data.validate()?;
    Ok(BrowsingCatalog {
        data: Arc::new(data),
    })
}
/// Install the native source-pinned snapshot before constructing browser selectors.
pub fn install_descriptors(bytes: &[u8]) -> Result<(), Error> {
    let value = parse(bytes)?;
    if let Err(proposed) = CURRENT.set(value) {
        if CURRENT.get().map(|current| current.edition()) != Some(proposed.edition()) {
            return crate::fail("restriction metadata changed during client initialization");
        }
    }
    Ok(())
}
#[cfg(not(target_arch = "wasm32"))]
pub fn descriptor_bytes() -> Result<Vec<u8>, Error> {
    let native = Catalog::builtin()?;
    let descriptor = Descriptor::from_catalog(&native);
    let bytes = serde_json::to_vec(&descriptor).map_err(|error| Error(error.to_string()))?;
    parse(&bytes)?;
    Ok(bytes)
}
impl BrowsingCatalog {
    pub fn builtin() -> Result<Self, Error> {
        #[cfg(not(target_arch = "wasm32"))]
        if CURRENT.get().is_none() {
            install_descriptors(&descriptor_bytes()?)?;
        }
        CURRENT
            .get()
            .cloned()
            .ok_or_else(|| Error("restriction metadata is not initialized".into()))
    }
    pub fn edition(&self) -> &Descriptor {
        &self.data
    }
    pub fn content_hash(&self) -> &str {
        &self.data.content_hash
    }
    pub fn hosts(&self) -> &[HostPreset] {
        &self.data.hosts
    }
    pub fn host(&self, id: &str) -> Result<&HostPreset, Error> {
        self.data
            .hosts
            .iter()
            .find(|host| host.id == id)
            .ok_or_else(|| Error("unknown exact host preset".into()))
    }
}
/// Exact identity and geometry/membership facts shared by native admission and
/// read-only browsing. Scientific condition lookup still requires full `Catalog`.
pub trait SelectionCatalog {
    fn edition_id(&self) -> &str;
    fn content_hash(&self) -> &str;
    fn enzymes(&self) -> &[Enzyme];
    fn has_formulation(&self, id: &str, enzyme: &str) -> bool;
}
impl SelectionCatalog for Catalog {
    fn edition_id(&self) -> &str {
        &self.edition().edition
    }
    fn content_hash(&self) -> &str {
        Catalog::content_hash(self)
    }
    fn enzymes(&self) -> &[Enzyme] {
        &self.edition().enzymes
    }
    fn has_formulation(&self, id: &str, enzyme: &str) -> bool {
        self.edition()
            .formulations
            .iter()
            .any(|form| form.id == id && form.enzyme == enzyme)
    }
}
impl SelectionCatalog for BrowsingCatalog {
    fn edition_id(&self) -> &str {
        &self.data.edition
    }
    fn content_hash(&self) -> &str {
        &self.data.content_hash
    }
    fn enzymes(&self) -> &[Enzyme] {
        &self.data.enzymes
    }
    fn has_formulation(&self, id: &str, enzyme: &str) -> bool {
        self.data
            .formulations
            .iter()
            .any(|form| form.id == id && form.enzyme == enzyme)
    }
}
impl<T: SelectionCatalog + ?Sized> SelectionCatalog for Arc<T> {
    fn edition_id(&self) -> &str {
        self.as_ref().edition_id()
    }
    fn content_hash(&self) -> &str {
        self.as_ref().content_hash()
    }
    fn enzymes(&self) -> &[Enzyme] {
        self.as_ref().enzymes()
    }
    fn has_formulation(&self, id: &str, enzyme: &str) -> bool {
        self.as_ref().has_formulation(id, enzyme)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn browsing_descriptor_matches_full_native_edition_exactly() {
        let native = Catalog::builtin().unwrap();
        let browsing = BrowsingCatalog::builtin().unwrap();
        assert_eq!(browsing.edition(), &Descriptor::from_catalog(&native));
        let retained = include_bytes!("../data/browsing-catalog.json");
        assert_eq!(parse(retained).unwrap().edition(), browsing.edition());
        let bytes = descriptor_bytes().unwrap();
        install_descriptors(&bytes).unwrap();
        assert!(parse(b"{}").is_err());
        assert!(bytes.len() < 256 * 1024);
        assert_eq!(browsing.content_hash(), native.content_hash());
    }
}

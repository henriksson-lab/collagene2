//! Immutable installed grammar and its exact catalog binding.
use crate::assessment::{Assessment, Examiner, Limits};
use crate::grammar::{Grammar, Successors};
use crate::{Error, MAX_PROFILE_BYTES, Result, bounded_json, mask, require, text};
use crate::{
    input::Input,
    rules::{ContextClass, Motif, PriorRequirement, ProducerRef, Rule},
};
use collagene_enzyme_catalog::browsing::SelectionCatalog;
use collagene_model::restriction::Mechanism;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Bounded installed-prior closure, including the root Definition.
pub const MAX_DEPENDENCY_PROFILES: usize = 48;
/// Actual cumulative compact Definition admission for a full contextual closure.
pub const MAX_DEPENDENCY_BYTES: usize = 3 * 1024 * 1024;

pub const RFC10_ID: &str = "biobrick-rfc10-part-sequence-2007";
pub const RFC1000_L0_ID: &str = "igem-rfc1000-level0-documented-body-2026";
pub const MOCLO_2011_L0_ID: &str = "moclo-2011-level0-two-path-module-grammar";
pub const PHYTOBRICK_2015_ID: &str = "phytobrick-2015-contiguous-span-body-syntax";
pub const YTK_2015_ID: &str = "ytk-2015-bsai-named-part-interface-syntax";
pub const SEVA_DEFAULT_CONTEXTS_ID: &str = "seva-default-reference-contexts-jx560321-2-jx560322-1";
pub const EMMA_2017_ENTRY_BOUNDARIES_ID: &str = "emma-2017-entry-boundaries";
pub const EMMA_2017_ENTRY_TU_A_UPSTREAM_ID: &str = "emma-2017-entry-tu-a-upstream";
pub const EMMA_2017_ENTRY_TU_A_PROTEIN_ID: &str = "emma-2017-entry-tu-a-protein";
pub const EMMA_2017_ENTRY_TU_A_OUTPUT_ID: &str = "emma-2017-entry-tu-a-output";
pub const EMMA_2017_ENTRY_TU_B_ID: &str = "emma-2017-entry-tu-b";
pub const EMMA_2017_ENTRY_TU_C_TERMINAL_ID: &str = "emma-2017-entry-tu-c-terminal";
pub const EMMA_2017_EXPRESSION_RECEIVER_ID: &str = "emma-2017-expression-receiver";
pub const EMMA_2017_ORDINARY_ID: &str = "emma-2017-ordinary-product";
pub const EMMA_2017_FIRST_CASSETTE_ID: &str = "emma-2017-first-cassette";
pub const EMMA_2017_SECOND_CASSETTE_ID: &str = "emma-2017-second-cassette";
pub const EMMA_2017_TWO_CASSETTE_ID: &str = "emma-2017-two-cassette-product";

pub const BUILTIN_IDS: &[&str] = &[
    RFC10_ID,
    RFC1000_L0_ID,
    MOCLO_2011_L0_ID,
    PHYTOBRICK_2015_ID,
    YTK_2015_ID,
    SEVA_DEFAULT_CONTEXTS_ID,
    EMMA_2017_ENTRY_BOUNDARIES_ID,
    EMMA_2017_ENTRY_TU_A_UPSTREAM_ID,
    EMMA_2017_ENTRY_TU_A_PROTEIN_ID,
    EMMA_2017_ENTRY_TU_A_OUTPUT_ID,
    EMMA_2017_ENTRY_TU_B_ID,
    EMMA_2017_ENTRY_TU_C_TERMINAL_ID,
    EMMA_2017_EXPRESSION_RECEIVER_ID,
    EMMA_2017_ORDINARY_ID,
    EMMA_2017_FIRST_CASSETTE_ID,
    EMMA_2017_SECOND_CASSETTE_ID,
    EMMA_2017_TWO_CASSETTE_ID,
    "ytk-2015-sources-tu-modules",
    "ytk-2015-sources-maintenance",
    "ytk-2015-sources-left-connectors",
    "ytk-2015-sources-right-connectors",
    "ytk-2015-part-entry-receiver",
    "ytk-2015-cassette-s-1",
    "ytk-2015-cassette-s-2",
    "ytk-2015-cassette-s-3",
    "ytk-2015-cassette-s-4",
    "ytk-2015-cassette-s-5",
    "ytk-2015-cassette-s-e",
    "ytk-2015-cassette-1-1",
    "ytk-2015-cassette-1-2",
    "ytk-2015-cassette-1-3",
    "ytk-2015-cassette-1-4",
    "ytk-2015-cassette-1-5",
    "ytk-2015-cassette-1-e",
    "ytk-2015-cassette-2-1",
    "ytk-2015-cassette-2-2",
    "ytk-2015-cassette-2-3",
    "ytk-2015-cassette-2-4",
    "ytk-2015-cassette-2-5",
    "ytk-2015-cassette-2-e",
    "ytk-2015-cassette-3-1",
    "ytk-2015-cassette-3-2",
    "ytk-2015-cassette-3-3",
    "ytk-2015-cassette-3-4",
    "ytk-2015-cassette-3-5",
    "ytk-2015-cassette-3-e",
    "ytk-2015-cassette-4-1",
    "ytk-2015-cassette-4-2",
    "ytk-2015-cassette-4-3",
    "ytk-2015-cassette-4-4",
    "ytk-2015-cassette-4-5",
    "ytk-2015-cassette-4-e",
    "ytk-2015-cassette-5-1",
    "ytk-2015-cassette-5-2",
    "ytk-2015-cassette-5-3",
    "ytk-2015-cassette-5-4",
    "ytk-2015-cassette-5-5",
    "ytk-2015-cassette-5-e",
    "ytk-2015-prime-multigene-receiver",
    "ytk-2015-multigene-product",
];

fn builtin_bytes(id: &str) -> Result<&'static [u8]> {
    match id {
        RFC10_ID => Ok(include_bytes!("../data/rfc10-2007/profile.json")),
        RFC1000_L0_ID => Ok(include_bytes!("../data/rfc1000-l0-2026/profile.json")),
        MOCLO_2011_L0_ID => Ok(include_bytes!("../data/moclo-l0-2011/profile.json")),
        PHYTOBRICK_2015_ID => Ok(include_bytes!("../data/phytobrick-2015/profile.json")),
        YTK_2015_ID => Ok(include_bytes!("../data/ytk-2015/profile.json")),
        SEVA_DEFAULT_CONTEXTS_ID => {
            Ok(include_bytes!("../data/seva-default-contexts/profile.json"))
        }
        EMMA_2017_ENTRY_BOUNDARIES_ID => Ok(include_bytes!(
            "../data/emma-2017-entry-boundaries/profile.json"
        )),
        EMMA_2017_ENTRY_TU_A_UPSTREAM_ID => Ok(include_bytes!(
            "../data/emma-2017-entry-tu-a-upstream/profile.json"
        )),
        EMMA_2017_ENTRY_TU_A_PROTEIN_ID => Ok(include_bytes!(
            "../data/emma-2017-entry-tu-a-protein/profile.json"
        )),
        EMMA_2017_ENTRY_TU_A_OUTPUT_ID => Ok(include_bytes!(
            "../data/emma-2017-entry-tu-a-output/profile.json"
        )),
        EMMA_2017_ENTRY_TU_B_ID => Ok(include_bytes!("../data/emma-2017-entry-tu-b/profile.json")),
        EMMA_2017_ENTRY_TU_C_TERMINAL_ID => Ok(include_bytes!(
            "../data/emma-2017-entry-tu-c-terminal/profile.json"
        )),
        EMMA_2017_EXPRESSION_RECEIVER_ID => Ok(include_bytes!(
            "../data/emma-2017-expression-receiver/profile.json"
        )),
        EMMA_2017_ORDINARY_ID => Ok(include_bytes!(
            "../data/emma-2017-ordinary-product/profile.json"
        )),
        EMMA_2017_FIRST_CASSETTE_ID => Ok(include_bytes!(
            "../data/emma-2017-first-cassette/profile.json"
        )),
        EMMA_2017_SECOND_CASSETTE_ID => Ok(include_bytes!(
            "../data/emma-2017-second-cassette/profile.json"
        )),
        EMMA_2017_TWO_CASSETTE_ID => Ok(include_bytes!(
            "../data/emma-2017-two-cassette-product/profile.json"
        )),
        "ytk-2015-sources-tu-modules" => Ok(include_bytes!(
            "../data/ytk-2015-sources-tu-modules/profile.json"
        )),
        "ytk-2015-sources-maintenance" => Ok(include_bytes!(
            "../data/ytk-2015-sources-maintenance/profile.json"
        )),
        "ytk-2015-sources-left-connectors" => Ok(include_bytes!(
            "../data/ytk-2015-sources-left-connectors/profile.json"
        )),
        "ytk-2015-sources-right-connectors" => Ok(include_bytes!(
            "../data/ytk-2015-sources-right-connectors/profile.json"
        )),
        "ytk-2015-part-entry-receiver" => Ok(include_bytes!(
            "../data/ytk-2015-part-entry-receiver/profile.json"
        )),
        "ytk-2015-cassette-s-1" => Ok(include_bytes!("../data/ytk-2015-cassette-s-1/profile.json")),
        "ytk-2015-cassette-s-2" => Ok(include_bytes!("../data/ytk-2015-cassette-s-2/profile.json")),
        "ytk-2015-cassette-s-3" => Ok(include_bytes!("../data/ytk-2015-cassette-s-3/profile.json")),
        "ytk-2015-cassette-s-4" => Ok(include_bytes!("../data/ytk-2015-cassette-s-4/profile.json")),
        "ytk-2015-cassette-s-5" => Ok(include_bytes!("../data/ytk-2015-cassette-s-5/profile.json")),
        "ytk-2015-cassette-s-e" => Ok(include_bytes!("../data/ytk-2015-cassette-s-e/profile.json")),
        "ytk-2015-cassette-1-1" => Ok(include_bytes!("../data/ytk-2015-cassette-1-1/profile.json")),
        "ytk-2015-cassette-1-2" => Ok(include_bytes!("../data/ytk-2015-cassette-1-2/profile.json")),
        "ytk-2015-cassette-1-3" => Ok(include_bytes!("../data/ytk-2015-cassette-1-3/profile.json")),
        "ytk-2015-cassette-1-4" => Ok(include_bytes!("../data/ytk-2015-cassette-1-4/profile.json")),
        "ytk-2015-cassette-1-5" => Ok(include_bytes!("../data/ytk-2015-cassette-1-5/profile.json")),
        "ytk-2015-cassette-1-e" => Ok(include_bytes!("../data/ytk-2015-cassette-1-e/profile.json")),
        "ytk-2015-cassette-2-1" => Ok(include_bytes!("../data/ytk-2015-cassette-2-1/profile.json")),
        "ytk-2015-cassette-2-2" => Ok(include_bytes!("../data/ytk-2015-cassette-2-2/profile.json")),
        "ytk-2015-cassette-2-3" => Ok(include_bytes!("../data/ytk-2015-cassette-2-3/profile.json")),
        "ytk-2015-cassette-2-4" => Ok(include_bytes!("../data/ytk-2015-cassette-2-4/profile.json")),
        "ytk-2015-cassette-2-5" => Ok(include_bytes!("../data/ytk-2015-cassette-2-5/profile.json")),
        "ytk-2015-cassette-2-e" => Ok(include_bytes!("../data/ytk-2015-cassette-2-e/profile.json")),
        "ytk-2015-cassette-3-1" => Ok(include_bytes!("../data/ytk-2015-cassette-3-1/profile.json")),
        "ytk-2015-cassette-3-2" => Ok(include_bytes!("../data/ytk-2015-cassette-3-2/profile.json")),
        "ytk-2015-cassette-3-3" => Ok(include_bytes!("../data/ytk-2015-cassette-3-3/profile.json")),
        "ytk-2015-cassette-3-4" => Ok(include_bytes!("../data/ytk-2015-cassette-3-4/profile.json")),
        "ytk-2015-cassette-3-5" => Ok(include_bytes!("../data/ytk-2015-cassette-3-5/profile.json")),
        "ytk-2015-cassette-3-e" => Ok(include_bytes!("../data/ytk-2015-cassette-3-e/profile.json")),
        "ytk-2015-cassette-4-1" => Ok(include_bytes!("../data/ytk-2015-cassette-4-1/profile.json")),
        "ytk-2015-cassette-4-2" => Ok(include_bytes!("../data/ytk-2015-cassette-4-2/profile.json")),
        "ytk-2015-cassette-4-3" => Ok(include_bytes!("../data/ytk-2015-cassette-4-3/profile.json")),
        "ytk-2015-cassette-4-4" => Ok(include_bytes!("../data/ytk-2015-cassette-4-4/profile.json")),
        "ytk-2015-cassette-4-5" => Ok(include_bytes!("../data/ytk-2015-cassette-4-5/profile.json")),
        "ytk-2015-cassette-4-e" => Ok(include_bytes!("../data/ytk-2015-cassette-4-e/profile.json")),
        "ytk-2015-cassette-5-1" => Ok(include_bytes!("../data/ytk-2015-cassette-5-1/profile.json")),
        "ytk-2015-cassette-5-2" => Ok(include_bytes!("../data/ytk-2015-cassette-5-2/profile.json")),
        "ytk-2015-cassette-5-3" => Ok(include_bytes!("../data/ytk-2015-cassette-5-3/profile.json")),
        "ytk-2015-cassette-5-4" => Ok(include_bytes!("../data/ytk-2015-cassette-5-4/profile.json")),
        "ytk-2015-cassette-5-5" => Ok(include_bytes!("../data/ytk-2015-cassette-5-5/profile.json")),
        "ytk-2015-cassette-5-e" => Ok(include_bytes!("../data/ytk-2015-cassette-5-e/profile.json")),
        "ytk-2015-prime-multigene-receiver" => Ok(include_bytes!(
            "../data/ytk-2015-prime-multigene-receiver/profile.json"
        )),
        "ytk-2015-multigene-product" => Ok(include_bytes!(
            "../data/ytk-2015-multigene-product/profile.json"
        )),
        _ => Err(Error::UnsupportedProfile),
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum ProfileKind {
    Builtin,
    Custom,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Source {
    pub id: String,
    pub author: String,
    pub url: String,
    pub revision: String,
    pub reviewed_on: String,
    pub locator: String,
    pub source_license: String,
    #[serde(deserialize_with = "crate::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub upstream_sha256: Option<String>,
    pub snapshot_note: String,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct CatalogPin {
    pub edition: String,
    pub content_hash: String,
}
impl CatalogPin {
    pub fn current(catalog: &(impl SelectionCatalog + ?Sized)) -> Self {
        Self {
            edition: catalog.edition_id().into(),
            content_hash: catalog.content_hash().into(),
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct EnzymeBinding {
    pub id: String,
    pub recognition: String,
    pub mechanism: Mechanism,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Requirement {
    Required,
    Advisory,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Phase {
    pub id: String,
    pub name: String,
    pub scope: String,
    pub grammar: Grammar,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ContextClass, 16>")]
    pub contexts: Vec<ContextClass>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Rule, 256>")]
    pub rules: Vec<Rule>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PriorRequirement, 64>")]
    pub prior_requirements: Vec<PriorRequirement>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
    pub unresolved_facts: Vec<String>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
    pub source_ids: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Definition {
    pub schema_version: u16,
    pub id: String,
    pub revision: String,
    pub name: String,
    pub scope: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
    pub limitations: Vec<String>,
    pub curation_license: String,
    pub expected_catalog_edition: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 16>")]
    pub sources: Vec<Source>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, EnzymeBinding, 32>")]
    pub enzymes: Vec<EnzymeBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Motif, 64>")]
    pub motifs: Vec<Motif>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Phase, 16>")]
    pub phases: Vec<Phase>,
}
impl Definition {
    /// Current serialized identity for curation and dependency pins. This is a
    /// checksum, not validation or proof of an installed/supplier identity.
    pub fn content_identity(&self, kind: ProfileKind, pin: &CatalogPin) -> Result<String> {
        let bytes = bounded_json(&(kind, self, pin), MAX_PROFILE_BYTES)?;
        let mut hash = blake3::Hasher::new();
        hash.update(b"assembly-standard-profile-5\0");
        hash.update(&bytes);
        Ok(hash.finalize().to_hex().to_string())
    }

    pub fn validate(&self, catalog: &(impl SelectionCatalog + ?Sized)) -> Result<()> {
        // Native DTO proposals receive the same bounded serialization before
        // normalization, hashing or any installation clone.
        bounded_json(self, MAX_PROFILE_BYTES)?;
        if self.schema_version != 5 {
            return Err(Error::UnsupportedVersion);
        }
        require(
            text(&self.id, 96)
                && text(&self.revision, 128)
                && text(&self.name, 256)
                && text(&self.scope, 1024)
                && text(&self.curation_license, 128)
                && self.limitations.len() <= 16
                && self.limitations.iter().all(|s| text(s, 2048))
                && !self.sources.is_empty()
                && self.sources.len() <= 16
                && self.enzymes.len() <= 32
                && self.motifs.len() <= 64
                && !self.phases.is_empty()
                && self.phases.len() <= 16,
            "profile inventory/metadata",
        )?;
        if self.expected_catalog_edition != catalog.edition_id() {
            return Err(Error::CatalogMismatch);
        }
        let mut sources = BTreeSet::new();
        for source in &self.sources {
            require(
                text(&source.id, 96)
                    && sources.insert(source.id.as_str())
                    && text(&source.author, 256)
                    && text(&source.url, 2048)
                    && source.url.starts_with("https://")
                    && text(&source.revision, 256)
                    && text(&source.reviewed_on, 32)
                    && text(&source.locator, 1024)
                    && text(&source.source_license, 128)
                    && text(&source.snapshot_note, 1024)
                    && source.upstream_sha256.as_ref().is_none_or(|s| hex(s)),
                "source provenance",
            )?;
        }
        let mut enzymes = BTreeSet::new();
        for binding in &self.enzymes {
            require(
                text(&binding.id, 96) && enzymes.insert(binding.id.as_str()),
                "enzyme identity",
            )?;
            let installed = catalog
                .enzymes()
                .iter()
                .find(|e| e.id == binding.id)
                .ok_or(Error::CatalogMismatch)?;
            if installed.recognition != binding.recognition
                || installed.mechanism != binding.mechanism
            {
                return Err(Error::CatalogMismatch);
            }
        }
        let refs_valid = |refs: &[String]| {
            let mut unique = BTreeSet::new();
            !refs.is_empty()
                && refs.len() <= 16
                && refs
                    .iter()
                    .all(|id| sources.contains(id.as_str()) && unique.insert(id))
        };
        let mut motif_ids = BTreeSet::new();
        for motif in &self.motifs {
            require(
                text(&motif.id, 96)
                    && motif_ids.insert(motif.id.as_str())
                    && !motif.recognition.is_empty()
                    && motif.recognition.len() <= 32
                    && motif.recognition.bytes().all(|b| mask(b) != 0)
                    && refs_valid(&motif.source_ids),
                "motif identity/facts",
            )?;
            if let Some(id) = &motif.enzyme_id {
                require(enzymes.contains(id.as_str()), "motif enzyme")?;
                let installed = self.enzymes.iter().find(|enzyme| enzyme.id == *id).unwrap();
                require(
                    installed.recognition == motif.recognition,
                    "motif enzyme recognition",
                )?;
            }
        }
        let mut phase_ids = BTreeSet::new();
        let mut slots = 0usize;
        let mut transitions = 0usize;
        let mut rule_count = 0usize;
        let mut priors = 0usize;
        for phase in &self.phases {
            require(
                text(&phase.id, 96)
                    && phase_ids.insert(phase.id.as_str())
                    && text(&phase.name, 256)
                    && text(&phase.scope, 1024)
                    && refs_valid(&phase.source_ids)
                    && phase.contexts.len() <= 16
                    && phase.rules.len() <= 256
                    && phase.prior_requirements.len() <= 64
                    && phase.unresolved_facts.len() <= 16
                    && phase.unresolved_facts.iter().all(|fact| text(fact, 2048)),
                "phase fields",
            )?;
            phase.grammar.validate()?;
            if matches!(phase.grammar.order, crate::grammar::Order::Circular) {
                require(phase.contexts.iter().any(|class| class.topology == collagene_model::Topology::Circular
                    && class.coverage == crate::rules::Coverage::FullAxis
                    && phase.rules.iter().any(|rule| matches!(&rule.predicate,
                        crate::rules::Predicate::Layout { context_id, .. } if context_id == &class.id))),
                    "circular grammar requires full circular layout context")?;
            }
            slots += phase.grammar.slots.len();
            transitions += phase.grammar.transitions.len();
            rule_count += phase.rules.len();
            priors += phase.prior_requirements.len();
            if slots > 128 || transitions > 256 || rule_count > 256 || priors > 64 {
                return Err(Error::Limit("aggregate phase inventory"));
            }
            let mut contexts = BTreeSet::new();
            for context in &phase.contexts {
                require(
                    text(&context.id, 96)
                        && contexts.insert(context.id.as_str())
                        && refs_valid(&context.source_ids),
                    "phase context",
                )?;
            }
            let mut rules = BTreeSet::new();
            for rule in &phase.rules {
                require(
                    rules.insert(rule.id.as_str()) && refs_valid(&rule.source_ids),
                    "rule identity/source",
                )?;
                rule.validate(phase, &self.motifs)?;
            }
            for slot in &phase.grammar.slots {
                require(refs_valid(&slot.source_ids), "slot evidence")?;
                if let Some(interface) = &slot.interface {
                    require(
                        enzymes.contains(interface.left_enzyme.as_str())
                            && enzymes.contains(interface.right_enzyme.as_str()),
                        "slot interface enzyme",
                    )?;
                }
            }
            let mut ids = BTreeSet::new();
            for prior in &phase.prior_requirements {
                require(
                    text(&prior.id, 96)
                        && ids.insert(prior.id.as_str())
                        && !rules.contains(prior.id.as_str())
                        && phase.grammar.slot(&prior.consumer_slot).is_some()
                        && !prior.producers.is_empty()
                        && prior.producers.len() <= 4
                        && refs_valid(&prior.source_ids),
                    "prior requirement",
                )?;
                let mut allowed = BTreeSet::new();
                for reference in &prior.producers {
                    let resolved = reference.resolve(&self.id, "");
                    require(
                        text(resolved.phase_id, 96)
                            && text(resolved.output_context_id, 96)
                            && allowed.insert(resolved),
                        "unique producer reference",
                    )?;
                    match reference {
                        ProducerRef::ThisDefinition {
                            phase_id,
                            output_context_id,
                        } => {
                            let producer = self
                                .phases
                                .iter()
                                .find(|p| p.id == *phase_id)
                                .ok_or(Error::Invalid("prior producer phase"))?;
                            require(
                                producer.contexts.iter().any(|c| c.id == *output_context_id),
                                "prior output context",
                            )?;
                        }
                        ProducerRef::Installed {
                            profile_id,
                            profile_identity,
                            ..
                        } => {
                            require(
                                profile_id != &self.id
                                    && BUILTIN_IDS.contains(&profile_id.as_str())
                                    && hex(profile_identity),
                                "installed prior reference",
                            )?;
                        }
                    }
                }
            }
        }
        // Iterative dependency-cycle admission, including disconnected phases.
        let mut pending = self
            .phases
            .iter()
            .map(|p| p.id.as_str())
            .collect::<BTreeSet<_>>();
        while !pending.is_empty() {
            let ready = pending.iter().copied().filter(|id| {
                self.phases.iter().find(|p| p.id == *id).unwrap().prior_requirements.iter().all(|r| {
                    r.producers.iter().all(|producer| !matches!(producer, ProducerRef::ThisDefinition { phase_id, .. } if pending.contains(phase_id.as_str())))
                })
            }).collect::<Vec<_>>();
            require(!ready.is_empty(), "phase dependency cycle")?;
            for id in ready {
                pending.remove(id);
            }
        }
        Ok(())
    }
}
pub(crate) fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// A validated installed definition. Neither imported source citations nor a
/// checksum establish upstream authenticity or experimental authority.
pub struct Profile {
    definition: Definition,
    catalog_pin: CatalogPin,
    identity: String,
    kind: ProfileKind,
}
impl Profile {
    pub fn new(
        definition: Definition,
        pin: CatalogPin,
        catalog: &(impl SelectionCatalog + ?Sized),
    ) -> Result<Self> {
        definition.validate(catalog)?;
        Self::validate_prior_closure(&definition, catalog)?;
        if pin != CatalogPin::current(catalog) {
            return Err(Error::CatalogMismatch);
        }
        let kind = if BUILTIN_IDS.contains(&definition.id.as_str()) {
            let canonical: Definition = serde_json::from_slice(builtin_bytes(&definition.id)?)
                .map_err(|_| Error::Invalid("embedded standard definition"))?;
            if definition != canonical {
                return Err(Error::Invalid(
                    "reserved built-in profile identity/facts altered",
                ));
            }
            ProfileKind::Builtin
        } else {
            ProfileKind::Custom
        };
        let identity = definition.content_identity(kind, &pin)?;
        Ok(Self {
            definition,
            catalog_pin: pin,
            identity,
            kind,
        })
    }
    fn validate_prior_closure(
        root: &Definition,
        catalog: &(impl SelectionCatalog + ?Sized),
    ) -> Result<()> {
        // Current installed dependencies only. No caller report/profile is used
        // as evidence, and no recursive constructor can overflow on cycles.
        let mut definitions = std::collections::BTreeMap::<String, Definition>::new();
        let mut agenda = vec![root.id.clone()];
        let mut graph = std::collections::BTreeMap::<String, BTreeSet<String>>::new();
        let mut identities = BTreeMap::new();
        let mut retained_bytes = bounded_json(root, MAX_DEPENDENCY_BYTES)?.len();
        let catalog_pin = CatalogPin::current(catalog);
        while let Some(id) = agenda.pop() {
            if graph.contains_key(&id) {
                continue;
            }
            if graph.len() >= MAX_DEPENDENCY_PROFILES {
                return Err(Error::Limit("profile dependency inventory"));
            }
            let definition = if id == root.id {
                root
            } else {
                &definitions[&id]
            };
            let mut edges = BTreeSet::new();
            let references = definition
                .phases
                .iter()
                .flat_map(|phase| phase.prior_requirements.iter())
                .flat_map(|prior| &prior.producers)
                .filter_map(|producer| match producer {
                    ProducerRef::Installed {
                        profile_id,
                        profile_identity,
                        phase_id,
                        output_context_id,
                    } => Some((
                        profile_id.clone(),
                        profile_identity.clone(),
                        phase_id.clone(),
                        output_context_id.clone(),
                    )),
                    _ => None,
                })
                .collect::<Vec<_>>();
            for (profile_id, expected, phase_id, output) in references {
                if !definitions.contains_key(&profile_id) {
                    if definitions.len() + 1 >= MAX_DEPENDENCY_PROFILES {
                        return Err(Error::Limit("profile dependency inventory"));
                    }
                    let source = builtin_bytes(&profile_id)?;
                    if source.len() > MAX_PROFILE_BYTES {
                        return Err(Error::Limit("profile JSON bytes"));
                    }
                    let loaded: Definition = serde_json::from_slice(source)
                        .map_err(|_| Error::Invalid("installed prior definition"))?;
                    loaded.validate(catalog)?;
                    let remaining = MAX_DEPENDENCY_BYTES.saturating_sub(retained_bytes);
                    let bytes = bounded_json(&loaded, remaining)?;
                    retained_bytes = retained_bytes
                        .checked_add(bytes.len())
                        .ok_or(Error::Limit("profile dependency bytes"))?;
                    identities.insert(
                        profile_id.clone(),
                        loaded.content_identity(ProfileKind::Builtin, &catalog_pin)?,
                    );
                    definitions.insert(profile_id.clone(), loaded);
                }
                let loaded = &definitions[&profile_id];
                require(
                    identities[&profile_id] == expected,
                    "installed prior profile pin",
                )?;
                let phase = loaded
                    .phases
                    .iter()
                    .find(|phase| phase.id == phase_id)
                    .ok_or(Error::Invalid("installed prior phase"))?;
                require(
                    phase.contexts.iter().any(|context| context.id == output),
                    "installed prior context",
                )?;
                edges.insert(profile_id.clone());
                agenda.push(profile_id);
            }
            graph.insert(id, edges);
        }
        let mut pending = graph.keys().cloned().collect::<BTreeSet<_>>();
        while !pending.is_empty() {
            let ready = pending
                .iter()
                .filter(|id| graph[*id].iter().all(|parent| !pending.contains(parent)))
                .cloned()
                .collect::<Vec<_>>();
            require(!ready.is_empty(), "installed profile dependency cycle")?;
            for id in ready {
                pending.remove(&id);
            }
        }
        Ok(())
    }
    /// Import a current definition, with an explicit separately supplied exact
    /// catalog pin. There is no old-format reader or implicit stale rebinding.
    pub fn from_json(
        bytes: &[u8],
        pin: CatalogPin,
        catalog: &(impl SelectionCatalog + ?Sized),
    ) -> Result<Self> {
        if bytes.len() > MAX_PROFILE_BYTES {
            return Err(Error::Limit("profile JSON bytes"));
        }
        #[derive(Deserialize)]
        struct Version {
            schema_version: u16,
        }
        let version: Version =
            serde_json::from_slice(bytes).map_err(|_| Error::Invalid("profile JSON"))?;
        if version.schema_version != 5 {
            return Err(Error::UnsupportedVersion);
        }
        let definition =
            serde_json::from_slice(bytes).map_err(|_| Error::Invalid("profile JSON"))?;
        Self::new(definition, pin, catalog)
    }
    pub fn builtin(id: &str, catalog: &(impl SelectionCatalog + ?Sized)) -> Result<Self> {
        Self::from_json(builtin_bytes(id)?, CatalogPin::current(catalog), catalog)
    }
    pub fn definition(&self) -> &Definition {
        &self.definition
    }
    pub fn catalog_pin(&self) -> &CatalogPin {
        &self.catalog_pin
    }
    pub fn identity(&self) -> &str {
        &self.identity
    }
    pub fn kind(&self) -> ProfileKind {
        self.kind
    }
    pub fn validate(&self, catalog: &(impl SelectionCatalog + ?Sized)) -> Result<()> {
        if self.catalog_pin != CatalogPin::current(catalog) {
            return Err(Error::CatalogMismatch);
        }
        self.definition.validate(catalog)
    }
    pub fn phase(&self, id: &str) -> Result<&Phase> {
        self.definition
            .phases
            .iter()
            .find(|phase| phase.id == id)
            .ok_or(Error::Invalid("unknown profile phase"))
    }
    pub fn legal_successors(&self, phase_id: &str, prefix: &[String]) -> Result<Successors> {
        self.phase(phase_id)?.grammar.legal_successors(prefix)
    }
    pub fn assess(&self, input: &Input, limits: &Limits) -> Result<Assessment> {
        Examiner::assess(self, input, limits)
    }
}

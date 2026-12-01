//! Native SBOL parsing/projection/export with small browser graph summaries.
use super::file_service::Artifact;
use collagene_design_exchange::{
    self as exchange, ExportIds, Issue, Kind, Projection, ProjectionPolicy, Selection,
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum GraphKind {
    Component,
    Sequence,
    Feature,
    Location,
    Constraint,
    Other,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GraphObject {
    pub label: String,
    pub summary: String,
    pub kind: GraphKind,
    pub sequences: Vec<String>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GraphSummary {
    pub source_revision: String,
    pub objects: BTreeMap<String, GraphObject>,
    pub issues: Vec<Issue>,
}
impl GraphSummary {
    pub fn objects(&self) -> &BTreeMap<String, GraphObject> {
        &self.objects
    }
    pub fn issues(&self) -> &[Issue] {
        &self.issues
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExportReview {
    pub bytes: usize,
    pub content_hash: String,
    pub issues: Vec<Issue>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Request {
    Inspect {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { exchange::MAX_BYTES }>"
        )]
        bytes: Vec<u8>,
    },
    Project {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { exchange::MAX_BYTES }>"
        )]
        bytes: Vec<u8>,
        selection: Selection,
        policy: ProjectionPolicy,
    },
    ExportReview {
        molecule: Molecule,
        ids: ExportIds,
        policy: ProjectionPolicy,
    },
    Export {
        molecule: Molecule,
        ids: ExportIds,
        policy: ProjectionPolicy,
    },
    Retained {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { exchange::MAX_BYTES }>"
        )]
        bytes: Vec<u8>,
        expanded: bool,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Outcome {
    Graph(GraphSummary),
    Projection(Projection),
    ExportReview(ExportReview),
    Artifact(Artifact),
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Receipt {
    pub context_revision: String,
    pub outcome: Outcome,
}
fn failure(error: impl std::fmt::Display) -> Error {
    Error::Format(format!("SBOL: {error}"))
}
impl Request {
    pub fn revision(&self) -> Result<String, Error> {
        match self {
            Self::Inspect { bytes }
            | Self::Project { bytes, .. }
            | Self::Retained { bytes, .. }
                if bytes.len() > exchange::MAX_BYTES =>
            {
                return Err(Error::TooLarge);
            }
            Self::ExportReview { molecule, .. } | Self::Export { molecule, .. } => {
                collagene_model::bounds::model_preflight(&[molecule])?
            }
            _ => (),
        }
        let source = match self {
            Self::Inspect { bytes }
            | Self::Project { bytes, .. }
            | Self::Retained { bytes, .. } => blake3::hash(bytes).to_hex().to_string(),
            Self::ExportReview { molecule, .. } | Self::Export { molecule, .. } => {
                molecule.revision()
            }
        };
        match self {
            Self::Inspect { .. } => {
                crate::encoding::bounded_json::hash(&("sbol-inspect-1", source))
            }
            Self::Project {
                selection, policy, ..
            } => {
                crate::encoding::bounded_json::hash(&("sbol-project-1", source, selection, policy))
            }
            Self::ExportReview { ids, policy, .. } => {
                crate::encoding::bounded_json::hash(&("sbol-review-export-1", source, ids, policy))
            }
            Self::Export { ids, policy, .. } => {
                crate::encoding::bounded_json::hash(&("sbol-export-1", source, ids, policy))
            }
            Self::Retained { expanded, .. } => {
                crate::encoding::bounded_json::hash(&("sbol-retained-1", source, expanded))
            }
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(self) -> Result<Receipt, Error> {
        let context_revision = self.revision()?;
        let outcome = match self {
            Self::Inspect { bytes } => {
                let doc = exchange::import(&bytes).map_err(failure)?;
                let objects = doc
                    .objects()
                    .iter()
                    .map(|(id, object)| {
                        let name = object
                            .identity
                            .name
                            .as_ref()
                            .or(object.identity.display_id.as_ref());
                        let label = name
                            .map(|name| {
                                format!("{} · {}", name.chars().take(96).collect::<String>(), id)
                            })
                            .unwrap_or_else(|| id.clone());
                        let kind = match object.kind {
                            Kind::Component(_) => GraphKind::Component,
                            Kind::Sequence(_) => GraphKind::Sequence,
                            Kind::Feature(_) => GraphKind::Feature,
                            Kind::Location(_) => GraphKind::Location,
                            Kind::Constraint(_) => GraphKind::Constraint,
                            _ => GraphKind::Other,
                        };
                        let sequences = if let Kind::Component(component) = &object.kind {
                            component.sequences.clone()
                        } else {
                            vec![]
                        };
                        (
                            id.clone(),
                            GraphObject {
                                label,
                                summary: object.summary(),
                                kind,
                                sequences,
                            },
                        )
                    })
                    .collect();
                Outcome::Graph(GraphSummary {
                    source_revision: doc.revision(),
                    objects,
                    issues: doc.issues().to_vec(),
                })
            }
            Self::Project {
                bytes,
                selection,
                policy,
            } => Outcome::Projection(
                exchange::import(&bytes)
                    .map_err(failure)?
                    .project(&selection, policy)
                    .map_err(failure)?,
            ),
            Self::ExportReview {
                molecule,
                ids,
                policy,
            } => {
                crate::formats::fidelity::reference_export_guard(&molecule)?;
                let exported =
                    exchange::export_molecule(&molecule, &ids, policy).map_err(failure)?;
                Outcome::ExportReview(ExportReview {
                    bytes: exported.bytes.len(),
                    content_hash: blake3::hash(&exported.bytes).to_hex().to_string(),
                    issues: exported.issues,
                })
            }
            Self::Export {
                molecule,
                ids,
                policy,
            } => {
                crate::formats::fidelity::reference_export_guard(&molecule)?;
                let exported =
                    exchange::export_molecule(&molecule, &ids, policy).map_err(failure)?;
                let warnings = exported
                    .issues
                    .iter()
                    .map(|issue| issue.message.clone())
                    .collect();
                Outcome::Artifact(Artifact::new(
                    context_revision.clone(),
                    molecule.revision(),
                    "current-design",
                    ".sbol.jsonld",
                    "application/ld+json",
                    exported.bytes,
                    warnings,
                )?)
            }
            Self::Retained { bytes, expanded } => {
                let source = blake3::hash(&bytes).to_hex().to_string();
                let bytes = if expanded {
                    exchange::import(&bytes)
                        .map_err(failure)?
                        .expanded_bytes()
                        .map_err(failure)?
                } else {
                    bytes
                };
                Outcome::Artifact(Artifact::new(
                    context_revision.clone(),
                    source,
                    if expanded {
                        "retained-design"
                    } else {
                        "original-design"
                    },
                    if expanded {
                        ".expanded.jsonld"
                    } else {
                        ".sbol.jsonld"
                    },
                    "application/ld+json",
                    bytes,
                    vec![],
                )?)
            }
        };
        let receipt = Receipt {
            context_revision,
            outcome,
        };
        receipt.validate_receipt(&receipt.context_revision)?;
        Ok(receipt)
    }
}
impl Receipt {
    pub fn validate_receipt(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision || revision.len() != 64 {
            return Err(failure("source context changed"));
        }
        match &self.outcome {
            Outcome::Graph(graph) => {
                if graph.objects.len() > exchange::MAX_OBJECTS
                    || graph.issues.len() > 1000
                    || graph.source_revision.len() != 64
                    || graph.objects.iter().any(|(id, o)| {
                        id.len() > 8192
                            || o.label.len() > 16384
                            || o.summary.len() > 16384
                            || o.sequences.len() > exchange::MAX_OBJECTS
                    })
                {
                    return Err(Error::TooLarge);
                }
            }
            Outcome::Projection(value) => {
                value.molecule.validate()?;
                collagene_model::bounds::model_preflight(&[&value.molecule])?;
                if value.issues.len() > 1000 || value.warnings.len() > 1000 {
                    return Err(Error::TooLarge);
                }
            }
            Outcome::ExportReview(value) => {
                if value.bytes > exchange::MAX_BYTES
                    || value.content_hash.len() != 64
                    || value.issues.len() > 1000
                {
                    return Err(Error::TooLarge);
                }
            }
            Outcome::Artifact(artifact) => artifact.validate_binding(revision)?,
        }
        crate::encoding::bounded_json::preflight(self, super::MAX_IMPORT_BYTES)
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub fn recognized(bytes: &[u8]) -> bool {
    exchange::import(bytes).is_ok_and(|doc| {
        doc.objects().values().any(|object| {
            object
                .classes
                .iter()
                .any(|class| class.starts_with(exchange::SBOL))
        })
    })
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use collagene_model::Topology;
    #[test]
    fn reviewed_export_matches_native_artifact_and_retains_source_exactly() {
        let molecule = Molecule::dna("reference", "ACGT", Topology::Circular).unwrap();
        let ids = ExportIds {
            namespace: "https://example.org/design".into(),
            component: "https://example.org/design/component".into(),
            sequence: "https://example.org/design/sequence".into(),
        };
        let Outcome::ExportReview(review) = (Request::ExportReview {
            molecule: molecule.clone(),
            ids: ids.clone(),
            policy: ProjectionPolicy::Strict,
        })
        .execute()
        .unwrap()
        .outcome
        else {
            panic!("expected review")
        };
        let Outcome::Artifact(artifact) = (Request::Export {
            molecule,
            ids,
            policy: ProjectionPolicy::Strict,
        })
        .execute()
        .unwrap()
        .outcome
        else {
            panic!("expected artifact")
        };
        assert_eq!(review.bytes, artifact.bytes.len());
        assert_eq!(review.content_hash, artifact.content_blake3);
        assert!(recognized(&artifact.bytes));
        let original = artifact.bytes;
        let Outcome::Artifact(retained) = (Request::Retained {
            bytes: original.clone(),
            expanded: false,
        })
        .execute()
        .unwrap()
        .outcome
        else {
            panic!("expected original")
        };
        assert_eq!(retained.bytes, original);
    }
}

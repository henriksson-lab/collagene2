//! Bounded native publication/import operations over the current typed library models.
//! Source-bound acknowledgements are declarations; native review is recomputed.
use crate::{
    Selection,
    import::{ImportOptions, ImportReport},
    sbol_subset::{ChoiceRequirement, PublicationChoices, PublicationReview, ReviewedPublication},
};
use collagene_core::documents::workspace::Workspace;
use serde::{Deserialize, Serialize};

pub const MAX_FRAME_BYTES: usize = 128 * 1024 * 1024;
const MAX_ARCHIVE_BYTES: usize = 64 * 1024 * 1024;
const MAX_SCHEMA_BYTES: usize = 8 << 20;
const HEADER: usize = 42;
const VERSION: u16 = 5;
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum Request {
    WorkflowSchema {
        subject: collagene_core::planning::workflow::authoring::SchemaSubject,
    },
    CaptureWorkflow {
        workspace: Workspace,
        workflow: collagene_core::planning::workflow::Workflow,
    },
    DecodeWorkflow {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, {collagene_core::planning::workflow::MAX_FILE_BYTES}>"
        )]
        bytes: Vec<u8>,
    },
    CapturePrivateBatch {
        workspace: Workspace,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Selection, 1000>")]
        selections: Vec<Selection>,
    },
    CapturePublicBatch {
        workspace: Workspace,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Selection, 1000>")]
        selections: Vec<Selection>,
    },
    CapturePublic {
        workspace: Workspace,
        selection: Selection,
        choices: PublicationChoices,
        approved: Option<ReviewedPublication>,
    },
    CapturePrivate {
        workspace: Workspace,
        selection: Selection,
    },
    DecodeArchive {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, MAX_ARCHIVE_BYTES>"
        )]
        bytes: Vec<u8>,
        selection: Selection,
        private: bool,
    },
    DecodeDocument {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, {collagene_core::formats::sequence::MAX_IMPORT_BYTES}>"
        )]
        bytes: Vec<u8>,
        document_id: String,
    },
    Merge {
        local: Workspace,
        fetched: Workspace,
        selection: Selection,
        options: ImportOptions,
        private: bool,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum Outcome {
    CapturedBatch {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, CapturedPublication, 1000>"
        )]
        publications: Vec<CapturedPublication>,
    },
    WorkflowSchema {
        #[serde(deserialize_with = "schema_json")]
        json: String,
    },
    WorkflowCaptured {
        workflow: collagene_core::planning::workflow::Workflow,
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, {collagene_core::planning::workflow::MAX_FILE_BYTES}>"
        )]
        bytes: Vec<u8>,
    },
    WorkflowDecoded(collagene_core::planning::workflow::Workflow),
    Captured {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, MAX_ARCHIVE_BYTES>"
        )]
        archive: Vec<u8>,
        selection: Selection,
    },
    ChoicesRequired(Vec<ChoiceRequirement>),
    ReviewRequired(PublicationReview),
    Decoded {
        workspace: Workspace,
        selection: Selection,
    },
    Merged(ImportReport),
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CapturedPublication {
    #[serde(
        serialize_with = "collagene_model::decode::serialize_bytes",
        deserialize_with = "collagene_model::decode::bounded_bytes::<_, MAX_ARCHIVE_BYTES>"
    )]
    pub archive: Vec<u8>,
    pub selection: Selection,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Response {
    request_revision: String,
    outcome: Result<Outcome, String>,
}
/// Admit the borrowed Postcard/JSON text before allocating an owned schema.
fn schema_json<'de, D: serde::Deserializer<'de>>(deserializer: D) -> Result<String, D::Error> {
    struct SchemaText;
    impl<'de> serde::de::Visitor<'de> for SchemaText {
        type Value = String;
        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(
                formatter,
                "at most {MAX_SCHEMA_BYTES} UTF-8 bytes of schema JSON"
            )
        }
        fn visit_str<E: serde::de::Error>(self, text: &str) -> Result<String, E> {
            if text.len() > MAX_SCHEMA_BYTES {
                return Err(collagene_model::decode::admission::<E>(
                    collagene_model::Error::TooLarge,
                ));
            }
            let mut owned = String::new();
            owned.try_reserve_exact(text.len()).map_err(|_| {
                collagene_model::decode::admission::<E>(collagene_model::Error::TooLarge)
            })?;
            owned.push_str(text);
            Ok(owned)
        }
        fn visit_string<E: serde::de::Error>(self, text: String) -> Result<String, E> {
            if text.len() > MAX_SCHEMA_BYTES {
                return Err(collagene_model::decode::admission::<E>(
                    collagene_model::Error::TooLarge,
                ));
            }
            Ok(text)
        }
    }
    deserializer.deserialize_str(SchemaText)
}
fn error(value: impl std::fmt::Display) -> String {
    value.to_string()
}
struct Count(usize);
impl postcard::ser_flavors::Flavor for Count {
    type Output = usize;
    fn try_push(&mut self, _: u8) -> Result<(), postcard::Error> {
        self.try_extend(&[0])
    }
    fn try_extend(&mut self, bytes: &[u8]) -> Result<(), postcard::Error> {
        self.0 = self
            .0
            .checked_add(bytes.len())
            .filter(|n| *n <= MAX_FRAME_BYTES)
            .ok_or(postcard::Error::SerializeBufferFull)?;
        Ok(())
    }
    fn finalize(self) -> Result<usize, postcard::Error> {
        Ok(self.0)
    }
}
fn encode<T: Serialize>(magic: &[u8; 4], value: &T) -> Result<Vec<u8>, String> {
    let length = postcard::serialize_with_flavor(value, Count(0)).map_err(error)?;
    let payload = postcard::to_allocvec(value).map_err(error)?;
    if payload.len() != length {
        return Err("Library operation changed during encoding.".into());
    }
    let mut bytes = Vec::new();
    bytes.try_reserve_exact(HEADER + length).map_err(error)?;
    bytes.extend_from_slice(magic);
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&(length as u32).to_le_bytes());
    bytes.extend_from_slice(blake3::hash(&payload).as_bytes());
    bytes.extend_from_slice(&payload);
    Ok(bytes)
}
fn decode<T: serde::de::DeserializeOwned>(magic: &[u8; 4], bytes: &[u8]) -> Result<T, String> {
    if bytes.len() < HEADER
        || bytes.len() > MAX_FRAME_BYTES + HEADER
        || bytes.get(..4) != Some(magic.as_slice())
        || bytes.get(4..6) != Some(VERSION.to_le_bytes().as_slice())
    {
        return Err("Unsupported library operation frame.".into());
    }
    let length = u32::from_le_bytes(bytes[6..10].try_into().map_err(error)?) as usize;
    if length != bytes.len() - HEADER
        || blake3::hash(&bytes[HEADER..]).as_bytes() != &bytes[10..HEADER]
    {
        return Err("Library operation frame is incomplete or changed.".into());
    }
    let (value, remainder) = postcard::take_from_bytes(&bytes[HEADER..]).map_err(error)?;
    if !remainder.is_empty() {
        return Err("Unexpected library operation data.".into());
    }
    Ok(value)
}
impl Request {
    pub fn encode(&self) -> Result<Vec<u8>, String> {
        encode(b"LSQ\0", self)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(self) -> Result<Outcome, String> {
        match self {
            Self::WorkflowSchema { subject } => Ok(Outcome::WorkflowSchema {
                json: collagene_core::planning::workflow::authoring::schema_json(subject)?,
            }),
            Self::CaptureWorkflow {
                workspace,
                mut workflow,
            } => {
                workspace.validate().map_err(error)?;
                workflow.source_context =
                    crate::workflow_sources::project_workflow_sources(&workspace, &workflow)
                        .map_err(error)?;
                if let Some(context) = &workflow.source_context {
                    crate::workflow_sources::validate_workflow_sources(context, &workflow)
                        .map_err(error)?;
                }
                Ok(Outcome::WorkflowCaptured {
                    bytes: workflow.encode()?,
                    workflow,
                })
            }
            Self::DecodeWorkflow { bytes } => {
                let workflow = collagene_core::planning::workflow::Workflow::decode(&bytes)?;
                if let Some(context) = &workflow.source_context {
                    crate::workflow_sources::validate_workflow_sources(context, &workflow)
                        .map_err(error)?;
                }
                Ok(Outcome::WorkflowDecoded(workflow))
            }
            Self::CapturePrivateBatch {
                workspace,
                selections,
            } => {
                workspace.validate().map_err(error)?;
                if selections.is_empty() || selections.len() > 1000 {
                    return Err("Choose one to 1,000 records to import.".into());
                }
                let mut ids = std::collections::BTreeSet::new();
                let mut publications = Vec::with_capacity(selections.len());
                let mut total = 0usize;
                for selection in selections {
                    validate_selection(&selection)?;
                    if !ids.insert(selection.document_id.clone()) {
                        return Err("An import record was selected more than once.".into());
                    }
                    // Retain the selected native graph and its exact private originals,
                    // without repeating every unrelated imported record in each archive.
                    let projection =
                        crate::project_private_document_closure(&workspace, &selection)
                            .map_err(error)?;
                    let archive =
                        collagene_core::documents::workspace::save_workspace(&projection.workspace)
                            .map_err(error)?;
                    total = total
                        .checked_add(archive.len())
                        .filter(|bytes| *bytes <= MAX_ARCHIVE_BYTES)
                        .ok_or("The selected import archives exceed 64 MiB.")?;
                    publications.push(CapturedPublication { archive, selection });
                }
                Ok(Outcome::CapturedBatch { publications })
            }
            Self::CapturePublicBatch {
                workspace,
                selections,
            } => {
                workspace.validate().map_err(error)?;
                if selections.is_empty() || selections.len() > 1000 {
                    return Err("Choose one to 1,000 records to publish.".into());
                }
                let mut ids = std::collections::BTreeSet::new();
                for selection in &selections {
                    validate_selection(selection)?;
                    if !ids.insert(&selection.document_id) {
                        return Err("A publication record was selected more than once.".into());
                    }
                }
                let projections =
                    crate::project_document_closures(&workspace, &selections).map_err(error)?;
                let mut publications = Vec::with_capacity(selections.len());
                let mut total = 0usize;
                for (projection, selection) in projections.into_iter().zip(selections) {
                    let archive =
                        collagene_core::documents::workspace::save_workspace(&projection.workspace)
                            .map_err(error)?;
                    total = total
                        .checked_add(archive.len())
                        .filter(|bytes| *bytes <= MAX_ARCHIVE_BYTES)
                        .ok_or("The selected publication archives exceed 64 MiB.")?;
                    publications.push(CapturedPublication { archive, selection });
                }
                Ok(Outcome::CapturedBatch { publications })
            }
            Self::CapturePublic {
                workspace,
                selection,
                choices,
                approved,
            } => {
                workspace.validate().map_err(error)?;
                let projection = if let Some(approved) = approved {
                    crate::sbol_subset::project_document_closure_reviewed(
                        &workspace, &selection, &approved,
                    )
                    .map_err(error)?
                } else {
                    match crate::project_document_closure(&workspace, &selection) {
                        Ok(projection) => projection,
                        Err(cause @ crate::Error::OriginalSource(_)) => return Err(error(cause)),
                        Err(_) => {
                            let requirements =
                                crate::sbol_subset::choice_requirements(&workspace, &selection)
                                    .map_err(error)?;
                            if requirements.iter().any(|requirement| {
                                requirement.required_sequences.is_empty()
                                    && choices
                                        .get(&requirement.original_hash)
                                        .and_then(|choices| choices.get(&requirement.component_iri))
                                        .is_none()
                            }) {
                                return Ok(Outcome::ChoicesRequired(requirements));
                            }
                            return crate::sbol_subset::prepare_documentary_subset(
                                &workspace, &selection, &choices,
                            )
                            .map(Outcome::ReviewRequired)
                            .map_err(error);
                        }
                    }
                };
                let archive =
                    collagene_core::documents::workspace::save_workspace(&projection.workspace)
                        .map_err(error)?;
                Ok(Outcome::Captured { archive, selection })
            }
            Self::CapturePrivate {
                workspace,
                selection,
            } => {
                workspace.validate().map_err(error)?;
                validate_selection(&selection)?;
                let projection = crate::project_private_document_closure(&workspace, &selection)
                    .map_err(error)?;
                let archive =
                    collagene_core::documents::workspace::save_workspace(&projection.workspace)
                        .map_err(error)?;
                Ok(Outcome::Captured { archive, selection })
            }
            Self::DecodeArchive {
                bytes,
                selection,
                private,
            } => {
                let source =
                    collagene_core::documents::workspace::load_workspace(&bytes).map_err(error)?;
                let projection = if private {
                    crate::project_private_document_closure(&source, &selection)
                } else {
                    crate::project_document_closure_for_read(&source, &selection)
                }
                .map_err(error)?;
                Ok(Outcome::Decoded {
                    workspace: projection.workspace,
                    selection,
                })
            }
            Self::DecodeDocument { bytes, document_id } => {
                let document = collagene_core::protocol::document::NativeDocument::load(&bytes)
                    .map_err(error)?;
                let history = collagene_core::documents::history::DocumentHistory::new(
                    &document_id,
                    document.molecule,
                )
                .map_err(error)?;
                let selection = Selection {
                    document_id: document_id.clone(),
                    revision: history.head_revision().into(),
                    head_event: Some(history.head_event().into()),
                };
                let mut workspace = Workspace {
                    name: "Library plasmid".into(),
                    active_document: document_id,
                    documents: vec![],
                    revisions: Default::default(),
                    history: vec![],
                    candidates: vec![],
                    active_candidate: None,
                    attachments: document.sources,
                };
                history.contribute(&mut workspace).map_err(error)?;
                workspace.validate().map_err(error)?;
                Ok(Outcome::Decoded {
                    workspace,
                    selection,
                })
            }
            Self::Merge {
                local,
                fetched,
                selection,
                options,
                private,
            } => {
                let merged = if private {
                    crate::import::merge_private_document_closure(
                        &local, &fetched, &selection, &options,
                    )
                } else {
                    crate::import::merge_document_closure_for_read(
                        &local, &fetched, &selection, &options,
                    )
                }
                .map_err(error)?;
                Ok(Outcome::Merged(merged))
            }
        }
    }
}
impl Outcome {
    fn validate_receipt(&self) -> Result<(), String> {
        match self {
            Self::WorkflowSchema { json } => {
                if json.is_empty() || json.len() > 8 << 20 {
                    return Err("Workflow schema exceeds its limit.".into());
                }
            }
            Self::CapturedBatch { publications } => {
                if publications.is_empty() || publications.len() > 1000 {
                    return Err("Invalid publication roster.".into());
                }
                let mut total = 0usize;
                for item in publications {
                    validate_selection(&item.selection)?;
                    total = total
                        .checked_add(item.archive.len())
                        .filter(|bytes| *bytes <= MAX_ARCHIVE_BYTES)
                        .ok_or("Publication archives exceed 64 MiB.")?;
                }
            }
            Self::WorkflowCaptured { bytes, workflow } => {
                if workflow.fingerprint()? != blake3::hash(bytes).to_hex().as_str() {
                    return Err("Workflow archive changed.".into());
                }
                if bytes.is_empty()
                    || bytes.len() > collagene_core::planning::workflow::MAX_FILE_BYTES
                {
                    return Err("Workflow exceeds its size limit.".into());
                }
            }
            Self::WorkflowDecoded(workflow) => workflow.validate_structure()?,
            Self::Captured { archive, selection } => {
                if archive.len() > MAX_ARCHIVE_BYTES {
                    return Err("Library archive exceeds its limit.".into());
                }
                validate_selection(selection)?;
            }
            Self::Decoded {
                workspace,
                selection,
            } => {
                workspace.validate_receipt().map_err(error)?;
                validate_selection(selection)?;
            }
            Self::Merged(report) => {
                report.workspace.validate_receipt().map_err(error)?;
                validate_selection(&report.selected)?;
            }
            Self::ChoicesRequired(requirements) => {
                if requirements.len() > 10000 {
                    return Err("Too many library sequence choices.".into());
                }
            }
            Self::ReviewRequired(review) => {
                if review.entries().len() > 10000 {
                    return Err("Too many library publication review entries.".into());
                }
            }
        }
        Ok(())
    }
}
fn validate_selection(selection: &Selection) -> Result<(), String> {
    if selection.document_id.is_empty()
        || selection.document_id.len() > 128
        || selection.revision.len() != 64
        || !selection
            .revision
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit())
        || selection
            .head_event
            .as_ref()
            .is_some_and(|event| event.len() > 128)
    {
        return Err("Invalid library document selection.".into());
    }
    Ok(())
}
impl Response {
    pub fn decode(bytes: &[u8], request: &[u8]) -> Result<Outcome, String> {
        let response: Self = decode(b"LSR\0", bytes)?;
        if response.request_revision != blake3::hash(request).to_hex().as_str() {
            return Err("Library response belongs to another request.".into());
        }
        let outcome = response.outcome?;
        outcome.validate_receipt()?;
        Ok(outcome)
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub fn process(frame: &[u8]) -> Result<Vec<u8>, String> {
    let request: Request = decode(b"LSQ\0", frame)?;
    let response = Response {
        request_revision: blake3::hash(frame).to_hex().to_string(),
        outcome: request.execute(),
    };
    if let Ok(outcome) = &response.outcome {
        outcome.validate_receipt()?;
    }
    encode(b"LSR\0", &response)
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use collagene_core::documents::workspace::{self, WorkspaceAttachment};
    use collagene_design_exchange as sbol;
    use collagene_model::{Molecule, Topology};
    #[test]
    fn empty_and_incomplete_workflow_drafts_capture_without_a_scientific_protocol() {
        use collagene_core::{
            cloning::overlap::profiles::OverlapMethod,
            planning::workflow::{BuilderMethod, Workflow, overlap},
        };
        let source = Molecule::dna(
            "Source",
            "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
            Topology::Linear,
        )
        .unwrap();
        let workspace =
            Workspace::from_documents("Current documents", vec![source.clone()], 0).unwrap();
        let empty = Workflow::new("Unfinished assembly".into());
        let mut incomplete = empty.clone();
        let document = &workspace.documents[0];
        incomplete
            .capture(
                &source,
                document.id.clone(),
                document.head_event.clone().unwrap(),
                None,
                false,
            )
            .unwrap();
        incomplete.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
            overlap::Settings::new(OverlapMethod::Gibson, 20),
        ));
        for draft in [empty, incomplete] {
            let Outcome::WorkflowCaptured { workflow, bytes } = Request::CaptureWorkflow {
                workspace: workspace.clone(),
                workflow: draft,
            }
            .execute()
            .unwrap() else {
                panic!("expected a persisted draft");
            };
            assert!(workflow.plan.steps.is_empty());
            let decoded = Workflow::decode(&bytes).unwrap();
            assert_eq!(
                decoded.fingerprint().unwrap(),
                workflow.fingerprint().unwrap()
            );
            assert_eq!(decoded.components.len(), workflow.components.len());
        }
    }
    #[test]
    fn native_publication_recomputes_review_and_preserves_private_source() {
        let raw=br#"{"@context":{"sbol":"http://sbols.org/v3#"},"@graph":[{"@id":"https://example.test/c","@type":"sbol:Component","sbol:hasNamespace":{"@id":"https://example.test"},"sbol:type":[{"@id":"https://identifiers.org/SBO:0000251"},{"@id":"http://identifiers.org/SO:0000987"}],"sbol:hasSequence":{"@id":"https://example.test/s"}},{"@id":"https://example.test/s","@type":"sbol:Sequence","sbol:hasNamespace":{"@id":"https://example.test"},"sbol:encoding":{"@id":"https://identifiers.org/edam:format_1207"},"sbol:elements":"AGTCCGATGCTACGTAGGACTTCA"},{"@id":"https://example.test/private-activity","@type":"https://example.test/Activity","https://example.test/note":"PRIVATE-NEVER-PUBLISHED"}]}"#.to_vec();
        let molecule = sbol::import(&raw)
            .unwrap()
            .project(
                &sbol::Selection {
                    component: "https://example.test/c".into(),
                    sequence: "https://example.test/s".into(),
                    topology: Some(Topology::Linear),
                },
                sbol::ProjectionPolicy::AllowOmissions,
            )
            .unwrap()
            .molecule;
        let mut source = Workspace::from_documents(
            "Private source",
            vec![
                molecule,
                Molecule::dna("Unrelated private plasmid", "ACGTACGT", Topology::Circular).unwrap(),
            ],
            0,
        )
        .unwrap();
        source.attachments.insert(
            blake3::hash(&raw).to_hex().to_string(),
            WorkspaceAttachment {
                kind: crate::SBOL_SOURCE_ATTACHMENT_KIND.into(),
                name: "original.sbol.jsonld".into(),
                media_type: "application/ld+json".into(),
                bytes: raw,
            },
        );
        let selected = &source.documents[0];
        let selection = Selection {
            document_id: selected.id.clone(),
            revision: selected.head.clone(),
            head_event: selected.head_event.clone(),
        };
        let before = workspace::save_workspace(&source).unwrap();
        let request = Request::CapturePublic {
            workspace: source.clone(),
            selection: selection.clone(),
            choices: Default::default(),
            approved: None,
        }
        .encode()
        .unwrap();
        let reply = process(&request).unwrap();
        let Outcome::ReviewRequired(review) = Response::decode(&reply, &request).unwrap() else {
            panic!("expected publication review")
        };
        assert_eq!(review.entries().len(), 1);
        assert_eq!(review.entries()[0].omissions.unrelated_objects, 1);
        assert_eq!(before, workspace::save_workspace(&source).unwrap());
        let approved = review.approve();
        let mut changed = serde_json::to_value(&approved).unwrap();
        changed["binding"] = serde_json::Value::String("0".repeat(64));
        let forged = serde_json::from_value(changed).unwrap();
        assert!(
            Request::CapturePublic {
                workspace: source.clone(),
                selection: selection.clone(),
                choices: Default::default(),
                approved: Some(forged)
            }
            .execute()
            .is_err()
        );
        let request = Request::CapturePublic {
            workspace: source.clone(),
            selection,
            choices: Default::default(),
            approved: Some(approved),
        }
        .encode()
        .unwrap();
        let Outcome::Captured { archive, .. } =
            Response::decode(&process(&request).unwrap(), &request).unwrap()
        else {
            panic!("expected reviewed archive")
        };
        let exported = workspace::load_workspace(&archive).unwrap();
        assert_eq!(exported.documents.len(), 1);
        assert!(exported.attachments.values().all(|attachment| {
            !String::from_utf8_lossy(&attachment.bytes).contains("PRIVATE-NEVER-PUBLISHED")
        }));
        assert_eq!(before, workspace::save_workspace(&source).unwrap());
    }
}

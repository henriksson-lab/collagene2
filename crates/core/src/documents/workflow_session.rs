//! Durable cloning documents and navigation state within a private workspace.
//! Workflow sources are captured by the workflow itself; no plasmid placeholder
//! or cached verification result is persisted for a workflow tab.
use super::workspace::WorkspaceAttachment;
use crate::planning::workflow::Workflow;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const ATTACHMENT_KIND: &str = "cloning-workflow-session-v5";
pub const MEDIA_TYPE: &str = "application/vnd.collagene.workflow-session+postcard";
pub const MAX_DOCUMENTS: usize = 1000;
pub const MAX_SESSION_BYTES: usize = super::workspace::MAX_ENTRY_BYTES;
const MAGIC: &[u8] = b"CG2WORKFLOWSESSION\x08";

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    pub id: u64,
    pub workflow: Workflow,
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Session {
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, Document, MAX_DOCUMENTS>"
    )]
    pub documents: Vec<Document>,
    pub destination: Option<u64>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, MAX_DOCUMENTS>")]
    pub open_tabs: Vec<String>,
    pub active_tab: Option<String>,
}
impl Session {
    /// Fixed envelope and document-vector prefix for incremental UI admission.
    /// Document bodies and the navigation tail are measured independently.
    pub fn frame_prefix_bytes(document_count: usize) -> Result<usize, String> {
        if document_count > MAX_DOCUMENTS {
            return Err("Too many open cloning workflows.".into());
        }
        postcard::experimental::serialized_size(&document_count)
            .map_err(|error| error.to_string())?
            .checked_add(MAGIC.len())
            .ok_or_else(|| "Workflow session size overflow".into())
    }
    pub fn validate_receipt(&self) -> Result<(), String> {
        if self.documents.len() > MAX_DOCUMENTS {
            return Err("Too many open cloning workflows.".into());
        }
        let mut ids = BTreeSet::new();
        for document in &self.documents {
            if document.id == 0 || document.id == u64::MAX || !ids.insert(document.id) {
                return Err("Invalid cloning workflow document identity.".into());
            }
            document.workflow.fingerprint()?;
        }
        if self.destination.is_some_and(|id| !ids.contains(&id)) {
            return Err("Cloning workflow navigation refers to a missing document.".into());
        }
        if self.open_tabs.len() > MAX_DOCUMENTS
            || self
                .open_tabs
                .iter()
                .any(|id| id.is_empty() || id.len() > 256)
            || self.open_tabs.iter().collect::<BTreeSet<_>>().len() != self.open_tabs.len()
            || self
                .active_tab
                .as_ref()
                .is_some_and(|id| !self.open_tabs.contains(id))
        {
            return Err("Invalid open document tabs.".into());
        }
        for tab in &self.open_tabs {
            if let Some(id) = tab.strip_prefix("cloning-workflow:") {
                let id = id
                    .parse::<u64>()
                    .map_err(|_| "Invalid workflow tab identity")?;
                if !ids.contains(&id) {
                    return Err("Workflow tab refers to a missing document.".into());
                }
            }
        }
        Ok(())
    }
    pub fn validate_workspace(
        &self,
        workspace: &super::workspace::Workspace,
    ) -> Result<(), String> {
        self.validate_receipt()?;
        if workspace
            .documents
            .len()
            .checked_add(self.documents.len())
            .is_none_or(|n| n > MAX_DOCUMENTS)
        {
            return Err("Workspace supports at most 1,000 sequence and workflow documents.".into());
        }
        if self
            .open_tabs
            .iter()
            .filter(|id| !id.starts_with("cloning-workflow:"))
            .any(|id| {
                !workspace
                    .documents
                    .iter()
                    .any(|document| &document.id == id)
            })
        {
            return Err("Workflow session does not match the workspace documents.".into());
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self) -> Result<(), String> {
        self.validate_receipt()?;
        for document in &self.documents {
            document.workflow.validate_draft()?;
        }
        Ok(())
    }
    pub fn encode(&self) -> Result<Vec<u8>, String> {
        self.validate_receipt()?;
        // Preflight serialized size before allocating the binary body.
        let size = postcard::experimental::serialized_size(self).map_err(|e| e.to_string())?;
        if size > MAX_SESSION_BYTES - MAGIC.len() {
            return Err("Open cloning workflows exceed the 32 MiB workspace limit.".into());
        }
        let mut bytes = MAGIC.to_vec();
        bytes.extend(postcard::to_allocvec(self).map_err(|e| e.to_string())?);
        Ok(bytes)
    }
    pub fn decode(bytes: &[u8]) -> Result<Self, String> {
        if bytes.len() > MAX_SESSION_BYTES || !bytes.starts_with(MAGIC) {
            return Err("Unsupported cloning workflow session.".into());
        }
        let (session, rest): (Self, &[u8]) =
            postcard::take_from_bytes(&bytes[MAGIC.len()..]).map_err(|e| e.to_string())?;
        if !rest.is_empty() {
            return Err("Unexpected cloning workflow session data.".into());
        }
        session.validate_receipt()?;
        Ok(session)
    }
    pub fn from_attachments(
        attachments: &BTreeMap<String, WorkspaceAttachment>,
    ) -> Result<Self, String> {
        let mut found = None;
        for attachment in attachments.values() {
            if attachment.kind.starts_with("cloning-workflow-session-") {
                if attachment.kind != ATTACHMENT_KIND || attachment.media_type != MEDIA_TYPE {
                    return Err("Unsupported cloning workflow session attachment.".into());
                }
                if found.is_some() {
                    return Err("Duplicate cloning workflow sessions.".into());
                }
                found = Some(Self::decode(&attachment.bytes)?);
            }
        }
        Ok(found.unwrap_or_default())
    }
    pub fn store(
        &self,
        attachments: &mut BTreeMap<String, WorkspaceAttachment>,
    ) -> Result<(), String> {
        // Reject ambiguous records before replacing the one current session.
        Self::from_attachments(attachments)?;
        let bytes = self.encode()?;
        let hash = blake3::hash(&bytes).to_hex().to_string();
        if !attachments.values().any(|a| a.kind == ATTACHMENT_KIND)
            && attachments.len() >= super::workspace::MAX_ATTACHMENTS
        {
            return Err("Workspace attachment limit reached.".into());
        }
        if attachments
            .get(&hash)
            .is_some_and(|a| a.kind != ATTACHMENT_KIND || a.media_type != MEDIA_TYPE)
        {
            return Err("Workflow session conflicts with another attachment.".into());
        }
        attachments.retain(|_, a| a.kind != ATTACHMENT_KIND);
        attachments.insert(
            hash,
            WorkspaceAttachment {
                kind: ATTACHMENT_KIND.into(),
                name: "Cloning workflows".into(),
                media_type: MEDIA_TYPE.into(),
                bytes,
            },
        );
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::{Molecule, Topology};

    fn session() -> Session {
        let source = Molecule::dna("Exact source", "ACGTACGT", Topology::Circular).unwrap();
        let mut workflow = Workflow::new("Unfinished assembly".into());
        workflow
            .capture(
                &source,
                "document-1".into(),
                "event-source".into(),
                Some((6, 10)),
                true,
            )
            .unwrap();
        Session {
            documents: vec![Document { id: 21, workflow }],
            destination: Some(21),
            open_tabs: vec!["document-1".into(), "cloning-workflow:21".into()],
            active_tab: Some("cloning-workflow:21".into()),
        }
    }
    #[test]
    fn unfinished_workflow_sources_and_mixed_tab_navigation_survive_archive_roundtrip() {
        let mut workspace = super::super::workspace::Workspace::from_documents(
            "Work",
            vec![Molecule::dna("Unrelated open plasmid", "AAAACCCC", Topology::Linear).unwrap()],
            0,
        )
        .unwrap();
        let original = session();
        original.store(&mut workspace.attachments).unwrap();
        let bytes = super::super::workspace::save_workspace(&workspace).unwrap();
        let loaded = super::super::workspace::load_workspace(&bytes).unwrap();
        let restored = Session::from_attachments(&loaded.attachments).unwrap();
        assert_eq!(restored.destination, Some(21));
        assert_eq!(restored.open_tabs, original.open_tabs);
        assert_eq!(restored.active_tab, original.active_tab);
        assert_eq!(
            restored.documents[0].workflow.fingerprint().unwrap(),
            original.documents[0].workflow.fingerprint().unwrap()
        );
        assert_eq!(
            restored.documents[0].workflow.plan.inputs[0]
                .molecule
                .sequence
                .as_str(),
            "ACGTACGT"
        );
    }
    #[test]
    fn authored_builder_without_a_route_survives_record_files_and_requires_fresh_resolution() {
        use crate::{
            cloning::overlap::profiles::OverlapMethod,
            planning::workflow::{self, BuilderMethod, Placement, overlap},
        };
        let mut workflow = Workflow::new("Pending Gibson assembly".into());
        for (index, mut seed) in [731u64, 879].into_iter().enumerate() {
            let bases = (0..180)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    b"ACGT"[(seed & 3) as usize] as char
                })
                .collect::<String>();
            let source =
                Molecule::dna(format!("Source {index}"), &bases, Topology::Linear).unwrap();
            workflow
                .capture(
                    &source,
                    format!("source-{index}"),
                    "event-1".into(),
                    Some((25, 135)),
                    false,
                )
                .unwrap();
        }
        let builder = workflow.builder.as_mut().unwrap();
        builder.method = Some(BuilderMethod::Overlap(overlap::Settings::new(
            OverlapMethod::Gibson,
            20,
        )));
        builder.arrangement = workflow
            .components
            .iter()
            .map(|component| Placement::Component {
                component: component.id.clone(),
                reverse: false,
            })
            .collect();
        let target = workflow.target().unwrap();
        assert!(
            workflow.validate().is_err(),
            "A pending draft must not pass implementation validation"
        );
        let encoded_draft = workflow.encode().unwrap();
        let decoded_draft = Workflow::decode(&encoded_draft).unwrap();
        assert_eq!(
            decoded_draft.fingerprint().unwrap(),
            workflow.fingerprint().unwrap()
        );
        assert!(decoded_draft.plan.steps.is_empty());
        assert!(
            decoded_draft.validate().is_err(),
            "Saving a builder draft must not make it an implemented workflow"
        );
        let original = Session {
            documents: vec![Document { id: 21, workflow }],
            destination: Some(21),
            open_tabs: vec!["cloning-workflow:21".into()],
            active_tab: Some("cloning-workflow:21".into()),
        };
        original.validate_native().unwrap();
        let mut workspace = super::super::workspace::Workspace::from_documents(
            "Draft archive",
            vec![Molecule::dna("Open reference", "ACGT", Topology::Linear).unwrap()],
            0,
        )
        .unwrap();
        original.store(&mut workspace.attachments).unwrap();
        let bytes = super::super::workspace::save_workspace(&workspace).unwrap();
        let loaded = super::super::workspace::load_workspace(&bytes).unwrap();
        let restored = Session::from_attachments(&loaded.attachments).unwrap();
        assert!(restored.documents[0].workflow.plan.steps.is_empty());
        assert!(restored.documents[0].workflow.topo_preparations.is_empty());
        let resolved = workflow::resolve(restored.documents[0].workflow.clone()).unwrap();
        resolved.validate_native().unwrap();
        assert!(
            resolved.assessment.ready(true),
            "{}",
            resolved.assessment.detail
        );
        let expected = original.documents[0]
            .workflow
            .plan
            .inputs
            .iter()
            .map(|input| &input.molecule.sequence.as_str()[25..135])
            .collect::<String>();
        assert_eq!(target.sequence.as_str(), expected);
        let product = resolved.assessment.product.as_ref().unwrap();
        assert_eq!(product.topology, Topology::Circular);
        assert_eq!(product.sequence.len(), expected.len());
        assert!(
            format!("{expected}{expected}").contains(product.sequence.as_str()),
            "The product must preserve the forward circular component order"
        );
        let mut conflicting = restored;
        conflicting.documents[0].workflow = resolved.workflow;
        conflicting.validate_native().unwrap();
        conflicting.documents[0].workflow.plan.steps.pop();
        assert!(!conflicting.documents[0].workflow.plan.steps.is_empty());
        conflicting.documents[0]
            .workflow
            .validate_structure()
            .unwrap();
        assert!(
            conflicting.validate_native().is_err(),
            "A nonempty conflicting implementation must still be rejected"
        );
        conflicting.store(&mut workspace.attachments).unwrap();
        assert!(super::super::workspace::save_workspace(&workspace).is_err());
    }
    #[test]
    fn invalid_identity_navigation_versions_and_duplicate_sessions_are_rejected() {
        let mut invalid = session();
        invalid.documents.push(invalid.documents[0].clone());
        assert!(invalid.encode().is_err());
        invalid = session();
        invalid.destination = Some(999);
        assert!(invalid.encode().is_err());
        invalid = session();
        invalid.active_tab = Some("absent".into());
        assert!(invalid.encode().is_err());
        let mut bytes = session().encode().unwrap();
        bytes[MAGIC.len() - 1] = MAGIC[MAGIC.len() - 1] - 1;
        assert!(Session::decode(&bytes).is_err());
        let mut attachments = BTreeMap::new();
        session().store(&mut attachments).unwrap();
        let mut unsupported = attachments.clone();
        unsupported.values_mut().next().unwrap().kind = "cloning-workflow-session-v4".into();
        assert!(Session::from_attachments(&unsupported).is_err());
        let attachment = attachments.values().next().unwrap().clone();
        attachments.insert("duplicate".into(), attachment);
        assert!(Session::from_attachments(&attachments).is_err());
    }
    #[test]
    fn more_than_twelve_real_workflow_documents_are_supported_and_bounded() {
        let mut state = Session::default();
        for id in 1..=13 {
            state.documents.push(Document {
                id,
                workflow: Workflow::new(format!("Assembly {id}")),
            });
        }
        assert_eq!(
            Session::decode(&state.encode().unwrap())
                .unwrap()
                .documents
                .len(),
            13
        );
        for id in 14..=MAX_DOCUMENTS as u64 + 1 {
            state.documents.push(Document {
                id,
                workflow: Workflow::new(format!("Assembly {id}")),
            });
        }
        assert!(state.encode().is_err());
    }
}

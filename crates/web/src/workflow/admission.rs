//! Local workflow-session accounting. Full receipt/workspace validation remains
//! at persistence and publication boundaries; typing does not clone other drafts.
use collagene_core::{documents::workflow_session, planning::workflow::Workflow};
use std::collections::BTreeMap;

#[derive(Clone, Default)]
pub(super) struct SessionBudget {
    documents: BTreeMap<u64, usize>,
}
impl SessionBudget {
    pub fn document_bytes(id: u64, workflow: &Workflow) -> usize {
        // A tuple has the same Postcard field sequence as a session Document.
        // Serialization failures conservatively fail admission rather than
        // understating retained data.
        postcard::experimental::serialized_size(&(id, workflow)).unwrap_or(usize::MAX)
    }
    pub fn record(&mut self, id: u64, bytes: usize) {
        self.documents.insert(id, bytes);
    }
    pub fn remove(&mut self, id: u64) {
        self.documents.remove(&id);
    }
    pub fn allows(&self, id: u64, replacement: usize, navigation: usize) -> Result<(), String> {
        if !self.documents.contains_key(&id) {
            return Err("Workflow is unavailable".into());
        }
        // The codec owns framing; navigation is measured without visiting DNA.
        let prefix = workflow_session::Session::frame_prefix_bytes(self.documents.len())?;
        let mut bytes = prefix.checked_add(navigation);
        for (current, size) in &self.documents {
            bytes = bytes.and_then(|total| {
                total.checked_add(if *current == id { replacement } else { *size })
            });
        }
        if bytes.is_none_or(|bytes| bytes > workflow_session::MAX_SESSION_BYTES) {
            return Err("Open cloning workflows exceed the 32 MiB workspace limit.".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn accounting_matches_the_current_codec_without_an_arbitrary_reserve() {
        let workflow = Workflow::new("Current".into());
        let session = workflow_session::Session {
            documents: vec![workflow_session::Document {
                id: 7,
                workflow: workflow.clone(),
            }],
            destination: Some(7),
            open_tabs: vec!["cloning-workflow:7".into()],
            active_tab: Some("cloning-workflow:7".into()),
        };
        let navigation = postcard::experimental::serialized_size(&(
            session.destination,
            &session.open_tabs,
            &session.active_tab,
        ))
        .unwrap();
        assert_eq!(
            session.encode().unwrap().len(),
            workflow_session::Session::frame_prefix_bytes(1).unwrap()
                + SessionBudget::document_bytes(7, &workflow)
                + navigation
        );
    }
    #[test]
    fn replacement_accounting_preserves_other_documents_and_rejects_overflow() {
        let mut budget = SessionBudget::default();
        budget.record(1, 100);
        budget.record(2, 200);
        assert!(budget.allows(1, 50, 20).is_ok());
        assert!(budget.allows(1, usize::MAX, 20).is_err());
        assert!(
            budget
                .allows(1, workflow_session::MAX_SESSION_BYTES - 200, 20)
                .is_err()
        );
        assert!(budget.allows(3, 10, 0).is_err());
        budget.remove(2);
        assert!(
            budget
                .allows(1, workflow_session::MAX_SESSION_BYTES - 100, 20)
                .is_ok()
        );
    }
}

//! A request pins each configuration owner whose credentials or endpoint it uses.
use std::sync::{
    Arc,
    atomic::{AtomicU64, Ordering},
};

#[derive(Clone, Default)]
pub(crate) struct Validity {
    revisions: Vec<(Arc<AtomicU64>, u64)>,
}
impl Validity {
    pub(crate) fn with_revision(mut self, revision: Arc<AtomicU64>, expected: u64) -> Self {
        self.revisions.push((revision, expected));
        self
    }
    pub(crate) fn current(&self) -> Result<(), String> {
        if self
            .revisions
            .iter()
            .any(|(revision, expected)| revision.load(Ordering::SeqCst) != *expected)
        {
            return Err("AI connection changed. Send the question again.".into());
        }
        Ok(())
    }
}

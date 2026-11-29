//! Private live native proposal sessions; serialized reports never restore them.
use crate::{
    server::response::bad,
    session::{Session, Store},
};
use collagene_core::planning::combinatorial::primer_proposals as native;
use rmcp::ErrorData;
use std::sync::{Arc, Mutex};

pub(crate) const MAX_SESSIONS: usize = 4;
pub(crate) struct Job {
    pub(crate) native: Option<native::Session>,
    pub(crate) context: String,
    pub(crate) reserved: usize,
}
impl Job {
    pub(crate) fn get(&self, context: &str) -> Result<&native::Session, ErrorData> {
        if self.context != context {
            return Err(bad("stale library-primer session context"));
        }
        self.native
            .as_ref()
            .ok_or_else(|| bad("library-primer session is closed"))
    }
    pub(crate) fn get_mut(&mut self, context: &str) -> Result<&mut native::Session, ErrorData> {
        if self.context != context {
            return Err(bad("stale library-primer session context"));
        }
        self.native
            .as_mut()
            .ok_or_else(|| bad("library-primer session is closed"))
    }
}
/// Reservation exists before native initialization, and drops on every failed
/// construction path. Pending starts count toward the live-job ceiling.
pub(crate) struct Reservation {
    store: Arc<Mutex<Store>>,
    pub(crate) id: String,
    bytes: usize,
    committed: bool,
}
impl Reservation {
    pub(crate) fn begin(session: &Session, bytes: usize) -> Result<Self, ErrorData> {
        let mut store = session.store.lock().unwrap();
        if store.primer_proposals.len() + store.primer_proposal_pending >= MAX_SESSIONS {
            return Err(bad(
                "close a library-primer session before starting another; at most four live or pending sessions",
            ));
        }
        let serial = store
            .primer_proposal_serial
            .checked_add(1)
            .ok_or_else(|| bad("library-primer session identifier exhausted"))?;
        store.reserve(bytes)?;
        store.primer_proposal_serial = serial;
        store.primer_proposal_pending += 1;
        Ok(Self {
            store: session.store.clone(),
            id: format!("library-primers-{serial}"),
            bytes,
            committed: false,
        })
    }
    pub(crate) fn commit(mut self, native: native::Session) {
        let context = native.summary().context_revision;
        let mut store = self.store.lock().unwrap();
        store.primer_proposals.insert(
            self.id.clone(),
            Arc::new(Mutex::new(Job {
                native: Some(native),
                context,
                reserved: self.bytes,
            })),
        );
        store.primer_proposal_pending -= 1;
        self.committed = true;
    }
}
impl Drop for Reservation {
    fn drop(&mut self) {
        if !self.committed {
            let mut store = self.store.lock().unwrap();
            store.used -= self.bytes;
            store.primer_proposal_pending -= 1;
        }
    }
}
impl Session {
    pub(crate) fn primer_job(&self, id: &str) -> Result<Arc<Mutex<Job>>, ErrorData> {
        self.store
            .lock()
            .unwrap()
            .primer_proposals
            .get(id)
            .cloned()
            .ok_or_else(|| bad("unknown live library-primer session"))
    }
    pub(crate) fn close_primer_job(&self, id: &str, context: &str) -> Result<(), ErrorData> {
        let job = self.primer_job(id)?;
        // Match advance/inspect/apply lock ordering: release Store before waiting
        // on the job, then take Store only while holding this exact job guard.
        let mut guard = job.lock().unwrap();
        guard.get(context)?;
        let mut store = self.store.lock().unwrap();
        if !store
            .primer_proposals
            .get(id)
            .is_some_and(|current| Arc::ptr_eq(current, &job))
        {
            return Err(bad("library-primer session was already closed"));
        }
        // Drop native memory before making its reservation reusable. Already
        // queued holders of the Arc see None and cannot resume an old session.
        guard.native.take();
        store.primer_proposals.remove(id);
        store.used -= guard.reserved;
        Ok(())
    }
}

#[cfg(test)]
mod tests;

//! One private sequence-import job. Serialized inspections cannot restore it.
use super::{Session, Store, references::WorkspaceRef};
use crate::server::response::bad;
use collagene_core::formats::migration as native;
use rmcp::ErrorData;
use std::{
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};
const IDLE_LIFETIME: Duration = Duration::from_secs(10 * 60);

pub(crate) struct Job {
    pub(crate) id: String,
    pub(crate) workspace: WorkspaceRef,
    pub(crate) context: String,
    pub(crate) native: Option<native::Session>,
    reserved: usize,
    pub(crate) last_used: Instant,
}
impl Job {
    pub(crate) fn check(
        &mut self,
        id: &str,
        context: &str,
        workspace: &WorkspaceRef,
        now: Instant,
    ) -> Result<(), ErrorData> {
        if self.id != id
            || self.context != context
            || self.workspace.id != workspace.id
            || self.workspace.revision != workspace.revision
            || self.native.is_none()
        {
            return Err(bad(
                "sequence import job, workspace or review context changed",
            ));
        }
        // Only a complete live handle/workspace/context match renews the lease.
        // A later invalid row/profile/decision does not undo authenticated activity;
        // guessed identifiers or stale bindings never extend this job's lifetime.
        self.last_used = now;
        Ok(())
    }
}
pub(crate) struct Reservation {
    store: Arc<Mutex<Store>>,
    pub(crate) id: String,
    bytes: usize,
    committed: bool,
}
impl Reservation {
    pub(crate) fn begin(session: &Session, bytes: usize) -> Result<Self, ErrorData> {
        session.expire_migration(Instant::now());
        let mut store = session.store.lock().unwrap();
        if store.migration.is_some() || store.migration_pending {
            return Err(bad(
                "close the current sequence import before starting another",
            ));
        }
        let serial = store
            .migration_serial
            .checked_add(1)
            .ok_or_else(|| bad("sequence import identifier exhausted"))?;
        store.reserve(bytes)?;
        store.migration_pending = true;
        store.migration_serial = serial;
        Ok(Self {
            store: session.store.clone(),
            id: format!("sequence-import-{serial}"),
            bytes,
            committed: false,
        })
    }
    pub(crate) fn commit(mut self, native: native::Session, workspace: WorkspaceRef) {
        let mut store = self.store.lock().unwrap();
        store.migration = Some(Arc::new(Mutex::new(Job {
            id: self.id.clone(),
            workspace,
            context: native.context_revision().into(),
            native: Some(native),
            reserved: self.bytes,
            last_used: Instant::now(),
        })));
        store.migration_pending = false;
        self.committed = true;
    }
}
impl Drop for Reservation {
    fn drop(&mut self) {
        if !self.committed {
            let mut store = self.store.lock().unwrap();
            store.used -= self.bytes;
            store.migration_pending = false;
        }
    }
}
impl Session {
    fn expire_migration(&self, now: Instant) {
        let pending = self.store.lock().unwrap().migration.clone();
        if let Some(job) = pending {
            // Never retire memory while native work holds its job lease.
            if let Ok(mut guard) = job.try_lock() {
                if now.saturating_duration_since(guard.last_used) >= IDLE_LIFETIME {
                    self.retire_migration(&job, &mut guard);
                }
            }
        }
    }
    pub(crate) fn migration_job(&self, id: &str) -> Result<Arc<Mutex<Job>>, ErrorData> {
        self.expire_migration(Instant::now());
        let job = self
            .store
            .lock()
            .unwrap()
            .migration
            .clone()
            .ok_or_else(|| bad("no live sequence import"))?;
        // Do not hold Store while waiting on a native job or performing science.
        if job.lock().unwrap().id != id {
            return Err(bad("unknown sequence import"));
        }
        Ok(job)
    }
    pub(crate) fn retire_migration(&self, job: &Arc<Mutex<Job>>, guard: &mut Job) {
        let mut store = self.store.lock().unwrap();
        // A caller holds this job mutex: close and replacement cannot race it.
        // Retired Arc holders see None before the reserved bytes are reusable.
        guard.native.take();
        if store
            .migration
            .as_ref()
            .is_some_and(|current| Arc::ptr_eq(current, job))
        {
            store.migration = None;
            store.used -= guard.reserved;
        }
    }
}

#[cfg(test)]
mod tests;

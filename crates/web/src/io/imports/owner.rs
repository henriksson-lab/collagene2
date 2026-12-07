//! App-owned sequence import tasks. Heap flags outlive disposed UI storage.
use super::model::{FileImports, ImportPin};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

#[derive(Clone, Copy)]
pub(crate) struct ImportOwner {
    alive: StoredValue<Arc<AtomicBool>>,
    tasks: StoredValue<FileImports>,
    epoch: RwSignal<u64>,
    restoring: RwSignal<bool>,
}
pub(crate) struct ImportTask {
    owner: ImportOwner,
    pin: ImportPin,
}
impl ImportOwner {
    pub(crate) fn new(epoch: RwSignal<u64>, restoring: RwSignal<bool>) -> Self {
        let alive = Arc::new(AtomicBool::new(true));
        let cleanup = alive.clone();
        let tasks = StoredValue::new(FileImports::default());
        on_cleanup(move || {
            cleanup.store(false, Ordering::Relaxed);
            let _ = tasks.try_update_value(FileImports::cancel);
        });
        Effect::new(move |_| {
            let current_epoch = if restoring.get() {
                None
            } else {
                Some(epoch.get())
            };
            let connection = crate::library::library_client::analysis_connection();
            tasks.update_value(|tasks| tasks.retain_scope(current_epoch, connection));
        });
        Self {
            alive: StoredValue::new(alive),
            tasks,
            epoch,
            restoring,
        }
    }
    pub(crate) fn start(self) -> Result<ImportTask, String> {
        if self.restoring.try_get_untracked() != Some(false) {
            return Err("Wait for the workspace operation to finish.".into());
        }
        let epoch = self
            .epoch
            .try_get_untracked()
            .ok_or("Workspace is unavailable.")?;
        let owner = self
            .alive
            .try_get_value()
            .ok_or("Workspace is unavailable.")?;
        let connection = untrack(crate::library::library_client::analysis_connection);
        let pin = self
            .tasks
            .try_update_value(|tasks| tasks.start(epoch, connection, owner))
            .ok_or("Workspace is unavailable.")??;
        Ok(ImportTask { owner: self, pin })
    }
}
impl ImportTask {
    pub(crate) fn current(&self) -> bool {
        self.pin.active()
            && self.owner.restoring.try_get_untracked() == Some(false)
            && self
                .owner
                .tasks
                .try_with_value(|tasks| {
                    tasks.current(
                        &self.pin,
                        self.owner.epoch.try_get_untracked(),
                        untrack(crate::library::library_client::analysis_connection),
                    )
                })
                .unwrap_or(false)
    }
    pub(crate) fn cancellation(&self) -> Arc<AtomicBool> {
        self.pin.run.clone()
    }
}
impl Drop for ImportTask {
    fn drop(&mut self) {
        self.pin.run.store(false, Ordering::Relaxed);
        let _ = self
            .owner
            .tasks
            .try_update_value(|tasks| tasks.finish(&self.pin));
    }
}

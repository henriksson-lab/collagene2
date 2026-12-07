//! Independent file-import lifetimes within one live workspace and connection.
#[cfg(target_arch = "wasm32")]
mod controller;

use std::{
    collections::BTreeMap,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};

#[derive(Clone, Copy, PartialEq, Eq)]
struct Scope {
    epoch: u64,
    connection: (u64, bool),
}

pub(super) struct ImportPin {
    id: u64,
    scope: Scope,
    owner: Arc<AtomicBool>,
    pub(super) run: Arc<AtomicBool>,
}
impl ImportPin {
    /// Check these heap-owned flags before accessing any disposed UI signals.
    pub(super) fn active(&self) -> bool {
        self.owner.load(Ordering::Relaxed) && self.run.load(Ordering::Relaxed)
    }
}

#[derive(Default)]
pub(super) struct FileImports {
    scope: Option<Scope>,
    next: u64,
    active: BTreeMap<u64, Arc<AtomicBool>>,
}
impl FileImports {
    pub(super) fn retain_scope(&mut self, epoch: Option<u64>, connection: (u64, bool)) {
        let scope = epoch
            .filter(|_| connection.1)
            .map(|epoch| Scope { epoch, connection });
        if self.scope != scope {
            self.cancel();
            self.scope = scope;
        }
    }

    pub(super) fn start(
        &mut self,
        epoch: u64,
        connection: (u64, bool),
        owner: Arc<AtomicBool>,
    ) -> Result<ImportPin, String> {
        if !owner.load(Ordering::Relaxed) || !connection.1 {
            return Err("Connect to the lab before importing a workflow.".into());
        }
        self.retain_scope(Some(epoch), connection);
        self.next = self
            .next
            .checked_add(1)
            .ok_or("Workflow import limit reached.")?;
        let run = Arc::new(AtomicBool::new(true));
        self.active.insert(self.next, run.clone());
        Ok(ImportPin {
            id: self.next,
            scope: Scope { epoch, connection },
            owner,
            run,
        })
    }

    pub(super) fn current(
        &self,
        pin: &ImportPin,
        epoch: Option<u64>,
        connection: (u64, bool),
    ) -> bool {
        pin.active()
            && epoch == Some(pin.scope.epoch)
            && connection == pin.scope.connection
            && self.scope == Some(pin.scope)
            && self
                .active
                .get(&pin.id)
                .is_some_and(|run| Arc::ptr_eq(run, &pin.run))
    }

    pub(super) fn finish(&mut self, pin: &ImportPin) {
        if self
            .active
            .get(&pin.id)
            .is_some_and(|run| Arc::ptr_eq(run, &pin.run))
        {
            self.active.remove(&pin.id);
        }
        pin.run.store(false, Ordering::Relaxed);
    }

    pub(super) fn cancel(&mut self) {
        for (_, run) in std::mem::take(&mut self.active) {
            run.store(false, Ordering::Relaxed);
        }
    }
}
impl Drop for FileImports {
    fn drop(&mut self) {
        self.cancel();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn owner() -> Arc<AtomicBool> {
        Arc::new(AtomicBool::new(true))
    }

    #[test]
    fn replaced_workspace_cannot_receive_an_old_success_or_error() {
        let mut imports = FileImports::default();
        let pin = imports.start(4, (7, true), owner()).unwrap();
        assert!(imports.current(&pin, Some(4), (7, true)));
        assert!(!imports.current(&pin, Some(5), (7, true)));
        imports.retain_scope(Some(5), (7, true));
        assert!(!pin.active());
        assert!(!imports.current(&pin, Some(4), (7, true)));
    }

    #[test]
    fn disposal_blocks_completion_before_any_ui_signal_is_accessed() {
        let mut imports = FileImports::default();
        let owner = owner();
        let pin = imports.start(4, (7, true), owner.clone()).unwrap();
        owner.store(false, Ordering::Relaxed);
        assert!(!pin.active());
        assert!(!imports.current(&pin, Some(4), (7, true)));
        imports.cancel();
        assert!(!pin.run.load(Ordering::Relaxed));
    }

    #[test]
    fn overlapping_imports_finish_independently_in_either_order() {
        for first_finishes_first in [false, true] {
            let mut imports = FileImports::default();
            let owner = owner();
            let first = imports.start(4, (7, true), owner.clone()).unwrap();
            let second = imports.start(4, (7, true), owner).unwrap();
            assert_ne!(first.id, second.id);
            assert!(imports.current(&first, Some(4), (7, true)));
            assert!(imports.current(&second, Some(4), (7, true)));
            let (completed, pending) = if first_finishes_first {
                (&first, &second)
            } else {
                (&second, &first)
            };
            imports.finish(completed);
            assert!(!imports.current(completed, Some(4), (7, true)));
            assert!(imports.current(pending, Some(4), (7, true)));
            imports.finish(pending);
            assert!(!imports.current(pending, Some(4), (7, true)));
            assert!(imports.active.is_empty());
        }
    }

    #[test]
    fn reconnecting_to_the_same_lab_invalidates_old_dispatch_authority() {
        let mut imports = FileImports::default();
        let pin = imports.start(4, (7, true), owner()).unwrap();
        assert!(!imports.current(&pin, Some(4), (8, true)));
        imports.retain_scope(Some(4), (8, true));
        assert!(!pin.active());
        let current = imports.start(4, (8, true), owner()).unwrap();
        assert!(imports.current(&current, Some(4), (8, true)));
    }

    #[test]
    fn cancelling_chat_import_preserves_concurrent_file_import() {
        let mut imports = FileImports::default();
        let owner = owner();
        let chat = imports.start(4, (7, true), owner.clone()).unwrap();
        let file = imports.start(4, (7, true), owner).unwrap();
        // Chat generation/source replacement cancels its own native decode only.
        chat.run.store(false, Ordering::Relaxed);
        assert!(!imports.current(&chat, Some(4), (7, true)));
        assert!(imports.current(&file, Some(4), (7, true)));
        imports.finish(&chat);
        assert!(imports.current(&file, Some(4), (7, true)));
        imports.cancel();
        assert!(!file.active());
    }

    #[test]
    fn another_import_identity_cannot_authorize_a_finished_pin() {
        let mut imports = FileImports::default();
        let first = imports.start(4, (7, true), owner()).unwrap();
        imports.finish(&first);
        let second = imports.start(4, (7, true), owner()).unwrap();
        assert!(!imports.current(&first, Some(4), (7, true)));
        assert!(imports.current(&second, Some(4), (7, true)));
        drop(imports);
        assert!(!second.active());
    }
}

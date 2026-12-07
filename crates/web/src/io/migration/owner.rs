//! Migration completion guards outlive their disposed reactive owner.
#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
#[cfg(not(target_arch = "wasm32"))]
use reactive_graph::{
    owner::{StoredValue, on_cleanup},
    traits::*,
};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

#[derive(Clone, Copy)]
pub(crate) struct MigrationOwner {
    alive: StoredValue<Arc<AtomicBool>>,
}
#[derive(Clone)]
pub(crate) struct MigrationTask {
    alive: Arc<AtomicBool>,
}
impl MigrationOwner {
    pub(crate) fn new() -> Self {
        let alive = Arc::new(AtomicBool::new(true));
        let cleanup = alive.clone();
        on_cleanup(move || cleanup.store(false, Ordering::Relaxed));
        Self {
            alive: StoredValue::new(alive),
        }
    }
    pub(crate) fn task(self) -> MigrationTask {
        MigrationTask {
            alive: self.alive.get_value(),
        }
    }
    pub(crate) fn active(self) -> bool {
        self.alive
            .try_with_value(|alive| alive.load(Ordering::Relaxed))
            .unwrap_or(false)
    }
}
impl MigrationTask {
    /// Check before touching any captured signal or stored value after an await.
    pub(crate) fn active(&self) -> bool {
        self.alive.load(Ordering::Relaxed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(target_arch = "wasm32"))]
    use reactive_graph::{owner::Owner, signal::RwSignal};

    #[test]
    fn disposed_migration_discards_choose_and_reassess_completions() {
        for operation in ["choose", "reassess"] {
            for response in [Ok("review ready"), Err("late failure")] {
                let owner = Owner::new();
                let (migration, generation, status) = owner.with(|| {
                    (
                        MigrationOwner::new(),
                        RwSignal::new(1u32),
                        RwSignal::new(String::new()),
                    )
                });
                // The mounted view obtains this handle before spawning either job.
                let task = migration.task();
                owner.cleanup();
                assert!(generation.try_get_untracked().is_none());
                if task.active() && generation.get_untracked() == 1 {
                    status.set(response.unwrap_or_else(|error| error).to_owned());
                    panic!("Disposed {operation} published a response");
                }
                assert!(!task.active());
                assert!(!migration.active());
            }
        }
    }
}

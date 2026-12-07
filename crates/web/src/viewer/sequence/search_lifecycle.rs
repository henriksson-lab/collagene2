//! Find's native request lifetime is independent of disposed reactive storage.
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
pub(crate) struct SearchOwner {
    runs: StoredValue<Runs>,
}
struct Runs {
    alive: Arc<AtomicBool>,
    active: Option<Arc<AtomicBool>>,
}
impl Default for Runs {
    fn default() -> Self {
        Self {
            alive: Arc::new(AtomicBool::new(true)),
            active: None,
        }
    }
}
impl Runs {
    fn cancel(&mut self) {
        if let Some(active) = self.active.take() {
            active.store(false, Ordering::Relaxed);
        }
    }
    fn close(&mut self) {
        self.alive.store(false, Ordering::Relaxed);
        self.cancel();
    }
    fn start(&mut self) -> SearchTask {
        self.cancel();
        let active = Arc::new(AtomicBool::new(true));
        self.active = Some(active.clone());
        SearchTask {
            owner: self.alive.clone(),
            active,
        }
    }
}
impl Drop for Runs {
    fn drop(&mut self) {
        self.close();
    }
}
impl SearchOwner {
    pub(crate) fn new() -> Self {
        let runs = StoredValue::new(Runs::default());
        on_cleanup(move || {
            let _ = runs.try_update_value(Runs::close);
        });
        Self { runs }
    }
    pub(crate) fn start(self) -> Option<SearchTask> {
        self.runs.try_update_value(Runs::start)
    }
    pub(crate) fn cancel(self) {
        let _ = self.runs.try_update_value(Runs::cancel);
    }
}
pub(crate) struct SearchTask {
    owner: Arc<AtomicBool>,
    active: Arc<AtomicBool>,
}
impl SearchTask {
    /// Call before accessing signals captured by an asynchronous completion.
    pub(crate) fn current(&self) -> bool {
        self.owner.load(Ordering::Relaxed) && self.active.load(Ordering::Relaxed)
    }
    pub(crate) fn cancellation(&self) -> Arc<AtomicBool> {
        self.active.clone()
    }
}
impl Drop for SearchTask {
    fn drop(&mut self) {
        self.active.store(false, Ordering::Relaxed);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(target_arch = "wasm32"))]
    use reactive_graph::{owner::Owner, signal::RwSignal};
    #[test]
    fn disposed_owner_discards_late_success_and_error_before_reading_signals() {
        for response in [Ok("matches"), Err("late failure")] {
            let owner = Owner::new();
            let (search, signal) =
                owner.with(|| (SearchOwner::new(), RwSignal::new(String::new())));
            let task = search.start().unwrap();
            let cancelled = task.cancellation();
            owner.cleanup();
            assert!(signal.try_get_untracked().is_none());
            // This is the completion ordering used by Find. A normal get/set
            // below would panic after cleanup if the heap-owned guard failed.
            if task.current() {
                signal.set(response.unwrap_or_else(|error| error).to_owned());
            }
            assert!(!task.current());
            assert!(!cancelled.load(Ordering::Relaxed));
            assert!(search.start().is_none());
        }
    }
    #[test]
    fn superseded_and_cancelled_tasks_cannot_clear_a_new_run() {
        let owner = Owner::new();
        let search = owner.with(SearchOwner::new);
        let first = search.start().unwrap();
        let second = search.start().unwrap();
        assert!(!first.current());
        assert!(second.current());
        drop(first);
        assert!(second.current());
        search.cancel();
        assert!(!second.current());
        let third = search.start().unwrap();
        drop(second);
        assert!(third.current());
        owner.cleanup();
        assert!(!third.current());
    }
}

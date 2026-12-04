//! Bounded per-workflow capture lanes. Source events are frozen at the gesture;
//! each queued request starts from the workflow left by its predecessor.
use collagene_core::{
    material::lineage::EventBinding,
    planning::workflow::{MAX_FILE_BYTES, enzyme_selection::DigestCapture},
};
use std::{
    collections::{BTreeMap, VecDeque},
    future::Future,
    pin::Pin,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
    task::{Context, Poll, Waker},
};

#[derive(Default)]
struct CompletionState {
    result: Option<Result<(), String>>,
    waker: Option<Waker>,
}
#[derive(Clone, Default)]
pub(super) struct CaptureCompletion(Arc<Mutex<CompletionState>>);
impl CaptureCompletion {
    fn complete(&self, result: Result<(), String>) {
        let wake = {
            let mut state = self
                .0
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            if state.result.is_some() {
                return;
            }
            state.result = Some(result);
            state.waker.take()
        };
        if let Some(wake) = wake {
            wake.wake();
        }
    }
}
impl Future for CaptureCompletion {
    type Output = Result<(), String>;
    fn poll(self: Pin<&mut Self>, context: &mut Context<'_>) -> Poll<Self::Output> {
        let mut state = self
            .0
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some(result) = state.result.take() {
            Poll::Ready(result)
        } else {
            state.waker = Some(context.waker().clone());
            Poll::Pending
        }
    }
}
#[derive(Clone)]
pub(super) struct PendingCapture {
    pub source: EventBinding,
    pub range: Option<(usize, usize)>,
    pub digest: Option<DigestCapture>,
    pub epoch: u64,
    pub connection: (u64, bool),
    pub bytes: usize,
    pub completion: CaptureCompletion,
}
#[derive(Default)]
struct Lane {
    pending: VecDeque<PendingCapture>,
    active: Option<Arc<AtomicBool>>,
}
#[derive(Default)]
pub(super) struct CaptureQueue {
    lanes: BTreeMap<u64, Lane>,
}
impl Drop for CaptureQueue {
    fn drop(&mut self) {
        self.clear();
    }
}
impl CaptureQueue {
    pub fn enqueue(&mut self, id: u64, pending: PendingCapture) -> Result<(), String> {
        let count = self
            .lanes
            .values()
            .map(|lane| lane.pending.len())
            .sum::<usize>();
        let bytes = self
            .lanes
            .values()
            .flat_map(|lane| &lane.pending)
            .try_fold(pending.bytes, |total, pending| {
                total.checked_add(pending.bytes)
            });
        if count >= 16 || bytes.is_none_or(|bytes| bytes > MAX_FILE_BYTES) {
            return Err("Wait for the pending components to finish collecting.".into());
        }
        self.lanes.entry(id).or_default().pending.push_back(pending);
        Ok(())
    }
    pub fn collecting(&self, id: u64) -> bool {
        self.lanes
            .get(&id)
            .is_some_and(|lane| !lane.pending.is_empty())
    }
    pub fn start(&mut self, id: u64) -> Option<(PendingCapture, Arc<AtomicBool>)> {
        let lane = self.lanes.get_mut(&id)?;
        if lane.active.is_some() {
            return None;
        }
        let pending = lane.pending.front()?.clone();
        let active = Arc::new(AtomicBool::new(true));
        lane.active = Some(active.clone());
        Some((pending, active))
    }
    pub fn finish(
        &mut self,
        id: u64,
        active: &Arc<AtomicBool>,
        result: Result<(), String>,
    ) -> bool {
        let Some(lane) = self.lanes.get_mut(&id) else {
            return false;
        };
        if !lane
            .active
            .as_ref()
            .is_some_and(|current| Arc::ptr_eq(current, active))
        {
            return false;
        }
        lane.active = None;
        if let Some(pending) = lane.pending.pop_front() {
            pending.completion.complete(result);
        }
        if lane.pending.is_empty() {
            self.lanes.remove(&id);
        }
        true
    }
    pub fn remove(&mut self, id: u64) {
        if let Some(lane) = self.lanes.remove(&id) {
            if let Some(active) = lane.active {
                active.store(false, Ordering::Relaxed);
            }
            for pending in lane.pending {
                pending.completion.complete(Err("Workflow closed".into()));
            }
        }
    }
    pub fn clear(&mut self) {
        for lane in self.lanes.values() {
            if let Some(active) = &lane.active {
                active.store(false, Ordering::Relaxed);
            }
        }
        for lane in self.lanes.values() {
            for pending in &lane.pending {
                pending
                    .completion
                    .complete(Err("Workspace changed while collecting source".into()));
            }
        }
        self.lanes.clear();
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn pending(event: &str, bytes: usize) -> PendingCapture {
        PendingCapture {
            source: EventBinding {
                document_id: "doc".into(),
                event_id: event.into(),
                revision: "revision".into(),
            },
            range: None,
            digest: None,
            epoch: 1,
            connection: (2, true),
            bytes,
            completion: CaptureCompletion::default(),
        }
    }
    #[test]
    fn one_active_capture_per_workflow_preserves_gesture_order() {
        let mut queue = CaptureQueue::default();
        queue.enqueue(1, pending("first", 20)).unwrap();
        queue.enqueue(1, pending("second", 20)).unwrap();
        queue.enqueue(2, pending("other workflow", 20)).unwrap();
        let (first, active) = queue.start(1).unwrap();
        assert_eq!(first.source.event_id, "first");
        assert!(queue.start(1).is_none());
        assert!(queue.start(2).is_some());
        assert!(queue.finish(1, &active, Ok(())));
        let (second, active) = queue.start(1).unwrap();
        assert_eq!(second.source.event_id, "second");
        assert!(queue.finish(1, &active, Ok(())));
        assert!(!queue.collecting(1));
    }
    #[test]
    fn replacement_cancels_active_work_and_old_completion_cannot_retire_new_lane() {
        let mut queue = CaptureQueue::default();
        queue.enqueue(1, pending("old", 20)).unwrap();
        let (_, old) = queue.start(1).unwrap();
        queue.clear();
        assert!(!old.load(Ordering::Relaxed));
        queue.enqueue(1, pending("new", 20)).unwrap();
        let (_, new) = queue.start(1).unwrap();
        assert!(!queue.finish(1, &old, Ok(())));
        assert!(queue.collecting(1));
        assert!(new.load(Ordering::Relaxed));
    }
    #[test]
    fn library_import_waits_until_capture_commit_or_cancellation() {
        let mut queue = CaptureQueue::default();
        let item = pending("library", 20);
        let mut completion = item.completion.clone();
        queue.enqueue(1, item).unwrap();
        let (_, active) = queue.start(1).unwrap();
        let mut context = Context::from_waker(Waker::noop());
        assert!(Pin::new(&mut completion).poll(&mut context).is_pending());
        queue.finish(1, &active, Ok(()));
        assert!(matches!(
            Pin::new(&mut completion).poll(&mut context),
            Poll::Ready(Ok(()))
        ));
        let item = pending("cancelled library", 20);
        let mut completion = item.completion.clone();
        queue.enqueue(1, item).unwrap();
        queue.clear();
        assert!(matches!(
            Pin::new(&mut completion).poll(&mut context),
            Poll::Ready(Err(_))
        ));
    }
    #[test]
    fn dropping_the_queue_releases_an_import_waiter() {
        let pending = pending("closing controller", 20);
        let mut completion = pending.completion.clone();
        let mut queue = CaptureQueue::default();
        queue.enqueue(1, pending).unwrap();
        let (_, active) = queue.start(1).unwrap();
        drop(queue);
        assert!(!active.load(Ordering::Relaxed));
        let mut context = Context::from_waker(Waker::noop());
        assert!(matches!(
            Pin::new(&mut completion).poll(&mut context),
            Poll::Ready(Err(_))
        ));
    }
    #[test]
    fn queue_admission_counts_active_entries_and_checks_aggregate_overflow() {
        let mut queue = CaptureQueue::default();
        queue.enqueue(1, pending("first", MAX_FILE_BYTES)).unwrap();
        let (_, active) = queue.start(1).unwrap();
        assert!(queue.enqueue(2, pending("oversized", 1)).is_err());
        assert!(queue.enqueue(2, pending("overflow", usize::MAX)).is_err());
        queue.finish(1, &active, Ok(()));
        for _ in 0..16 {
            queue.enqueue(1, pending("bounded", 1)).unwrap();
        }
        assert!(queue.enqueue(2, pending("seventeenth", 1)).is_err());
    }
}

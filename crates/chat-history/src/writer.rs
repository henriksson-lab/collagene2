//! One bounded native writer owns server recording I/O. Enqueueing never opens,
//! serializes or syncs a file; terminal commands have slots reserved at admission.
use crate::{Error, MAX_EVENT_BYTES, Result, Status, Store, Turn};
use serde_json::Value;
use std::{
    collections::{BTreeMap, BTreeSet, VecDeque},
    path::Path,
    sync::{Arc, Condvar, Mutex},
    time::{Duration, Instant},
};
use tokio::sync::oneshot;

const MAX_QUEUED_BYTES: usize = 32 << 20;
const MAX_COMMANDS: usize = 256;
const MAX_TURNS: usize = 8;
const RETRY_INTERVAL: Duration = Duration::from_millis(100);
const SHUTDOWN_GRACE: Duration = Duration::from_secs(2);

#[derive(Clone)]
pub struct Writer(Arc<Handle>);
#[derive(Clone)]
pub struct QueuedTurn(Arc<Recording>);
struct Recording {
    writer: Writer,
    id: u64,
}
struct Handle {
    queue: Arc<Queue>,
}
struct Queue {
    state: Mutex<QueueState>,
    ready: Condvar,
}
#[derive(Default)]
struct QueueState {
    commands: VecDeque<Envelope>,
    bytes: usize,
    next_id: u64,
    active: BTreeSet<u64>,
    accepting: BTreeSet<u64>,
    closing: bool,
}
struct Envelope {
    bytes: usize,
    command: Command,
}
enum Command {
    Begin {
        id: u64,
        owner: String,
        story: String,
        metadata: Value,
    },
    Event {
        id: u64,
        kind: String,
        payload: Value,
    },
    Finish {
        id: u64,
        status: Status,
    },
    Flush(oneshot::Sender<Result<()>>),
}
impl Drop for Handle {
    fn drop(&mut self) {
        let mut state = self
            .queue
            .state
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        state.closing = true;
        self.queue.ready.notify_one();
    }
}
impl Drop for Recording {
    fn drop(&mut self) {
        self.writer.end(self.id, Status::Cancelled);
    }
}
impl Writer {
    /// Call once during native host startup, never from an HTTP request future.
    pub fn open(root: &Path) -> Result<Self> {
        let ownership = Store::writer_lock(root)?;
        let store = Store::open(root)?;
        store.recover_interrupted()?;
        Self::start(store, Some(ownership))
    }
    fn start(store: Store, ownership: Option<std::fs::File>) -> Result<Self> {
        // Contention delays this one native writer, never an async runtime worker.
        // A short attempt leaves time to repair terminal writes during shutdown.
        store.with(|db| {
            db.busy_timeout(RETRY_INTERVAL)?;
            Ok(())
        })?;
        let queue = Arc::new(Queue {
            state: Mutex::new(QueueState::default()),
            ready: Condvar::new(),
        });
        let worker_queue = queue.clone();
        std::thread::Builder::new()
            .name("collagene-ai-history".into())
            .spawn(move || {
                Worker {
                    store,
                    queue: worker_queue,
                    turns: BTreeMap::new(),
                    pending: BTreeMap::new(),
                    warned: false,
                    _ownership: ownership,
                }
                .run();
            })?;
        Ok(Self(Arc::new(Handle { queue })))
    }
    pub fn begin(&self, owner: &str, story: &str, metadata: Value) -> Result<QueuedTurn> {
        if !crate::storage::identifier(owner)
            || !crate::storage::identifier(story)
            || !metadata.is_object()
        {
            return Err(Error::Invalid(
                "Invalid AI history conversation identity or metadata",
            ));
        }
        let bytes = payload_charge(&metadata, 64 << 10)? + owner.len() + story.len() + 128;
        let mut state = self
            .0
            .queue
            .state
            .lock()
            .map_err(|_| Error::Invalid("AI history queue is unavailable"))?;
        if state.closing || state.active.len() >= MAX_TURNS || !state.can_add(bytes) {
            return Err(Error::Limit("recording queue"));
        }
        let id = state
            .next_id
            .checked_add(1)
            .ok_or(Error::Limit("recording identity"))?;
        state.next_id = id;
        state.active.insert(id);
        state.accepting.insert(id);
        state.push(
            bytes,
            Command::Begin {
                id,
                owner: owner.into(),
                story: story.into(),
                metadata,
            },
        );
        self.0.queue.ready.notify_one();
        Ok(QueuedTurn(Arc::new(Recording {
            writer: self.clone(),
            id,
        })))
    }
    /// A barrier for already accepted events and terminal writes. A failed
    /// terminal remains owned by the worker for retry even if this returns Err.
    pub async fn flush(&self) -> Result<()> {
        self.flush_request()?
            .await
            .map_err(|_| Error::Invalid("AI history writer stopped"))?
    }
    fn flush_request(&self) -> Result<oneshot::Receiver<Result<()>>> {
        let (sender, receiver) = oneshot::channel();
        let mut state = self
            .0
            .queue
            .state
            .lock()
            .map_err(|_| Error::Invalid("AI history queue is unavailable"))?;
        if state.closing || !state.can_add(0) {
            return Err(Error::Limit("recording queue"));
        }
        state.push(0, Command::Flush(sender));
        self.0.queue.ready.notify_one();
        Ok(receiver)
    }
    fn end(&self, id: u64, status: Status) {
        let mut state = self
            .0
            .queue
            .state
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        state.end(id, status);
        self.0.queue.ready.notify_one();
    }
}
impl QueuedTurn {
    pub fn event(&self, kind: &str, payload: Value) -> Result<()> {
        if kind.is_empty()
            || kind.len() > 64
            || !kind.bytes().all(|b| b.is_ascii_lowercase() || b == b'_')
        {
            self.finish(Status::Incomplete);
            return Err(Error::Invalid("Invalid AI history event kind"));
        }
        let bytes = match payload_charge(&payload, MAX_EVENT_BYTES) {
            Ok(bytes) => bytes + kind.len() + 128,
            Err(error) => {
                self.finish(Status::Incomplete);
                return Err(error);
            }
        };
        let queue = &self.0.writer.0.queue;
        let mut state = queue
            .state
            .lock()
            .map_err(|_| Error::Invalid("AI history queue is unavailable"))?;
        if !state.accepting.contains(&self.0.id) {
            return Err(Error::Invalid("AI history turn has already ended"));
        }
        if !state.can_add(bytes) {
            state.end(self.0.id, Status::Incomplete);
            queue.ready.notify_one();
            return Err(Error::Limit("recording queue"));
        }
        state.push(
            bytes,
            Command::Event {
                id: self.0.id,
                kind: kind.into(),
                payload,
            },
        );
        queue.ready.notify_one();
        Ok(())
    }
    pub fn finish(&self, status: Status) {
        self.0.writer.end(self.0.id, status);
    }
}
impl QueueState {
    fn end(&mut self, id: u64, status: Status) {
        if self.accepting.remove(&id) {
            // Every admitted turn reserves one terminal slot, independent of
            // the event/byte bounds, so saturation cannot lose cancellation.
            self.push(0, Command::Finish { id, status });
        }
    }
    fn can_add(&self, bytes: usize) -> bool {
        self.commands.len() < MAX_COMMANDS && bytes <= MAX_QUEUED_BYTES.saturating_sub(self.bytes)
    }
    fn push(&mut self, bytes: usize, command: Command) {
        self.bytes += bytes;
        self.commands.push_back(Envelope { bytes, command });
    }
}
/// Charge retained allocation, not JSON bytes. JSON encoding and its independent
/// on-disk bounds run on the writer. Conservatively allow for object tree nodes.
fn payload_charge(value: &Value, limit: usize) -> Result<usize> {
    fn charge(value: &Value, left: &mut usize, depth: usize) -> Result<()> {
        let own = match value {
            Value::String(value) => value.capacity(),
            Value::Array(values) => values
                .capacity()
                .checked_mul(std::mem::size_of::<Value>())
                .ok_or(Error::Limit("event memory"))?,
            Value::Object(values) => values
                .len()
                .checked_mul(192)
                .ok_or(Error::Limit("event memory"))?,
            _ => 0,
        };
        let own = own
            .checked_add(std::mem::size_of::<Value>())
            .ok_or(Error::Limit("event memory"))?;
        *left = left.checked_sub(own).ok_or(Error::Limit("event memory"))?;
        if depth > 128 {
            return Err(Error::Limit("event nesting"));
        }
        match value {
            Value::Array(values) => {
                for value in values {
                    charge(value, left, depth + 1)?;
                }
            }
            Value::Object(values) => {
                for (key, value) in values {
                    *left = left
                        .checked_sub(key.capacity())
                        .ok_or(Error::Limit("event memory"))?;
                    charge(value, left, depth + 1)?;
                }
            }
            _ => {}
        }
        Ok(())
    }
    let mut left = limit;
    charge(value, &mut left, 0)?;
    Ok(limit - left)
}
struct Worker {
    store: Store,
    queue: Arc<Queue>,
    turns: BTreeMap<u64, Turn>,
    pending: BTreeMap<u64, Status>,
    warned: bool,
    // Drop last, after pending turns and their final storage writes.
    _ownership: Option<std::fs::File>,
}
impl Worker {
    fn warn(&mut self, error: &Error) {
        if !self.warned {
            eprintln!("AI history recording incomplete: {error}");
            self.warned = true;
        }
    }
    fn release(&mut self, id: u64) {
        self.turns.remove(&id);
        self.pending.remove(&id);
        let mut state = self
            .queue
            .state
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        state.active.remove(&id);
        state.accepting.remove(&id);
    }
    fn repair(&mut self) {
        for (id, status) in self.pending.clone() {
            let result = self.turns.get(&id).map(|turn| turn.finish(status));
            match result {
                Some(Ok(())) | None => self.release(id),
                Some(Err(error)) => self.warn(&error),
            }
        }
    }
    fn execute(&mut self, command: Command) {
        match command {
            Command::Begin {
                id,
                owner,
                story,
                metadata,
            } => match self.store.begin_turn(&owner, &story, &metadata) {
                Ok(turn) => {
                    self.turns.insert(id, turn);
                }
                Err(error) => {
                    self.warn(&error);
                    self.release(id);
                }
            },
            Command::Event { id, kind, payload } => {
                if self.pending.contains_key(&id) {
                    return;
                }
                if let Some(turn) = self.turns.get(&id) {
                    if let Err(error) = turn.event(&kind, &payload) {
                        self.warn(&error);
                        self.pending.insert(id, Status::Incomplete);
                        self.queue
                            .state
                            .lock()
                            .unwrap_or_else(|error| error.into_inner())
                            .accepting
                            .remove(&id);
                    }
                }
            }
            Command::Finish { id, status } => {
                self.pending.entry(id).or_insert(status);
            }
            Command::Flush(sender) => {
                self.repair();
                let result = if self.pending.is_empty() {
                    Ok(())
                } else {
                    Err(Error::Invalid(
                        "AI history terminal writes are pending retry",
                    ))
                };
                let _ = sender.send(result);
            }
        }
    }
    fn run(mut self) {
        let mut shutdown = None;
        loop {
            let envelope = {
                let mut state = self
                    .queue
                    .state
                    .lock()
                    .unwrap_or_else(|error| error.into_inner());
                if state.closing {
                    shutdown.get_or_insert_with(Instant::now);
                }
                if state.commands.is_empty() && !state.closing {
                    state = self
                        .queue
                        .ready
                        .wait_timeout(state, RETRY_INTERVAL)
                        .unwrap_or_else(|error| error.into_inner())
                        .0;
                }
                state.commands.pop_front()
            };
            if let Some(envelope) = envelope {
                self.execute(envelope.command);
                self.queue
                    .state
                    .lock()
                    .unwrap_or_else(|error| error.into_inner())
                    .bytes -= envelope.bytes;
            }
            self.repair();
            if let Some(started) = shutdown {
                let empty = self
                    .queue
                    .state
                    .lock()
                    .unwrap_or_else(|error| error.into_inner())
                    .commands
                    .is_empty();
                if empty && self.turns.is_empty() {
                    break;
                }
                if empty && started.elapsed() >= SHUTDOWN_GRACE {
                    self.warn(&Error::Invalid("AI history terminal writes could not be flushed during shutdown; startup recovery will mark them interrupted"));
                    break;
                }
                if empty {
                    std::thread::sleep(RETRY_INTERVAL);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests;

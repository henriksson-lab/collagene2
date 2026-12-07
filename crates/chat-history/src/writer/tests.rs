use super::*;
use crate::Filter;
use serde_json::json;
use std::sync::mpsc;

fn terminal_trigger(store: &Store, enabled: bool) {
    store.with(|db| {
        if enabled {
            db.execute_batch("CREATE TRIGGER reject_terminal BEFORE UPDATE OF status ON turn BEGIN SELECT RAISE(FAIL,'injected terminal failure'); END;")?;
        } else {
            db.execute_batch("DROP TRIGGER reject_terminal;")?;
        }
        Ok(())
    }).unwrap();
}
fn statuses(store: &Store) -> Vec<String> {
    store
        .with(|db| {
            Ok(db
                .prepare("SELECT status FROM turn ORDER BY id")?
                .query_map([], |row| row.get(0))?
                .collect::<std::result::Result<Vec<_>, _>>()?)
        })
        .unwrap()
}
fn flush(writer: &Writer) {
    for _ in 0..200 {
        if let Ok(receiver) = writer.flush_request() {
            if receiver.blocking_recv().unwrap().is_ok() {
                return;
            }
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    panic!("writer did not flush");
}
fn hold_database(store: Store) -> (mpsc::Sender<()>, std::thread::JoinHandle<()>) {
    let (held, locked) = mpsc::channel();
    let (release, wait) = mpsc::channel();
    let thread = std::thread::spawn(move || {
        store
            .with(|_| {
                held.send(()).unwrap();
                // A watchdog keeps a failed nonblocking assertion from hanging CI.
                let _ = wait.recv_timeout(Duration::from_secs(3));
                Ok(())
            })
            .unwrap();
    });
    locked.recv().unwrap();
    (release, thread)
}
#[test]
fn terminal_failure_retains_first_status_and_drop_can_retry() {
    let store = Store::in_memory().unwrap();
    let turn = store.begin_turn("owner", "retry", &json!({})).unwrap();
    terminal_trigger(&store, true);
    assert!(turn.finish(Status::Complete).is_err());
    assert!(turn.event("answer", &json!({})).is_err());
    assert_eq!(statuses(&store), vec!["running"]);
    terminal_trigger(&store, false);
    turn.finish(Status::Failed).unwrap();
    assert_eq!(statuses(&store), vec!["complete"]);

    let turn = store.begin_turn("owner", "drop-retry", &json!({})).unwrap();
    terminal_trigger(&store, true);
    assert!(turn.finish(Status::Failed).is_err());
    terminal_trigger(&store, false);
    drop(turn);
    assert_eq!(statuses(&store), vec!["complete", "failed"]);
}
#[test]
fn failed_event_keeps_incomplete_terminal_pending_until_it_can_commit() {
    let store = Store::in_memory().unwrap();
    let turn = store
        .begin_turn("owner", "event-retry", &json!({}))
        .unwrap();
    store
        .with(|db| {
            db.execute(
                "UPDATE turn SET payload_bytes=?1",
                [crate::MAX_TURN_BYTES as i64],
            )?;
            Ok(())
        })
        .unwrap();
    terminal_trigger(&store, true);
    assert!(turn.event("answer", &json!({"text":"over limit"})).is_err());
    terminal_trigger(&store, false);
    turn.finish(Status::Complete).unwrap();
    assert_eq!(statuses(&store), vec!["incomplete"]);
}
#[tokio::test(flavor = "current_thread")]
async fn recording_and_flush_wait_do_not_block_the_async_runtime() {
    let store = Store::in_memory().unwrap();
    let writer = Writer::start(store.clone(), None).unwrap();
    let (release, holder) = hold_database(store.clone());
    let turn = writer.begin("owner", "nonblocking", json!({})).unwrap();
    turn.event("source", json!({"order":1})).unwrap();
    turn.event("answer", json!({"order":2})).unwrap();
    turn.finish(Status::Complete);
    let flushing = writer.clone();
    let flush = tokio::spawn(async move { flushing.flush().await });
    tokio::task::yield_now().await;
    assert!(!flush.is_finished());
    // The writer is blocked by the held database, but this runtime remains free.
    tokio::time::timeout(Duration::from_millis(100), tokio::task::yield_now())
        .await
        .unwrap();
    release.send(()).unwrap();
    flush.await.unwrap().unwrap();
    holder.join().unwrap();
    assert_eq!(statuses(&store), vec!["complete"]);
    let values = store
        .with(|db| {
            Ok(db
                .prepare("SELECT json_extract(payload,'$.order') FROM event ORDER BY seq")?
                .query_map([], |row| row.get::<_, i64>(0))?
                .collect::<std::result::Result<Vec<_>, _>>()?)
        })
        .unwrap();
    assert_eq!(values, vec![1, 2]);
}
#[test]
fn writer_repairs_terminal_failure_without_restarting_or_losing_ownership() {
    let store = Store::in_memory().unwrap();
    let writer = Writer::start(store.clone(), None).unwrap();
    let turn = writer.begin("owner", "repair", json!({})).unwrap();
    flush(&writer);
    terminal_trigger(&store, true);
    turn.finish(Status::Complete);
    assert!(
        writer
            .flush_request()
            .unwrap()
            .blocking_recv()
            .unwrap()
            .is_err()
    );
    assert_eq!(statuses(&store), vec!["running"]);
    // Drop the request's last owner while terminal persistence is failing.
    // The writer, not the request, still owns the original Complete status.
    drop(turn);
    terminal_trigger(&store, false);
    let deadline = Instant::now() + Duration::from_secs(2);
    while statuses(&store) == ["running"] && Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(statuses(&store), vec!["complete"]);
    flush(&writer);
    store
        .with(|db| {
            db.execute("UPDATE story SET updated_at=1", [])?;
            Ok(())
        })
        .unwrap();
    assert_eq!(store.prune(2, None).unwrap().stories, 1);
    store.compact().unwrap();
}
#[test]
fn saturated_event_queue_keeps_reserved_terminal_and_cancellation_slots() {
    let store = Store::in_memory().unwrap();
    let writer = Writer::start(store.clone(), None).unwrap();
    let (release, holder) = hold_database(store.clone());
    let turn = writer.begin("owner", "saturation", json!({})).unwrap();
    let clone = turn.clone();
    let mut accepted = 0;
    while turn.event("source", json!({"n":accepted})).is_ok() {
        accepted += 1;
    }
    assert!(accepted <= MAX_COMMANDS);
    turn.finish(Status::Complete); // Incomplete from saturation has precedence.
    drop(turn);
    drop(clone);
    release.send(()).unwrap();
    holder.join().unwrap();
    flush(&writer);
    assert_eq!(statuses(&store), vec!["incomplete"]);
    let cancelled = writer.begin("owner", "cancelled", json!({})).unwrap();
    let clone = cancelled.clone();
    drop(cancelled);
    flush(&writer);
    assert_eq!(statuses(&store), vec!["incomplete", "running"]);
    drop(clone);
    flush(&writer);
    assert_eq!(statuses(&store), vec!["incomplete", "cancelled"]);
}
#[test]
fn queue_is_bounded_by_retained_bytes_and_admitted_turns() {
    let store = Store::in_memory().unwrap();
    let writer = Writer::start(store.clone(), None).unwrap();
    let (release, holder) = hold_database(store.clone());
    let turn = writer.begin("owner", "bytes", json!({})).unwrap();
    turn.event("source", Value::String("A".repeat(12 << 20)))
        .unwrap();
    turn.event("source", Value::String("B".repeat(12 << 20)))
        .unwrap();
    assert!(
        turn.event("source", Value::String("C".repeat(12 << 20)))
            .is_err()
    );
    assert!(writer.0.queue.state.lock().unwrap().bytes <= MAX_QUEUED_BYTES);
    release.send(()).unwrap();
    holder.join().unwrap();
    flush(&writer);
    assert_eq!(statuses(&store), vec!["incomplete"]);

    let (release, holder) = hold_database(store.clone());
    let turns = (0..MAX_TURNS)
        .map(|i| {
            writer
                .begin("owner", &format!("admission-{i}"), json!({}))
                .unwrap()
        })
        .collect::<Vec<_>>();
    assert!(writer.begin("owner", "too-many", json!({})).is_err());
    drop(turns);
    release.send(()).unwrap();
    holder.join().unwrap();
    flush(&writer);
    assert_eq!(store.list(&Filter::default()).unwrap().len(), MAX_TURNS + 1);
    let reserved = String::with_capacity(MAX_EVENT_BYTES + 1);
    assert!(payload_charge(&Value::String(reserved), MAX_EVENT_BYTES).is_err());
}

struct PrivateRoot(std::path::PathBuf);
impl PrivateRoot {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "collagene-history-owner-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(&path).unwrap();
        Self(path)
    }
}
impl Drop for PrivateRoot {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn wait_for_writer_release(root: &std::path::Path) -> std::fs::File {
    let deadline = Instant::now() + Duration::from_secs(30);
    loop {
        if let Ok(lock) = Store::writer_lock(root) {
            return lock;
        }
        assert!(
            Instant::now() < deadline,
            "writer did not release ownership"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
}

#[test]
fn another_writer_cannot_recover_live_turns_and_abandoned_turns_recover_after_release() {
    let root = PrivateRoot::new();
    let writer = Writer::open(&root.0).unwrap();
    let turn = writer.begin("owner", "live", json!({})).unwrap();
    turn.event("question", json!({"text":"still recording"}))
        .unwrap();
    flush(&writer);
    let reader = Store::open(&root.0).unwrap();
    assert_eq!(statuses(&reader), vec!["running"]);
    assert!(Writer::open(&root.0).is_err());
    assert_eq!(statuses(&reader), vec!["running"]);
    turn.event("answer", json!({"text":"not interrupted"}))
        .unwrap();
    turn.finish(Status::Complete);
    flush(&writer);
    assert_eq!(statuses(&reader), vec!["complete"]);

    // An outstanding queued turn retains its writer even if the host lets go.
    drop(writer);
    assert!(Writer::open(&root.0).is_err());
    drop(turn);
    let ownership = wait_for_writer_release(&root.0);
    // Model an abandoned database row left by an unclean previous process exit.
    reader.with(|db| {
        db.execute("INSERT INTO turn(story_id,started_at,status,metadata,payload_bytes) SELECT story_id,started_at,'running','{}',0 FROM turn LIMIT 1", [])?;
        Ok(())
    }).unwrap();
    drop(ownership);
    let recovered = Writer::open(&root.0).unwrap();
    assert_eq!(statuses(&reader), vec!["complete", "interrupted"]);
    drop(recovered);
    drop(wait_for_writer_release(&root.0));
}

#[cfg(unix)]
#[test]
fn writer_lock_rejects_symlinks_and_public_files() {
    use std::os::unix::fs::{PermissionsExt, symlink};
    let root = PrivateRoot::new();
    let target = root.0.join("target");
    std::fs::write(&target, b"untouched").unwrap();
    std::fs::set_permissions(&target, std::fs::Permissions::from_mode(0o600)).unwrap();
    let lock = root.0.join("ai-history.writer.lock");
    symlink(&target, &lock).unwrap();
    assert!(Writer::open(&root.0).is_err());
    assert_eq!(std::fs::read(&target).unwrap(), b"untouched");
    std::fs::remove_file(&lock).unwrap();
    std::fs::write(&lock, b"").unwrap();
    std::fs::set_permissions(&lock, std::fs::Permissions::from_mode(0o644)).unwrap();
    assert!(Writer::open(&root.0).is_err());
}

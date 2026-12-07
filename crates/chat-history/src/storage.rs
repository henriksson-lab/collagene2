use crate::{Error, MAX_DATABASE_BYTES, MAX_EVENT_BYTES, MAX_TURN_BYTES, Result, json};
use rusqlite::{Connection, TransactionBehavior, params};
use serde::Serialize;
use serde_json::Value;
use std::{
    path::Path,
    sync::{Arc, Mutex},
    time::{Duration, SystemTime, UNIX_EPOCH},
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Complete,
    Failed,
    Cancelled,
    Interrupted,
    Incomplete,
}
impl Status {
    fn name(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::Failed => "failed",
            Self::Cancelled => "cancelled",
            Self::Interrupted => "interrupted",
            Self::Incomplete => "incomplete",
        }
    }
}
#[derive(Clone)]
pub struct Store {
    database: Arc<Mutex<Connection>>,
}
#[derive(Clone)]
pub struct Turn(Arc<Recording>);
struct Recording {
    store: Store,
    id: i64,
    story: i64,
    state: Mutex<RecordingState>,
}
#[derive(Clone, Copy)]
enum RecordingState {
    Active,
    Ending(Status),
    Finished,
}
impl Drop for Recording {
    fn drop(&mut self) {
        let state = self
            .state
            .get_mut()
            .unwrap_or_else(|error| error.into_inner());
        let status = match *state {
            RecordingState::Active => Status::Cancelled,
            RecordingState::Ending(status) => status,
            RecordingState::Finished => return,
        };
        let _ = self.store.finish(self.id, status);
    }
}
impl Turn {
    pub fn id(&self) -> i64 {
        self.0.id
    }
    pub fn story_id(&self) -> i64 {
        self.0.story
    }
    pub fn event(&self, kind: &str, payload: &Value) -> Result<()> {
        let mut state = self
            .0
            .state
            .lock()
            .map_err(|_| Error::Invalid("AI history turn is unavailable"))?;
        if !matches!(*state, RecordingState::Active) {
            return Err(Error::Invalid("AI history turn has already ended"));
        }
        if let Err(error) = self.0.store.append(self.id(), kind, payload) {
            *state = RecordingState::Ending(Status::Incomplete);
            if self.0.store.finish(self.id(), Status::Incomplete).is_ok() {
                *state = RecordingState::Finished;
            }
            return Err(error);
        }
        Ok(())
    }
    pub fn finish(&self, status: Status) -> Result<()> {
        let mut state = self
            .0
            .state
            .lock()
            .map_err(|_| Error::Invalid("AI history turn is unavailable"))?;
        let status = match *state {
            RecordingState::Active => status,
            RecordingState::Ending(pending) => pending,
            RecordingState::Finished => return Ok(()),
        };
        // Stop accepting events immediately, but retain the first requested
        // terminal state until its transaction commits. Later finish/drop can retry.
        *state = RecordingState::Ending(status);
        self.0.store.finish(self.id(), status)?;
        *state = RecordingState::Finished;
        Ok(())
    }
}
#[derive(Default)]
pub struct Filter {
    pub owner: Option<String>,
    pub model: Option<String>,
    pub status: Option<String>,
    pub since: Option<i64>,
    pub limit: usize,
}
#[derive(Serialize)]
pub struct Story {
    pub id: i64,
    pub owner: String,
    pub created_at: i64,
    pub updated_at: i64,
    pub turns: i64,
    pub running: i64,
    pub incomplete: i64,
    pub models: String,
}
#[derive(Default, Serialize)]
pub struct Pruned {
    pub stories: i64,
    pub turns: i64,
    pub events: i64,
}
pub(crate) fn now() -> Result<i64> {
    i64::try_from(
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_err(|_| Error::Invalid("System clock precedes Unix epoch"))?
            .as_secs(),
    )
    .map_err(|_| Error::Invalid("System clock exceeds history bounds"))
}
pub(crate) fn identifier(value: &str) -> bool {
    !value.is_empty()
        && value.len() <= 128
        && value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b':' | b'@'))
}
impl Store {
    fn private_root(root: &Path) -> Result<()> {
        let metadata = std::fs::symlink_metadata(root)?;
        if !metadata.is_dir() || metadata.file_type().is_symlink() {
            return Err(Error::Invalid(
                "AI history root must be a real private directory",
            ));
        }
        private(&metadata)?;
        Ok(())
    }
    /// The OS releases this lock after process exit, including an unclean exit.
    pub(crate) fn writer_lock(root: &Path) -> Result<std::fs::File> {
        use cap_fs_ext::{FollowSymlinks, OpenOptionsFollowExt};
        use fs2::FileExt;
        Self::private_root(root)?;
        let directory = cap_std::fs::Dir::open_ambient_dir(root, cap_std::ambient_authority())?;
        let mut options = cap_std::fs::OpenOptions::new();
        options
            .read(true)
            .write(true)
            .create(true)
            .follow(FollowSymlinks::No);
        #[cfg(unix)]
        {
            use cap_std::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let file = directory
            .open_with("ai-history.writer.lock", &options)?
            .into_std();
        let metadata = file.metadata()?;
        if !metadata.is_file() {
            return Err(Error::Invalid(
                "AI history writer lock must be a regular private file",
            ));
        }
        private(&metadata)?;
        file.try_lock_exclusive().map_err(|error| {
            if error.kind() == std::io::ErrorKind::WouldBlock {
                Error::Invalid("AI history is already being recorded by another Collagene instance")
            } else {
                Error::Io(error)
            }
        })?;
        Ok(file)
    }
    pub fn open(root: &Path) -> Result<Self> {
        Self::private_root(root)?;
        for suffix in [
            "ai-history.sqlite",
            "ai-history.sqlite-wal",
            "ai-history.sqlite-shm",
        ] {
            match std::fs::symlink_metadata(root.join(suffix)) {
                Ok(metadata) => {
                    if !metadata.is_file() || metadata.file_type().is_symlink() {
                        return Err(Error::Invalid(
                            "AI history database must be a regular private file",
                        ));
                    }
                    private(&metadata)?;
                }
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
            }
        }
        let path = root.join("ai-history.sqlite");
        if !path.exists() {
            let mut options = std::fs::OpenOptions::new();
            options.write(true).create_new(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::OpenOptionsExt;
                options.mode(0o600);
            }
            options.open(&path)?;
        }
        Self::from_connection(Connection::open(path)?)
    }
    #[cfg(test)]
    pub(crate) fn in_memory() -> Result<Self> {
        Self::from_connection(Connection::open_in_memory()?)
    }
    fn from_connection(database: Connection) -> Result<Self> {
        database.busy_timeout(Duration::from_secs(5))?;
        database.pragma_update(None, "foreign_keys", "ON")?;
        let version: i64 = database.pragma_query_value(None, "user_version", |row| row.get(0))?;
        if version == 0 {
            let tables:i64=database.query_row("SELECT count(*) FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'",[],|row|row.get(0))?;
            if tables != 0 {
                return Err(Error::Invalid("Unsupported AI history database schema"));
            }
            database.execute_batch("BEGIN IMMEDIATE;
CREATE TABLE story(id INTEGER PRIMARY KEY AUTOINCREMENT,owner TEXT NOT NULL,client_id TEXT NOT NULL,created_at INTEGER NOT NULL,updated_at INTEGER NOT NULL,UNIQUE(owner,client_id));
CREATE TABLE turn(id INTEGER PRIMARY KEY AUTOINCREMENT,story_id INTEGER NOT NULL REFERENCES story(id) ON DELETE CASCADE,started_at INTEGER NOT NULL,ended_at INTEGER,status TEXT NOT NULL CHECK(status IN('running','complete','failed','cancelled','interrupted','incomplete')),metadata TEXT NOT NULL,payload_bytes INTEGER NOT NULL CHECK(payload_bytes>=0));
CREATE TABLE event(turn_id INTEGER NOT NULL REFERENCES turn(id) ON DELETE CASCADE,seq INTEGER NOT NULL,at INTEGER NOT NULL,kind TEXT NOT NULL,payload TEXT NOT NULL,PRIMARY KEY(turn_id,seq));
CREATE INDEX turn_story ON turn(story_id);
CREATE INDEX story_updated ON story(updated_at);
PRAGMA user_version=1; COMMIT;")?;
        } else if version != 1 {
            return Err(Error::Invalid("Unsupported AI history database schema"));
        }
        database.pragma_update(None, "journal_mode", "WAL")?;
        Ok(Self {
            database: Arc::new(Mutex::new(database)),
        })
    }
    pub(crate) fn with<T>(&self, f: impl FnOnce(&mut Connection) -> Result<T>) -> Result<T> {
        let mut database = self
            .database
            .lock()
            .map_err(|_| Error::Invalid("AI history database is unavailable"))?;
        f(&mut database)
    }
    pub(crate) fn recover_interrupted(&self) -> Result<usize> {
        self.with(|db| {
            Ok(db.execute(
                "UPDATE turn SET status='interrupted',ended_at=?1 WHERE status='running'",
                [now()?],
            )?)
        })
    }
    pub fn begin_turn(&self, owner: &str, client_story: &str, metadata: &Value) -> Result<Turn> {
        if !identifier(owner) || !identifier(client_story) {
            return Err(Error::Invalid("Invalid AI history conversation identity"));
        }
        if !metadata.is_object() {
            return Err(Error::Invalid("AI history metadata must be an object"));
        }
        let text = json(metadata, 64 << 10)?;
        let timestamp = now()?;
        let (id,story)=self.with(|db|{
            let tx=db.transaction_with_behavior(TransactionBehavior::Immediate)?;
            let total:i64=tx.query_row("SELECT COALESCE(SUM(payload_bytes),0) FROM turn",[],|r|r.get(0))?;
            if total as usize+text.len()>MAX_DATABASE_BYTES{return Err(Error::Limit("database"));}
            tx.execute("INSERT INTO story(owner,client_id,created_at,updated_at) VALUES(?1,?2,?3,?3) ON CONFLICT(owner,client_id) DO UPDATE SET updated_at=excluded.updated_at",params![owner,client_story,timestamp])?;
            let story:i64=tx.query_row("SELECT id FROM story WHERE owner=?1 AND client_id=?2",params![owner,client_story],|r|r.get(0))?;
            tx.execute("INSERT INTO turn(story_id,started_at,status,metadata,payload_bytes) VALUES(?1,?2,'running',?3,?4)",params![story,timestamp,text,text.len() as i64])?;
            let id=tx.last_insert_rowid();tx.commit()?;Ok((id,story))
        })?;
        Ok(Turn(Arc::new(Recording {
            store: self.clone(),
            id,
            story,
            state: Mutex::new(RecordingState::Active),
        })))
    }
    fn append(&self, turn: i64, kind: &str, payload: &Value) -> Result<()> {
        if kind.is_empty()
            || kind.len() > 64
            || !kind.bytes().all(|b| b.is_ascii_lowercase() || b == b'_')
        {
            return Err(Error::Invalid("Invalid AI history event kind"));
        }
        let text = json(payload, MAX_EVENT_BYTES)?;
        self.with(|db| {
            let tx = db.transaction_with_behavior(TransactionBehavior::Immediate)?;
            let (story, used, status): (i64, i64, String) = tx.query_row(
                "SELECT story_id,payload_bytes,status FROM turn WHERE id=?1",
                [turn],
                |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?)),
            )?;
            if status != "running" {
                return Err(Error::Invalid("AI history turn is not running"));
            }
            if used as usize + text.len() > MAX_TURN_BYTES {
                return Err(Error::Limit("turn"));
            }
            let total: i64 =
                tx.query_row("SELECT COALESCE(SUM(payload_bytes),0) FROM turn", [], |r| {
                    r.get(0)
                })?;
            if total as usize + text.len() > MAX_DATABASE_BYTES {
                return Err(Error::Limit("database"));
            }
            let seq: i64 = tx.query_row(
                "SELECT COALESCE(MAX(seq),0)+1 FROM event WHERE turn_id=?1",
                [turn],
                |r| r.get(0),
            )?;
            let timestamp = now()?;
            tx.execute(
                "INSERT INTO event(turn_id,seq,at,kind,payload) VALUES(?1,?2,?3,?4,?5)",
                params![turn, seq, timestamp, kind, text],
            )?;
            tx.execute(
                "UPDATE turn SET payload_bytes=payload_bytes+?2 WHERE id=?1",
                params![turn, text.len() as i64],
            )?;
            tx.execute(
                "UPDATE story SET updated_at=?2 WHERE id=?1",
                params![story, timestamp],
            )?;
            tx.commit()?;
            Ok(())
        })
    }
    fn finish(&self, turn: i64, status: Status) -> Result<()> {
        self.with(|db| {
            let tx = db.transaction_with_behavior(TransactionBehavior::Immediate)?;
            let timestamp = now()?;
            tx.execute(
                "UPDATE turn SET status=?2,ended_at=?3 WHERE id=?1 AND status='running'",
                params![turn, status.name(), timestamp],
            )?;
            tx.execute(
                "UPDATE story SET updated_at=?2 WHERE id=(SELECT story_id FROM turn WHERE id=?1)",
                params![turn, timestamp],
            )?;
            tx.commit()?;
            Ok(())
        })
    }
    pub fn list(&self, filter: &Filter) -> Result<Vec<Story>> {
        if filter.limit > 1000 {
            return Err(Error::Invalid("History list limit must be at most1000"));
        }
        self.with(|db| {
            let mut query = db.prepare(
                "SELECT s.id,s.owner,s.created_at,s.updated_at,COUNT(t.id),
                        SUM(t.status='running'),
                        SUM(t.status IN('incomplete','interrupted','cancelled','failed')),
                        COALESCE(GROUP_CONCAT(DISTINCT json_extract(t.metadata,'$.model')),'')
                 FROM story s JOIN turn t ON t.story_id=s.id
                 WHERE (?1 IS NULL OR s.owner=?1)
                   AND (?2 IS NULL OR json_extract(t.metadata,'$.model')=?2)
                   AND (?3 IS NULL OR t.status=?3)
                   AND (?4 IS NULL OR s.updated_at>=?4)
                 GROUP BY s.id ORDER BY s.updated_at DESC,s.id DESC LIMIT ?5",
            )?;
            let rows = query.query_map(
                params![
                    filter.owner,
                    filter.model,
                    filter.status,
                    filter.since,
                    if filter.limit == 0 { 50 } else { filter.limit }
                ],
                |row| {
                    Ok(Story {
                        id: row.get(0)?,
                        owner: row.get(1)?,
                        created_at: row.get(2)?,
                        updated_at: row.get(3)?,
                        turns: row.get(4)?,
                        running: row.get(5)?,
                        incomplete: row.get(6)?,
                        models: row.get(7)?,
                    })
                },
            )?;
            rows.collect::<std::result::Result<Vec<_>, _>>()
                .map_err(Into::into)
        })
    }
    pub fn prune(&self, before: i64, owner: Option<&str>) -> Result<Pruned> {
        self.with(|db|{
            let tx=db.transaction_with_behavior(TransactionBehavior::Immediate)?;
            const SELECT:&str="s.updated_at<?1 AND (?2 IS NULL OR s.owner=?2) AND NOT EXISTS(SELECT 1 FROM turn active WHERE active.story_id=s.id AND active.status='running')";
            let stories=tx.query_row(&format!("SELECT COUNT(*) FROM story s WHERE {SELECT}"),params![before,owner],|r|r.get(0))?;
            let turns=tx.query_row(&format!("SELECT COUNT(*) FROM turn t JOIN story s ON s.id=t.story_id WHERE {SELECT}"),params![before,owner],|r|r.get(0))?;
            let events=tx.query_row(&format!("SELECT COUNT(*) FROM event e JOIN turn t ON t.id=e.turn_id JOIN story s ON s.id=t.story_id WHERE {SELECT}"),params![before,owner],|r|r.get(0))?;
            tx.execute(&format!("DELETE FROM story WHERE id IN(SELECT s.id FROM story s WHERE {SELECT})"),params![before,owner])?;
            tx.commit()?;Ok(Pruned{stories,turns,events})
        })
    }
    pub fn compact(&self) -> Result<()> {
        self.with(|db| {
            let active: i64 = db.query_row(
                "SELECT COUNT(*) FROM turn WHERE status='running'",
                [],
                |r| r.get(0),
            )?;
            if active != 0 {
                return Err(Error::Invalid(
                    "Stop active chat before compacting AI history",
                ));
            }
            let busy: i64 = db.query_row("PRAGMA wal_checkpoint(TRUNCATE)", [], |r| r.get(0))?;
            if busy != 0 {
                return Err(Error::Invalid(
                    "AI history is busy; compact during maintenance",
                ));
            }
            db.execute_batch("VACUUM;")?;
            Ok(())
        })
    }
}
fn private(metadata: &std::fs::Metadata) -> Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if metadata.permissions().mode() & 0o077 != 0 {
            return Err(Error::Invalid("AI history storage must be owner-only"));
        }
    }
    let _ = metadata;
    Ok(())
}

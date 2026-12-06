//! Independent small view preferences in one fixed host-owned SQLite database.
use crate::{HostError, HostResult};
use collagene_desktop_protocol as wire;
use collagene_library_protocol::{Blob, Digest};
use rusqlite::{Connection, OpenFlags, TransactionBehavior, params};
use std::{path::Path, time::Duration};
const APPLICATION: i64 = 0x43474450;
const SCHEMA: i64 = 1;
pub(crate) struct Preferences {
    connection: Connection,
}
fn digest(value: Option<String>) -> HostResult<Option<Digest>> {
    value
        .map(|s| Digest::new(s).map_err(|_| HostError::Corrupt))
        .transpose()
}
impl Preferences {
    pub(crate) fn open(path: &Path) -> HostResult<Self> {
        let connection = Connection::open_with_flags(
            path,
            OpenFlags::SQLITE_OPEN_READ_WRITE
                | OpenFlags::SQLITE_OPEN_CREATE
                | OpenFlags::SQLITE_OPEN_NOFOLLOW,
        )?;
        connection.busy_timeout(Duration::from_secs(5))?;
        let application: i64 = connection.query_row("PRAGMA application_id", [], |r| r.get(0))?;
        let schema: i64 = connection.query_row("PRAGMA user_version", [], |r| r.get(0))?;
        if application == 0 && schema == 0 {
            let tables: i64 = connection.query_row(
                "SELECT count(*) FROM sqlite_master WHERE name NOT LIKE 'sqlite_%'",
                [],
                |r| r.get(0),
            )?;
            if tables != 0 {
                return Err(HostError::Corrupt);
            }
        } else if application != APPLICATION || schema != SCHEMA {
            return Err(HostError::Corrupt);
        }
        connection.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA synchronous = FULL;
             PRAGMA foreign_keys = ON;
             BEGIN IMMEDIATE;
             CREATE TABLE IF NOT EXISTS preferences (
                 singleton INTEGER PRIMARY KEY CHECK(singleton = 1),
                 generation INTEGER NOT NULL CHECK(generation >= 0),
                 version TEXT,
                 prior_version TEXT,
                 bytes BLOB NOT NULL CHECK(length(bytes) <= 1024)
             );
             INSERT OR IGNORE INTO preferences VALUES(1, 0, NULL, NULL, x'');
             PRAGMA application_id = 1128744016;
             PRAGMA user_version = 1;
             COMMIT;",
        )?;
        let result = Self { connection };
        result.preferences()?;
        Ok(result)
    }
    pub(crate) fn preferences(&self) -> HostResult<wire::Preferences> {
        let (generation, version_raw, prior_raw, bytes): (
            i64,
            Option<String>,
            Option<String>,
            Option<Vec<u8>>,
        ) = self.connection.query_row(
            "SELECT generation, version, prior_version,
                    CASE WHEN length(bytes) <= 1024 THEN bytes ELSE NULL END
             FROM preferences WHERE singleton = 1",
            [],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?, row.get(3)?)),
        )?;
        let bytes = bytes.ok_or(HostError::Corrupt)?;
        let version_value = digest(version_raw)?;
        let prior = digest(prior_raw)?;
        if generation == 0 {
            if version_value.is_some() || prior.is_some() || !bytes.is_empty() {
                return Err(HostError::Corrupt);
            }
        } else if generation < 0
            || version_value.as_ref()
                != Some(&Digest::of(
                    &serde_json::to_vec(&(
                        "desktop-preferences-1",
                        generation,
                        prior,
                        Digest::of(&bytes),
                    ))
                    .map_err(|_| HostError::Unavailable)?,
                ))
        {
            return Err(HostError::Corrupt);
        }
        Ok(wire::Preferences {
            version: version_value,
            bytes: Blob::new(bytes).map_err(|_| HostError::Corrupt)?,
        })
    }
    pub(crate) fn save_preferences<F>(
        &mut self,
        expected: &Option<Digest>,
        bytes: &[u8],
        gate: F,
    ) -> HostResult<wire::Preferences>
    where
        F: FnOnce() -> HostResult<()>,
    {
        if bytes.len() > 1024 {
            return Err(HostError::Invalid("View preferences exceed 1024 bytes."));
        }
        let tx = self
            .connection
            .transaction_with_behavior(TransactionBehavior::Immediate)?;
        let (generation, raw): (i64, Option<String>) = tx.query_row(
            "SELECT generation,version FROM preferences WHERE singleton=1",
            [],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )?;
        let prior = digest(raw)?;
        if &prior != expected {
            drop(tx);
            return Err(HostError::PreferencesConflict(self.preferences()?));
        }
        let generation = generation.checked_add(1).ok_or(HostError::Unavailable)?;
        let new = Digest::of(
            &serde_json::to_vec(&(
                "desktop-preferences-1",
                generation,
                &prior,
                Digest::of(bytes),
            ))
            .map_err(|_| HostError::Unavailable)?,
        );
        gate()?;
        tx.execute(
            "UPDATE preferences
             SET generation = ?1, version = ?2, prior_version = ?3, bytes = ?4
             WHERE singleton = 1",
            params![
                generation,
                new.as_str(),
                prior.as_ref().map(Digest::as_str),
                bytes
            ],
        )?;
        tx.commit()?;
        Ok(wire::Preferences {
            version: Some(new),
            bytes: Blob::new(bytes.to_vec()).map_err(|_| HostError::Unavailable)?,
        })
    }
}

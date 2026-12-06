use super::{
    storage,
    transport::{self, Prepared, Reply},
};
use crate::library::{
    library_bindings::{Binding, Remote},
    persistence::record::{Captured, LocalDocument},
};
use collagene_library_protocol as wire;
use leptos::prelude::*;
use serde::{Deserialize, Serialize};
use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    rc::Rc,
};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Scope {
    pub server: String,
    pub lab: wire::LabId,
    pub account: String,
}
pub(crate) struct Ack {
    pub instance: String,
    pub local: LocalDocument,
    pub document: wire::Document,
    pub context: String,
}
#[derive(Clone, Serialize, Deserialize)]
struct Desired {
    capture: Captured,
    folder: Option<wire::FolderId>,
}
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct Fingerprint {
    hash: wire::Digest,
    kind: wire::PayloadKind,
    selection: Option<wire::NativeSelection>,
    sharing: Option<wire::WorkspaceSharing>,
}
impl From<&wire::Payload> for Fingerprint {
    fn from(payload: &wire::Payload) -> Self {
        Self {
            hash: payload.archive_hash.clone(),
            kind: payload.kind,
            selection: payload.selection.clone(),
            sharing: payload.sharing.clone(),
        }
    }
}
#[derive(Clone, Serialize, Deserialize)]
struct Record {
    instance: String,
    context: String,
    version: u16,
    scope: Scope,
    writer: String,
    local: LocalDocument,
    prepared: Prepared,
    fingerprint: Fingerprint,
    desired: Option<Desired>,
    error: Option<String>,
    rejected: bool,
    creation_attempt: u8,
}
enum Attempt {
    Ack(Ack),
    Empty,
    RetryCreation,
}
struct Pending {
    key: String,
    bytes: Vec<u8>,
    record: Record,
}
struct Inner {
    database: web_sys::IdbDatabase,
    scope: Scope,
    prefix: String,
    writer: String,
    guard: Callback<(), bool>,
    flushing: Cell<bool>,
    status: RefCell<Vec<(String, LocalDocument, Option<String>)>>,
    // Another window may commit and remove a shared queue row before this
    // writer receives its receipt. Keep its exact operation available to replay.
    own_unacknowledged: RefCell<BTreeMap<String, Record>>,
}
#[derive(Clone)]
pub(crate) struct Queue(Rc<Inner>);
struct FlushGuard(Rc<Inner>);
impl Drop for FlushGuard {
    fn drop(&mut self) {
        self.0.flushing.set(false);
    }
}

impl Scope {
    fn validate(&self) -> Result<(), String> {
        if self.server.is_empty()
            || self.server.len() > 2048
            || self.server.contains(['@', '?', '#'])
            || self.server.chars().any(char::is_control)
            || self.account.is_empty()
            || self.account.len() > 256
            || self.account.chars().any(char::is_control)
        {
            return Err("Invalid pending-save account or library".into());
        }
        Ok(())
    }
    fn prefix(&self) -> Result<String, String> {
        let bytes = postcard::to_allocvec(self).map_err(|error| error.to_string())?;
        Ok(format!("{}:", blake3::hash(&bytes).to_hex()))
    }
}
fn writer() -> Result<String, String> {
    let storage = web_sys::window()
        .ok_or("No browser window")?
        .session_storage()
        .map_err(|_| "Pending saves require tab storage")?
        .ok_or("Pending saves require tab storage")?;
    const KEY: &str = "collagene-pending-save-writer";
    if let Some(value) = storage
        .get_item(KEY)
        .map_err(|_| "Cannot read save writer identity")?
    {
        collagene_desktop_protocol::OperationId::new(&value)
            .map_err(|_| "Invalid pending-save writer identity")?;
        return Ok(value);
    }
    let value = crate::platform::desktop_rpc::new_operation_id()?
        .as_str()
        .to_owned();
    storage
        .set_item(KEY, &value)
        .map_err(|_| "Cannot preserve save writer identity")?;
    Ok(value)
}
fn key(prefix: &str, writer: &str, instance: &str) -> String {
    let mut hash = blake3::Hasher::new();
    hash.update(writer.as_bytes());
    hash.update(b"\0");
    hash.update(instance.as_bytes());
    format!("{prefix}{}", hash.finalize().to_hex())
}
fn same_local(left: &LocalDocument, right: &LocalDocument) -> bool {
    left.id == right.id
        && left.name == right.name
        && left.revision == right.revision
        && left.head_event == right.head_event
}
fn validate_instance(instance: &str) -> Result<(), String> {
    if instance.is_empty()
        || instance.len() > 128
        || !instance
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-'))
    {
        return Err("Invalid opened-record instance".into());
    }
    Ok(())
}
fn validate_local(local: &LocalDocument) -> Result<(), String> {
    if local.id.is_empty()
        || local.id.len() > 256
        || local.name.is_empty()
        || local.name.len() > 1024
        || local
            .head_event
            .as_ref()
            .is_some_and(|head| head.len() > 256)
    {
        return Err("Invalid pending document identity".into());
    }
    Ok(())
}
impl Record {
    fn encode(&self) -> Result<Vec<u8>, String> {
        let bytes = postcard::to_allocvec(self).map_err(|error| error.to_string())?;
        if bytes.len() > storage::MAX_BYTES {
            return Err("Pending save exceeds 64 MiB".into());
        }
        Ok(bytes)
    }
    fn decode(bytes: &[u8]) -> Result<Self, String> {
        if bytes.len() > storage::MAX_BYTES {
            return Err("Pending save exceeds 64 MiB".into());
        }
        let (record, tail) = postcard::take_from_bytes::<Self>(bytes)
            .map_err(|_| "Invalid pending-save encoding")?;
        if record.version != 1 {
            return Err("Unsupported pending-save version".into());
        }
        if !(1..=20).contains(&record.creation_attempt) {
            return Err("Invalid queued creation attempt".into());
        }
        if !tail.is_empty()
            || record
                .error
                .as_ref()
                .is_some_and(|error| error.len() > 1024)
        {
            return Err("Invalid pending-save record".into());
        }
        record.scope.validate()?;
        wire::Digest::new(&record.context)
            .map_err(|_| "Invalid pending-save attachment context")?;
        validate_instance(&record.instance)?;
        validate_local(&record.local)?;
        collagene_desktop_protocol::OperationId::new(&record.writer)
            .map_err(|_| "Invalid pending-save writer")?;
        if transport::validate(&record.prepared, &record.scope, &record.local)?
            != record.fingerprint
        {
            return Err("Pending-save payload fingerprint mismatch".into());
        }
        if let Some(desired) = &record.desired {
            wire::Digest::new(&desired.capture.context)
                .map_err(|_| "Invalid desired attachment context")?;
            validate_local(&desired.capture.local)?;
            if desired.capture.local.id != record.local.id {
                return Err("Pending save changes document identity".into());
            }
            super::receipt::validate_local_payload(
                &desired.capture.local,
                &desired.capture.payload,
            )?;
        }
        Ok(record)
    }
}
impl Queue {
    pub async fn open(scope: Scope, guard: Callback<(), bool>) -> Result<Self, String> {
        scope.validate()?;
        if !guard.run(()) {
            return Err("The account or library changed; save paused".into());
        }
        let database = storage::open().await?;
        if !guard.run(()) {
            return Err("The account or library changed; save paused".into());
        }
        let queue = Self(Rc::new(Inner {
            database,
            prefix: scope.prefix()?,
            scope,
            writer: writer()?,
            guard,
            flushing: Cell::new(false),
            status: RefCell::new(Vec::new()),
            own_unacknowledged: RefCell::new(BTreeMap::new()),
        }));
        let records = queue.records().await?;
        for pending in records {
            if pending.record.writer == queue.0.writer && !pending.record.rejected {
                queue.remember(&pending.key, &pending.record)?;
            }
        }
        Ok(queue)
    }
    pub fn pending(&self) -> usize {
        self.pending_instances().len()
    }
    pub fn pending_instances(&self) -> BTreeSet<String> {
        self.0
            .status
            .borrow()
            .iter()
            .map(|(instance, _, _)| instance.clone())
            .chain(
                self.0
                    .own_unacknowledged
                    .borrow()
                    .values()
                    .map(|record| record.instance.clone()),
            )
            .collect()
    }
    fn can_remember(&self, key: &str, record: &Record) -> Result<(), String> {
        let own = self.0.own_unacknowledged.borrow();
        let other_bytes = own
            .iter()
            .filter(|(existing, _)| existing.as_str() != key)
            .map(|(_, record)| transport::encoded_len(&record.prepared))
            .sum::<usize>();
        if (!own.contains_key(key) && own.len() >= storage::MAX_ROWS)
            || other_bytes
                .checked_add(transport::encoded_len(&record.prepared))
                .is_none_or(|bytes| bytes > storage::MAX_BYTES)
        {
            return Err("Finish earlier pending saves before adding more records.".into());
        }
        Ok(())
    }
    fn remember(&self, key: &str, record: &Record) -> Result<(), String> {
        self.can_remember(key, record)?;
        let mut snapshot = record.clone();
        // The physical row retains the coalesced next capture. Replaying only
        // needs the immutable request that was actually prepared.
        snapshot.desired = None;
        self.0
            .own_unacknowledged
            .borrow_mut()
            .insert(key.to_owned(), snapshot);
        Ok(())
    }
    fn forget(&self, key: &str, prepared: &Prepared) {
        let mut own = self.0.own_unacknowledged.borrow_mut();
        if own
            .get(key)
            .is_some_and(|record| transport::same(&record.prepared, prepared))
        {
            own.remove(key);
        }
    }
    fn acknowledgement(&self, pending: Pending, document: wire::Document) -> Attempt {
        self.forget(&pending.key, &pending.record.prepared);
        Attempt::Ack(Ack {
            instance: pending.record.instance,
            local: pending.record.local,
            document,
            context: pending.record.context,
        })
    }
    pub fn pending_failures(&self) -> Vec<(String, LocalDocument, String)> {
        self.0
            .status
            .borrow()
            .iter()
            .filter_map(|(instance, local, error)| {
                error
                    .as_ref()
                    .map(|error| (instance.clone(), local.clone(), error.clone()))
            })
            .collect()
    }
    fn check(&self) -> Result<(), String> {
        if self.0.guard.run(()) {
            Ok(())
        } else {
            Err("The account or library changed; save paused".into())
        }
    }
    async fn records(&self) -> Result<Vec<Pending>, String> {
        self.check()?;
        let entries = storage::list(&self.0.database).await?;
        self.check()?;
        let mut pending = Vec::new();
        for entry in entries
            .into_iter()
            .filter(|entry| entry.key.starts_with(&self.0.prefix))
        {
            let record = Record::decode(&entry.bytes)?;
            if record.scope != self.0.scope
                || entry.key != key(&self.0.prefix, &record.writer, &record.instance)
            {
                return Err("Pending save belongs to another account or library".into());
            }
            pending.push(Pending {
                key: entry.key,
                bytes: entry.bytes,
                record,
            });
        }
        *self.0.status.borrow_mut() = pending
            .iter()
            .map(|pending| {
                (
                    pending.record.instance.clone(),
                    pending.record.local.clone(),
                    pending.record.error.clone(),
                )
            })
            .collect();
        for entry in &pending {
            let observed = self.0.own_unacknowledged.borrow().contains_key(&entry.key);
            if observed {
                if entry.record.rejected {
                    self.0.own_unacknowledged.borrow_mut().remove(&entry.key);
                } else {
                    // A larger promoted request may temporarily exceed the
                    // receipt cache budget. Its physical row remains durable;
                    // retain the earlier immutable request until it is settled.
                    let _ = self.remember(&entry.key, &entry.record);
                }
            }
        }
        Ok(pending)
    }
    pub async fn enqueue(
        &self,
        capture: Captured,
        binding: Option<Binding>,
        folder: Option<wire::FolderId>,
        instance: String,
    ) -> Result<(), String> {
        self.check()?;
        validate_local(&capture.local)?;
        validate_instance(&instance)?;
        wire::Digest::new(&capture.context).map_err(|_| "Invalid captured attachment context")?;
        super::receipt::validate_local_payload(&capture.local, &capture.payload)?;
        let target = key(&self.0.prefix, &self.0.writer, &instance);
        for _ in 0..8 {
            let records = self.records().await?;
            let existing = records.iter().find(|pending| pending.key == target);
            if existing.is_none() && self.0.own_unacknowledged.borrow().contains_key(&target) {
                return Err("An earlier save is awaiting its receipt. Retry shortly.".into());
            }
            let mut record = if let Some(existing) = existing {
                existing.record.clone()
            } else {
                if records
                    .iter()
                    .any(|pending| pending.record.instance == instance)
                    && binding.is_none()
                {
                    return Err(
                        "This draft has a pending save in another window; retry after it completes"
                            .into(),
                    );
                }
                Record {
                    instance: instance.clone(),
                    context: capture.context.clone(),
                    version: 1,
                    scope: self.0.scope.clone(),
                    writer: self.0.writer.clone(),
                    local: capture.local.clone(),
                    prepared: transport::prepare(
                        capture.clone(),
                        binding.clone(),
                        folder.clone(),
                        &self.0.scope,
                    )?,
                    fingerprint: Fingerprint::from(&capture.payload),
                    desired: None,
                    error: None,
                    rejected: false,
                    creation_attempt: 1,
                }
            };
            if existing.is_some() {
                if record.local.id != capture.local.id {
                    return Err(
                        "The opened record changed identity; preserve its pending save separately"
                            .into(),
                    );
                }
                let latest = record
                    .desired
                    .as_ref()
                    .map(|desired| &desired.capture.local)
                    .unwrap_or(&record.local);
                let fingerprint = record
                    .desired
                    .as_ref()
                    .map(|desired| Fingerprint::from(&desired.capture.payload))
                    .unwrap_or_else(|| record.fingerprint.clone());
                let context = record
                    .desired
                    .as_ref()
                    .map(|desired| desired.capture.context.as_str())
                    .unwrap_or(record.context.as_str());
                if same_local(latest, &capture.local)
                    && fingerprint == Fingerprint::from(&capture.payload)
                    && context == capture.context
                {
                    return Ok(());
                }
                record.desired = Some(Desired {
                    capture: capture.clone(),
                    folder: folder.clone(),
                });
            }
            let bytes = record.encode()?;
            self.can_remember(&target, &record)?;
            self.check()?;
            let changed = storage::compare_exchange(
                &self.0.database,
                &target,
                existing.map(|pending| pending.bytes.as_slice()),
                Some(&bytes),
            )
            .await?;
            self.check()?;
            if changed {
                self.remember(&target, &record)?;
                self.records().await?;
                return Ok(());
            }
        }
        Err("Another window is updating this pending save; retry shortly".into())
    }
    pub async fn flush_one(&self) -> Result<Option<Ack>, String> {
        self.check()?;
        if self.0.flushing.replace(true) {
            return Ok(None);
        }
        let _flushing = FlushGuard(self.0.clone());
        for _ in 0..20 {
            match self.flush_attempt().await? {
                Attempt::Ack(ack) => return Ok(Some(ack)),
                Attempt::Empty => return Ok(None),
                Attempt::RetryCreation => {}
            }
        }
        Err("Could not find an available library label after 20 attempts".into())
    }
    async fn flush_attempt(&self) -> Result<Attempt, String> {
        let records = self.records().await?;
        let blocked = records
            .iter()
            .find(|pending| pending.record.rejected)
            .and_then(|pending| pending.record.error.clone());
        let cached = self
            .0
            .own_unacknowledged
            .borrow()
            .iter()
            .find(|(key, _)| !records.iter().any(|pending| &pending.key == *key))
            .map(|(key, record)| Pending {
                key: key.clone(),
                bytes: Vec::new(),
                record: record.clone(),
            });
        let pending =
            cached.or_else(|| records.into_iter().find(|pending| !pending.record.rejected));
        let Some(pending) = pending else {
            return match blocked {
                Some(error) => Err(error),
                None => Ok(Attempt::Empty),
            };
        };
        let reply =
            transport::dispatch(&pending.record.prepared, &self.0.scope, self.0.guard).await;
        self.check()?;
        match reply {
            Ok(Reply::Committed(document)) => {
                for _ in 0..8 {
                    let records = self.records().await?;
                    let Some(current) = records
                        .into_iter()
                        .find(|current| current.key == pending.key)
                    else {
                        return Ok(self.acknowledgement(pending, document));
                    };
                    if !transport::same(&current.record.prepared, &pending.record.prepared) {
                        return Ok(self.acknowledgement(pending, document));
                    }
                    let mut acknowledged_local = pending.record.local.clone();
                    let mut acknowledged_context = pending.record.context.clone();
                    let replacement = if let Some(desired) = current.record.desired {
                        if same_local(&current.record.local, &desired.capture.local)
                            && current.record.fingerprint
                                == Fingerprint::from(&desired.capture.payload)
                        {
                            acknowledged_local = desired.capture.local;
                            acknowledged_context = desired.capture.context;
                            None
                        } else {
                            let binding = Binding {
                                remote: Remote {
                                    server: self.0.scope.server.clone(),
                                    lab: self.0.scope.lab.clone(),
                                },
                                local_document: current.record.local.id.clone(),
                                local_revision: current.record.local.revision.clone(),
                                local_head_event: current.record.local.head_event.clone(),
                                remote_document: document.id.clone(),
                                remote_revision: document.head.id.clone(),
                            };
                            let record = Record {
                                instance: current.record.instance.clone(),
                                context: desired.capture.context.clone(),
                                version: 1,
                                scope: self.0.scope.clone(),
                                writer: current.record.writer,
                                local: desired.capture.local.clone(),
                                fingerprint: Fingerprint::from(&desired.capture.payload),
                                prepared: transport::prepare(
                                    desired.capture,
                                    Some(binding),
                                    desired.folder,
                                    &self.0.scope,
                                )?,
                                desired: None,
                                error: None,
                                rejected: false,
                                creation_attempt: 1,
                            };
                            Some(record.encode()?)
                        }
                    } else {
                        None
                    };
                    self.check()?;
                    let changed = storage::compare_exchange(
                        &self.0.database,
                        &pending.key,
                        Some(&current.bytes),
                        replacement.as_deref(),
                    )
                    .await?;
                    self.check()?;
                    if changed {
                        self.records().await?;
                        self.forget(&pending.key, &pending.record.prepared);
                        return Ok(Attempt::Ack(Ack {
                            instance: pending.record.instance,
                            local: acknowledged_local,
                            document,
                            context: acknowledged_context,
                        }));
                    }
                }
                // The receipt is valid even if another worker kept changing the
                // shared row. Let the owner advance its CAS binding; the row
                // remains intact for the next exact replay.
                Ok(self.acknowledgement(pending, document))
            }
            result => {
                let (rejected, already_exists, message) = match result {
                    Ok(Reply::Rejected {
                        message,
                        already_exists,
                    }) => (true, already_exists, message),
                    Err(message) => (false, false, message),
                    _ => unreachable!(),
                };
                let message = message.chars().take(250).collect::<String>();
                for _ in 0..8 {
                    let records = self.records().await?;
                    let Some(mut current) = records
                        .into_iter()
                        .find(|current| current.key == pending.key)
                    else {
                        if rejected {
                            self.forget(&pending.key, &pending.record.prepared);
                        }
                        return Err(message);
                    };
                    if !transport::same(&current.record.prepared, &pending.record.prepared) {
                        return Err(message);
                    }
                    let mut retry_creation = false;
                    if already_exists && current.record.creation_attempt < 20 {
                        let attempt = current.record.creation_attempt + 1;
                        let suffix = format!(" ({attempt})");
                        let mut end = current.record.local.name.len().min(1024 - suffix.len());
                        while !current.record.local.name.is_char_boundary(end) {
                            end -= 1;
                        }
                        let name = wire::Name::new(format!(
                            "{}{suffix}",
                            current.record.local.name[..end].trim_end()
                        ))
                        .map_err(|error| error.to_string())?;
                        if let Some(prepared) =
                            transport::rename_import(&current.record.prepared, name)?
                        {
                            current.record.prepared = prepared;
                            current.record.creation_attempt = attempt;
                            retry_creation = true;
                        }
                    }
                    current.record.error = if retry_creation {
                        None
                    } else {
                        Some(message.clone())
                    };
                    current.record.rejected = rejected && !retry_creation;
                    let bytes = current.record.encode()?;
                    self.check()?;
                    let changed = storage::compare_exchange(
                        &self.0.database,
                        &pending.key,
                        Some(&current.bytes),
                        Some(&bytes),
                    )
                    .await?;
                    self.check()?;
                    if changed {
                        self.records().await?;
                        return if retry_creation {
                            Ok(Attempt::RetryCreation)
                        } else {
                            Err(message)
                        };
                    }
                }
                Err(message)
            }
        }
    }
}

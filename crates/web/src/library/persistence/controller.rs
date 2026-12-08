//! Automatic record persistence. Runtime editor state is never a recovery archive.
use super::{Ack, Queue, Scope};
use crate::library::{
    library_bindings::{Binding, Bindings, Remote},
    library_documents,
    library_view::LocalResult,
    persistence::record::{Captured, LocalDocument},
};
use crate::workspace::session::WorkspaceSession;
use collagene_library_protocol as wire;
use leptos::prelude::*;
use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    rc::Rc,
    sync::Arc,
};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone)]
struct Record {
    local: LocalDocument,
    workflow: Option<(u64, Arc<collagene_core::planning::workflow::Workflow>)>,
    context: String,
}
#[derive(Clone)]
struct AuthoredRecords {
    generation: (u64, Vec<(u64, u64, u64)>),
    workflows: Result<
        Vec<(
            u64,
            LocalDocument,
            Arc<collagene_core::planning::workflow::Workflow>,
        )>,
        String,
    >,
}
impl PartialEq for AuthoredRecords {
    fn eq(&self, other: &Self) -> bool {
        self.generation == other.generation
    }
}
fn version(local: &LocalDocument) -> String {
    format!(
        "{}:{}",
        local.revision.as_str(),
        local.head_event.as_deref().unwrap_or("")
    )
}
struct Confirmed {
    revision: String,
    context: String,
    archive: wire::Digest,
    receipt: Option<(wire::DocumentId, wire::RevisionSummary)>,
}
fn input_version(local: &LocalDocument, context: &str) -> String {
    format!("{}:{context}", version(local))
}
#[derive(Default)]
struct Tracking {
    baseline: BTreeMap<String, String>,
    instances: BTreeMap<String, String>,
    queued: BTreeMap<String, String>,
    confirmed: BTreeMap<String, Confirmed>,
    scope: Option<Scope>,
}
impl Tracking {
    fn instance(&mut self, id: &str) -> Result<String, String> {
        if let Some(value) = self.instances.get(id) {
            return Ok(value.clone());
        }
        let value = crate::platform::desktop_rpc::new_operation_id()?
            .as_str()
            .to_owned();
        self.instances.insert(id.to_owned(), value.clone());
        Ok(value)
    }
}
#[derive(Clone, Copy)]
pub(crate) struct RecordPersistence {
    session: WorkspaceSession,
    domain_context: Memo<String>,
    authored_records: StoredValue<Option<Memo<AuthoredRecords>>>,
    account: Option<crate::accounts::session::AccountContext>,
    tracking: StoredValue<Rc<RefCell<Tracking>>, LocalStorage>,
    queue: StoredValue<Option<(Scope, u64, Queue)>, LocalStorage>,
    alive: StoredValue<Rc<Cell<bool>>, LocalStorage>,
    pub bindings: RwSignal<Bindings>,
    pub native_library_context: RwSignal<Option<wire::LabContext>>,
    pub ready: RwSignal<bool>,
    pub status: RwSignal<String>,
    pub error: RwSignal<String>,
    pub needs_review: RwSignal<BTreeSet<String>>,
    capture_errors: StoredValue<Rc<RefCell<BTreeMap<String, String>>>, LocalStorage>,
    retry: RwSignal<u64>,
    unsafe_changes: RwSignal<bool>,
}
impl RecordPersistence {
    pub fn new(session: WorkspaceSession) -> Self {
        let tracking = Rc::new(RefCell::new(Tracking::default()));
        session.documents.with_untracked(|documents| {
            for document in documents {
                tracking.borrow_mut().baseline.insert(
                    document.id.clone(),
                    format!("{}:{}", document.head_revision(), document.head_event()),
                );
            }
        });
        let this = Self {
            session,
            domain_context: Memo::new(move |_| {
                session.attachments.with(super::context::fingerprint)
            }),
            authored_records: StoredValue::new(None),
            account: use_context(),
            tracking: StoredValue::new_local(tracking),
            queue: StoredValue::new_local(None),
            alive: StoredValue::new_local(Rc::new(Cell::new(true))),
            bindings: RwSignal::new(Bindings::default()),
            native_library_context: RwSignal::new(None),
            ready: RwSignal::new(false),
            status: RwSignal::new("Saved".into()),
            error: RwSignal::new(String::new()),
            needs_review: RwSignal::new(BTreeSet::new()),
            capture_errors: StoredValue::new_local(Rc::new(RefCell::new(BTreeMap::new()))),
            retry: RwSignal::new(0),
            unsafe_changes: RwSignal::new(false),
        };
        on_cleanup(move || this.alive.with_value(|alive| alive.set(false)));
        this
    }
    fn scope(self) -> Option<Scope> {
        let _ = crate::library::library_client::analysis_connection();
        if crate::platform::desktop_rpc::is_desktop() {
            return self.native_library_context.get().map(|context| Scope {
                server: "collagene-desktop://local".into(),
                lab: context.lab_id,
                account: "desktop".into(),
            });
        }
        let account = self.account?;
        let owner = if account.is_development() {
            "development".into()
        } else {
            account.user.get()?.id.as_str().to_owned()
        };
        let client = crate::library::library_client::browser();
        Some(Scope {
            server: client.remote_key(),
            lab: client.context()?.lab_id,
            account: owner,
        })
    }
    fn records(self) -> Result<Vec<Record>, String> {
        let epoch = self.session.workspace_epoch.get();
        let context = self.domain_context.get();
        let mut records = self.session.documents.with(|documents| {
            documents
                .iter()
                .map(|document| Record {
                    local: LocalDocument {
                        id: document.id.clone(),
                        name: document.molecule.name.clone(),
                        revision: wire::Digest::new(document.head_revision())
                            .expect("validated document revision"),
                        head_event: Some(document.head_event().into()),
                        workspace_epoch: epoch,
                    },
                    workflow: None,
                    context: context.clone(),
                })
                .collect::<Vec<_>>()
        });
        let authored = self
            .authored_records
            .get_value()
            .ok_or("Workflow persistence is not ready.")?;
        let saved = authored.get();
        for (id, local, workflow) in saved.workflows? {
            records.push(Record {
                local,
                workflow: Some((id, workflow)),
                context: context.clone(),
            });
        }
        Ok(records)
    }
    fn activate_scope(self, scope: &Scope, records: &[Record]) {
        let changed = self.tracking.with_value(|tracking| {
            let mut tracking = tracking.borrow_mut();
            let changed = tracking
                .scope
                .as_ref()
                .is_some_and(|previous| previous != scope);
            if changed {
                *tracking = Tracking::default();
                for record in records {
                    tracking
                        .baseline
                        .insert(record.local.id.clone(), version(&record.local));
                }
            }
            tracking.scope = Some(scope.clone());
            changed
        });
        if changed {
            self.bindings.set(Bindings::default());
            self.capture_errors
                .with_value(|errors| errors.borrow_mut().clear());
            self.needs_review.set(BTreeSet::new());
        }
    }
    fn clean(self, record: &Record, scope: &Scope) -> bool {
        let local = &record.local;
        let remote = Remote {
            server: scope.server.clone(),
            lab: scope.lab.clone(),
        };
        let bound = self
            .bindings
            .with_untracked(|bindings| bindings.get(&remote, &local.id).is_some());
        self.tracking.with_value(|tracking| {
            let tracking = tracking.borrow();
            if bound {
                tracking.confirmed.get(&local.id).is_some_and(|saved| {
                    saved.revision == version(local) && saved.context == record.context
                })
            } else {
                tracking.baseline.get(&local.id) == Some(&version(local))
            }
        })
    }
    fn queued(self, record: &Record) -> bool {
        self.tracking.with_value(|tracking| {
            let tracking = tracking.borrow();
            tracking
                .instances
                .get(&record.local.id)
                .and_then(|instance| tracking.queued.get(instance))
                == Some(&input_version(&record.local, &record.context))
        })
    }
    pub fn accepted_record(self, local: &LocalDocument, archive: wire::Digest) {
        let context = self
            .session
            .attachments
            .with_untracked(super::context::fingerprint);
        self.tracking.with_value(|tracking| {
            tracking.borrow_mut().confirmed.insert(
                local.id.clone(),
                Confirmed {
                    revision: version(local),
                    context,
                    archive,
                    receipt: None,
                },
            );
        });
    }
    pub fn accepted_checkout(self, before_ids: &BTreeSet<String>) {
        if let Ok(records) = self.records() {
            self.tracking.with_value(|tracking| {
                let mut tracking = tracking.borrow_mut();
                for record in records {
                    if !before_ids.contains(&record.local.id) {
                        tracking
                            .baseline
                            .entry(record.local.id.clone())
                            .or_insert_with(|| version(&record.local));
                    }
                }
            });
        }
    }
    pub fn edited_record(self, id: &str) {
        self.tracking.with_value(|tracking| {
            tracking.borrow_mut().baseline.remove(id);
        });
        self.retry.update(|value| *value = value.wrapping_add(1));
    }
    pub fn imported_workspace(self) {
        self.bindings.set(Bindings::default());
        self.tracking
            .with_value(|tracking| *tracking.borrow_mut() = Tracking::default());
        self.needs_review.set(BTreeSet::new());
        self.capture_errors
            .with_value(|errors| errors.borrow_mut().clear());
        self.retry.update(|value| *value = value.wrapping_add(1));
    }
    async fn queue_for(self, scope: Scope) -> Result<Queue, String> {
        let epoch = untrack(crate::library::library_client::analysis_connection).0;
        if let Some((current, current_epoch, queue)) = self.queue.get_value() {
            if current == scope && current_epoch == epoch {
                return Ok(queue);
            }
        }
        let expected = scope.clone();
        let guard = Callback::new(move |()| {
            self.alive.with_value(|alive| alive.get())
                && untrack(|| self.scope()) == Some(expected.clone())
                && untrack(crate::library::library_client::analysis_connection).0 == epoch
        });
        let queue = Queue::open(scope.clone(), guard).await?;
        if !guard.run(()) {
            return Err("The account or library changed.".into());
        }
        self.queue.set_value(Some((scope, epoch, queue.clone())));
        Ok(queue)
    }
    pub fn queue_capture(self) -> Callback<(Captured, Option<wire::FolderId>), LocalResult<()>> {
        Callback::new(
            move |(capture, folder): (Captured, Option<wire::FolderId>)| -> LocalResult<()> {
                let scope = untrack(|| self.scope())
                    .ok_or("Connect to the library to save this record.".to_owned());
                Box::pin(async move {
                    let scope = scope?;
                    let queue = self.queue_for(scope.clone()).await?;
                    self.enqueue(&queue, &scope, capture, folder).await?;
                    self.retry.update(|value| *value = value.wrapping_add(1));
                    Ok(())
                })
            },
        )
    }
    async fn enqueue(
        self,
        queue: &Queue,
        scope: &Scope,
        capture: Captured,
        folder: Option<wire::FolderId>,
    ) -> Result<(), String> {
        let id = capture.local.id.clone();
        let fingerprint = input_version(&capture.local, &capture.context);
        let instance = self
            .tracking
            .with_value(|tracking| tracking.borrow_mut().instance(&id))?;
        let remote = Remote {
            server: scope.server.clone(),
            lab: scope.lab.clone(),
        };
        let binding = self
            .bindings
            .with_untracked(|bindings| bindings.get(&remote, &id).cloned());
        queue
            .enqueue(capture, binding, folder, instance.clone())
            .await?;
        if untrack(|| self.scope()) != Some(scope.clone()) {
            return Err("The account or library changed.".into());
        }
        self.tracking.with_value(|tracking| {
            let mut tracking = tracking.borrow_mut();
            tracking.queued.insert(instance, fingerprint);
            tracking.baseline.remove(&id);
        });
        self.needs_review.update(|items| {
            items.remove(&id);
        });
        self.capture_errors.with_value(|errors| {
            errors.borrow_mut().remove(&id);
        });
        Ok(())
    }
    fn acknowledge(self, ack: Ack, scope: &Scope, refresh: RwSignal<u64>) -> Result<(), String> {
        if untrack(|| self.scope()) != Some(scope.clone()) {
            return Err("The account or library changed.".into());
        }
        refresh.update(|value| *value = value.wrapping_add(1));
        let current = self.tracking.with_value(|tracking| {
            tracking.borrow().instances.get(&ack.local.id) == Some(&ack.instance)
        });
        if !current {
            return Ok(());
        }
        let older = self.tracking.with_value(|tracking| {
            tracking
                .borrow()
                .confirmed
                .get(&ack.local.id)
                .and_then(|saved| saved.receipt.as_ref())
                .map(|(document, revision)| {
                    if document != &ack.document.id {
                        return Err("The save receipt belongs to a different document.".to_owned());
                    }
                    if revision.number == ack.document.head.number
                        && revision.id != ack.document.head.id
                    {
                        return Err(
                            "The save receipts disagree about a document revision.".to_owned()
                        );
                    }
                    Ok(revision.number > ack.document.head.number)
                })
                .transpose()
        })?;
        if older == Some(true) {
            return Ok(());
        }
        let archive = ack.document.head.archive_hash.clone();
        let receipt = Some((ack.document.id.clone(), ack.document.head.clone()));
        let binding = Binding {
            remote: Remote {
                server: scope.server.clone(),
                lab: scope.lab.clone(),
            },
            local_document: ack.local.id.clone(),
            local_revision: ack.local.revision.clone(),
            local_head_event: ack.local.head_event.clone(),
            remote_document: ack.document.id,
            remote_revision: ack.document.head.id,
        };
        // The queue receipt and per-record instance establish ownership. Advancing
        // the CAS base is also necessary when Undo removed the acknowledged event
        // from the current local branch while its save was in flight.
        self.bindings
            .try_update(|records| records.record(binding))
            .ok_or("Editor closed before recording its saved revision.")??;
        self.tracking.with_value(|tracking| {
            let mut tracking = tracking.borrow_mut();
            tracking.confirmed.insert(
                ack.local.id.clone(),
                Confirmed {
                    revision: version(&ack.local),
                    context: ack.context.clone(),
                    archive,
                    receipt,
                },
            );
            tracking.baseline.remove(&ack.local.id);
            if tracking.queued.get(&ack.instance) == Some(&input_version(&ack.local, &ack.context))
            {
                tracking.queued.remove(&ack.instance);
            }
        });
        Ok(())
    }
    pub fn observe(
        self,
        workflows: crate::workflow::view::Controller,
        snapshot: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
        folder: RwSignal<Option<wire::FolderId>>,
        refresh: RwSignal<u64>,
    ) {
        let authored = workflows.authored_changes(self.session.workspace_epoch);
        let projection = Memo::new(move |_| {
            let generation = authored.get();
            let result = workflows.entries.with_untracked(|entries| {
                entries
                    .iter()
                    .map(|entry| {
                        Ok((
                            entry.id,
                            library_documents::current_workflow(
                                &entry.data,
                                entry.id,
                                generation.0,
                            )?,
                            Arc::new(entry.data.clone()),
                        ))
                    })
                    .collect::<Result<Vec<_>, String>>()
            });
            AuthoredRecords {
                generation,
                workflows: result,
            }
        });
        self.authored_records.set_value(Some(projection));
        let alive = self.alive.get_value();
        spawn_local(async move {
            if crate::platform::desktop_rpc::is_desktop() {
                match crate::platform::desktop_rpc::call(
                    collagene_desktop_protocol::Command::Bootstrap,
                )
                .await
                {
                    Ok(collagene_desktop_protocol::Success::Bootstrap(value)) => {
                        if alive.get() {
                            self.native_library_context.set(value.library_context);
                        }
                    }
                    Err(error) => {
                        if alive.get() {
                            self.error.set(error);
                            self.status.set("Could not save".into());
                        }
                    }
                    _ => {}
                }
            }
            if alive.get() {
                self.ready.set(true);
                self.session.workspace_restoring.set(false);
                self.retry.update(|value| *value = value.wrapping_add(1));
            }
        });
        let running = StoredValue::new_local(Rc::new(Cell::new(false)));
        let requested = StoredValue::new_local(Rc::new(Cell::new(0u64)));
        let capture_errors = self.capture_errors;
        Effect::new(move |_| {
            let _ = self.retry.get();
            let _ = self.ready.get();
            let scope = self.scope();
            let _ = self.bindings.get();
            let restoring = self.session.workspace_restoring.get();
            let records = self.records();
            if let (Some(scope), Ok(records)) = (&scope, &records) {
                self.activate_scope(scope, records);
            }
            let dirty = records.as_ref().is_ok_and(|records| {
                records.iter().any(|record| {
                    if let Some(scope) = &scope {
                        !self.clean(record, scope) && !self.queued(record)
                    } else {
                        self.tracking.with_value(|tracking| {
                            tracking.borrow().baseline.get(&record.local.id)
                                != Some(&version(&record.local))
                        })
                    }
                })
            });
            self.unsafe_changes.set(dirty);
            requested.with_value(|value| value.set(value.get().wrapping_add(1)));
            if !self.ready.get_untracked() || restoring {
                return;
            }
            if scope.is_none() {
                self.status.set("Could not save".into());
                self.error
                    .set("Connect to the library to save changes.".into());
                return;
            }
            if running.get_value().replace(true) {
                return;
            }
            let scope = scope.expect("checked connected scope");
            let ticket = requested.get_value().get();
            let alive = self.alive.get_value();
            spawn_local(async move {
                let result = async {
                    let queue = self.queue_for(scope.clone()).await?;
                    if !alive.get() || untrack(|| self.scope()) != Some(scope.clone()) {
                        return Ok(());
                    }
                    let records = untrack(|| self.records())?;
                    for record in records {
                        if self.clean(&record, &scope) {
                            capture_errors.with_value(|errors| {
                                errors.borrow_mut().remove(&record.local.id);
                            });
                            self.needs_review.update(|items| {
                                items.remove(&record.local.id);
                            });
                            continue;
                        }
                        if self.queued(&record) {
                            continue;
                        }
                        if self
                            .needs_review
                            .with_untracked(|items| items.contains(&record.local.id))
                        {
                            continue;
                        }
                        self.status.set("Saving…".into());
                        let id = record.local.id.clone();
                        let instance = self
                            .tracking
                            .with_value(|tracking| tracking.borrow_mut().instance(&id))?;
                        let capture = async {
                            let mut frame = snapshot.run(())?;
                            if let Some((workflow_id, workflow)) = record.workflow {
                                let fingerprint = record.local.revision.as_str().to_owned();
                                let (capture, prepared) =
                                    library_documents::capture_workflow_record(
                                        frame,
                                        workflow.as_ref().clone(),
                                        workflow_id,
                                        record.local.workspace_epoch,
                                    )
                                    .await?;
                                if !alive.get() {
                                    return Err("Editor closed.".into());
                                }
                                if self.tracking.with_value(|tracking| {
                                    tracking.borrow().instances.get(&id) == Some(&instance)
                                }) {
                                    let _ = crate::workflow::view::Handle {
                                        controller: workflows,
                                        id: workflow_id,
                                    }
                                    .install_captured(&fingerprint, prepared);
                                }
                                Ok(capture)
                            } else {
                                frame.active_document.clone_from(&record.local.id);
                                let outcome = if crate::platform::desktop_rpc::is_desktop() {
                                    library_documents::capture_private_local(
                                        frame,
                                        record.local.workspace_epoch,
                                        Default::default(),
                                    )
                                    .await?
                                } else {
                                    library_documents::capture(
                                        frame,
                                        record.local.workspace_epoch,
                                        Default::default(),
                                    )
                                    .await?
                                };
                                match outcome {
                                    library_documents::CaptureOutcome::Ready(value) => Ok(value),
                                    _ => {
                                        self.needs_review.update(|items| {
                                            items.insert(id.clone());
                                        });
                                        Err("Review imported source sequences before saving."
                                            .into())
                                    }
                                }
                            }
                        }
                        .await;
                        if self.tracking.with_value(|tracking| {
                            tracking.borrow().instances.get(&id) != Some(&instance)
                        }) {
                            continue;
                        }
                        match capture {
                            Ok(capture) => {
                                let identical = self.tracking.with_value(|tracking| {
                                    tracking.borrow().confirmed.get(&id).is_some_and(|saved| {
                                        saved.revision == version(&capture.local)
                                            && saved.archive == capture.payload.archive_hash
                                    })
                                });
                                if identical {
                                    self.tracking.with_value(|tracking| {
                                        if let Some(saved) =
                                            tracking.borrow_mut().confirmed.get_mut(&id)
                                        {
                                            saved.context = capture.context;
                                        }
                                    });
                                } else if let Err(error) = self
                                    .enqueue(&queue, &scope, capture, folder.get_untracked())
                                    .await
                                {
                                    capture_errors.with_value(|errors| {
                                        errors.borrow_mut().insert(id, error);
                                    });
                                    continue;
                                }
                                capture_errors.with_value(|errors| {
                                    errors.borrow_mut().remove(&id);
                                });
                            }
                            Err(error) => {
                                capture_errors.with_value(|errors| {
                                    errors.borrow_mut().insert(id, error);
                                });
                            }
                        }
                    }
                    let flushed = async {
                        while let Some(ack) = queue.flush_one().await? {
                            if !alive.get() {
                                return Ok(());
                            }
                            self.acknowledge(ack, &scope, refresh)?;
                        }
                        Ok::<(), String>(())
                    }
                    .await;
                    let pending = queue.pending_instances();
                    let removed = self.tracking.with_value(|tracking| {
                        let mut tracking = tracking.borrow_mut();
                        let before = tracking.queued.len();
                        tracking
                            .queued
                            .retain(|instance, _| pending.contains(instance));
                        tracking.queued.len() != before
                    });
                    if removed {
                        self.retry.update(|value| *value = value.wrapping_add(1));
                    }
                    flushed?;
                    if !alive.get() || untrack(|| self.scope()) != Some(scope.clone()) {
                        return Ok(());
                    }
                    let errors = capture_errors
                        .with_value(|errors| errors.borrow().values().cloned().collect::<Vec<_>>());
                    let failures = queue.pending_failures();
                    if let Some(error) = errors.first().cloned().or_else(|| {
                        failures
                            .first()
                            .map(|(_, local, error)| format!("{}: {}", local.name, error))
                    }) {
                        return Err(error);
                    }
                    self.error.set(String::new());
                    let dirty = untrack(|| self.records())?
                        .iter()
                        .any(|record| !self.clean(record, &scope));
                    self.unsafe_changes.set(
                        untrack(|| self.records())?
                            .iter()
                            .any(|record| !self.clean(record, &scope) && !self.queued(record)),
                    );
                    self.status.set(
                        if queue.pending() == 0 && !dirty {
                            "Saved"
                        } else {
                            "Saving…"
                        }
                        .into(),
                    );
                    Ok::<(), String>(())
                }
                .await;
                running.get_value().set(false);
                if !alive.get() {
                    return;
                }
                if untrack(|| self.scope()) == Some(scope) {
                    if let Err(error) = result {
                        self.error.set(error);
                        self.status.set("Could not save".into());
                    }
                }
                if requested.get_value().get() != ticket {
                    self.retry.update(|value| *value = value.wrapping_add(1));
                }
            });
        });
        if let Some(window) = web_sys::window() {
            let before_unload = Closure::<dyn FnMut(web_sys::BeforeUnloadEvent)>::new(
                move |event: web_sys::BeforeUnloadEvent| {
                    if self.unsafe_changes.get_untracked() {
                        event.prevent_default();
                        event.set_return_value("");
                    }
                },
            );
            if window
                .add_event_listener_with_callback(
                    "beforeunload",
                    before_unload.as_ref().unchecked_ref(),
                )
                .is_ok()
            {
                let listener = StoredValue::new_local(Some((window.clone(), before_unload)));
                on_cleanup(move || {
                    listener.update_value(|listener| {
                        if let Some((window, callback)) = listener.take() {
                            let _ = window.remove_event_listener_with_callback(
                                "beforeunload",
                                callback.as_ref().unchecked_ref(),
                            );
                        }
                    });
                });
            }

            let alive = self.alive.get_value();
            let retry = Closure::<dyn FnMut()>::new(move || {
                if alive.get() && self.status.get_untracked() != "Saved" {
                    self.retry.update(|value| *value = value.wrapping_add(1));
                }
            });
            if let Ok(timer) = window.set_interval_with_callback_and_timeout_and_arguments_0(
                retry.as_ref().unchecked_ref(),
                10_000,
            ) {
                let interval = StoredValue::new_local(Some((window, timer, retry)));
                on_cleanup(move || {
                    interval.update_value(|interval| {
                        if let Some((window, timer, _callback)) = interval.take() {
                            window.clear_interval_with_handle(timer);
                        }
                    });
                });
            }
        }
    }
    pub fn retry(self) {
        self.retry.update(|value| *value = value.wrapping_add(1));
    }
}
#[component]
pub(crate) fn SaveStatus(persistence: RecordPersistence) -> impl IntoView {
    view! {<span class="record-save-status" role="status" title=move||persistence.error.get()>{move||persistence.status.get()}</span><Show when=move||!persistence.error.get().is_empty()><button class="text-tool" on:click=move|_|persistence.retry()>"Retry"</button><span class="status-message" role="alert">{move||persistence.error.get()}</span></Show>}
}

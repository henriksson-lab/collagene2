use super::analysis::{CalculationPin, invalidate_builder_derivation};
use super::collection::{CaptureCompletion, CaptureQueue, PendingCapture};
use crate::io::imports::model::FileImports;
use crate::workspace::document_tabs_model::{DocumentItem, DocumentKind, Tabs};
use collagene_core::planning::workflow::{Assessment, BuilderChoices, MAX_FILE_BYTES, Workflow};
use collagene_core::protocol::{
    request::Request,
    schema::{AnalysisJob, AnalysisResult},
};
use collagene_model::Molecule;
use leptos::{html, prelude::*};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::{JsFuture, spawn_local};

#[derive(Clone)]
pub struct Capture {
    pub molecule: Molecule,
    pub document: String,
    pub event: String,
    pub range: Option<(usize, usize)>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CreatedProduct {
    pub workflow_fingerprint: String,
    pub event: collagene_core::material::lineage::EventBinding,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Focus {
    Component(String),
    Junction(usize),
}
#[derive(Clone)]
pub struct Entry {
    pub id: u64,
    pub data: Workflow,
    pub assessment: Option<Assessment>,
    pub choices: Option<BuilderChoices>,
    pub created: Option<CreatedProduct>,
    pub error: String,
    pub running: bool,
    pub ticket: u64,
    pub revision: u64,
    data_generation: u64,
    pub active_run: Option<Arc<AtomicBool>>,
    pub(super) focus: Option<Focus>,
    pub(super) primer_conditions_draft: Option<crate::primers::conditions::Draft>,
    pub(super) spacer_draft: String,
    pub(super) spacer_open: bool,
    pub(super) relative_scale: bool,
}
/// The active editor tracks only authored/generated DNA changes. Transient status
/// and another workflow's edits must not invalidate its builder/map readers.
#[derive(Clone, Copy)]
struct WorkflowDataChanges {
    id: u64,
    generation: Memo<Option<(Option<u64>, u64)>>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum ImportDisposition {
    Open,
    KeepCurrent,
}

#[derive(Clone, Copy)]
pub struct Controller {
    pub entries: RwSignal<Vec<Entry>>,
    pub tabs: RwSignal<Tabs>,
    pub destination: RwSignal<Option<u64>>,
    pub message: RwSignal<String>,
    next_id: StoredValue<u64>,
    context: StoredValue<Option<Context>>,
    pub(super) alive: StoredValue<Arc<AtomicBool>>,
    pub(super) imports: StoredValue<FileImports>,
    stage: StoredValue<Option<StageContext>>,
    captures: StoredValue<CaptureQueue>,
    capture_revision: RwSignal<u64>,
    budget: StoredValue<super::admission::SessionBudget>,
}
#[derive(Clone)]
struct StageContext {
    parent: Workflow,
    bindings: Vec<collagene_core::planning::workflow::method_stage::Binding>,
}
#[derive(Clone, Copy)]
struct Context {
    snapshot: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
    epoch: RwSignal<u64>,
    restoring: RwSignal<bool>,
}
impl Controller {
    pub fn new(tabs: RwSignal<Tabs>) -> Self {
        let alive = Arc::new(AtomicBool::new(true));
        let entries = RwSignal::new(Vec::<Entry>::new());
        let cleanup = alive.clone();
        on_cleanup(move || {
            cleanup.store(false, Ordering::Relaxed);
            let _ = entries.try_with_untracked(|entries| {
                for entry in entries {
                    if let Some(run) = &entry.active_run {
                        run.store(false, Ordering::Relaxed);
                    }
                }
            });
        });
        let imports = StoredValue::new(FileImports::default());
        on_cleanup(move || {
            let _ = imports.try_update_value(FileImports::cancel);
        });
        let captures = StoredValue::new(CaptureQueue::default());
        on_cleanup(move || {
            let _ = captures.try_update_value(CaptureQueue::clear);
        });
        Self {
            entries,
            tabs,
            destination: RwSignal::new(None),
            message: RwSignal::new(String::new()),
            next_id: StoredValue::new(1),
            context: StoredValue::new(None),
            alive: StoredValue::new(alive),
            imports,
            stage: StoredValue::new(None),
            captures,
            capture_revision: RwSignal::new(0),
            budget: StoredValue::new(super::admission::SessionBudget::default()),
        }
    }
    pub fn document_id(id: u64) -> String {
        format!("cloning-workflow:{id}")
    }
    /// Ephemeral method editor; the committed parent remains the only saved plan.
    pub fn configure_stage(
        self,
        parent: Workflow,
        bindings: Vec<collagene_core::planning::workflow::method_stage::Binding>,
    ) {
        self.stage
            .set_value(Some(StageContext { parent, bindings }));
    }
    pub fn record_created(
        self,
        id: u64,
        workflow_fingerprint: String,
        event: collagene_core::material::lineage::EventBinding,
    ) -> Result<(), String> {
        let context = self
            .context
            .get_value()
            .ok_or("Created product is unavailable.")?;
        let frame = context.snapshot.run(())?;
        if !frame.history.iter().any(|retained| {
            retained.id == event.event_id
                && retained.document_id == event.document_id
                && retained.revision == event.revision
        }) {
            return Err("Created product is unavailable.".into());
        }
        let mut result = Err("Workflow changed after creating the product.".to_string());
        self.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == id) {
                if entry.data.fingerprint().ok().as_deref() == Some(workflow_fingerprint.as_str()) {
                    entry.created = Some(CreatedProduct {
                        workflow_fingerprint,
                        event,
                    });
                    result = Ok(());
                }
            }
        });
        result
    }
    pub fn workspace_epoch(self) -> Option<u64> {
        self.context
            .try_get_value()
            .flatten()
            .and_then(|context| context.epoch.try_get())
    }
    pub fn workspace_busy(self) -> bool {
        self.context
            .get_value()
            .is_some_and(|context| context.restoring.get())
    }
    pub fn active_id(self) -> Option<u64> {
        self.tabs.with(|tabs| {
            tabs.active()
                .and_then(|id| id.strip_prefix("cloning-workflow:"))
                .and_then(|id| id.parse().ok())
        })
    }
    pub fn items(self) -> Memo<Vec<DocumentItem>> {
        Memo::new(move |_| {
            self.entries.with(|entries| {
                entries
                    .iter()
                    .map(|e| DocumentItem {
                        id: Self::document_id(e.id),
                        name: e.data.name.clone(),
                        kind: DocumentKind::CloningWorkflow {
                            id: e.id,
                            components: e.data.components.len(),
                        },
                        source: None,
                    })
                    .collect()
            })
        })
    }
    pub(crate) fn insert(
        self,
        data: Workflow,
        disposition: ImportDisposition,
    ) -> Result<u64, String> {
        data.validate_structure()?;
        let mut state = self.snapshot();
        let proposed = self.next_id.get_value();
        state
            .documents
            .push(collagene_core::documents::workflow_session::Document {
                id: proposed,
                workflow: data.clone(),
            });
        self.admit_state(&state, None)?;
        let id = self.next_id.get_value();
        self.next_id
            .set_value(id.checked_add(1).ok_or("Workflow identity limit reached")?);
        let bytes = super::admission::SessionBudget::document_bytes(id, &data);
        self.budget.update_value(|budget| budget.record(id, bytes));
        self.entries.update(|entries| {
            entries.push(Entry {
                id,
                data,
                assessment: None,
                choices: None,
                created: None,
                error: String::new(),
                running: false,
                ticket: 0,
                revision: 0,
                data_generation: 0,
                active_run: None,
                focus: None,
                primer_conditions_draft: None,
                spacer_draft: String::new(),
                spacer_open: false,
                relative_scale: true,
            })
        });
        if disposition == ImportDisposition::Open {
            self.open_existing(id)?;
        }
        if self.destination.get_untracked().is_none() {
            self.destination.set(Some(id));
        }
        Ok(id)
    }
    fn admit_state(
        self,
        state: &collagene_core::documents::workflow_session::Session,
        document: Option<&crate::workspace::session::OpenDocument>,
    ) -> Result<(), String> {
        let context = self.context.get_value().ok_or("Workspace is not ready")?;
        let mut mutation = crate::workspace::admission::Mutation::new(context.snapshot.run(())?);
        if let Some(document) = document {
            mutation.replace(document)?;
        }
        mutation.workflows(state)?;
        mutation.finish().map(|_| ())
    }
    fn proposed_workflow(
        self,
        workflow: &Workflow,
        existing: Option<u64>,
    ) -> Result<collagene_core::documents::workflow_session::Session, String> {
        let mut state = self.snapshot();
        match existing {
            Some(id) => {
                state
                    .documents
                    .iter_mut()
                    .find(|document| document.id == id)
                    .ok_or("Workflow is unavailable")?
                    .workflow = workflow.clone();
            }
            None => state
                .documents
                .push(collagene_core::documents::workflow_session::Document {
                    id: self.next_id.get_value(),
                    workflow: workflow.clone(),
                }),
        }
        Ok(state)
    }
    pub(crate) fn admit_document_workflow(
        self,
        document: &crate::workspace::session::OpenDocument,
        workflow: &Workflow,
        existing: Option<u64>,
    ) -> Result<(), String> {
        self.admit_state(&self.proposed_workflow(workflow, existing)?, Some(document))
    }
    pub fn create(self) -> Result<u64, String> {
        self.insert(
            Workflow::new(format!("Cloning workflow {}", self.next_id.get_value())),
            ImportDisposition::Open,
        )
    }
    pub fn configure(
        self,
        snapshot: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
        epoch: RwSignal<u64>,
        restoring: RwSignal<bool>,
    ) {
        self.context.set_value(Some(Context {
            snapshot,
            epoch,
            restoring,
        }));
        Effect::new(move |_| {
            let epoch = self.workspace_epoch();
            let connection = crate::library::library_client::analysis_connection();
            self.imports
                .update_value(|imports| imports.retain_scope(epoch, connection));
        });
    }
    /// Only persisted workflow data invalidates autosave and workspace admission.
    pub(crate) fn authored_changes(
        self,
        epoch: RwSignal<u64>,
    ) -> Memo<(u64, Vec<(u64, u64, u64)>)> {
        Memo::new(move |_| {
            (
                epoch.get(),
                self.entries.with(|entries| {
                    entries
                        .iter()
                        .map(|entry| (entry.id, entry.revision, entry.data_generation))
                        .collect()
                }),
            )
        })
    }
    pub fn snapshot(self) -> collagene_core::documents::workflow_session::Session {
        collagene_core::documents::workflow_session::Session {
            documents: self.entries.with(|entries| {
                entries
                    .iter()
                    .map(
                        |entry| collagene_core::documents::workflow_session::Document {
                            id: entry.id,
                            workflow: entry.data.clone(),
                        },
                    )
                    .collect()
            }),
            destination: self.destination.get(),
            open_tabs: self.tabs.with(|tabs| tabs.ids().to_vec()),
            active_tab: self.tabs.with(|tabs| tabs.active().map(str::to_owned)),
        }
    }
    pub fn restore(self, state: collagene_core::documents::workflow_session::Session) {
        self.imports.update_value(FileImports::cancel);
        self.captures.update_value(CaptureQueue::clear);
        self.capture_revision
            .update(|revision| *revision = revision.wrapping_add(1));
        let mut budget = super::admission::SessionBudget::default();
        for document in &state.documents {
            budget.record(
                document.id,
                super::admission::SessionBudget::document_bytes(document.id, &document.workflow),
            );
        }
        self.budget.set_value(budget);
        let previous = self.entries.get_untracked();
        let revisions = previous
            .iter()
            .map(|entry| (entry.id, entry.revision.saturating_add(1)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for entry in previous {
            if let Some(run) = entry.active_run {
                run.store(false, Ordering::Relaxed);
            }
        }
        self.next_id.set_value(
            state
                .documents
                .iter()
                .map(|d| d.id)
                .max()
                .unwrap_or(0)
                .saturating_add(1),
        );
        self.entries.set(
            state
                .documents
                .into_iter()
                .map(|d| Entry {
                    id: d.id,
                    focus: None,
                    primer_conditions_draft: None,
                    spacer_draft: String::new(),
                    spacer_open: false,
                    relative_scale: true,
                    data: d.workflow,
                    assessment: None,
                    choices: None,
                    created: None,
                    error: String::new(),
                    running: false,
                    ticket: 0,
                    revision: revisions.get(&d.id).copied().unwrap_or(0),
                    data_generation: 0,
                    active_run: None,
                })
                .collect(),
        );
        self.destination.set(state.destination);
        self.tabs.update(|tabs| {
            tabs.reset(None);
            for id in state.open_tabs {
                tabs.open_background(&id);
            }
            if let Some(id) = state.active_tab {
                tabs.open(&id);
            }
        });
    }
    pub fn send(self, destination: Option<u64>, capture: Capture) {
        if let Err(error) = self.send_capture(destination, capture, None) {
            self.message.set(error);
        }
    }
    pub fn send_capture(
        self,
        destination: Option<u64>,
        capture: Capture,
        digest: Option<collagene_core::planning::workflow::enzyme_selection::DigestCapture>,
    ) -> Result<(), String> {
        self.enqueue_capture(destination, capture, digest)
            .map(|_| ())
    }
    pub async fn send_capture_wait(
        self,
        destination: Option<u64>,
        capture: Capture,
    ) -> Result<(), String> {
        self.enqueue_capture(destination, capture, None)?.await
    }
    fn enqueue_capture(
        self,
        destination: Option<u64>,
        capture: Capture,
        digest: Option<collagene_core::planning::workflow::enzyme_selection::DigestCapture>,
    ) -> Result<CaptureCompletion, String> {
        let context = self.context.get_value().ok_or("Workspace is not ready")?;
        if context.restoring.get_untracked() {
            return Err("Workspace is busy".into());
        }
        let id = match destination {
            Some(id) => id,
            None => self.create()?,
        };
        if !self
            .entries
            .with_untracked(|entries| entries.iter().any(|entry| entry.id == id))
        {
            return Err("Workflow is unavailable".into());
        }
        let source = collagene_core::material::lineage::EventBinding {
            document_id: capture.document,
            event_id: capture.event,
            revision: capture.molecule.revision(),
        };
        let bytes = postcard::experimental::serialized_size(&(&source, &capture.range, &digest))
            .map_err(|error| error.to_string())?;
        let completion = CaptureCompletion::default();
        let pending = PendingCapture {
            completion: completion.clone(),
            source,
            range: capture.range,
            digest,
            bytes,
            epoch: context.epoch.get_untracked(),
            connection: untrack(crate::library::library_client::analysis_connection),
        };
        self.captures
            .try_update_value(|queue| queue.enqueue(id, pending))
            .ok_or("Workflow closed")??;
        // Derived resolution must not replace the input of an in-flight capture.
        self.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == id) {
                if let Some(run) = entry.active_run.take() {
                    run.store(false, Ordering::Relaxed);
                }
                entry.ticket = entry.ticket.wrapping_add(1);
                entry.running = false;
            }
        });
        self.capture_revision
            .update(|revision| *revision = revision.wrapping_add(1));
        self.start_capture(id);
        Ok(completion)
    }
    pub fn collecting(self, id: u64) -> bool {
        self.capture_revision.get();
        self.captures.with_value(|queue| queue.collecting(id))
    }
    fn start_capture(self, id: u64) {
        let Some((pending, alive)) = self
            .captures
            .try_update_value(|queue| queue.start(id))
            .flatten()
        else {
            return;
        };
        let owner_alive = self.alive.get_value();
        spawn_local(async move {
            let result = self.collect_capture(id, pending, alive.clone()).await;
            if !owner_alive.load(Ordering::Relaxed) {
                return;
            }
            // A replacement workspace may reuse the ID. Only retire our lane.
            let error = result.as_ref().err().cloned();
            let retired = self
                .captures
                .try_update_value(|queue| queue.finish(id, &alive, result))
                .unwrap_or(false);
            if !retired {
                return;
            }
            if let Some(error) = error {
                self.message.set(error);
            }
            self.capture_revision
                .update(|revision| *revision = revision.wrapping_add(1));
            self.start_capture(id);
        });
    }
    async fn collect_capture(
        self,
        id: u64,
        pending: PendingCapture,
        alive: Arc<AtomicBool>,
    ) -> Result<(), String> {
        let context = self.context.get_value().ok_or("Workspace is not ready")?;
        let epoch = pending.epoch;
        let connection = pending.connection;
        let guard = || -> Result<(), String> {
            if !alive.load(Ordering::Relaxed) || !self.alive.get_value().load(Ordering::Relaxed) {
                return Err("Workflow closed".into());
            }
            if context.epoch.get_untracked() != epoch || context.restoring.get_untracked() {
                return Err("Workspace changed while collecting source".into());
            }
            if untrack(crate::library::library_client::analysis_connection) != connection {
                return Err("Connection changed while collecting source".into());
            }
            Ok(())
        };
        guard()?;
        let handle = Handle {
            controller: self,
            id,
        };
        let (workflow, authored_revision) = self
            .entries
            .with_untracked(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == id)
                    .map(|entry| (entry.data.clone(), entry.revision))
            })
            .ok_or("Workflow was removed")?;
        let original = workflow.fingerprint()?;
        let workspace = context.snapshot.run(())?;
        let request = collagene_core::material::workflow_outputs::Capture {
            workspace: workspace.clone(),
            workflow,
            source: pending.source,
            selection: pending
                .digest
                .as_ref()
                .and_then(|capture| match &capture.recipe.origin {
                    collagene_core::material::derivation::SourceOrigin::Saved(origin) => {
                        Some(origin.selection())
                    }
                    collagene_core::material::derivation::SourceOrigin::OriginalReference => None,
                }),
            range: pending.range,
            reverse: false,
        };
        let response = crate::platform::analysis::analyze_cancellable(
            Request {
                id: 0,
                revision: request.revision().map_err(|error| error.to_string())?,
                job: AnalysisJob::WorkflowCapture {
                    request: request.clone(),
                },
            },
            alive.clone(),
        )
        .await?;
        guard()?;
        let captured = match response.result {
            AnalysisResult::WorkflowCaptured(captured) => captured,
            AnalysisResult::Error(error) => return Err(error),
            _ => return Err("Could not collect workflow source".into()),
        };
        captured
            .validate_for(&request)
            .map_err(|error| error.to_string())?;
        let mut workflow = captured.workflow;
        if let Some(digest) = pending.digest {
            workflow
                .components
                .last_mut()
                .ok_or("Missing captured component")?
                .digest_capture = Some(digest);
        }
        let workflow =
            crate::library::library_documents::prepare_workflow(workspace, workflow).await?;
        guard()?;
        if !self.entries.with_untracked(|entries| {
            entries
                .iter()
                .any(|entry| entry.id == id && entry.revision == authored_revision)
        }) {
            return Err("Workflow changed while collecting source".into());
        }
        handle.edit(|current| {
            if current.fingerprint()? != original {
                return Err("Workflow changed while collecting source".into());
            }
            *current = workflow;
            Ok(())
        })?;
        self.tabs.update(|tabs| tabs.open(&Self::document_id(id)));
        Ok(())
    }
    pub fn remove(self, id: u64) {
        self.captures.update_value(|queue| queue.remove(id));
        self.capture_revision
            .update(|revision| *revision = revision.wrapping_add(1));
        self.budget.update_value(|budget| budget.remove(id));
        self.entries.update(|entries| {
            entries.retain(|entry| {
                if entry.id == id {
                    if let Some(run) = &entry.active_run {
                        run.store(false, Ordering::Relaxed);
                    }
                    false
                } else {
                    true
                }
            })
        });
        self.tabs.update(|tabs| tabs.close(&Self::document_id(id)));
        if self.destination.get_untracked() == Some(id) {
            self.destination.set(None);
        }
    }
}
#[derive(Clone, Copy)]
pub struct Handle {
    pub controller: Controller,
    pub id: u64,
}
impl Handle {
    pub fn open_protocol(self) {
        if let Some(element) = web_sys::window()
            .and_then(|window| window.document())
            .and_then(|document| {
                document.get_element_by_id(&format!("workflow-{}-protocol", self.id))
            })
        {
            if element.set_attribute("open", "").is_err() {
                self.controller
                    .message
                    .set("Could not open the protocol. Reopen this workflow tab.".into());
                return;
            }
            element.scroll_into_view();
        } else {
            self.controller
                .message
                .set("Protocol view is unavailable. Reopen this workflow tab.".into());
        }
    }
    /// Resume the retained design, replacing generated/custom operations rather
    /// than attempting to derive intent from a previously calculated product.
    /// Saved sequence documents remain independent workspace documents.
    pub(super) fn return_to_builder(self) {
        let result = self.edit(|workflow| {
            workflow
                .builder
                .as_mut()
                .ok_or("This workflow has no saved builder design.")?
                .enabled = true;
            Ok(())
        });
        if result.is_err() {
            return;
        }
        // A custom workflow's builder controls mount after the state change.
        // Focus the existing method selector once those controls are available.
        let alive = self.controller.alive.get_value();
        let callback = wasm_bindgen::closure::Closure::once_into_js(move || {
            if alive.load(Ordering::Relaxed) && self.controller.active_id() == Some(self.id) {
                self.scroll_to("method");
            }
        });
        if let Some(window) = web_sys::window() {
            let _ = window.request_animation_frame(callback.unchecked_ref());
        }
    }

    pub(super) fn selected(self) -> Option<Focus> {
        self.controller.entries.with(|entries| {
            let entry = entries.iter().find(|entry| entry.id == self.id)?;
            entry
                .focus
                .clone()
                .filter(|focus| match focus {
                    Focus::Component(id) => entry.data.component(id).is_ok(),
                    Focus::Junction(index) => entry
                        .data
                        .builder
                        .as_ref()
                        .is_some_and(|builder| *index < builder.arrangement.len()),
                })
                .or_else(|| {
                    entry
                        .data
                        .builder
                        .as_ref()?
                        .arrangement
                        .iter()
                        .find_map(|placement| match placement {
                            collagene_core::planning::workflow::Placement::Component {
                                component,
                                ..
                            } => Some(Focus::Component(component.clone())),
                            _ => None,
                        })
                })
        })
    }
    pub(super) fn focus(self, focus: Focus) {
        self.controller.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == self.id) {
                entry.focus = Some(focus);
            }
        });
    }
    pub(super) fn scroll_to(self, section: &str) {
        if let Some(element) = web_sys::window()
            .and_then(|window| window.document())
            .and_then(|document| {
                document.get_element_by_id(&format!("workflow-{}-{section}", self.id))
            })
        {
            element.scroll_into_view();
            if let Ok(Some(control)) = element.query_selector("select, input, button") {
                if let Some(control) = control.dyn_ref::<web_sys::HtmlElement>() {
                    let _ = control.focus();
                }
            }
        }
    }
    pub fn with<T>(self, read: impl FnOnce(&Workflow) -> T) -> T {
        let projected = use_context::<WorkflowDataChanges>().filter(|data| data.id == self.id);
        if let Some(data) = projected {
            data.generation.track();
        }
        let read_entry = |entries: &Vec<Entry>| {
            read(
                &entries
                    .iter()
                    .find(|entry| entry.id == self.id)
                    .expect("retained workflow")
                    .data,
            )
        };
        if projected.is_some() {
            self.controller.entries.with_untracked(read_entry)
        } else {
            self.controller.entries.with(read_entry)
        }
    }
    pub fn component_labels(self) -> Vec<(String, String)> {
        self.with(|workflow| {
            workflow
                .components
                .iter()
                .map(|component| (component.id.clone(), component.label.clone()))
                .collect()
        })
    }
    pub fn protocol_job(self, pdf: bool) -> Result<(String, AnalysisJob), String> {
        self.controller.entries.with_untracked(|entries| {
            let entry = entries
                .iter()
                .find(|entry| entry.id == self.id)
                .ok_or("Workflow is unavailable.")?;
            if let Some(error) = entry
                .primer_conditions_draft
                .as_ref()
                .and_then(|draft| draft.prepare().err())
            {
                return Err(error);
            }
            if entry.running || self.controller.collecting(self.id) {
                return Err("Updating protocol…".into());
            }
            let source = super::protocol_model::ProtocolSource::capture(
                &entry.data,
                entry.assessment.as_ref(),
            )?;
            Ok((
                source.fingerprint.clone(),
                if pdf {
                    source.pdf_job()
                } else {
                    source.html_job()
                },
            ))
        })
    }
    pub fn data(self) -> Workflow {
        self.with(Clone::clone)
    }
    fn admit(self, workflow: &Workflow) -> Result<usize, String> {
        if self.controller.workspace_busy() {
            return Err("Workspace is busy".into());
        }
        workflow.validate_structure()?;
        let bytes = super::admission::SessionBudget::document_bytes(self.id, workflow);
        let navigation = self.controller.tabs.with_untracked(|tabs| {
            postcard::experimental::serialized_size(&(
                self.controller.destination.get_untracked(),
                tabs.ids(),
                tabs.active(),
            ))
            .map_err(|error| error.to_string())
        })?;
        self.controller
            .budget
            .with_value(|budget| budget.allows(self.id, bytes, navigation))?;
        let state = self.controller.proposed_workflow(workflow, Some(self.id))?;
        self.controller.admit_state(&state, None)?;
        Ok(bytes)
    }
    pub fn edit(
        self,
        change: impl FnOnce(&mut Workflow) -> Result<(), String>,
    ) -> Result<(), String> {
        let result = (|| {
            let mut next = self
                .controller
                .entries
                .with_untracked(|entries| {
                    entries
                        .iter()
                        .find(|entry| entry.id == self.id)
                        .map(|entry| entry.data.clone())
                })
                .ok_or("Workflow is unavailable")?;
            change(&mut next)?;
            invalidate_builder_derivation(&mut next);
            next.prune_topo_preparations()?;
            self.install_data(next)
        })();
        result.inspect_err(|error| self.error(error.clone()))
    }

    /// Install native source normalization without treating its verified output
    /// as a new authored builder change. The submitted source must still be current.
    pub(crate) fn install_captured(
        self,
        expected_fingerprint: &str,
        prepared: Workflow,
    ) -> Result<(), String> {
        let current = self
            .controller
            .entries
            .with_untracked(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == self.id)
                    .map(|entry| entry.data.fingerprint())
            })
            .transpose()?
            .ok_or("Workflow closed while saving")?;
        if current != expected_fingerprint {
            return Err("Workflow changed while saving".into());
        }
        if prepared.fingerprint()? == expected_fingerprint {
            return Ok(());
        }
        self.install_data(prepared)
    }

    fn install_data(self, next: Workflow) -> Result<(), String> {
        let bytes = self.admit(&next)?;
        self.controller
            .budget
            .update_value(|budget| budget.record(self.id, bytes));
        self.controller.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == self.id) {
                if entry.data.lab_settings.primer_conditions != next.lab_settings.primer_conditions
                {
                    entry.primer_conditions_draft =
                        Some(crate::primers::conditions::Draft::from_conditions(
                            &next.lab_settings.primer_conditions,
                        ));
                }
                entry.data = next;
                entry.data_generation = entry.data_generation.wrapping_add(1);
                entry.assessment = None;
                entry.choices = None;
                entry.created = None;
                entry.ticket = entry.ticket.wrapping_add(1);
                entry.revision = entry.revision.wrapping_add(1);
                if let Some(run) = entry.active_run.take() {
                    run.store(false, Ordering::Relaxed);
                }
                entry.running = false;
                entry.error = entry
                    .primer_conditions_draft
                    .as_ref()
                    .and_then(|draft| draft.prepare().err())
                    .unwrap_or_default();
            }
        });
        Ok(())
    }
    pub fn apply(self, change: impl FnOnce(&mut Workflow) -> Result<(), String>) {
        let _ = self.edit(change);
    }
    pub fn error(self, text: String) {
        self.controller.entries.try_update(|entries| {
            if let Some(e) = entries.iter_mut().find(|e| e.id == self.id) {
                e.error = text;
            }
        });
    }
    pub fn manual_apply(self, change: impl FnOnce(&mut Workflow) -> Result<(), String>) {
        self.apply(|w| {
            change(w)?;
            if let Some(builder) = &mut w.builder {
                builder.enabled = false;
            }
            Ok(())
        });
    }
    pub fn check(self) {
        let invalid = self.controller.entries.with_untracked(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == self.id)
                .and_then(|entry| entry.primer_conditions_draft.as_ref())
                .and_then(|draft| draft.prepare().err())
        });
        if let Some(error) = invalid {
            self.error(error);
            return;
        }
        if self.controller.collecting(self.id) {
            return;
        }
        let connection = untrack(crate::library::library_client::analysis_connection);
        if !connection.1 {
            return;
        }
        let data = self.data();
        let fingerprint = match data.fingerprint() {
            Ok(value) => value,
            Err(error) => {
                self.error(error);
                return;
            }
        };
        let stage_request = self.controller.stage.get_value().map(|stage| {
            collagene_core::planning::workflow::method_stage::Request {
                parent: stage.parent,
                task: collagene_core::planning::workflow::method_stage::Task::Preview {
                    draft: collagene_core::planning::workflow::method_stage::Draft {
                        workflow: data.clone(),
                        bindings: stage
                            .bindings
                            .into_iter()
                            .filter(|binding| {
                                data.plan
                                    .inputs
                                    .iter()
                                    .any(|input| input.id == binding.component)
                            })
                            .collect(),
                    },
                },
            }
        });
        let (revision, job) = if let Some(stage) = &stage_request {
            match stage.revision() {
                Ok(revision) => (
                    revision,
                    AnalysisJob::WorkflowMethodStage {
                        request: stage.clone(),
                    },
                ),
                Err(error) => {
                    self.error(error);
                    return;
                }
            }
        } else {
            (
                fingerprint.clone(),
                AnalysisJob::ResolveWorkflow {
                    workflow: data.clone(),
                },
            )
        };
        let mut ticket = 0;
        let alive = Arc::new(AtomicBool::new(true));
        let active_run = alive.clone();
        self.controller.entries.update(|entries| {
            if let Some(e) = entries.iter_mut().find(|e| e.id == self.id) {
                if let Some(old) = e.active_run.replace(active_run) {
                    old.store(false, Ordering::Relaxed);
                }
                e.ticket += 1;
                ticket = e.ticket;
                e.running = true;
                e.assessment = None;
                e.error.clear();
            }
        });
        let pin = CalculationPin {
            epoch: self.controller.workspace_epoch(),
            ticket,
            run: alive.clone(),
        };
        let owner_alive = self.controller.alive.get_value();
        let request = Request {
            id: 0,
            revision,
            job,
        };
        spawn_local(async move {
            let response = crate::platform::analysis::analyze_cancellable(request, alive).await;
            if !owner_alive.load(Ordering::Relaxed) {
                return;
            }
            if untrack(crate::library::library_client::analysis_connection) != connection {
                return;
            }
            if !self
                .controller
                .entries
                .try_with_untracked(|entries| {
                    entries.iter().any(|e| {
                        e.id == self.id
                            && pin.current(
                                self.controller.workspace_epoch(),
                                e.ticket,
                                e.active_run.as_ref(),
                            )
                            && e.data.fingerprint().ok().as_ref() == Some(&fingerprint)
                    })
                })
                .unwrap_or(false)
            {
                return;
            }
            let resolved = match response {
                Ok(reply) => {
                    match reply.result {
                        AnalysisResult::WorkflowResolved(result) => {
                            result.validate_for(&data).map(|()| result)
                        }
                        AnalysisResult::WorkflowMethodStage(result) => {
                            let validated = stage_request
                                .as_ref()
                                .ok_or_else(|| "Unexpected stage result.".to_string())
                                .and_then(|request| result.validate_for(request));
                            validated.and_then(|()| match result.outcome {
                            collagene_core::planning::workflow::method_stage::Outcome::Preview(resolved) => resolved.validate_for(&data).map(|()| resolved),
                            _ => Err("Unexpected stage calculation result.".into()),
                        })
                        }
                        AnalysisResult::Error(error) => Err(error),
                        _ => Err("Unexpected workflow calculation response.".into()),
                    }
                }
                Err(error) => Err(error),
            };
            let resolved =
                resolved.and_then(|value| self.admit(&value.workflow).map(|bytes| (value, bytes)));
            self.controller.entries.update(|entries| {
                if let Some(e) = entries.iter_mut().find(|e| e.id == self.id) {
                    e.running = false;
                    e.active_run = None;
                    match resolved {
                        Ok((value, bytes)) => {
                            self.controller
                                .budget
                                .update_value(|budget| budget.record(self.id, bytes));
                            e.data = value.workflow;
                            e.data_generation = e.data_generation.wrapping_add(1);
                            if let Some(error) = e
                                .primer_conditions_draft
                                .as_ref()
                                .and_then(|draft| draft.prepare().err())
                            {
                                e.assessment = None;
                                e.error = error;
                            } else {
                                e.assessment = Some(value.assessment);
                            }
                            e.choices = value.choices;
                        }
                        Err(error) => e.error = error,
                    }
                }
            });
        });
    }
}

#[component]
pub fn WorkflowActions(
    controller: Controller,
    on_upload: Callback<()>,
    on_paste: Callback<()>,
    on_url: Callback<()>,
    on_migration: Callback<()>,
) -> impl IntoView {
    let input = NodeRef::<html::Input>::new();
    let open = move |_| {
        let file = input.get().and_then(|i| i.files()).and_then(|f| f.get(0));
        if let Some(input) = input.get() {
            input.set_value("");
        }
        let Some(file) = file else {
            return;
        };
        if file.size() > MAX_FILE_BYTES as f64 {
            controller
                .message
                .set("Workflow file exceeds 8 MiB.".into());
            return;
        }
        let task = match controller.begin_import() {
            Ok(task) => task,
            Err(error) => {
                controller.message.set(error);
                return;
            }
        };
        spawn_local(async move {
            let result = async {
                if !task.current() {
                    return Ok(None);
                }
                let buffer = JsFuture::from(file.array_buffer())
                    .await
                    .map_err(|_| "Could not read the workflow file.".to_string())?;
                if !task.current() {
                    return Ok(None);
                }
                task.load(
                    js_sys::Uint8Array::new(&buffer).to_vec(),
                    ImportDisposition::Open,
                    || true,
                )
                .await
            }
            .await;
            if task.current() {
                if let Err(error) = result {
                    controller.message.set(error);
                }
            }
        });
    };
    let create = move |_| {
        if let Err(error) = controller.create() {
            controller.message.set(error);
        }
    };
    view! {
        <details class="new-document-menu toolbar-action-menu" data-transient-menu="">
            <summary aria-label="Add or import document" title="Add or import document">
                "+"
            </summary>
            <div class="toolbar-action-menu-content">
                <button class="text-tool" on:click=create>
                    "New cloning workflow"
                </button>
                <button class="text-tool" on:click=move |_| on_upload.run(())>
                    "Upload sequence files…"
                </button>
                <button class="text-tool" on:click=move |_| on_url.run(())>
                    "Import from URL…"
                </button>
                <button class="text-tool" on:click=move |_| on_paste.run(())>
                    "Paste sequence…"
                </button>
                <button class="text-tool" on:click=move |_| on_migration.run(())>
                    "Import files or folder…"
                </button>
                <button
                    class="text-tool"
                    on:click=move |_| {
                        if let Some(input) = input.get() {
                            input.click();
                        }
                    }
                >
                    "Import workflow file…"
                </button>
            </div>
        </details>
        <input node_ref=input type="file" accept=".cg2workflow" hidden on:change=open />
    }
}
fn workflow_name(controller: Controller, id: u64) -> String {
    controller.entries.with(|es| {
        es.iter()
            .find(|e| e.id == id)
            .map(|e| e.data.name.clone())
            .unwrap_or_default()
    })
}
#[component]
pub fn WorkflowDocuments(
    controller: Controller,
    on_product: Callback<(Workflow, bool)>,
) -> impl IntoView {
    view! {
        <For
            each=move || {
                if controller.workspace_busy() {
                    return Vec::new();
                }
                controller
                    .active_id()
                    .filter(|id| {
                        controller
                            .entries
                            .with(|entries| entries.iter().any(|entry| entry.id == *id))
                    })
                    .map(|id| (id, controller.workspace_epoch()))
                    .into_iter()
                    .collect::<Vec<_>>()
            }
            key=|identity| *identity
            children=move |(id, _)| {
                view! { <WorkflowDocument handle=Handle { controller, id } on_product /> }
            }
        />
    }
}
#[component]
pub fn SendToWorkflow(
    controller: Controller,
    capture: Callback<(), Result<Capture, String>>,
) -> impl IntoView {
    let send_new = move |_| match capture.run(()) {
        Ok(value) => controller.send(None, value),
        Err(error) => controller.message.set(error),
    };
    view! {
        <details class="toolbar-action-menu" data-transient-menu="">
            <summary>"Send selection to ▾"</summary>
            <div class="toolbar-action-menu-content">
                <For
                    each=move || {
                        controller.entries.with(|es| es.iter().map(|e| e.id).collect::<Vec<_>>())
                    }
                    key=|id| *id
                    children=move |id| {
                        let send = move |_| match capture.run(()) {
                            Ok(value) => controller.send(Some(id), value),
                            Err(error) => controller.message.set(error),
                        };
                        view! {
                            <button class="text-tool" on:click=send>
                                {move || {
                                    let name = workflow_name(controller, id);
                                    if controller.destination.get() == Some(id) {
                                        format!("Current: {name}")
                                    } else {
                                        name
                                    }
                                }}
                            </button>
                        }
                    }
                />
                <button class="text-tool" on:click=send_new>
                    "New cloning workflow…"
                </button>
            </div>
        </details>
    }
}
#[component]
fn WorkflowDocument(handle: Handle, on_product: Callback<(Workflow, bool)>) -> impl IntoView {
    let allow_incomplete = RwSignal::new(false);
    let controller = handle.controller;
    let editor_epoch = controller.workspace_epoch();
    let data_changes = Memo::new(move |_| {
        let epoch = controller.workspace_epoch();
        controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| (epoch, entry.data_generation))
        })
    });
    provide_context(WorkflowDataChanges {
        id: handle.id,
        generation: data_changes,
    });
    let editor_run = StoredValue::new(None::<CalculationPin>);
    Effect::new(move |_| {
        let run = controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .and_then(|entry| {
                    entry.active_run.as_ref().map(|run| CalculationPin {
                        epoch: editor_epoch,
                        ticket: entry.ticket,
                        run: run.clone(),
                    })
                })
        });
        editor_run.set_value(run);
    });
    let scheduled = StoredValue::new(None::<i32>);
    let observed_session = StoredValue::new(None::<u64>);
    let changes = Memo::new(move |_| {
        let active = controller.active_id() == Some(handle.id);
        let collecting = controller.collecting(handle.id);
        let revision = controller
            .entries
            .with(|es| es.iter().find(|e| e.id == handle.id).map(|e| e.revision));
        (
            active,
            revision,
            collecting,
            crate::library::library_client::analysis_connection(),
        )
    });
    Effect::new(move |_| {
        let (active, revision, collecting, connection) = changes.get();
        let session_changed = observed_session
            .get_value()
            .is_some_and(|epoch| epoch != connection.0);
        observed_session.set_value(Some(connection.0));
        if let Some(id) = scheduled.get_value() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(id);
            }
            scheduled.set_value(None);
        }
        if session_changed || !connection.1 {
            // Authentication is application-scoped. Retain the editable workflow,
            // but discard all results and work bound to the previous session.
            controller.entries.update(|entries| {
                if let Some(entry) = entries.iter_mut().find(|entry| entry.id == handle.id) {
                    if let Some(run) = entry.active_run.take() {
                        run.store(false, Ordering::Relaxed);
                    }
                    entry.ticket += 1;
                    entry.running = false;
                    entry.assessment = None;
                    entry.choices = None;
                    entry.error = entry
                        .primer_conditions_draft
                        .as_ref()
                        .and_then(|draft| draft.prepare().err())
                        .unwrap_or_default();
                }
            });
        }
        let has_steps = controller.entries.with_untracked(|es| {
            es.iter().find(|e| e.id == handle.id).is_some_and(|e| {
                !e.data.plan.steps.is_empty()
                    || e.data
                        .builder
                        .as_ref()
                        .is_some_and(|b| b.enabled && b.method.is_some())
            })
        });
        if !active || collecting || !connection.1 || !has_steps {
            return;
        }
        let callback = wasm_bindgen::closure::Closure::once_into_js(move || {
            let current = controller
                .entries
                .with_untracked(|es| es.iter().find(|e| e.id == handle.id).map(|e| e.revision));
            let needs_check = controller.entries.with_untracked(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == handle.id)
                    .is_some_and(|entry| entry.assessment.is_none() && !entry.running)
            });
            if controller.active_id() == Some(handle.id)
                && current == revision
                && needs_check
                && !controller.collecting(handle.id)
                && untrack(crate::library::library_client::analysis_connection) == connection
            {
                handle.check();
            }
        });
        if let Some(window) = web_sys::window() {
            if let Ok(id) = window.set_timeout_with_callback_and_timeout_and_arguments_0(
                callback.unchecked_ref(),
                500,
            ) {
                scheduled.set_value(Some(id));
            }
        }
    });
    on_cleanup(move || {
        if let Some(id) = scheduled.get_value() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(id);
            }
        }
        let epoch = controller.workspace_epoch();
        if epoch != editor_epoch {
            return;
        }
        let pin = editor_run.get_value();
        controller.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == handle.id) {
                if pin
                    .as_ref()
                    .is_some_and(|pin| pin.current(epoch, entry.ticket, entry.active_run.as_ref()))
                {
                    if let Some(run) = entry.active_run.take() {
                        run.store(false, Ordering::Relaxed);
                    }
                    entry.running = false;
                    entry.ticket = entry.ticket.wrapping_add(1);
                }
            }
        });
    });
    let protocol_ready = move || {
        controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .is_some_and(|entry| {
                    !entry.running
                        && super::protocol_model::ProtocolSource::is_ready(
                            &entry.data,
                            entry.assessment.as_ref(),
                        )
                })
        })
    };
    let rename = move |event| {
        let name = event_target_value(&event);
        handle.apply(|w| {
            w.name = name;
            Ok(())
        });
    };
    let save = move |_| {
        let workflow = handle.data();
        let fingerprint = match workflow.fingerprint() {
            Ok(value) => value,
            Err(error) => {
                handle.error(error);
                return;
            }
        };
        let alive = controller.alive.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        spawn_local(async move {
            let result = async {
                let context = handle
                    .controller
                    .context
                    .get_value()
                    .ok_or("Workspace is not ready")?;
                let epoch = context.epoch.get_untracked();
                let workflow = crate::library::library_documents::prepare_workflow(
                    context.snapshot.run(())?,
                    workflow,
                )
                .await?;
                if !alive.load(Ordering::Relaxed) {
                    return Err("Workflow closed".into());
                }
                if untrack(crate::library::library_client::analysis_connection) != connection {
                    return Err("Connection changed before export".into());
                }
                if context.epoch.get_untracked() != epoch || context.restoring.get_untracked() {
                    return Err("Workspace changed before export".into());
                }
                let artifact = crate::platform::analysis::prepare_artifact(Request {
                    id: 0,
                    revision: workflow.fingerprint()?,
                    job: AnalysisJob::SaveWorkflow { workflow },
                })
                .await?;
                let download_alive = alive.clone();
                artifact
                    .save(move || {
                        if !download_alive.load(Ordering::Relaxed) {
                            return Err("Workflow closed".into());
                        }
                        if untrack(crate::library::library_client::analysis_connection)
                            != connection
                        {
                            return Err("Connection changed before export".into());
                        }
                        let current = handle
                            .controller
                            .entries
                            .try_with_untracked(|entries| {
                                entries
                                    .iter()
                                    .find(|entry| entry.id == handle.id)
                                    .is_some_and(|entry| {
                                        entry.data.fingerprint().ok().as_ref() == Some(&fingerprint)
                                    })
                            })
                            .unwrap_or(false);
                        if current {
                            Ok(())
                        } else {
                            Err("Workflow changed before export.".into())
                        }
                    })
                    .await?;
                Ok::<_, String>(())
            }
            .await;
            if alive.load(Ordering::Relaxed) {
                if let Err(error) = result {
                    handle.error(error);
                }
            }
        });
    };
    view! {
        <section
            class="wf-document"
            id=format!("workflow-document-{}", handle.id)
            hidden=move || controller.active_id() != Some(handle.id)
            aria-label="Cloning workflow"
        >
            <header>
                <input
                    class="wf-name"
                    aria-label="Workflow name"
                    maxlength="256"
                    prop:value=move || handle.with(|workflow| workflow.name.clone())
                    on:change=rename
                />
                <button
                    class="button secondary"
                    on:click=move |_| controller.destination.set(Some(handle.id))
                    disabled=move || controller.destination.get() == Some(handle.id)
                >
                    {move || {
                        if controller.destination.get() == Some(handle.id) {
                            "Current destination"
                        } else {
                            "Collect here"
                        }
                    }}
                </button>
                <button class="button secondary" on:click=save>
                    "Save workflow…"
                </button>
                <button
                    class="text-tool"
                    title="Delete workflow"
                    aria-label="Delete workflow"
                    on:click=move |_| {
                        controller.remove(handle.id);
                    }
                >
                    "×"
                </button>
            </header>
            <div class="wf-working-surface">
                <Show when=move || handle.with(|workflow| workflow.builder_enabled())>
                    <super::design_view::DesignView handle>
                        <super::review_view::ReviewView handle on_product allow_incomplete />
                    </super::design_view::DesignView>
                </Show>
                <Show when=move || !handle.with(|workflow| workflow.builder_enabled())>
                    <div class="wf-custom-heading">
                        <strong>"Custom workflow"</strong>
                        <button class="text-tool" on:click=move |_| handle.open_protocol()>
                            "View protocol"
                        </button>
                        <Show when=move || handle.with(|workflow| workflow.builder.is_some())>
                            <button
                                class="text-tool"
                                title="Replace experimental steps using the saved design"
                                on:click=move |_| handle.return_to_builder()
                            >
                                "Rebuild from design"
                            </button>
                        </Show>
                    </div>
                    <details class="wf-custom-sources">
                        <summary>"Sources"</summary>
                        {move || {
                            handle
                                .with(|workflow| {
                                    workflow
                                        .components
                                        .iter()
                                        .filter_map(|component| {
                                            super::linear_map::LinearMap::component(
                                                    &workflow,
                                                    &component.id,
                                                    component.reverse,
                                                )
                                                .map(|map| {
                                                    view! {
                                                        <div class="wf-source-card">
                                                            <strong>{component.label.clone()}</strong>
                                                            <super::linear_map::MapView
                                                                map
                                                                label=component.label.clone()
                                                            />
                                                        </div>
                                                    }
                                                })
                                        })
                                        .collect_view()
                                })
                        }}
                    </details>
                    <super::steps_view::StepsView handle />
                    <super::review_view::ReviewView handle on_product allow_incomplete />
                </Show>
            </div>
            <details class="wf-inline-protocol" id=format!("workflow-{}-protocol", handle.id)>
                <summary>"Protocol"</summary>
                <Show when=move || protocol_ready() && controller.active_id() == Some(handle.id)>
                    <Show when=move || handle.with(|workflow| workflow.builder_enabled())>
                        <div class="wf-controls">
                            <button
                                class="text-tool"
                                on:click=move |_| {
                                    handle.manual_apply(|_| Ok(()));
                                    handle.scroll_to("method");
                                }
                            >
                                "Edit experimental steps"
                            </button>
                        </div>
                    </Show>
                    <super::protocol_view::ProtocolView handle />
                </Show>
                <Show when=move || !protocol_ready()>
                    <span class="wf-local-issue">
                        {move || {
                            controller
                                .entries
                                .with(|entries| {
                                    entries
                                        .iter()
                                        .find(|entry| entry.id == handle.id)
                                        .map(|entry| {
                                            super::readiness::Readiness::current(
                                                    &entry.data,
                                                    entry.running,
                                                    &entry.error,
                                                    entry.assessment.as_ref(),
                                                )
                                                .message
                                        })
                                })
                                .unwrap_or_default()
                        }}
                    </span>
                </Show>
            </details>
        </section>
    }
}
#[component]
pub fn WorkflowStatus(controller: Controller) -> impl IntoView {
    let status = move || {
        controller
            .active_id()
            .and_then(|id| {
                controller.entries.with(|entries| {
                    entries.iter().find(|entry| entry.id == id).map(|entry| {
                        if entry.created.as_ref().is_some_and(|created| {
                            entry.data.fingerprint().ok().as_deref()
                                == Some(created.workflow_fingerprint.as_str())
                        }) {
                            String::new()
                        } else {
                            super::readiness::Readiness::current(
                                &entry.data,
                                entry.running,
                                &entry.error,
                                entry.assessment.as_ref(),
                            )
                            .message
                        }
                    })
                })
            })
            .unwrap_or_default()
    };
    view! {
        <Show when=move || controller.active_id().is_some()>
            <span class="wf-auto-status" role="status">
                {status}
            </span>
        </Show>
    }
}

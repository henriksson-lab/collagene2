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
#[derive(Clone)]
pub struct Entry {
    pub id: u64,
    pub data: Workflow,
    pub assessment: Option<Assessment>,
    pub choices: Option<BuilderChoices>,
    pub error: String,
    pub running: bool,
    pub ticket: u64,
    pub revision: u64,
    pub active_run: Option<Arc<AtomicBool>>,
    pub mode: &'static str,
}
#[derive(Clone, Copy)]
pub struct Controller {
    pub entries: RwSignal<Vec<Entry>>,
    pub tabs: RwSignal<Tabs>,
    pub destination: RwSignal<Option<u64>>,
    pub message: RwSignal<String>,
    next_id: StoredValue<u64>,
}
impl Controller {
    pub fn new(tabs: RwSignal<Tabs>) -> Self {
        Self {
            entries: RwSignal::new(vec![]),
            tabs,
            destination: RwSignal::new(None),
            message: RwSignal::new(String::new()),
            next_id: StoredValue::new(1),
        }
    }
    pub fn document_id(id: u64) -> String {
        format!("cloning-workflow:{id}")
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
    pub fn insert(self, data: Workflow) -> Result<u64, String> {
        data.validate_structure()?;
        let mode = if data.builder_enabled() {
            "design"
        } else {
            "steps"
        };
        if self.entries.with_untracked(Vec::len) >= 12 {
            return Err("This prototype supports up to 12 workflow documents. Save files before reloading the application.".into());
        }
        let id = self.next_id.get_value();
        self.next_id.set_value(id + 1);
        self.entries.update(|entries| {
            entries.push(Entry {
                id,
                data,
                assessment: None,
                choices: None,
                error: String::new(),
                running: false,
                ticket: 0,
                revision: 0,
                active_run: None,
                mode,
            })
        });
        self.tabs.update(|tabs| tabs.open(&Self::document_id(id)));
        if self.destination.get_untracked().is_none() {
            self.destination.set(Some(id));
        }
        Ok(id)
    }
    pub fn create(self) -> Result<u64, String> {
        self.insert(Workflow::new(format!(
            "Cloning workflow {}",
            self.next_id.get_value()
        )))
    }
    pub fn send(self, destination: Option<u64>, capture: Capture) {
        let result = (|| {
            let id = match destination {
                Some(id) => id,
                None => self.create()?,
            };
            let handle = Handle {
                controller: self,
                id,
            };
            handle.edit(|w| {
                w.capture(
                    &capture.molecule,
                    capture.document,
                    capture.event,
                    capture.range,
                    false,
                )
            })?;
            self.tabs.update(|tabs| tabs.open(&Self::document_id(id)));
            self.message.set(String::new());
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            self.message.set(error);
        }
    }
}
#[derive(Clone, Copy)]
pub struct Handle {
    pub controller: Controller,
    pub id: u64,
}
impl Handle {
    pub fn data(self) -> Workflow {
        self.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|e| e.id == self.id)
                .expect("retained workflow")
                .data
                .clone()
        })
    }
    pub fn edit(
        self,
        change: impl FnOnce(&mut Workflow) -> Result<(), String>,
    ) -> Result<(), String> {
        let mut result = Err("Workflow is unavailable.".into());
        self.controller.entries.update(|entries| {
            if let Some(e) = entries.iter_mut().find(|e| e.id == self.id) {
                let mut next = e.data.clone();
                result = change(&mut next).and_then(|()| next.validate_structure());
                match &result {
                    Ok(()) => {
                        e.data = next;
                        e.assessment = None;
                        e.choices = None;
                        e.ticket += 1;
                        e.revision += 1;
                        if let Some(run) = e.active_run.take() {
                            run.store(false, Ordering::Relaxed);
                        }
                        e.running = false;
                        e.error.clear();
                    }
                    Err(error) => e.error = error.clone(),
                }
            }
        });
        result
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
    pub fn builder_edit(
        self,
        change: impl FnOnce(&mut Workflow) -> Result<(), String>,
    ) -> Result<(), String> {
        self.edit(|w| {
            change(w)?;
            if w.builder_enabled() {
                w.plan.steps.clear();
            }
            Ok(())
        })
    }
    pub fn builder_apply(self, change: impl FnOnce(&mut Workflow) -> Result<(), String>) {
        let _ = self.builder_edit(change);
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
        let request = Request {
            id: 0,
            revision: fingerprint.clone(),
            job: AnalysisJob::ResolveWorkflow {
                workflow: data.clone(),
            },
        };
        spawn_local(async move {
            let response = crate::platform::analysis::analyze_cancellable(request, alive).await;
            if untrack(crate::library::library_client::analysis_connection) != connection {
                return;
            }
            let Some(entries) = self.controller.entries.try_get_untracked() else {
                return;
            };
            if !entries.iter().any(|e| {
                e.id == self.id
                    && e.ticket == ticket
                    && e.data.fingerprint().ok().as_ref() == Some(&fingerprint)
            }) {
                return;
            }
            let resolved = match response {
                Ok(reply) => match reply.result {
                    AnalysisResult::WorkflowResolved(result) => {
                        result.validate_for(&data).map(|()| result)
                    }
                    AnalysisResult::Error(error) => Err(error),
                    _ => Err("Unexpected workflow calculation response.".into()),
                },
                Err(error) => Err(error),
            };
            self.controller.entries.update(|entries| {
                if let Some(e) = entries.iter_mut().find(|e| e.id == self.id) {
                    e.running = false;
                    e.active_run = None;
                    match resolved {
                        Ok(value) => {
                            e.data = value.workflow;
                            e.assessment = Some(value.assessment);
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
        spawn_local(async move {
            let result = async {
                let buffer = JsFuture::from(file.array_buffer())
                    .await
                    .map_err(|_| "Could not read the workflow file.".to_string())?;
                let bytes = js_sys::Uint8Array::new(&buffer).to_vec();
                let revision = blake3::hash(&bytes).to_hex().to_string();
                let reply = crate::platform::analysis::analyze(Request {
                    id: 0,
                    revision,
                    job: AnalysisJob::LoadWorkflow { bytes },
                })
                .await?;
                match reply.result {
                    AnalysisResult::WorkflowLoaded(workflow) => {
                        controller.insert(workflow)?;
                    }
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected workflow import response.".into()),
                }
                Ok::<_, String>(())
            }
            .await;
            if let Err(error) = result {
                controller.message.set(error);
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
            <summary aria-label="Add or import document" title="Add or import document">"+"</summary>
            <div class="toolbar-action-menu-content">
                <button class="text-tool" on:click=create>"New cloning workflow"</button>
                <button class="text-tool" on:click=move |_|on_upload.run(())>"Upload sequence files…"</button>
                <button class="text-tool" on:click=move |_|on_url.run(())>"Import from URL…"</button>
                <button class="text-tool" on:click=move |_|on_paste.run(())>"Paste sequence…"</button>
                <button class="text-tool" on:click=move |_|on_migration.run(())>"Import files or folder…"</button>
                <button class="text-tool" on:click=move |_|if let Some(input)=input.get(){input.click();}>"Import workflow file…"</button>
            </div>
        </details>
        <input node_ref=input type="file" accept=".cg2workflow" hidden on:change=open/>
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
pub fn WorkflowDocuments(controller: Controller) -> impl IntoView {
    view! {
        <For each=move || controller.entries.with(|es| es.iter().map(|e| e.id).collect::<Vec<_>>())
            key=|id| *id children=move |id| view! { <WorkflowDocument handle=Handle {controller,id}/> }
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
                <For each=move || controller.entries.with(|es| es.iter().map(|e| e.id).collect::<Vec<_>>())
                    key=|id| *id children=move |id| {
                    let send = move |_| match capture.run(()) {
                        Ok(value) => controller.send(Some(id),value),
                        Err(error) => controller.message.set(error),
                    };
                    view! { <button class="text-tool" on:click=send>{move || {
                        let name = workflow_name(controller,id);
                        if controller.destination.get() == Some(id) { format!("Current: {name}") } else { name }
                    }}</button> }
                }/>
                <button class="text-tool" on:click=send_new>"New cloning workflow…"</button>
            </div>
        </details>
    }
}
#[component]
fn WorkflowDocument(handle: Handle) -> impl IntoView {
    let controller = handle.controller;
    let scheduled = StoredValue::new(None::<i32>);
    let observed_session = StoredValue::new(None::<u64>);
    let changes = Memo::new(move |_| {
        let active = controller.active_id() == Some(handle.id);
        let revision = controller
            .entries
            .with(|es| es.iter().find(|e| e.id == handle.id).map(|e| e.revision));
        (
            active,
            revision,
            crate::library::library_client::analysis_connection(),
        )
    });
    Effect::new(move |_| {
        let (active, revision, connection) = changes.get();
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
                    entry.error.clear();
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
        if !active || !connection.1 || !has_steps {
            return;
        }
        let callback = wasm_bindgen::closure::Closure::once_into_js(move || {
            let current = controller
                .entries
                .with_untracked(|es| es.iter().find(|e| e.id == handle.id).map(|e| e.revision));
            if controller.active_id() == Some(handle.id)
                && current == revision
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
        controller.entries.update(|es| {
            if let Some(e) = es.iter_mut().find(|e| e.id == handle.id) {
                if let Some(run) = e.active_run.take() {
                    run.store(false, Ordering::Relaxed);
                }
            }
        });
    });
    let mode = move || {
        let selected = controller.entries.with(|es| {
            es.iter()
                .find(|e| e.id == handle.id)
                .map(|e| e.mode)
                .unwrap_or("design")
        });
        if selected == "design" && !handle.data().builder_enabled() {
            "steps"
        } else {
            selected
        }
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
        spawn_local(async move {
            let result = async {
                let artifact = crate::platform::analysis::prepare_artifact(Request {
                    id: 0,
                    revision: fingerprint.clone(),
                    job: AnalysisJob::SaveWorkflow { workflow },
                })
                .await?;
                artifact
                    .save(move || {
                        let current = handle
                            .controller
                            .entries
                            .try_get_untracked()
                            .and_then(|es| es.into_iter().find(|e| e.id == handle.id));
                        if current.is_some_and(|e| {
                            e.data.fingerprint().ok().as_ref() == Some(&fingerprint)
                        }) {
                            Ok(())
                        } else {
                            Err("Workflow changed before export.".into())
                        }
                    })
                    .await?;
                Ok::<_, String>(())
            }
            .await;
            if let Err(error) = result {
                handle.error(error);
            }
        });
    };
    view! {
        <section class="wf-document" id=format!("workflow-document-{}",handle.id) hidden=move || controller.active_id() != Some(handle.id) aria-label="Cloning workflow">
            <header>
                <input class="wf-name" aria-label="Workflow name" maxlength="256"
                    prop:value=move || handle.data().name on:change=rename
                />
                <button class="button secondary" on:click=move |_| controller.destination.set(Some(handle.id))
                    disabled=move || controller.destination.get() == Some(handle.id)
                >{move || if controller.destination.get() == Some(handle.id) {
                    "Current destination"
                } else { "Collect here" }}</button>
                <button class="button secondary" on:click=save>"Save workflow…"</button>
            <nav class="wf-views" aria-label="Workflow view">
                {["design","steps","protocol"].into_iter().map(move |name| {
                    let activate = move |_| controller.entries.update(|es| {
                        if let Some(e) = es.iter_mut().find(|e| e.id == handle.id) { e.mode = name; }
                    });
                    view! { <button hidden=move ||name=="design"&&!handle.data().builder_enabled() class:active=move || mode() == name on:click=activate>
                        {match name { "design" => "Workflow builder", "steps" => "Workflow", _ => "Protocol" }}
                    </button> }
                }).collect_view()}
            </nav>
            </header>
            <div hidden=move || mode() != "design"><super::design_view::DesignView handle/></div>
            <div hidden=move || mode() != "steps"><super::steps_view::StepsView handle/><CalculatedProduct handle/></div>
            <Show when=move ||mode()=="protocol"&&controller.active_id()==Some(handle.id)><super::protocol_view::ProtocolView handle/></Show>
        </section>
    }
}
#[component]
pub fn WorkflowStatus(controller: Controller) -> impl IntoView {
    let entry = move || {
        controller.active_id().and_then(|id| {
            controller
                .entries
                .with(|es| es.iter().find(|e| e.id == id).cloned())
        })
    };
    view! {
        <Show when=move ||controller.active_id().is_some()>
            <span class="wf-auto-status" role="status" title=move ||entry().map(|e|if !e.error.is_empty(){e.error}else{e.assessment.map(|a|a.detail).unwrap_or_default()}).unwrap_or_default()>
                {move ||entry().map(|e|if e.running {"Checking…".into()}else if !e.error.is_empty(){"Cannot yet check".into()}else{e.assessment.as_ref().map(|a|a.label.clone()).unwrap_or_else(||"Not checked".into())}).unwrap_or_else(||"Not checked".into())}
            </span>
        </Show>
    }
}
#[component]
fn CalculatedProduct(handle: Handle) -> impl IntoView {
    view! {
        {move ||handle.controller.entries.with(|es|es.iter().find(|e|e.id==handle.id).and_then(|e|e.assessment.as_ref().and_then(|a|a.product.clone()))).map(|product|view! {
            <details class="wf-calculated-product">
                <summary>{format!("Calculated product · {} bp",product.sequence.len())}</summary>
                <pre class="wf-sequence">{product.sequence.as_str().to_owned()}</pre>
            </details>
        })}
    }
}

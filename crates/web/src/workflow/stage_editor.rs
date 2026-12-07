//! Temporary method configuration, committed into the parent's single dependency graph.
use super::{
    design_view::DesignView,
    view::{Controller, Handle},
};
use collagene_core::{
    planning::{
        plan::{Operation, Source},
        workflow::{
            BuilderMethod, Workflow,
            method_stage::{Draft, Outcome, Report, Request as StageRequest, Task},
        },
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, PartialEq, Eq)]
struct ParentPin {
    fingerprint: String,
    revision: u64,
    epoch: Option<u64>,
}
impl ParentPin {
    fn capture(handle: Handle) -> Option<Self> {
        let epoch = untrack(move || handle.controller.workspace_epoch());
        handle
            .controller
            .entries
            .try_with_untracked(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == handle.id)
                    .and_then(|entry| {
                        Some(Self {
                            fingerprint: entry.data.fingerprint().ok()?,
                            revision: entry.revision,
                            epoch,
                        })
                    })
            })
            .flatten()
    }
    fn matches(&self, handle: Handle) -> bool {
        Self::capture(handle).as_ref() == Some(self)
            && !untrack(move || handle.controller.workspace_busy())
    }
}
async fn request(request: StageRequest, alive: Arc<AtomicBool>) -> Result<Report, String> {
    let response = crate::platform::analysis::analyze_cancellable(
        Request {
            id: 0,
            revision: request.revision()?,
            job: AnalysisJob::WorkflowMethodStage {
                request: request.clone(),
            },
        },
        alive,
    )
    .await?;
    match response.result {
        AnalysisResult::WorkflowMethodStage(report) => {
            report.validate_for(&request)?;
            Ok(report)
        }
        AnalysisResult::Error(error) => Err(error),
        _ => Err("Unexpected stage response.".into()),
    }
}

#[derive(Clone)]
struct Prepared {
    parent: Workflow,
    draft: Draft,
    pin: ParentPin,
    serial: u64,
}

#[component]
pub(super) fn StageEditor(handle: Handle) -> impl IntoView {
    let selected = RwSignal::new(Vec::<Source>::new());
    let prepared = RwSignal::new(None::<Prepared>);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let alive = Arc::new(AtomicBool::new(true));
    let owner = StoredValue::new(alive.clone());
    let serial = StoredValue::new(0u64);
    on_cleanup(move || {
        alive.store(false, Ordering::Relaxed);
        if let Some(task) = task.get_value() {
            task.store(false, Ordering::Relaxed);
        }
    });
    let identity = Memo::new(move |_| {
        let epoch = handle.controller.workspace_epoch();
        handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| {
                    (
                        entry.revision,
                        entry.data.fingerprint(),
                        epoch,
                        crate::library::library_client::analysis_connection(),
                    )
                })
        })
    });
    Effect::new(move |_| {
        let _ = identity.get();
        if let Some(task) = task.get_value() {
            task.store(false, Ordering::Relaxed);
        }
        busy.set(false);
        prepared.set(None);
        selected.set(vec![]);
    });
    let toggle = move |source: Source, checked: bool| {
        selected.update(|sources| {
            if checked && !sources.contains(&source) {
                sources.push(source);
            } else if !checked {
                sources.retain(|entry| entry != &source);
            }
        })
    };
    let prepare = move |_| {
        let Some(pin) = ParentPin::capture(handle) else {
            return;
        };
        let parent = handle.data();
        let sources = selected.get_untracked();
        if sources.is_empty() {
            return;
        }
        if let Some(old) = task.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        let active = Arc::new(AtomicBool::new(true));
        task.set_value(Some(active.clone()));
        let lifetime = owner.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = request(
                StageRequest {
                    parent: parent.clone(),
                    task: Task::Prepare { sources },
                },
                active.clone(),
            )
            .await;
            if !lifetime.load(Ordering::Relaxed) || !active.load(Ordering::Relaxed) {
                return;
            }
            busy.set(false);
            if !pin.matches(handle)
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            match result {
                Ok(Report {
                    outcome: Outcome::Prepared(draft),
                    ..
                }) => {
                    let next = serial.get_value().wrapping_add(1);
                    serial.set_value(next);
                    prepared.set(Some(Prepared {
                        parent,
                        draft,
                        pin,
                        serial: next,
                    }));
                }
                Ok(_) => error.set("Unexpected stage response.".into()),
                Err(message) => error.set(message),
            }
        });
    };
    view! {<details class="wf-stage-editor"><summary>"Add stage"</summary>
        <fieldset disabled=move ||busy.get()><legend>"Inputs"</legend>
            <For each=move ||handle.with(|workflow|workflow.plan.inputs.iter().map(|input|(input.id.clone(),input.molecule.name.clone())).collect::<Vec<_>>()) key=|input|input.0.clone() children=move |(id,name)| {
                let source=StoredValue::new(Source::Input(id));
                view! {<label><input type="checkbox" prop:checked=move ||selected.with(|sources|sources.contains(&source.get_value()))
                    on:change=move |event|toggle(source.get_value(),event_target_checked(&event))/>{name}</label>}
            }/>
            <For each=move ||0..handle.with(|workflow|workflow.plan.steps.len()) key=|index|*index children=move |index|view! {
                <label><input type="checkbox" prop:checked=move ||selected.with(|sources|sources.contains(&Source::Step(index)))
                    on:change=move |event|toggle(Source::Step(index),event_target_checked(&event))/>
                    {move ||handle.with(|workflow|workflow.plan.steps.get(index).map(|operation|format!("Step {} · {}{}",index+1,operation.label(),if matches!(operation,Operation::Topo{..}|Operation::CheckedTopo{..}|Operation::Overlap{..}|Operation::ProfiledOverlap{..}|Operation::RecombineReference{..}){" · reference"}else{""})).unwrap_or_default())}
                </label>
            }/>
        </fieldset>
        <button class="button secondary" on:click=prepare disabled=move ||busy.get() || selected.get().is_empty() || handle.controller.workspace_busy()
            ||handle.with(|workflow|workflow.plan.steps.iter().any(|operation|matches!(operation,Operation::CheckedTopo{..})))>
            {move ||if busy.get(){"Preparing…"}else{"Configure stage"}}
        </button>
        <Show when=move ||!error.get().is_empty()><p class="error">{error}</p></Show>
        <For each=move ||prepared.with(|value|value.iter().map(|value|value.serial).collect::<Vec<_>>())
            key=|serial|*serial children=move |_| {
                let value=prepared.get_untracked().expect("Prepared stage");
                view! {<StageDraftView parent_handle=handle prepared=value on_done=Callback::new(move |()|prepared.set(None))/>}
            }/>
    </details>}
}

#[component]
fn StageDraftView(
    parent_handle: Handle,
    prepared: Prepared,
    on_done: Callback<()>,
) -> impl IntoView {
    let controller = Controller::new(RwSignal::new(
        crate::workspace::document_tabs_model::Tabs::default(),
    ));
    controller.configure_stage(prepared.parent.clone(), prepared.draft.bindings.clone());
    let id = match controller.insert(
        prepared.draft.workflow.clone(),
        super::view::ImportDisposition::Open,
    ) {
        Ok(id) => id,
        Err(message) => return view! {<p class="error">{message}</p>}.into_any(),
    };
    let handle = Handle { controller, id };
    let context = StoredValue::new(prepared);
    let error = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let projection = RwSignal::new(false);
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let alive = Arc::new(AtomicBool::new(true));
    let owner = StoredValue::new(alive.clone());
    on_cleanup(move || {
        alive.store(false, Ordering::Relaxed);
        if let Some(task) = task.get_value() {
            task.store(false, Ordering::Relaxed);
        }
    });
    let schedule = StoredValue::new(None::<i32>);
    let identity = Memo::new(move |_| {
        (
            controller.entries.with(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == id)
                    .map(|entry| entry.revision)
            }),
            crate::library::library_client::analysis_connection(),
        )
    });
    Effect::new(move |_| {
        let (_, connection) = identity.get();
        if let Some(timer) = schedule.get_value() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(timer);
            }
        }
        if !connection.1 {
            return;
        }
        if handle.with(|workflow| {
            workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.method.as_ref())
                .is_none()
        }) {
            return;
        }
        if let Some(window) = web_sys::window() {
            let callback = wasm_bindgen::closure::Closure::once_into_js(move || handle.check());
            if let Ok(timer) = window.set_timeout_with_callback_and_timeout_and_arguments_0(
                callback.unchecked_ref(),
                250,
            ) {
                schedule.set_value(Some(timer));
            }
        }
    });
    on_cleanup(move || {
        if let Some(timer) = schedule.get_value() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(timer);
            }
        }
    });
    let append = move |_| {
        let context = context.get_value();
        if !context.pin.matches(parent_handle) {
            error.set("Workflow changed. Configure the stage again.".into());
            return;
        }
        let workflow = handle.data();
        let stage_fingerprint = match workflow.fingerprint() {
            Ok(value) => value,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        let bindings = context
            .draft
            .bindings
            .iter()
            .filter(|binding| {
                workflow
                    .plan
                    .inputs
                    .iter()
                    .any(|input| input.id == binding.component)
            })
            .cloned()
            .collect();
        let draft = Draft { workflow, bindings };
        let source = StageRequest {
            parent: context.parent,
            task: Task::Append {
                draft,
                topo_projection: projection.get_untracked(),
            },
        };
        let active = Arc::new(AtomicBool::new(true));
        if let Some(old) = task.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        task.set_value(Some(active.clone()));
        let lifetime = owner.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = request(source, active.clone()).await;
            if !lifetime.load(Ordering::Relaxed) || !active.load(Ordering::Relaxed) {
                return;
            }
            busy.set(false);
            if !context.pin.matches(parent_handle)
                || untrack(crate::library::library_client::analysis_connection) != connection
                || handle.with(|workflow| workflow.fingerprint().ok()).as_ref()
                    != Some(&stage_fingerprint)
            {
                error.set("Workflow changed. Configure the stage again.".into());
                return;
            }
            let result = result.and_then(|report| match report.outcome {
                Outcome::Appended {
                    workflow,
                    assessment,
                } => {
                    parent_handle.edit(|current| {
                        if current.fingerprint()? != context.pin.fingerprint {
                            return Err("Workflow changed.".into());
                        }
                        *current = workflow;
                        Ok(())
                    })?;
                    parent_handle.controller.entries.update(|entries| {
                        if let Some(entry) = entries
                            .iter_mut()
                            .find(|entry| entry.id == parent_handle.id)
                        {
                            entry.assessment = Some(assessment);
                        }
                    });
                    Ok(())
                }
                _ => Err("Unexpected stage response.".into()),
            });
            match result {
                Ok(()) => on_done.run(()),
                Err(message) => error.set(message),
            }
        });
    };
    view! {<section class="wf-stage-draft">
        <h3>"Configure stage"</h3>
        <For each={move ||handle.with(|workflow|workflow.components.iter().map(|component|component.id.clone()).collect::<Vec<_>>())} key=|id|id.clone() children=move |id|view! {<StageRange handle id/>}/>
        <DesignView handle/>
        <Show when=move ||matches!(handle.with(|workflow|workflow.builder.clone()).and_then(|builder|builder.method),Some(BuilderMethod::Topo(_)))>
            <label><input type="checkbox" prop:checked=move ||projection.get() on:change=move |event|projection.set(event_target_checked(&event))/>
                "Append as TOPO projection"</label>
        </Show>
        <span>{move ||controller.entries.with(|entries|entries.iter().find(|entry|entry.id==id).map(|entry|if entry.running {"Checking stage…".into()} else {entry.assessment.as_ref().map(|assessment|assessment.label().to_string()).unwrap_or_default()})).unwrap_or_default()}</span>
        <button class="button secondary" disabled=move ||busy.get()||controller.entries.with(|entries|entries.iter().find(|entry|entry.id==id).is_none_or(|entry|entry.running||!super::protocol_model::ProtocolSource::is_ready(&entry.data,entry.assessment.as_ref())))
            ||matches!(handle.with(|workflow|workflow.builder.clone()).and_then(|builder|builder.method),Some(BuilderMethod::Topo(_)))&&!projection.get()
            on:click=append>{move ||if busy.get(){"Adding…"}else{"Add steps"}}</button>
        <button class="text-tool" disabled=move ||busy.get() on:click=move |_|on_done.run(())>"Cancel"</button>
        {move ||controller.entries.with(|entries|entries.iter().find(|entry|entry.id==id).map(|entry|entry.error.clone())).filter(|message|!message.is_empty()).map(|message|view! {<p class="error">{message}</p>})}
        <Show when=move ||!error.get().is_empty()><p class="error">{error}</p></Show>
    </section>}.into_any()
}

#[component]
fn StageRange(handle: Handle, id: String) -> impl IntoView {
    let id = StoredValue::new(id);
    let update = move |start: bool, text: String| {
        handle.apply(|workflow| {
            let value = text
                .parse::<usize>()
                .map_err(|_| "Enter a base position.")?;
            let component = workflow
                .components
                .iter_mut()
                .find(|component| component.id == id.get_value())
                .ok_or("Component unavailable.")?;
            if start {
                component.start = value.checked_sub(1).ok_or("Positions start at 1.")?;
            } else {
                component.end = value;
            }
            Ok(())
        })
    };
    view! {<div class="wf-controls"><strong>{move ||handle.with(|workflow|workflow.component(&id.get_value()).map(|component|component.label.clone()).unwrap_or_default())}</strong>
        <label>"From "<input type="number" min="1" prop:value=move ||handle.with(|workflow|workflow.component(&id.get_value()).map(|component|component.start+1).unwrap_or(1))
            on:change=move |event|update(true,event_target_value(&event))/></label>
        <label>"To "<input type="number" min="1" prop:value=move ||handle.with(|workflow|workflow.component(&id.get_value()).map(|component|component.end).unwrap_or(1))
            on:change=move |event|update(false,event_target_value(&event))/></label>
    </div>}
}

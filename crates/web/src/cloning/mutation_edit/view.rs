//! Independent target editing with automatic native inverse-PCR design.
use super::model::{TargetEdit, accept_design};
use crate::{
    platform::analysis::analyze_cancellable,
    viewer::sequence::{editing::SequenceEditor, selection::ViewerSelection},
    workflow::view::{Capture, Controller as Workflows, Handle},
    workspace::session::{WorkspaceSession, current_event_binding, document_bytes},
};
use collagene_core::{
    cloning::pcr::{mutagenesis, mutation_intent, primer_mapping},
    documents::{reference_edit::Operation, workspace::Workspace},
    material::lineage::EventBinding,
    planning::workflow::{BuilderMethod, Workflow},
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::{Alphabet, Molecule, Topology};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone)]
struct Seed {
    token: u64,
    epoch: u64,
    capture: Capture,
    head: EventBinding,
    target: Molecule,
    existing: Option<(Handle, u64)>,
}
#[derive(Clone, Copy)]
pub(crate) struct Controller {
    state: RwSignal<Option<Seed>>,
    next: StoredValue<u64>,
    session: WorkspaceSession,
    workflows: Workflows,
    snapshot: Callback<(), Result<Workspace, String>>,
}
impl Controller {
    pub fn new(
        session: WorkspaceSession,
        workflows: Workflows,
        snapshot: Callback<(), Result<Workspace, String>>,
    ) -> Self {
        let state = RwSignal::new(None);
        Effect::new(move |_| {
            let _ = session.workspace_epoch.get();
            state.set(None);
        });
        Self {
            state,
            next: StoredValue::new(1),
            session,
            workflows,
            snapshot,
        }
    }
    pub fn open(self, capture: Capture) -> Result<(), String> {
        let mut target = capture.molecule.clone();
        target.metadata.clear();
        target.name = format!("{} mutant", target.name);
        self.seed(capture, target, None)
    }
    pub fn edit(self, handle: Handle) -> Result<(), String> {
        let (workflow, target, revision) = handle.controller.entries.with_untracked(|entries| {
            let entry = entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .ok_or("Workflow is unavailable.")?;
            let target = entry
                .assessment
                .as_ref()
                .and_then(|assessment| assessment.protocol_target.clone())
                .ok_or("The design is still updating.")?;
            Ok::<_, String>((entry.data.clone(), target, entry.revision))
        })?;
        let Some(BuilderMethod::Mutagenesis(settings)) = workflow
            .builder
            .as_ref()
            .and_then(|builder| builder.method.as_ref())
        else {
            return Err("Choose a PCR mutagenesis design.".into());
        };
        let component = workflow.component(&settings.component)?;
        let source = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == settings.component)
            .ok_or("The template is unavailable.")?;
        self.seed(
            Capture {
                molecule: source.molecule.clone(),
                document: component.document.clone(),
                event: component.event.clone(),
                range: Some((
                    settings.options.edit_start.min(target.sequence.len()),
                    (settings.options.edit_start + settings.options.inserted.len())
                        .min(target.sequence.len()),
                )),
            },
            target,
            Some((handle, revision)),
        )
    }
    fn seed(
        self,
        capture: Capture,
        target: Molecule,
        existing: Option<(Handle, u64)>,
    ) -> Result<(), String> {
        if self.session.workspace_restoring.get_untracked() {
            return Err("Wait for the workspace to finish loading.".into());
        }
        if capture.molecule.sequence.alphabet() != Alphabet::Dna
            || capture.molecule.topology != Topology::Circular
        {
            return Err("Choose a circular DNA template.".into());
        }
        if capture.molecule.sequence.len() > 500_000 {
            return Err("This design supports templates up to 500,000 bases.".into());
        }
        let head = self.session.documents.with_untracked(|docs| {
            let doc = docs
                .iter()
                .find(|doc| doc.id == capture.document)
                .ok_or("The source document is unavailable.")?;
            if doc.molecule.sequence != capture.molecule.sequence
                || doc.molecule.topology != capture.molecule.topology
            {
                return Err(
                    "The source sequence changed. Open the intended template first.".into(),
                );
            }
            let original = doc
                .revision_molecule(&capture.event)
                .map_err(|error| error.to_string())?;
            if original.revision() != capture.molecule.revision() {
                return Err("The source event changed.".into());
            }
            Ok::<_, String>(current_event_binding(doc))
        })?;
        let token = self.next.get_value();
        self.next.set_value(
            token
                .checked_add(1)
                .ok_or("Editor identity limit reached.")?,
        );
        self.state.set(Some(Seed {
            token,
            epoch: self.session.workspace_epoch.get_untracked(),
            capture,
            head,
            target,
            existing,
        }));
        Ok(())
    }
    fn guard(self, seed: &Seed) -> Result<(), String> {
        if self.session.workspace_restoring.get_untracked()
            || self.session.workspace_epoch.get_untracked() != seed.epoch
            || self
                .state
                .with_untracked(|state| state.as_ref().map(|seed| seed.token))
                != Some(seed.token)
        {
            return Err("The editing session changed.".into());
        }
        if !self.session.documents.with_untracked(|docs| {
            docs.iter()
                .any(|doc| current_event_binding(doc) == seed.head)
        }) {
            return Err("The source changed. Reopen the mutation editor.".into());
        }
        if let Some((handle, revision)) = seed.existing {
            if !handle.controller.entries.with_untracked(|entries| {
                entries
                    .iter()
                    .any(|entry| entry.id == handle.id && entry.revision == revision)
            }) {
                return Err("The workflow changed. Reopen the mutation editor.".into());
            }
        }
        Ok(())
    }
    fn publish(
        self,
        seed: &Seed,
        workflow: Workflow,
        report: &mutagenesis::InversePcrDesign,
    ) -> Result<(), String> {
        self.guard(seed)?;
        let features = primer_mapping::inverse_features(&seed.capture.molecule, report)
            .map_err(|error| error.to_string())?;
        let mut staged = self
            .session
            .documents
            .with_untracked(|docs| {
                docs.iter()
                    .find(|doc| current_event_binding(doc) == seed.head)
                    .cloned()
            })
            .ok_or("The source changed.")?;
        staged
            .commit_receipt(
                features
                    .into_iter()
                    .map(|feature| Operation::SetFeature {
                        index: None,
                        feature,
                    })
                    .collect(),
                "Designed PCR mutagenesis primers",
            )
            .map_err(|error| error.to_string())?;
        let bytes = self
            .session
            .documents
            .with_untracked(|docs| {
                docs.iter()
                    .filter(|doc| doc.id != staged.id)
                    .try_fold(document_bytes(&staged.molecule), |sum, doc| {
                        sum.checked_add(document_bytes(&doc.molecule))
                    })
            })
            .ok_or("The workspace is too large.")?;
        if bytes > crate::workspace::session::MAX_WORKSPACE_BYTES {
            return Err("The primer annotations exceed the workspace size limit.".into());
        }
        self.guard(seed)?;
        batch(|| {
            // Publish the fallible workflow admission first. Every remaining
            // operation is a synchronous installation of already staged state.
            if let Some((handle, _)) = seed.existing {
                handle.edit(|current| {
                    *current = workflow;
                    Ok(())
                })?;
            } else {
                self.workflows
                    .insert(workflow, crate::workflow::view::ImportDisposition::Open)?;
            }
            self.session.documents.update(|docs| {
                if let Some(doc) = docs.iter_mut().find(|doc| doc.id == staged.id) {
                    *doc = staged;
                }
            });
            self.state.set(None);
            Ok(())
        })
    }
}

type Identity = (
    (u64, bool),
    u64,
    Option<EventBinding>,
    Result<TargetEdit, String>,
    bool,
);
#[derive(Clone)]
struct Preview {
    key: Identity,
    workflow: Workflow,
    report: mutagenesis::InversePcrDesign,
}
#[derive(Default)]
struct Task {
    timer: Option<(i32, Closure<dyn FnMut()>)>,
    alive: Option<Arc<AtomicBool>>,
}
impl Task {
    fn cancel(&mut self) {
        if let Some(alive) = self.alive.take() {
            alive.store(false, Ordering::Relaxed);
        }
        if let Some((id, _)) = self.timer.take() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(id);
            }
        }
    }
}

#[component]
pub(crate) fn MutationEditor(controller: Controller) -> impl IntoView {
    view! {
        <For
            each={move || controller.state.get().into_iter().collect::<Vec<_>>()}
            key={|seed| seed.token}
            children={move |seed| view! { <Editor controller seed/> }}
        />
    }
}

#[component]
fn Editor(controller: Controller, seed: Seed) -> impl IntoView {
    let seed = StoredValue::new(seed);
    let draft = WorkspaceSession::new(seed.get_value().target);
    draft.workspace_restoring.set(false);
    let name = RwSignal::new(
        draft
            .documents
            .with_untracked(|docs| docs[0].molecule.name.clone()),
    );
    let molecule = Memo::new(move |_| draft.documents.with(|docs| docs[0].molecule.clone()));
    let selection = RwSignal::new(seed.get_value().capture.range);
    let selected_feature = RwSignal::new(None);
    let search_regions = RwSignal::new(None);
    let has_open_document = Memo::new(|_| true);
    let editor = SequenceEditor::new(
        draft,
        ViewerSelection {
            selection,
            selected_feature,
            search_regions,
            molecule,
            has_open_document,
        },
    );
    Effect::new(move |_| {
        use crate::viewer::sequence::sequence_edit_transition::{Decision, SourcePin};
        let pin = draft.documents.with(|docs| {
            docs.first()
                .map(|doc| SourcePin::of(draft.workspace_epoch.get(), doc))
        });
        let mut decision = Decision::Unchanged;
        editor
            .sequence_transitions
            .update_value(|tracker| decision = tracker.observe(pin));
        if decision == Decision::Clear {
            selected_feature.set(None);
            selection.set(None);
            search_regions.set(None);
        }
    });
    let message = RwSignal::new(String::new());
    let prepared = RwSignal::new(None::<Workflow>);
    let preview = RwSignal::new(None::<Preview>);
    let error = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let task = StoredValue::new_local(Task::default());
    let capture_alive = Arc::new(AtomicBool::new(true));
    let cleanup = capture_alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        task.update_value(Task::cancel);
    });
    let connection = crate::library::library_client::analysis_connection;
    let capture_connection = untrack(connection);
    let mut captured = Workflow::new("PCR mutagenesis".into());
    let capture = seed.get_value().capture;
    let initialization = captured
        .capture(
            &capture.molecule,
            capture.document,
            capture.event,
            None,
            false,
        )
        .and_then(|()| controller.snapshot.run(()));
    match initialization {
        Err(message) => error.set(message),
        Ok(frame) => spawn_local(async move {
            let result = crate::library::library_documents::prepare_workflow(frame, captured).await;
            if !capture_alive.load(Ordering::Relaxed)
                || controller.guard(&seed.get_value()).is_err()
                || untrack(connection) != capture_connection
            {
                return;
            }
            match result {
                Ok(workflow) => prepared.set(Some(workflow)),
                Err(message) => error.set(message),
            }
        }),
    }
    let key: Memo<Identity> = Memo::new(move |_| {
        let connection = connection();
        let edit = TargetEdit::between(
            &seed.get_value().capture.molecule,
            &molecule.get(),
            name.get(),
        );
        let has_preparation = prepared.with(|value| value.is_some());
        let epoch = controller.session.workspace_epoch.get();
        let head = controller.session.documents.with(|docs| {
            docs.iter()
                .find(|doc| doc.id == seed.get_value().head.document_id)
                .map(current_event_binding)
        });
        (connection, epoch, head, edit, has_preparation)
    });
    Effect::new(move |_| {
        let expected = key.get();
        task.update_value(Task::cancel);
        preview.set(None);
        busy.set(false);
        let edit = match expected.3.as_ref() {
            Ok(edit) => edit.clone(),
            Err(message) => {
                error.set(message.clone());
                return;
            }
        };
        if !expected.0.1 {
            error.set("Connecting to the lab…".into());
            return;
        }
        if let Err(message) = controller.guard(&seed.get_value()) {
            error.set(message);
            return;
        }
        let Some(captured) = prepared.get_untracked() else {
            return;
        };
        let workflow = match edit.configure(captured) {
            Ok(workflow) => workflow,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        let source = seed.get_value().capture.molecule;
        let target = molecule.get_untracked();
        let origin = workflow.components[0].material_origin.clone();
        let alive = Arc::new(AtomicBool::new(true));
        task.update_value(|task| task.alive = Some(alive.clone()));
        busy.set(true);
        error.set(String::new());
        let request_key = expected.clone();
        let callback = Closure::<dyn FnMut()>::new(move || {
            if !alive.load(Ordering::Relaxed) || key.get_untracked() != expected {
                return;
            }
            let alive = alive.clone();
            let source = source.clone();
            let target = target.clone();
            let edit = edit.clone();
            let workflow = workflow.clone();
            let origin = origin.clone();
            let expected = expected.clone();
            let request_key = request_key.clone();
            spawn_local(async move {
                let result = async {
                    let request = edit.request();
                    let revision = mutation_intent::intent_revision(&source, &request)
                        .map_err(|error| error.to_string())?;
                    let reply = analyze_cancellable(
                        Request {
                            id: 0,
                            revision: revision.clone(),
                            job: AnalysisJob::BuildMutationIntent {
                                molecule: source.clone(),
                                request,
                            },
                        },
                        alive.clone(),
                    )
                    .await?;
                    if !alive.load(Ordering::Relaxed) || key.get_untracked() != expected {
                        return Err("Design changed.".into());
                    }
                    let intent = match reply.result {
                        AnalysisResult::MutationIntent(intent) => intent,
                        AnalysisResult::Error(error) => return Err(error),
                        _ => return Err("Unexpected edited sequence result.".into()),
                    };
                    intent
                        .validate_binding(&revision)
                        .map_err(|error| error.to_string())?;
                    if intent.source_revision != source.revision()
                        || intent.target.sequence != target.sequence
                    {
                        return Err(
                            "The edited sequence differs from the intended mutation.".into()
                        );
                    }
                    let options = edit.options();
                    let revision = mutagenesis::inverse_pcr_revision(
                        &source,
                        &intent.target,
                        origin.as_ref(),
                        &options,
                    )
                    .map_err(|error| error.to_string())?;
                    let target_revision = intent.target.revision();
                    let reply = analyze_cancellable(
                        Request {
                            id: 0,
                            revision: revision.clone(),
                            job: AnalysisJob::InversePcr {
                                molecule: source.clone(),
                                target: intent.target,
                                origin,
                                options,
                            },
                        },
                        alive.clone(),
                    )
                    .await?;
                    let report = match reply.result {
                        AnalysisResult::InversePcr(report) => report,
                        AnalysisResult::Error(error) => return Err(error),
                        _ => return Err("Unexpected PCR design result.".into()),
                    };
                    accept_design(&report, &revision, &source.revision(), &target_revision)?;
                    primer_mapping::inverse_features(&source, &report)
                        .map_err(|error| error.to_string())?;
                    Ok::<_, String>(Preview {
                        key: request_key,
                        workflow,
                        report,
                    })
                }
                .await;
                if !alive.load(Ordering::Relaxed) || key.get_untracked() != expected {
                    return;
                }
                busy.set(false);
                match result {
                    Ok(value) => preview.set(Some(value)),
                    Err(message) => error.set(message),
                }
            });
        });
        if let Some(window) = web_sys::window() {
            match window.set_timeout_with_callback_and_timeout_and_arguments_0(
                callback.as_ref().unchecked_ref(),
                350,
            ) {
                Ok(id) => task.update_value(|task| task.timer = Some((id, callback))),
                Err(_) => {
                    busy.set(false);
                    error.set("Could not update the PCR design.".into());
                }
            }
        }
    });
    let current_preview = move || preview.get().filter(|preview| preview.key == key.get());
    let publish = move |_| {
        let Some(preview) = current_preview() else {
            return;
        };
        if let Err(message) =
            controller.publish(&seed.get_value(), preview.workflow, &preview.report)
        {
            error.set(message);
        }
    };
    let surface = NodeRef::<leptos::html::Div>::new();
    Effect::new(move |_| {
        if let Some(surface) = surface.get() {
            if let Some(canvas) = surface
                .query_selector("canvas.sequence-canvas")
                .ok()
                .flatten()
                .and_then(|element| element.dyn_into::<web_sys::HtmlElement>().ok())
            {
                let _ = canvas.focus();
            }
        }
    });
    let initial = seed.get_value();
    view! {
        <div class="mutation-editor-shade" node_ref=surface on:keydown=move |event:web_sys::KeyboardEvent|{if event.key()=="Escape"{event.prevent_default();event.stop_propagation();controller.state.set(None);}}>
            <section class="mutation-editor" role="dialog" aria-modal="true" aria-label="PCR mutagenesis">
                <header><h2>"PCR mutagenesis"</h2><span>{format!("Template: {}",initial.capture.molecule.name)}</span><button class="text-tool" aria-label="Close mutation editor" on:click=move |_|controller.state.set(None)>"×"</button></header>
                <div class="mutation-editor-toolbar"><input aria-label="Mutant name" maxlength="256" prop:value=name on:input=move |event|name.set(event_target_value(&event))/>
                    <button class="icon-button" title="Undo edit" on:click=move |_|{if let Err(message)=editor.sequence_on_history.run(false){error.set(message);}}>"↶"</button>
                    <button class="icon-button" title="Redo edit" on:click=move |_|{if let Err(message)=editor.sequence_on_history.run(true){error.set(message);}}>"↷"</button>
                    <button class="button primary" disabled=move ||current_preview().is_none() on:click=publish>{if initial.existing.is_some(){"Update workflow"}else{"Create cloning workflow"}}</button>
                </div>
                <div class="mutation-editor-sequence"><crate::viewer::sequence::sequence_view::SequenceView molecule selection selected_feature highlighted_spans=Memo::new(move |_|selection.get().into_iter().collect()) search_regions
                    on_show_features=Callback::new(|_|{}) identity=Memo::new(move |_|format!("mutation-draft-{}",seed.get_value().token)) locked=Memo::new(|_|false)
                    on_edit=editor.sequence_on_edit on_history=editor.sequence_on_history on_message=Callback::new(move |value|message.set(value))
                    restriction_sites=Memo::new(|_|None) restriction_visible=RwSignal::new(false) on_show_restrictions=Callback::new(|_|{}) shared_restrictions=false/>
                </div>
                <footer><Show when=move ||busy.get()><span role="status">"Updating primers…"</span></Show>
                    <Show when=move ||!error.get().is_empty()><span class="error">{error}</span></Show>
                    <Show when=move ||!message.get().is_empty()><span>{message}</span></Show>
                    {move ||current_preview().map(|preview|view!{<div class="mutation-editor-primers">{[preview.report.forward,preview.report.reverse].into_iter().map(|primer|view!{<div><strong>{primer.name.clone()}</strong><code>{primer.ordered_sequence()}</code></div>}).collect_view()}</div>})}
                </footer>
            </section>
        </div>
    }
}

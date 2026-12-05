//! Shared folders live beside local documents. Capturing/importing native history
//! is delegated to App; this view never reconstructs DNA from display metadata.
use crate::library::library_bindings::Binding;
use crate::library::library_bindings::Bindings;
use crate::library::library_bindings::Remote;
use crate::library::library_client::Client;
use collagene_library_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, future::Future, pin::Pin, rc::Rc};
use wasm_bindgen_futures::{JsFuture, spawn_local};

pub type LocalResult<T> = Pin<Box<dyn Future<Output = Result<T, String>>>>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LocalDocument {
    pub id: String,
    pub name: String,
    pub revision: wire::Digest,
    pub head_event: Option<String>,
    pub workspace_epoch: u64,
}
pub struct Captured {
    pub local: LocalDocument,
    pub payload: wire::Payload,
}
pub struct Opened {
    pub document: wire::Document,
    pub revision: wire::RevisionSummary,
    pub payload: wire::Payload,
    pub remote: Remote,
    /// App must check immediately before committing an asynchronous import.
    pub guard: OpenGuard,
}

#[derive(Clone)]
pub struct OpenGuard {
    life: Rc<Cell<u64>>,
    sequence: u64,
    private_local: bool,
}
impl OpenGuard {
    pub(crate) fn local(life: Rc<Cell<u64>>, sequence: u64) -> Self {
        Self {
            life,
            sequence,
            private_local: true,
        }
    }
    pub fn is_private_local(&self) -> bool {
        self.private_local
    }
    pub fn is_current(&self) -> bool {
        self.life.get() == self.sequence
    }
}

#[derive(Clone, Default)]
struct Navigation {
    path: Vec<wire::Folder>,
    query: String,
    offset: u32,
    generation: Option<u64>,
    completion: Option<String>,
}
impl Navigation {
    fn parent(&self) -> Option<wire::FolderId> {
        self.path.last().map(|folder| folder.id.clone())
    }
    fn request(&self) -> Result<wire::Request, String> {
        let page = wire::PageRequest {
            offset: self.offset,
            limit: 100,
            expected_catalog_generation: self.generation,
        };
        if self.query.trim().is_empty() {
            Ok(wire::Request::Browse {
                parent: self.parent(),
                page,
            })
        } else {
            Ok(wire::Request::Search {
                query: wire::Text::new(self.query.trim()).map_err(|error| error.to_string())?,
                scope: wire::SearchScope::AllFolders,
                page,
            })
        }
    }
    fn refresh(&self, message: String) -> Self {
        Self {
            offset: 0,
            generation: None,
            completion: Some(message),
            ..self.clone()
        }
    }
}

#[derive(Clone)]
enum Command {
    Browse(Navigation),
    Request(wire::Request, String),
    Open(wire::Document, Option<wire::RevisionId>),
    Component(wire::Document, Option<u64>),
    Publish(crate::library::library_documents::CaptureRequest),
}
#[derive(Clone)]
struct PendingPublication {
    capture: crate::library::library_documents::CaptureReview,
    context: wire::LabContext,
    parent: Option<wire::FolderId>,
    sequence: u64,
    session_epoch: u64,
}

#[derive(Clone)]
struct HistoryPage {
    document: wire::Document,
    revisions: Vec<wire::RevisionSummary>,
    offset: u32,
    generation: u64,
    next_offset: Option<u32>,
}

#[derive(Clone)]
enum NameEditor {
    Folder,
    Rename(wire::Entry),
}

pub fn enabled() -> bool {
    if crate::platform::desktop_rpc::is_desktop() {
        return true;
    }
    web_sys::window()
        .and_then(|window| window.document())
        .and_then(|document| {
            document
                .query_selector("meta[name='collagene-library'][content='enabled']")
                .ok()
                .flatten()
        })
        .is_some()
}

#[component]
pub fn LibraryPane(
    client: Client,
    current: Memo<Option<LocalDocument>>,
    bindings: Memo<Bindings>,
    capture: Callback<
        crate::library::library_documents::CaptureRequest,
        LocalResult<crate::library::library_documents::CaptureOutcome>,
    >,
    on_open: Callback<Opened, LocalResult<LocalDocument>>,
    on_component: Callback<(Option<u64>, String), LocalResult<()>>,
    on_binding: Callback<(u64, Binding), Result<(), String>>,
    locked: Memo<bool>,
    #[prop(optional)] refresh: Option<RwSignal<u64>>,
    #[prop(optional)] on_folder: Option<Callback<Option<wire::FolderId>>>,
) -> impl IntoView {
    let transfer = expect_context::<crate::workspace::component_transfer::Transfer>();
    let local = client.is_local();
    let native_local = local && crate::platform::desktop_rpc::is_desktop();
    let initial_context = client.context();
    let server_key = client.remote_key();
    let session = StoredValue::new_local(client);
    let life = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let busy = RwSignal::new(false);
    let connected = RwSignal::new(initial_context);
    let status = RwSignal::new(String::new());
    let copy_mcp = Callback::new(move |document: wire::Document| {
        if !native_local {
            return;
        }
        let Some(window) = web_sys::window() else {
            status.set("System clipboard is unavailable.".into());
            return;
        };
        if !window.is_secure_context() {
            status.set("System clipboard access requires a secure application window.".into());
            return;
        }
        let clipboard = window.navigator().clipboard();
        if clipboard.is_undefined() || clipboard.is_null() {
            status.set("System clipboard is unavailable in this application window.".into());
            return;
        }
        let reference = format!("{}@{}", document.id.as_str(), document.head.id.as_str());
        // As in ClipboardActions, start clipboard access synchronously in the
        // actual click gesture, then await its result without retaining DNA.
        let promise = clipboard.write_text(&reference);
        let life = life.get_value();
        let epoch = life.get();
        spawn_local(async move {
            let result = JsFuture::from(promise).await;
            if life.get() != epoch {
                return;
            }
            status.set(if result.is_ok() {
                "MCP reference copied.".into()
            } else {
                "System clipboard access failed; the MCP reference was not copied.".into()
            });
        });
    });
    let navigation = RwSignal::new(Navigation::default());
    let entries = RwSignal::new(Vec::<wire::Entry>::new());
    let tree = RwSignal::new(super::library_tree::FolderTree::default());
    let next_offset = RwSignal::new(None::<u32>);
    let search = RwSignal::new(String::new());
    Effect::new(move |_| {
        if local {
            if let Some(callback) = on_folder {
                callback.run(navigation.with(Navigation::parent));
            }
        }
    });
    let editor = RwSignal::new(None::<NameEditor>);
    let name = RwSignal::new(String::new());
    let moving = RwSignal::new(None::<wire::Entry>);
    let history = RwSignal::new(None::<HistoryPage>);
    let publication = RwSignal::new(None::<PendingPublication>);
    let publication_choices =
        RwSignal::new(collagene_library_sharing::sbol_subset::PublicationChoices::new());
    let sequence_requirements = RwSignal::new(
        None::<(
            LocalDocument,
            Vec<collagene_library_sharing::sbol_subset::ChoiceRequirement>,
        )>,
    );
    let runner = StoredValue::new_local(None::<Callback<Command>>);
    let origin = StoredValue::new(server_key);
    on_cleanup(move || {
        life.with_value(|life| life.set(life.get().wrapping_add(1)));
        if local {
            session.with_value(|session| session.disconnect());
        }
    });
    let remote = Memo::new(move |_| {
        connected.get().map(|context| Remote {
            server: origin.get_value(),
            lab: context.lab_id,
        })
    });
    let current_binding = Memo::new(move |_| {
        let remote = remote.get()?;
        let local = current.get()?;
        bindings.with(|bindings| bindings.get(&remote, &local.id).cloned())
    });
    Effect::new(move |_| {
        if let Some(binding) = current_binding.get() {
            tree.update(|tree| tree.reveal_document(&binding.remote_document));
        }
    });
    let send = Callback::new(move |command: Command| {
        if busy.get_untracked() || locked.get_untracked() {
            return;
        }
        let client = session.get_value();
        if let Command::Publish(request) = &command {
            if request.approved.is_some() {
                let valid = publication.with_untracked(|pending| {
                    pending.as_ref().is_some_and(|pending| {
                        current.get_untracked().as_ref() == Some(&pending.capture.local)
                            && client.context().as_ref() == Some(&pending.context)
                            && client.publication_epoch() == pending.session_epoch
                            && life.with_value(|life| life.get()) == pending.sequence
                            && navigation.with_untracked(Navigation::parent) == pending.parent
                    })
                });
                if !valid {
                    publication.set(None);
                    status.set("Publication source or library destination changed; review it again. Nothing was sent.".into());
                    return;
                }
            }
        }
        publication.set(None);
        sequence_requirements.set(None);
        let context_before = client.context();
        let session_epoch_before = client.publication_epoch();
        let life = life.get_value();
        let sequence = life.get().wrapping_add(1);
        life.set(sequence);
        busy.set(true);
        status.set(
            match &command {
                Command::Publish(_) => "Preparing document…",
                Command::Open(..) | Command::Component(..) => "Opening library revision…",
                _ => "Loading library…",
            }
            .into(),
        );
        let nav = navigation.get_untracked();
        spawn_local(async move {
            let result = async {
                let mut captured = None;
                let request = match &command {
                    Command::Browse(target) => target.request()?,
                    Command::Request(request, _) => request.clone(),
                    Command::Open(document, revision) => wire::Request::OpenDocument {
                        id: document.id.clone(),
                        revision: revision.clone(),
                    },
                    Command::Component(document, _) => wire::Request::OpenDocument {
                        id: document.id.clone(),
                        revision: Some(document.head.id.clone()),
                    },
                    Command::Publish(request) => {
                        let outcome = capture.run(request.clone()).await?;
                        if client.context() != context_before || client.publication_epoch() != session_epoch_before {
                            return Err("Library login changed while preparing publication. Nothing was sent.".into());
                        }
                        if life.get() != sequence {
                            return Err("Library session changed.".into());
                        }
                        let value = match outcome {
                            crate::library::library_documents::CaptureOutcome::Ready(value) => value,
                            crate::library::library_documents::CaptureOutcome::ChoicesRequired { local, requirements } => {
                                if current.get_untracked().as_ref() != Some(&local) {
                                    return Err("Plasmid changed while inspecting SBOL choices. Nothing was sent.".into());
                                }
                                publication_choices.update(|choices| {
                                    for requirement in &requirements {
                                        choices.entry(requirement.original_hash.clone()).or_default()
                                            .entry(requirement.component_iri.clone()).or_default()
                                            .extend(requirement.required_sequences.iter().cloned());
                                    }
                                });
                                sequence_requirements.set(Some((local, requirements)));
                                status.set("Choose which imported sequences to share.".into());
                                return Ok(());
                            }
                            crate::library::library_documents::CaptureOutcome::ReviewRequired(review) => {
                                if current.get_untracked().as_ref() != Some(&review.local) {
                                    return Err("Plasmid changed while preparing documentary review. Nothing was sent.".into());
                                }
                                let context = client.context().ok_or("Connect to the library before reviewing publication.")?;
                                publication.set(Some(PendingPublication { capture: review, context, parent: nav.parent(), sequence, session_epoch: session_epoch_before }));
                                status.set("Review the imported records before saving.".into());
                                return Ok(());
                            }
                        };
                        value.payload.validate().map_err(|e| e.to_string())?;
                        match value.payload.kind {
                            wire::PayloadKind::CloningWorkflow => {
                                if value.payload.archive_hash != value.local.revision
                                    || value.local.head_event.is_some() {
                                    return Err("Captured workflow changed before saving.".into());
                                }
                            }
                            wire::PayloadKind::WorkspaceArchive => {
                                let selected = value.payload.selection.as_ref()
                                    .ok_or("The saved document needs its history.")?;
                                if value.payload.sharing != Some(if client.is_local() {
                                    wire::WorkspaceSharing::ExplicitWholeWorkspace
                                } else { wire::WorkspaceSharing::DocumentClosure })
                                    || selected.document_id.as_str() != value.local.id
                                    || selected.revision != value.local.revision
                                    || selected.head_event.as_ref().map(|id| id.as_str())
                                        != value.local.head_event.as_deref()
                                { return Err("Captured document changed before saving.".into()); }
                            }
                            wire::PayloadKind::NativeDocument => return Err("Save the document with its history.".into()),
                        }
                        let remote = remote
                            .get_untracked()
                            .ok_or("Connect to the lab library first.")?;
                        let binding = bindings.with_untracked(|bindings| {
                            bindings.get(&remote, &value.local.id).cloned()
                        });
                        let request = if let Some(binding) = binding {
                            wire::Request::SaveRevision {
                                id: binding.remote_document,
                                base_revision: binding.remote_revision,
                                payload: value.payload,
                            }
                        } else {
                            wire::Request::ImportDocument {
                                folder: nav.parent(),
                                name: wire::Text::new(&value.local.name)
                                    .map_err(|error| error.to_string())?,
                                payload: value.payload,
                            }
                        };
                        captured = Some(value.local);
                        request
                    }
                };
                let reply = client.request(request).await?;
                if life.get() != sequence {
                    return Err("Library session changed.".into());
                }
                connected.set(client.context());
                let success = match reply.outcome {
                    wire::Outcome::Success(success) => success,
                    wire::Outcome::Failure(failure) => {
                        return Err(format!(
                            "{}{}",
                            if failure.code == wire::ErrorCode::Conflict {
                                "Conflict: "
                            } else {
                                ""
                            },
                            failure.message.as_str()
                        ));
                    }
                };
                tree.update(|tree| tree.apply_mutation(&success));
                match success {
                    wire::Success::Browsed(page) | wire::Success::Searched(page) => {
                        let Command::Browse(mut target) = command else {
                            return Err("Unexpected library listing.".into());
                        };
                        if target.query.trim().is_empty() {
                            tree.try_update(|tree| tree.record(target.parent(), target.offset, &page))
                                .ok_or("Library closed.")??;
                            tree.update(|tree| {
                                tree.expand_path(&target.path);
                                if let Some(binding) = current_binding.get_untracked() {
                                    tree.reveal_document(&binding.remote_document);
                                }
                            });
                        }
                        target.generation = Some(page.catalog_generation);
                        let completion = target.completion.take();
                        navigation.set(target);
                        next_offset.set(page.next_offset);
                        entries.set(page.entries.iter().cloned().collect());
                        status.set(completion.unwrap_or_default());
                    }
                    wire::Success::Opened {
                        document,
                        revision,
                        payload,
                    } => {
                        let remote_revision = revision.id.clone();
                        let remote_document = document.id.clone();
                        let opened_remote =
                            remote.get_untracked().ok_or("Library session changed.")?;
                        let local = on_open
                            .run(Opened {
                                document,
                                revision,
                                payload,
                                remote: opened_remote,
                                guard: OpenGuard {
                                    life: life.clone(),
                                    sequence,
                                    private_local: client.is_local(),
                                },
                            })
                            .await?;
                        if life.get() != sequence {
                            return Err("Library session changed.".into());
                        }
                        let remote = remote.get_untracked().ok_or("Library session changed.")?;
                        let component_id = local.id.clone();
                        on_binding.run((
                            local.workspace_epoch,
                            Binding {
                                remote,
                                local_document: local.id,
                                local_revision: local.revision,
                                local_head_event: local.head_event,
                                remote_document,
                                remote_revision,
                            },
                        ))?;
                        if let Command::Component(_, destination) = command {
                            on_component.run((destination, component_id)).await?;
                            status.set(String::new());
                        } else {
                            status.set(format!("Opened {}.", local.name));
                        }
                    }
                    wire::Success::Imported(document) | wire::Success::Saved { document, .. } => {
                        let local =
                            captured.ok_or("Library save has no captured document receipt.")?;
                        let remote = remote.get_untracked().ok_or("Library session changed.")?;
                        on_binding.run((
                            local.workspace_epoch,
                            Binding {
                                remote,
                                local_document: local.id,
                                local_revision: local.revision,
                                local_head_event: local.head_event,
                                remote_document: document.id,
                                remote_revision: document.head.id,
                            },
                        ))?;
                        busy.set(false);
                        runner.get_value().expect("installed library handler").run(
                            Command::Browse(nav.refresh(format!(
                                "Saved {}. Local edits made during the save remain local.",
                                local.name
                            ))),
                        );
                        return Ok(());
                    }
                    wire::Success::Revisions(page) => {
                        let Command::Request(
                            wire::Request::ListRevisions {
                                id,
                                page: requested,
                            },
                            _,
                        ) = &command
                        else {
                            return Err("Unexpected library history.".into());
                        };
                        let document = history
                            .with_untracked(|history| {
                                history
                                    .as_ref()
                                    .filter(|history| &history.document.id == id)
                                    .map(|history| history.document.clone())
                            })
                            .or_else(|| {
                                tree.with_untracked(|tree| {
                                    tree.rows().into_iter().filter_map(|row|row.entry).find_map(|entry| match entry {
                                        wire::Entry::Document(document) if &document.id == id => {
                                            Some(document)
                                        }
                                        _ => None,
                                    })
                                })
                            })
                            .or_else(|| entries.with_untracked(|entries| entries.iter().find_map(|entry| match entry {
                                wire::Entry::Document(document) if &document.id == id => Some(document.clone()),
                                _ => None,
                            })))
                            .ok_or(
                                "The document is no longer in this listing; refresh the folder.",
                            )?;
                        history.set(Some(HistoryPage {
                            document,
                            revisions: page.revisions.iter().cloned().collect(),
                            offset: requested.offset,
                            generation: page.catalog_generation,
                            next_offset: page.next_offset,
                        }));
                        status.set(
                            "Choose an immutable revision to open. Local changes remain protected."
                                .into(),
                        );
                    }
                    _ => {
                        editor.set(None);
                        moving.set(None);
                        let message = if let Command::Request(_, message) = command {
                            message
                        } else {
                            "Library updated.".into()
                        };
                        busy.set(false);
                        runner
                            .get_value()
                            .expect("installed library handler")
                            .run(Command::Browse(nav.refresh(message)));
                        return Ok(());
                    }
                }
                Ok(())
            }
            .await;
            if life.get() != sequence {
                return;
            }
            busy.set(false);
            if let Err(error) = result {
                connected.set(client.context());
                status.set(error);
            }
        });
    });
    runner.set_value(Some(send));
    let initial_browse = RwSignal::new(local);
    Effect::new(move |_| {
        if local {
            return;
        }
        let _ = crate::library::library_client::analysis_connection();
        let context = session.with_value(|client| client.context());
        life.with_value(|life| life.set(life.get().wrapping_add(1)));
        busy.set(false);
        connected.set(context.clone());
        entries.set(vec![]);
        tree.set(Default::default());
        editor.set(None);
        moving.set(None);
        history.set(None);
        publication.set(None);
        sequence_requirements.set(None);
        search.set(String::new());
        status.set(String::new());
        navigation.set(Navigation::default());
        initial_browse.set(context.is_some());
    });
    Effect::new(move |_| {
        if initial_browse.get() && !locked.get() && !busy.get() {
            initial_browse.set(false);
            send.run(Command::Browse(Navigation::default()));
        }
    });
    let observed_refresh = StoredValue::new_local(0u64);
    Effect::new(move |_| {
        let Some(refresh) = refresh else {
            return;
        };
        let generation = refresh.get();
        if generation == observed_refresh.get_value()
            || busy.get()
            || locked.get()
            || connected.get().is_none()
        {
            return;
        }
        observed_refresh.set_value(generation);
        tree.set(Default::default());
        search.set(String::new());
        send.run(Command::Browse(Navigation::default()));
    });
    let choice_scope =
        StoredValue::new(None::<(Option<LocalDocument>, Option<wire::LabContext>, (u64, bool))>);
    Effect::new(move |_| {
        let scope = (
            current.get(),
            connected.get(),
            crate::library::library_client::analysis_connection(),
        );
        if choice_scope.get_value().as_ref() != Some(&scope) {
            choice_scope.set_value(Some(scope));
            publication_choices.set(Default::default());
            sequence_requirements.set(None);
            publication.set(None);
        }
    });
    Effect::new(move |_| {
        let selected = current.get();
        let context = connected.get();
        let blocked = locked.get();
        if publication.with(|pending| {
            pending.as_ref().is_some_and(|pending| {
                blocked
                    || selected.as_ref() != Some(&pending.capture.local)
                    || context.as_ref() != Some(&pending.context)
            })
        }) {
            publication.set(None);
        }
        if sequence_requirements.with(|requirements| {
            requirements
                .as_ref()
                .is_some_and(|(local, _)| blocked || selected.as_ref() != Some(local))
        }) {
            sequence_requirements.set(None);
            publication_choices.set(Default::default());
        }
    });
    let prepare_publication = Callback::new(move |()| {
        if local {
            send.run(Command::Publish(
                crate::library::library_documents::CaptureRequest {
                    expected: current.get_untracked(),
                    ..Default::default()
                },
            ));
            return;
        }
        send.run(Command::Publish(
            crate::library::library_documents::CaptureRequest {
                choices: publication_choices.get_untracked(),
                expected: current.get_untracked(),
                ..Default::default()
            },
        ));
    });
    let visible_rows = Memo::new(move |_| {
        if navigation.with(|nav| nav.query.trim().is_empty()) {
            tree.with(super::library_tree::FolderTree::rows)
        } else {
            entries.with(|entries| {
                entries
                    .iter()
                    .filter(|entry| matches!(entry, wire::Entry::Document(_)))
                    .map(|entry| super::library_tree::TreeRow {
                        entry: Some(entry.clone()),
                        path: Vec::new(),
                        depth: 0,
                        expanded: false,
                        next_offset: None,
                        generation: None,
                    })
                    .collect()
            })
        }
    });
    let approve_publication = Callback::new(move |()| {
        let Some(pending) = publication.get_untracked() else {
            return;
        };
        let approved = pending.capture.review.approve();
        send.run(Command::Publish(
            crate::library::library_documents::CaptureRequest {
                approved: Some(approved),
                expected: Some(pending.capture.local),
                ..Default::default()
            },
        ));
    });
    let submit_name = move || {
        let result = wire::Text::new(name.get_untracked())
            .map_err(|error| error.to_string())
            .and_then(|name| {
                wire::validate_name(&name).map_err(|error| error.to_string())?;
                let request = match editor.get_untracked().ok_or("No name action is active")? {
                    NameEditor::Folder => wire::Request::CreateFolder {
                        parent: navigation.get_untracked().parent(),
                        name,
                    },
                    NameEditor::Rename(wire::Entry::Folder(folder)) => {
                        wire::Request::RenameFolder {
                            id: folder.id,
                            expected_generation: folder.generation,
                            name,
                        }
                    }
                    NameEditor::Rename(wire::Entry::Document(document)) => {
                        wire::Request::RenameDocument {
                            id: document.id,
                            expected_generation: document.generation,
                            name,
                        }
                    }
                };
                Ok(request)
            });
        match result {
            Ok(request) => send.run(Command::Request(request, "Library name saved.".into())),
            Err(error) => status.set(error),
        }
    };
    view! {
        <details open class="lab-library-pane library-store-tree"><summary>{if local { "This computer" } else { "Lab library" }}</summary>
            <Show when=move||connected.with(Option::is_some)>
                <div class="library-tree-heading"><button class="library-root" disabled=move ||busy.get() on:click=move |_|{search.set(String::new());send.run(Command::Browse(Navigation::default()));}>{move ||connected.get().map(|context|context.name.into_string()).unwrap_or_default()}</button></div>
                <form class="library-search" on:submit=move|event|{event.prevent_default();send.run(Command::Browse(Navigation{query:search.get_untracked(),path:navigation.get_untracked().path,..Default::default()}));}>
                    <input type="search" aria-label="Search lab documents and folders" placeholder="Find plasmids or workflows" prop:value=move||search.get() on:input=move|event|search.set(event_target_value(&event))/><button type="submit" class="text-tool" disabled=move||busy.get()>"Find"</button>
                </form>
                <details class="library-actions library-add-menu" data-transient-menu=""><summary aria-label="Library actions">"+"</summary><button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{name.set(String::new());editor.set(Some(NameEditor::Folder));}>"New folder"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||current.with(Option::is_none) on:click=move|_|prepare_publication.run(())>{move ||if current_binding.get().is_some(){"Save changes"}else{"Save to library"}}</button>
                    <button class="text-tool" disabled=move||busy.get() on:click=move |_|{tree.set(Default::default());search.set(String::new());send.run(Command::Browse(Navigation::default()));}>"Refresh"</button>
                </details>
                    <Show when=move||!local>
                    {move || sequence_requirements.get().map(|(_, requirements)| view! {
                        <section aria-label="Imported sequence choices">
                            <h4>"Sequences to share"</h4>
                            {requirements.into_iter().map(|requirement| {
                                let component = requirement.component_iri.clone();
                                let original = requirement.original_hash.clone();
                                let heading = component.rsplit(['/', '#']).find(|part| !part.is_empty()).unwrap_or("Imported component").to_owned();
                                view! {<fieldset><legend>{heading}</legend>
                                    {requirement.available_sequences.into_iter().map(|sequence| {
                                        let required = requirement.required_sequences.contains(&sequence);
                                        let original = original.clone();
                                        let component = component.clone();
                                        let label = sequence.rsplit(['/', '#']).find(|part| !part.is_empty()).unwrap_or("Sequence").to_owned();
                                        let checked_sequence = sequence.clone();
                                        let checked_original = original.clone();
                                        let checked_component = component.clone();
                                        view! {<label class="checkbox-label"><input type="checkbox"
                                            disabled=move ||busy.get() || required
                                            prop:checked=move || required || publication_choices.with(|choices| choices.get(&checked_original).and_then(|components| components.get(&checked_component)).is_some_and(|sequences| sequences.contains(&checked_sequence)))
                                            on:change=move |event| {
                                                publication_choices.update(|choices| {
                                                    let sequences = choices.entry(original.clone()).or_default().entry(component.clone()).or_default();
                                                    if event_target_checked(&event) { sequences.insert(sequence.clone()); } else { sequences.remove(&sequence); }
                                                });
                                                publication.set(None);
                                            }/>{label}</label>}
                                    }).collect_view()}
                                </fieldset>}
                            }).collect_view()}
                        </section>
                    })}
                    {move||publication.get().map(|pending|view!{<section class="library-publication-review" aria-label="Documentary subset publication review">
                        <h4>"Save imported document"</h4><p>{pending.capture.local.name.clone()}</p>
                        <p>"Only linked records are shared. The original SBOL file stays local."</p>
                        <button class="button secondary" disabled=move||busy.get()||locked.get() on:click=move|_|approve_publication.run(())>"Save to library"</button><button class="text-tool" disabled=move||busy.get() on:click=move|_|{publication.set(None);status.set(String::new());}>"Cancel"</button>
                    </section>})}
                    </Show>

                {move||editor.get().map(|_|view!{<form class="library-name-editor" on:submit=move|event|{event.prevent_default();submit_name();}><label>"Name"<input autofocus=true prop:value=move||name.get() on:input=move|event|name.set(event_target_value(&event))/></label><button class="text-tool" disabled=move||busy.get()||locked.get() type="submit">"Save"</button><button class="text-tool" type="button" on:click=move|_|editor.set(None)>"Cancel"</button></form>})}
                {move||moving.get().map(|entry|view!{<div class="library-move"><p>{format!("Choose a destination for {}.",entry.name())}</p><button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{let parent=navigation.get_untracked().parent();let request=match entry.clone(){wire::Entry::Folder(folder)=>wire::Request::MoveFolder{id:folder.id,expected_generation:folder.generation,parent},wire::Entry::Document(document)=>wire::Request::MoveDocument{id:document.id,expected_generation:document.generation,folder:parent}};send.run(Command::Request(request,"Item moved.".into()));}>"Move here"</button><button class="text-tool" on:click=move|_|moving.set(None)>"Cancel move"</button></div>})}
                <ul class="lab-library-entries library-tree" role="tree" on:keydown=super::library_tree_menu::keyboard aria-label={if local { "Local documents and folders" } else { "Shared documents and folders" }}>{move||visible_rows.get().into_iter().map(|row|{
                    let Some(entry) = row.entry else {
                        let depth = row.depth;
                        let path = row.path;
                        let generation = row.generation;
                        let next = row.next_offset;
                        return view! {<li role="none" class="library-tree-tail" style:padding-left=format!("{}px", depth * 16 + 8)>
                            {next.map(|offset|view! {<button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(Command::Browse(Navigation {path:path.clone(),offset,generation,..Default::default()}))>{if offset==0 {"Refresh folder"}else{"Load more…"}}</button>})}
                            {next.is_none().then(||view!{<span class="helper">"Empty folder"</span>})}
                        </li>}.into_any();
                    };
                    let path = row.path;
                    let folder_path = path.clone();
                    let expanded = row.expanded;
                    let depth = row.depth;
                    let folder_id = if let wire::Entry::Folder(folder) = &entry {Some(folder.id.clone())} else {None};
                    let active_entry = entry.clone();
                    let mut menu_parent = path.clone();
                    if matches!(entry, wire::Entry::Folder(_)) {menu_parent.pop();}
                    let open=entry.clone();let rename=entry.clone();let move_entry=entry.clone();let history_entry=entry.clone();let mcp_entry=entry.clone();let delete=entry.clone();let is_folder=matches!(entry,wire::Entry::Folder(_));let label=entry.name().to_owned(); let is_workflow=matches!(&entry,wire::Entry::Document(document) if document.head.kind==wire::PayloadKind::CloningWorkflow);
                    let component_entry = entry.clone();
                    let component_context = session.with_value(|client|client.context());
                    let component_epoch = session.with_value(|client|client.publication_epoch());
                    let source = std::sync::Arc::new(move || {
                        if busy.get_untracked() || locked.get_untracked() { return None; }
                        let wire::Entry::Document(document) = &component_entry else { return None; };
                        if document.head.kind == wire::PayloadKind::CloningWorkflow { return None; }
                        let document = document.clone();
                        let component_context = component_context.clone();
                        Some(crate::workspace::component_transfer::SendComponent::new(move |destination| {
                            if !busy.get_untracked() && !locked.get_untracked()
                                && session.with_value(|client|client.context() == component_context
                                    && client.publication_epoch() == component_epoch) {
                                send.run(Command::Component(document.clone(), destination));
                            }
                        }))
                    });
                    let drag_source = source.clone();
                    view!{<li role="treeitem" attr:aria-level=(depth+1).to_string() aria-expanded=is_folder.then_some(expanded.to_string()) class:library-folder=is_folder
                        class:active=move ||match &active_entry {wire::Entry::Folder(folder)=>navigation.with(|nav|nav.parent().as_ref()==Some(&folder.id)),wire::Entry::Document(document)=>current_binding.with(|binding|binding.as_ref().is_some_and(|binding|binding.remote_document==document.id))}
                        style:padding-left=format!("{}px", depth*16)>
                        {folder_id.map(|id|view!{<button class="tree-expander" tabindex="-1" aria-label=if expanded {"Collapse folder"}else{"Expand folder"} disabled=move ||busy.get() on:click=move |_|{
                            let open=tree.try_update(|tree|tree.toggle(&id)).unwrap_or(false);
                            if open && !tree.with_untracked(|tree|tree.loaded(&id)) {
                                search.set(String::new());
                                send.run(Command::Browse(Navigation {path:folder_path.clone(),..Default::default()}));
                            }
                        }>{if expanded {"▾"}else{"▸"}}</button>})}
                        <button class="library-entry-name"
                        draggable=move ||(!is_folder&&!is_workflow&&!busy.get()&&!locked.get()).to_string()
                        on:contextmenu=move |event|{if !busy.get_untracked()&&!locked.get_untracked(){transfer.close();super::library_tree_menu::open(event);}}
                        on:dragstart=move |event:web_sys::DragEvent|{if let Some(source)=drag_source(){transfer.start_drag(event,source);}else{event.prevent_default();}}
                        on:dragend=move |_|transfer.end_drag() disabled=move||busy.get()||locked.get() on:click=move|_|match &open{wire::Entry::Folder(_)=>{search.set(String::new());send.run(Command::Browse(Navigation{path:path.clone(),..Default::default()}));},wire::Entry::Document(document)=>send.run(Command::Open(document.clone(),None))}><span aria-hidden="true">{if is_folder{"▱"}else if is_workflow{"⇢"}else{"○"}}</span>{label}</button>
                        <details class="library-entry-menu" data-transient-menu="" on:toggle=super::library_tree_menu::reset_closed><summary aria-label="Item actions" on:click=move |_|navigation.update(|nav|{nav.path=menu_parent.clone();nav.offset=0;nav.generation=None;})>"⋯"</summary><div>
                            {(!is_folder&&!is_workflow).then(||view!{<button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move |event|if let Some(source)=source(){transfer.open(event,source);}>"Send to workflow…"</button>})}
                            <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{name.set(rename.name().to_owned());editor.set(Some(NameEditor::Rename(rename.clone())));}>"Rename"</button>
                            <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|moving.set(Some(move_entry.clone()))>"Move…"</button>
                            {(!is_folder).then(||view!{<button class="text-tool" disabled=move||busy.get() on:click=move|_|if let wire::Entry::Document(document)=&history_entry{send.run(Command::Request(wire::Request::ListRevisions{id:document.id.clone(),page:Default::default()},String::new()));}>"Revision history"</button>})}
                            {(native_local&&!is_folder&&!is_workflow).then(||view!{<button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let wire::Entry::Document(document)=&mcp_entry{copy_mcp.run(document.clone());}>"Copy MCP reference"</button>})}
                            {is_folder.then(||view!{<button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let wire::Entry::Folder(folder)=&delete{send.run(Command::Request(wire::Request::DeleteEmptyFolder{id:folder.id.clone(),expected_generation:folder.generation},"Empty folder removed.".into()));}>"Delete empty folder"</button>})}
                        </div></details>
                    </li>}.into_any()
                }).collect_view()}</ul>
                <Show when=move ||!navigation.with(|nav|nav.query.is_empty())>
                    <div class="library-pages"><button class="text-tool" disabled=move ||busy.get()||navigation.with(|nav|nav.offset==0) on:click=move |_|{let mut nav=navigation.get_untracked();nav.offset=nav.offset.saturating_sub(100);send.run(Command::Browse(nav));}>"Previous results"</button><button class="text-tool" on:click=move |_|{search.set(String::new());send.run(Command::Browse(Navigation{path:navigation.get_untracked().path,..Default::default()}));}>"Clear search"</button>
                        <button class="text-tool" disabled=move ||busy.get()||next_offset.get().is_none() on:click=move |_|if let Some(offset)=next_offset.get_untracked(){let mut nav=navigation.get_untracked();nav.offset=offset;send.run(Command::Browse(nav));}>"Next results"</button>
                    </div>
                </Show>
                {move||history.get().map(|listing|{
                    let previous=listing.clone(); let next=listing.clone();
                    view!{<section class="library-revisions">
                        <div class="library-heading"><strong>{format!("{} revisions",listing.document.name.as_str())}</strong><button class="text-tool" on:click=move|_|history.set(None)>"Close"</button></div>
                        <ul>{listing.revisions.into_iter().map(|revision|{
                            let document=listing.document.clone();
                            let target=wire::discussion::Target{document:document.id.clone(),revision:revision.id.clone()};
                            view!{<li><button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|send.run(Command::Open(document.clone(),Some(revision.id.clone())))>{format!("Revision {} · {} bytes",revision.number,revision.archive_size)}</button>
                                {(!local).then(||view!{<crate::library::library_discussion_view::LibraryDiscussion target=target client=crate::library::library_discussion_client::Client::browser()/>})}
                            </li>}
                        }).collect_view()}</ul>
                        <div class="library-pages">
                            <button class="text-tool" disabled=move||busy.get()||previous.offset==0 on:click=move|_|send.run(Command::Request(wire::Request::ListRevisions{id:previous.document.id.clone(),page:wire::PageRequest{offset:previous.offset.saturating_sub(100),limit:100,expected_catalog_generation:Some(previous.generation)}},String::new()))>"Previous revisions"</button>
                            <button class="text-tool" disabled=move||busy.get()||next.next_offset.is_none() on:click=move|_|if let Some(offset)=next.next_offset{send.run(Command::Request(wire::Request::ListRevisions{id:next.document.id.clone(),page:wire::PageRequest{offset,limit:100,expected_catalog_generation:Some(next.generation)}},String::new()));}>"Older revisions"</button>
                        </div>
                    </section>}
                })}
            </Show>
            <p class="library-status" role="status" aria-live="polite">{move||status.get()}</p>
        </details>
    }
}

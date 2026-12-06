//! One native remote-store tree and its synchronization lifecycle. Clone/pull save into the local catalog;
//! App refreshes that catalog but deliberately does not replace its working editor.
use crate::platform::desktop_sync_client::Client;
use collagene_desktop_sync_protocol::{self as wire, library as base};
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SavedLocalDocument {
    pub id: base::DocumentId,
    pub revision: base::RevisionId,
    pub name: String,
    /// Working editor differs from this saved local record. Save locally first.
    pub dirty: bool,
}
#[derive(Clone, Default)]
struct Navigation {
    path: Vec<base::Folder>,
    query: String,
    offset: u32,
    generation: Option<u64>,
}
impl Navigation {
    fn parent(&self) -> Option<base::FolderId> {
        self.path.last().map(|f| f.id.clone())
    }
    fn command(&self, remote: wire::RemoteId) -> Result<wire::Command, String> {
        let page = base::PageRequest {
            offset: self.offset,
            limit: 100,
            expected_catalog_generation: self.generation,
        };
        if self.query.trim().is_empty() {
            Ok(wire::Command::Browse {
                remote,
                parent: self.parent(),
                page,
            })
        } else {
            Ok(wire::Command::Search {
                remote,
                query: base::Text::new(self.query.trim()).map_err(|_| "Search is too long.")?,
                scope: base::SearchScope::AllFolders,
                page,
            })
        }
    }
}
#[derive(Clone)]
struct History {
    document: base::Document,
    offset: u32,
    generation: Option<u64>,
    next: Option<u32>,
    rows: Vec<base::RevisionSummary>,
}
#[derive(Clone)]
struct PullReview {
    local: SavedLocalDocument,
    remote: wire::Remote,
    failure: wire::Failure,
}
fn review_is_current(
    review: &PullReview,
    local: Option<&SavedLocalDocument>,
    remote: Option<&wire::Remote>,
) -> bool {
    local.is_some_and(|local| {
        !local.dirty && local.id == review.local.id && local.revision == review.local.revision
    }) && remote == Some(&review.remote)
}
fn history_conflict(failure: &wire::Failure) -> bool {
    matches!(
        failure,
        wire::Failure::Error {
            code: wire::ErrorCode::HistoryConflict,
            ..
        }
    )
}
struct Action {
    command: wire::Command,
    navigation: Option<Navigation>,
}
impl Action {
    fn command(command: wire::Command) -> Self {
        Self {
            command,
            navigation: None,
        }
    }
}
fn metadata_changed(success: &wire::Success) -> bool {
    matches!(
        success,
        wire::Success::Cloned { .. } | wire::Success::Pulled { .. } | wire::Success::TreeUpdated(_)
    )
}
fn transfer_phase(phase: wire::TreePhase) -> &'static str {
    match phase {
        wire::TreePhase::Discovering => "Finding folders",
        wire::TreePhase::Scanning => "Reading entries",
        wire::TreePhase::Importing => "Copying",
        wire::TreePhase::Complete => "Complete",
        wire::TreePhase::Invalidated => "Needs refresh",
        wire::TreePhase::Blocked => "Needs review",
    }
}
fn transfer_issue(issue: &wire::TreeIssue) -> &'static str {
    match issue {
        wire::TreeIssue::RemoteUnavailable => "The lab is unavailable.",
        wire::TreeIssue::CatalogChanged { .. } => {
            "The lab library changed. Refresh before continuing."
        }
        wire::TreeIssue::RemoteRejected { .. } => "The lab rejected this transfer.",
        wire::TreeIssue::InvalidGraph => "The folder structure is invalid.",
        wire::TreeIssue::Limit => "The folder exceeds the transfer limit.",
        wire::TreeIssue::AlreadyBound => "A local copy already exists.",
        wire::TreeIssue::LocalParentChanged { .. } => {
            "The destination folder changed. Review it before continuing."
        }
        wire::TreeIssue::LocalMutationRejected => "The local library rejected this transfer.",
        wire::TreeIssue::LocalStateChanged => {
            "The local library changed. Review before continuing."
        }
    }
}
fn note(success: &wire::Success) -> String {
    match success {
        wire::Success::Cloned { .. } | wire::Success::Pulled { .. } => "Saved locally.".into(),
        wire::Success::Queued(_) => "Changes queued.".into(),
        wire::Success::Resumed(receipt) => match &receipt.outcome {
            wire::PushOutcome::Applied => "Changes sent.".into(),
            wire::PushOutcome::Rejected(failure) => failure.message.as_str().to_owned(),
        },
        wire::Success::CredentialSet { .. } => "Access key saved.".into(),
        wire::Success::CredentialDeleted { .. } => "Access key removed.".into(),
        wire::Success::CredentialStatus { state, .. } => match state {
            wire::CredentialState::Missing => "No access key saved.",
            wire::CredentialState::Session => "Access key available for this session.",
            wire::CredentialState::Remembered => "Access key saved on this computer.",
        }
        .into(),
        wire::Success::SessionsCleared { .. } => "Session key cleared.".into(),
        wire::Success::CancelledUnattempted { .. } => "Transfer cancelled.".into(),
        wire::Success::DiscardedRejected { .. } => "Rejected transfer dismissed.".into(),
        wire::Success::TreeStarted(_) => "Folder copy started.".into(),
        wire::Success::TreeUpdated(tree) => format!(
            "{}: {} folders, {} documents copied.",
            transfer_phase(tree.phase),
            tree.folders_created,
            tree.documents_created
        ),
        wire::Success::TreeParentReview(_) => "Review the changed destination folder.".into(),
        wire::Success::TreeParentAccepted(_) => {
            "Destination accepted. Continue the transfer when ready.".into()
        }
        _ => String::new(),
    }
}

/// Owns folder-clone pagination and exact-parent acknowledgment state.
/// Remote dispatch and native scope authority remain with the pane/client.
#[derive(Clone, Copy)]
struct CloneReview {
    trees: RwSignal<Vec<wire::TreeStatus>>,
    offset: RwSignal<u16>,
    next: RwSignal<Option<u16>>,
    parent: RwSignal<Option<wire::TreeParentReview>>,
    acknowledged: RwSignal<bool>,
}
impl CloneReview {
    fn new() -> Self {
        Self {
            trees: RwSignal::new(Vec::new()),
            offset: RwSignal::new(0),
            next: RwSignal::new(None),
            parent: RwSignal::new(None),
            acknowledged: RwSignal::new(false),
        }
    }
    fn clear_parent(&self) {
        self.parent.set(None);
        self.acknowledged.set(false);
    }
    fn update_status(&self, tree: wire::TreeStatus) {
        self.trees.update(|rows| {
            rows.retain(|row| row.job != tree.job);
            rows.push(tree);
        });
    }
    fn admit_parent(&self, review: wire::TreeParentReview, current_context: bool) {
        if current_context {
            self.clear_parent();
            self.parent.set(Some(review));
        }
    }
    fn set_page(&self, rows: Vec<wire::TreeStatus>, next: Option<u16>) {
        self.trees.set(rows);
        self.next.set(next);
    }
    fn page_request(&self, page: wire::LocalPageRequest) -> wire::Command {
        self.offset.set(page.offset);
        wire::Command::TreeJobs { page }
    }
    fn acceptance(&self) -> Result<Option<wire::Command>, &'static str> {
        if !self.acknowledged.get_untracked() {
            return Ok(None);
        }
        let Some(review) = self.parent.get_untracked() else {
            return Ok(None);
        };
        if !self
            .trees
            .with_untracked(|rows| rows.iter().any(|tree| tree == &review.tree))
        {
            self.clear_parent();
            return Err("The clone changed. Inspect its current parent again.");
        }
        Ok(Some(wire::Command::AcceptTreeParentChange { review }))
    }
}

/// Each configured lab owns an independent folder tree and transfer lifecycle.
#[component]
pub fn RemoteLibraryPane(
    client: Client,
    native: bool,
    saved: Memo<Option<SavedLocalDocument>>,
    destination: Memo<Option<base::FolderId>>,
    locked: Memo<bool>,
    on_local_change: Callback<()>,
    on_open: Callback<
        crate::library::library_view::Opened,
        crate::library::library_view::LocalResult<
            crate::library::persistence::record::LocalDocument,
        >,
    >,
) -> impl IntoView {
    let client = StoredValue::new_local(client);
    let remotes = RwSignal::new(Vec::<wire::Remote>::new());
    let loaded = RwSignal::new(false);
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let name = RwSignal::new(String::new());
    let endpoint = RwSignal::new(String::new());
    let expected_lab = RwSignal::new(String::new());
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    on_cleanup(move || alive.with_value(|alive| alive.set(false)));
    let manage = Callback::new(move |command: wire::Command| {
        if !native || busy.get_untracked() || locked.get_untracked() {
            return;
        }
        busy.set(true);
        status.set(String::new());
        let client = client.get_value();
        let alive = alive.get_value();
        spawn_local(async move {
            let response = client.request(command, None).await;
            if !alive.get() {
                return;
            }
            busy.set(false);
            match response {
                Ok(wire::Success::Remotes(rows)) => {
                    remotes.set(rows.into_vec());
                    loaded.set(true);
                }
                Ok(wire::Success::AddedRemote(remote)) => {
                    remotes.update(|rows| rows.push(remote));
                    name.set(String::new());
                    endpoint.set(String::new());
                    expected_lab.set(String::new());
                }
                Ok(_) => status.set("Could not update connected labs.".into()),
                Err(error) => status.set(error),
            }
        });
    });
    Effect::new(move |_| {
        if native && !locked.get() && !loaded.get() {
            manage.run(wire::Command::Remotes);
        }
    });
    let connect = move |event: leptos::ev::SubmitEvent| {
        event.prevent_default();
        let command = (|| {
            Ok::<_, String>(wire::Command::AddRemote {
                name: base::Text::new(name.get_untracked()).map_err(|_| "Enter a lab name.")?,
                endpoint: base::Text::new(endpoint.get_untracked())
                    .map_err(|_| "Enter a server address.")?,
                expected_lab: base::LabId::new(expected_lab.get_untracked().trim())
                    .map_err(|_| "Enter the lab ID supplied by its administrator.")?,
            })
        })();
        match command {
            Ok(command) => manage.run(command),
            Err(error) => status.set(error),
        }
    };
    view! {<Show when=move ||native>
        <For each=move ||remotes.get() key=|remote|remote.id.clone() children=move |remote|view! {
            <RemoteStorePane client=client.get_value() remote native saved destination locked on_local_change on_open
                on_removed=Callback::new(move |id: wire::RemoteId|remotes.update(|rows|rows.retain(|remote|remote.id!=id)))/>
        }/>
        <details class="library-connections"><summary>"Connect lab…"</summary>
            <form class="library-connect" on:submit=connect>
                <label>"Name"<input required maxlength="256" prop:value=move ||name.get() on:input=move |event|name.set(event_target_value(&event))/></label>
                <label>"Server"<input required type="url" placeholder="https://lab.example" maxlength="2048" prop:value=move ||endpoint.get() on:input=move |event|endpoint.set(event_target_value(&event))/></label>
                <label>"Lab ID"<input required maxlength="128" prop:value=move ||expected_lab.get() on:input=move |event|expected_lab.set(event_target_value(&event))/></label>
                <button class="button secondary" type="submit" disabled=move ||busy.get()||locked.get()>"Connect"</button>
            </form>
            <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|manage.run(wire::Command::Remotes)>"Refresh connections"</button>
            <p class="library-status" role="status">{move ||status.get()}</p>
        </details>
    </Show>}
}

#[component]
fn RemoteStorePane(
    client: Client,
    remote: wire::Remote,
    on_removed: Callback<wire::RemoteId>,
    /// Host-derived native context. Ordinary web must never mount this pane.
    native: bool,
    saved: Memo<Option<SavedLocalDocument>>,
    /// Selected local destination. None means local catalog root.
    destination: Memo<Option<base::FolderId>>,
    locked: Memo<bool>,
    on_local_change: Callback<()>,
    on_open: Callback<
        crate::library::library_view::Opened,
        crate::library::library_view::LocalResult<
            crate::library::persistence::record::LocalDocument,
        >,
    >,
) -> impl IntoView {
    let client = StoredValue::new_local(client);
    let life = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let sync_note = RwSignal::new(None::<(base::DocumentId, base::RevisionId, String)>);
    let recent_local_copy = RwSignal::new(None::<(base::DocumentId, base::RevisionId, bool)>);
    let runner = StoredValue::new_local(None::<Callback<Action>>);
    let store_name = StoredValue::new(remote.name.as_str().to_owned());
    let remotes = RwSignal::new(vec![remote.clone()]);
    let selected = RwSignal::new(Some(remote));
    let tree = RwSignal::new(super::library_tree::FolderTree::default());
    let key = NodeRef::<leptos::html::Input>::new();
    let remember = RwSignal::new(false);
    let navigation = RwSignal::new(Navigation::default());
    let query = RwSignal::new(String::new());
    let entries = RwSignal::new(Vec::<base::Entry>::new());
    let next = RwSignal::new(None::<u32>);
    let history = RwSignal::new(None::<History>);
    let pending = RwSignal::new(Vec::<wire::PendingPush>::new());
    let pending_offset = RwSignal::new(0u16);
    let pending_next = RwSignal::new(None::<u16>);
    let clone_review = CloneReview::new();
    let checkout = RwSignal::new(false);
    let review = RwSignal::new(None::<PullReview>);
    let bookmarks = RwSignal::new(None::<wire::BookmarkPage>);
    let bookmark_offset = RwSignal::new(0u16);
    // A review never follows a different editor selection, saved head, dirty
    // state or remote. Its acceptance always names the original exact pins.
    Effect::new(move |_| {
        let _ = (saved.get(), selected.get());
        checkout.set(false);
        review.set(None);
    });
    Effect::new(move |_| {
        let _ = selected.get();
        history.set(None);
    });
    Effect::new(move |_| {
        let _ = (selected.get(), destination.get(), locked.get());
        clone_review.clear_parent();
    });
    on_cleanup(move || {
        life.with_value(|v| v.set(v.get().wrapping_add(1)));
        if let Some(input) = key.get() {
            input.set_value("");
        }
    });
    let send = Callback::new(move |action: Action| {
        if !native || busy.get_untracked() || locked.get_untracked() {
            return;
        }
        if matches!(
            &action.command,
            wire::Command::SetCredential { .. }
                | wire::Command::DeleteCredential { .. }
                | wire::Command::ClearSession { .. }
                | wire::Command::ConfirmRemoteRemoval { .. }
        ) {
            history.set(None);
            recent_local_copy.set(None);
        }
        let send_immediately = matches!(&action.command, wire::Command::QueuePush { .. });
        let operation_document = match &action.command {
            wire::Command::Pull {
                local_document,
                expected_local_revision,
                ..
            }
            | wire::Command::QueuePush {
                local_document,
                expected_local_revision,
                ..
            } => Some((local_document.clone(), expected_local_revision.clone())),
            wire::Command::ResumePush { job } => pending.with_untracked(|rows| {
                rows.iter().find(|push| &push.job == job).and_then(|push| {
                    match (&push.target, &push.local_revision) {
                        (wire::LocalTarget::Document(document), Some(revision)) => {
                            Some((document.clone(), revision.clone()))
                        }
                        _ => None,
                    }
                })
            }),
            _ => None,
        };
        if let wire::Command::ResumePush { job } = &action.command {
            // Until refreshed from native storage, a failed reply is uncertain.
            // Never offer cancellation after dispatching a possible remote write.
            pending.update(|rows| {
                if let Some(push) = rows.iter_mut().find(|push| &push.job == job) {
                    push.attempted = true;
                }
            });
        }
        let client = client.get_value();
        let life = life.get_value();
        let epoch = life.get().wrapping_add(1);
        life.set(epoch);
        let remote_id = action
            .command
            .remote_id()
            .cloned()
            .or_else(|| match &action.command {
                wire::Command::ResumePush { job }
                | wire::Command::CancelUnattempted { job }
                | wire::Command::DiscardRejected { job } => pending.with(|rows| {
                    rows.iter()
                        .find(|p| &p.job == job)
                        .map(|p| p.remote.clone())
                }),
                wire::Command::ResumeTreeClone { job, .. }
                | wire::Command::RetryTreeClone { job }
                | wire::Command::RestartTreeClone { job }
                | wire::Command::InspectTreeParentChange { job }
                | wire::Command::QueueTreeFolderMetadata { job, .. }
                | wire::Command::QueueTreeDocumentMetadata { job, .. } => {
                    clone_review.trees.with(|rows| {
                        rows.iter()
                            .find(|t| &t.job == job)
                            .map(|t| t.remote.clone())
                    })
                }
                _ => None,
            });
        let expected =
            remote_id.and_then(|id| remotes.with(|rows| rows.iter().find(|r| r.id == id).cloned()));
        let review_context = match &action.command {
            wire::Command::Pull {
                local_document,
                expected_local_revision,
                ..
            }
            | wire::Command::QueuePush {
                local_document,
                expected_local_revision,
                ..
            } => saved
                .get_untracked()
                .filter(|local| {
                    !local.dirty
                        && &local.id == local_document
                        && &local.revision == expected_local_revision
                })
                .zip(expected.clone()),
            _ => None,
        };
        if let Some(nav) = &action.navigation {
            navigation.set(nav.clone());
        }
        let parent_context = (selected.get_untracked(), destination.get_untracked());
        clone_review.clear_parent();
        // Credentials are handed directly to native execution, never retained in a
        // signal, status, debug formatter, retry closure or local storage.
        busy.set(true);
        status.set("Working…".into());
        spawn_local(async move {
            let result = client.request_outcome(action.command, expected).await;
            // A real native mutation may finish after navigation changed. Refresh
            // the local catalog even then, without loading anything into the editor.
            if matches!(&result,Ok(wire::Outcome::Success(success)) if metadata_changed(success)) {
                on_local_change.run(());
            }
            if life.get() != epoch {
                return;
            }
            busy.set(false);
            match result {
                Err(error) => {
                    if let Some((document, revision)) = operation_document.clone() {
                        sync_note.set(Some((document, revision, "Sync failed".into())));
                    }
                    status.set(error);
                }
                Ok(wire::Outcome::Failure(failure)) => {
                    if let Some((document, revision)) = operation_document.clone() {
                        let label = match &failure {
                            wire::Failure::Error {
                                code: wire::ErrorCode::NoChanges,
                                ..
                            } => "No local changes to send",
                            wire::Failure::Error {
                                code: wire::ErrorCode::HistoryConflict,
                                ..
                            }
                            | wire::Failure::LocalConflict { .. } => "Needs review",
                            wire::Failure::Remote(failure)
                                if failure.code == base::ErrorCode::Conflict =>
                            {
                                "Needs review"
                            }
                            _ => "Sync failed",
                        };
                        sync_note.set(Some((document, revision, label.into())));
                    }
                    status.set(crate::platform::desktop_sync_client::failure_message(
                        &failure,
                    ));
                    if matches!(
                        &failure,
                        wire::Failure::Error {
                            code: wire::ErrorCode::BookmarkChanged,
                            ..
                        }
                    ) {
                        bookmarks.set(None);
                        bookmark_offset.set(0);
                    }
                    if history_conflict(&failure)
                        || matches!(&failure, wire::Failure::LocalConflict { .. })
                    {
                        if let Some((local, remote)) = review_context {
                            checkout.set(false);
                            let pinned = PullReview {
                                local,
                                remote,
                                failure,
                            };
                            if review_is_current(
                                &pinned,
                                saved.get_untracked().as_ref(),
                                selected.get_untracked().as_ref(),
                            ) {
                                review.set(Some(pinned));
                            }
                        }
                    }
                }
                Ok(wire::Outcome::Success(success)) => {
                    status.set(note(&success));
                    match success {
                        wire::Success::Bookmarks(page) => bookmarks.set(Some(page)),
                        wire::Success::Browsed(page) | wire::Success::Searched(page) => {
                            let nav = navigation.get_untracked();
                            if nav.query.is_empty() {
                                let mut failure = None;
                                tree.update(|tree| {
                                    if let Err(error) = tree.record(nav.parent(), nav.offset, &page)
                                    {
                                        failure = Some(error);
                                    }
                                });
                                if let Some(error) = failure {
                                    status.set(error);
                                }
                            }
                            navigation.update(|n| n.generation = Some(page.catalog_generation));
                            if !nav.query.is_empty() && nav.offset > 0 {
                                entries.update(|entries| entries.extend(page.entries.into_vec()));
                            } else {
                                entries.set(page.entries.into_vec());
                            }
                            next.set(page.next_offset);
                        }
                        wire::Success::Revisions(page) => history.update(|current| {
                            if let Some(h) = current {
                                h.generation = Some(page.catalog_generation);
                                h.next = page.next_offset;
                                h.rows = page.revisions.into_vec();
                            }
                        }),
                        wire::Success::Queued(push) => {
                            let job = push.job.clone();
                            pending.update(|rows| {
                                rows.retain(|p| p.job != push.job);
                                rows.push(push);
                            });
                            if send_immediately {
                                runner.with_value(|runner| {
                                    if let Some(send) = runner {
                                        send.run(Action::command(wire::Command::ResumePush {
                                            job,
                                        }));
                                    }
                                });
                            }
                        }
                        wire::Success::Pending(page) => {
                            pending.set(page.items.into_vec());
                            pending_next.set(page.next_offset);
                        }
                        wire::Success::Resumed(receipt) => {
                            if let Some((document, revision)) = operation_document.clone() {
                                let label = match &receipt.outcome {
                                    wire::PushOutcome::Applied => "Changes sent",
                                    wire::PushOutcome::Rejected(_) => "Needs review",
                                };
                                sync_note.set(Some((document, revision, label.into())));
                            }
                            pending.update(|rows| match receipt.outcome {
                                wire::PushOutcome::Applied => rows.retain(|p| p.job != receipt.job),
                                wire::PushOutcome::Rejected(rejection) => {
                                    if let Some(p) = rows.iter_mut().find(|p| p.job == receipt.job)
                                    {
                                        p.attempted = true;
                                        p.rejection = Some(rejection);
                                    }
                                }
                            })
                        }
                        wire::Success::CancelledUnattempted { job }
                        | wire::Success::DiscardedRejected { job } => {
                            pending.update(|rows| rows.retain(|p| p.job != job))
                        }
                        wire::Success::Cloned { local, .. } => {
                            recent_local_copy.set(Some((local.id, local.head.id, false)));
                        }
                        wire::Success::Pulled { local } => {
                            recent_local_copy.set(Some((
                                local.id.clone(),
                                local.head.id.clone(),
                                true,
                            )));
                            sync_note.set(Some((
                                local.id,
                                local.head.id,
                                "Latest version saved locally".into(),
                            )));
                        }
                        wire::Success::TreeStarted(tree) | wire::Success::TreeUpdated(tree) => {
                            clone_review.update_status(tree)
                        }
                        wire::Success::TreeParentReview(value) => {
                            clone_review.admit_parent(
                                value,
                                parent_context
                                    == (selected.get_untracked(), destination.get_untracked())
                                    && !locked.get_untracked(),
                            );
                        }
                        wire::Success::TreeParentAccepted(tree) => clone_review.update_status(tree),
                        wire::Success::TreeJobs(page) => {
                            clone_review.set_page(page.items.into_vec(), page.next_offset);
                        }
                        _ => {}
                    }
                }
            }
        });
    });
    runner.set_value(Some(send));
    let browse = Callback::new(move |nav: Navigation| {
        let Some(remote) = selected.get_untracked() else {
            return;
        };
        match nav.command(remote.id) {
            Ok(command) => {
                history.set(None);
                send.run(Action {
                    command,
                    navigation: Some(nav),
                });
            }
            Err(error) => status.set(error),
        }
    });
    let read_history = Callback::new(move |h: History| {
        let Some(remote) = selected.get_untracked() else {
            return;
        };
        let command = wire::Command::ListRevisions {
            remote: remote.id,
            document: h.document.id.clone(),
            page: base::PageRequest {
                offset: h.offset,
                limit: 100,
                expected_catalog_generation: h.generation,
            },
        };
        history.set(Some(h));
        send.run(Action::command(command));
    });
    let submit_key = move |event: leptos::ev::SubmitEvent| {
        event.prevent_default();
        // Clear the actual DOM value before validation or asynchronous dispatch.
        let value = key
            .get()
            .map(|input| {
                let value = input.value();
                input.set_value("");
                value
            })
            .unwrap_or_default();
        let Some(remote) = selected.get_untracked() else {
            status.set("Select a database first.".into());
            return;
        };
        match wire::Secret::new(&value) {
            Ok(secret) => send.run(Action::command(wire::Command::SetCredential {
                remote: remote.id,
                secret,
                retention: if remember.get_untracked() {
                    wire::CredentialRetention::Remember
                } else {
                    wire::CredentialRetention::Session
                },
            })),
            Err(_) => status
                .set("Enter a valid access key (at most 2048 nonspace ASCII characters).".into()),
        }
    };
    let open_saved = Callback::new(
        move |(id, revision): (base::DocumentId, Option<base::RevisionId>)| {
            if !native || busy.get_untracked() || locked.get_untracked() {
                return;
            }
            let local = crate::library::library_client::browser();
            let life = life.get_value();
            let sequence = life.get().wrapping_add(1);
            life.set(sequence);
            busy.set(true);
            status.set(String::new());
            spawn_local(async move {
                let result = async {
                    let reply = local
                        .request(base::Request::OpenDocument { id, revision })
                        .await?;
                    if life.get() != sequence || locked.get_untracked() {
                        return Err(
                            "The local library changed; open the saved version again.".into()
                        );
                    }
                    let (document, revision, payload) = match reply.outcome {
                        base::Outcome::Success(base::Success::Opened {
                            document,
                            revision,
                            payload,
                        }) => (document, revision, payload),
                        base::Outcome::Failure(error) => {
                            return Err(error.message.as_str().to_string());
                        }
                        _ => return Err("Unexpected saved document response.".into()),
                    };
                    let context = local.context().ok_or("Local library is unavailable.")?;
                    on_open
                        .run(crate::library::library_view::Opened {
                            document,
                            revision,
                            payload,
                            remote: crate::library::library_bindings::Remote {
                                server: local.remote_key(),
                                lab: context.lab_id,
                            },
                            guard: crate::library::library_view::OpenGuard::local(
                                life.clone(),
                                sequence,
                            ),
                        })
                        .await?;
                    Ok::<_, String>(())
                }
                .await;
                if life.get() != sequence {
                    return;
                }
                busy.set(false);
                status.set(result.err().unwrap_or_default());
            });
        },
    );
    let push = move |_| {
        let Some(local) = saved.get_untracked() else {
            status.set("Save this plasmid in the local library first.".into());
            return;
        };
        if local.dirty {
            status.set("Save current changes to the local library before pushing.".into());
            return;
        }
        let Some(remote) = selected.get_untracked() else {
            return;
        };
        send.run(Action::command(wire::Command::QueuePush {
            local_document: local.id,
            expected_local_revision: local.revision,
            remote: remote.id,
        }));
    };
    let pull = move |_| {
        let Some(local) = saved.get_untracked() else {
            return;
        };
        if local.dirty {
            status.set("Save current changes to the local library before pulling.".into());
            return;
        }
        let Some(remote) = selected.get_untracked() else {
            return;
        };
        review.set(None);
        send.run(Action::command(wire::Command::Pull {
            local_document: local.id,
            expected_local_revision: local.revision,
            remote: remote.id,
            mode: wire::PullMode::CleanFastForward,
        }));
    };
    let accept_checkout = Callback::new(move |()| {
        let Some(pinned) = review.get_untracked() else {
            return;
        };
        if !checkout.get_untracked()
            || !history_conflict(&pinned.failure)
            || !review_is_current(
                &pinned,
                saved.get_untracked().as_ref(),
                selected.get_untracked().as_ref(),
            )
        {
            status.set(
                "The reviewed selection changed. Review a fresh clean pull before checkout.".into(),
            );
            checkout.set(false);
            return;
        }
        checkout.set(false);
        review.set(None);
        send.run(Action::command(wire::Command::Pull {
            local_document: pinned.local.id,
            expected_local_revision: pinned.local.revision,
            remote: pinned.remote.id,
            mode: wire::PullMode::ExplicitCheckout,
        }));
    });
    view! {
        <Show when=move||native>
        <details class="lab-library-pane remote-library-pane store-tree" on:toggle=move |event| {
            let details = event_target::<web_sys::HtmlElement>(&event);
            if details.has_attribute("open") && tree.with_untracked(|tree| tree.rows().is_empty()) && !busy.get_untracked() {
                browse.run(Navigation::default());
            }
        }><summary>{move ||store_name.get_value()}</summary>
            <details class="store-connection-settings"><summary>"Connection settings"</summary>
            <crate::library::remote_removal_view::RemoteRemovalView
                client=client.get_value() selected busy locked
                on_removed=Callback::new(move |id: wire::RemoteId| {
                    remotes.update(|items|items.retain(|remote|remote.id!=id));
                    if selected.with_untracked(|remote|remote.as_ref().is_some_and(|remote|remote.id==id)) {
                        selected.set(None); navigation.set(Navigation::default()); entries.set(vec![]); history.set(None); recent_local_copy.set(None);
                    }
                    status.set("Connection removed.".into());
                    on_removed.run(id);
                })
            />
                <p class="helper">{move||selected.get().map(|r|format!("{} · {}",r.endpoint.as_str(),r.expected_lab.as_str())).unwrap_or_default()}</p>
                <details><summary>"Access key"</summary>
                    <form class="library-connect" on:submit=submit_key>
                        <label>"Access key"<input node_ref=key type="password" autocomplete="off" maxlength="2048" aria-label="Database access key" disabled=move||busy.get()||locked.get()/></label>
                        <label><input type="checkbox" prop:checked=move||remember.get() on:change=move|e|remember.set(event_target_checked(&e))/>"Remember in native credential vault"</label>
                        <p class="helper">"Unchecked: native session memory only. The field clears on submit."</p>
                        <button class="button secondary" type="submit" disabled=move||busy.get()||locked.get()>"Store key"</button>
                    </form>
                    <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let Some(r)=selected.get_untracked(){send.run(Action::command(wire::Command::CredentialStatus{remote:r.id}));}>"Credential status"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let Some(r)=selected.get_untracked(){send.run(Action::command(wire::Command::ClearSession{remote:Some(r.id)}));}>"Clear session key"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let Some(r)=selected.get_untracked(){send.run(Action::command(wire::Command::DeleteCredential{remote:r.id}));}>"Forget key"</button>
                </details>
            </details>
            <Show when=move||selected.with(Option::is_some)>
                <section class="store-tree-content">
                    <form class="library-search" on:submit=move|e|{e.prevent_default();browse.run(Navigation{query:query.get_untracked(),..Default::default()});}>
                        <input type="search" aria-label="Search remote plasmids" maxlength="256" placeholder="Find plasmids or workflows" prop:value=move||query.get() on:input=move|e|query.set(event_target_value(&e))/>
                        <button type="submit" class="text-tool" disabled=move||busy.get()||locked.get()>"Find"</button>
                    </form>
                    <ul class="lab-library-entries library-tree" role="tree" aria-label="Connected library folders" on:keydown=super::library_tree_menu::keyboard>{move || {
                        let rows = if navigation.with(|nav| !nav.query.is_empty()) {
                            entries.get().into_iter().filter(|entry|matches!(entry,base::Entry::Document(_))).map(|entry| super::library_tree::TreeRow {
                                entry: Some(entry), path: vec![], depth: 0, expanded: false,
                                next_offset: None, generation: None,
                            }).collect()
                        } else { tree.with(|tree| tree.rows()) };
                        rows.into_iter().map(|row| {
                            let path = row.path.clone();
                            let padding = format!("padding-left:{}px", row.depth.saturating_mul(16));
                            let Some(entry) = row.entry else {
                                let offset = row.next_offset;
                                let generation = row.generation;
                                return if let Some(offset) = offset {
                                    view! {<li role="none" style=padding><button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|browse.run(Navigation {path:path.clone(),offset,generation,..Default::default()})>"Load more"</button></li>}.into_any()
                                } else {
                                    view! {<li role="none" style=padding class="library-tree-empty">"Empty folder"</li>}.into_any()
                                };
                            };
                            match entry {
                                base::Entry::Folder(folder) => {
                                    let open = folder.clone();
                                    let clone_folder = folder.clone();
                                    let expanded = row.expanded;
                                    let level = row.depth.saturating_add(1).to_string();
                                    view! {<li role="treeitem" attr:aria-level=level aria-expanded=expanded.to_string() style=padding class="library-folder" on:contextmenu=move |event|if !busy.get_untracked()&&!locked.get_untracked(){super::library_tree_menu::open(event)}>
                                        <button class="library-entry-name" disabled=move ||busy.get()||locked.get() on:click=move |_| {
                                            let mut expanded = false;
                                            tree.update(|tree| expanded=tree.toggle(&open.id));
                                            if expanded {
                                                query.set(String::new());
                                                browse.run(Navigation {path:path.clone(),..Default::default()});
                                            }
                                        }><span aria-hidden="true">{if expanded {"▾"} else {"▸"}}</span>{folder.name.into_string()}</button>
                                        <details class="library-entry-menu" data-transient-menu="" on:toggle=super::library_tree_menu::reset_closed><summary aria-label="Folder actions">"⋯"</summary><div>
                                            <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|if let Some(remote)=selected.get_untracked() {
                                                send.run(Action::command(wire::Command::BeginTreeClone {
                                                    remote:remote.id,root:wire::TreeRoot::Folder {id:clone_folder.id.clone(),parent:clone_folder.parent.clone()},
                                                    destination:destination.get_untracked(),limits:wire::TreeLimits::default(),
                                                }));
                                            }>"Make local copy"</button>
                                        </div></details>
                                    </li>}.into_any()
                                }
                                base::Entry::Document(document) => {
                                    let clone_document = document.clone();
                                    let history_document = document.clone();
                                    let is_workflow = document.head.kind == base::PayloadKind::CloningWorkflow;
                                    let name = document.name.into_string();
                                    let action_label = format!("Actions for {name}");
                                    let level = row.depth.saturating_add(1).to_string();
                                    view! {<li role="treeitem" attr:aria-level=level style=padding on:contextmenu=move |event|if !busy.get_untracked()&&!locked.get_untracked(){super::library_tree_menu::open(event)}>
                                        <button class="library-entry-name" title=action_label.clone() aria-label=action_label disabled=move ||busy.get()||locked.get() on:click=super::library_tree_menu::open><span aria-hidden="true">{if is_workflow {"⇢"} else {"○"}}</span>{name}</button>
                                        <details class="library-entry-menu" data-transient-menu="" on:toggle=super::library_tree_menu::reset_closed><summary aria-label="Document actions">"⋯"</summary><div>
                                            <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|if let Some(remote)=selected.get_untracked() {
                                                send.run(Action::command(wire::Command::CloneDocument {remote:remote.id,document:clone_document.id.clone(),folder:destination.get_untracked()}));
                                            }>"Make local copy"</button>
                                            <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|read_history.run(History {document:history_document.clone(),offset:0,generation:None,next:None,rows:vec![]})>"History"</button>
                                        </div></details>
                                    </li>}.into_any()
                                }
                            }
                        }).collect_view()
                    }}</ul>
                    <Show when=move ||!navigation.with(|nav|nav.query.is_empty())&&next.get().is_some()><button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|if let Some(offset)=next.get_untracked(){let mut nav=navigation.get_untracked();nav.offset=offset;browse.run(nav);}>"More results"</button></Show>
                    <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|{tree.set(Default::default());query.set(String::new());browse.run(Navigation::default());}>"Refresh"</button>
                    <details><summary>"Clone database folders"</summary><p class="helper">"Creates a separate local tree at the selected local destination. Saved local heads are retained."</p><button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|if let Some(r)=selected.get_untracked(){send.run(Action::command(wire::Command::BeginTreeClone{remote:r.id,root:wire::TreeRoot::LabRoot,destination:destination.get_untracked(),limits:wire::TreeLimits::default()}));}>"Begin root tree clone"</button></details>
                </section>
                <Show when=move||history.with(Option::is_some)><details open><summary>"Remote revision history"</summary>
                    <p>{move||history.get().map(|h|h.document.name.into_string()).unwrap_or_default()}</p>
                    <ul>{move||history.get().and_then(|h|selected.get().map(|remote|(h,remote))).map(|(h,remote)|h.rows.into_iter().map(|r|{
                        let target=base::discussion::Target{document:h.document.id.clone(),revision:r.id.clone()};
                        let connection=crate::library::library_discussion_client::Client::Remote{client:client.get_value(),remote:remote.clone()};
                        view!{<li>{format!("Revision {} · {} · {} bytes",r.number,r.id.as_str(),r.archive_size)}
                            <crate::library::library_discussion_view::LibraryDiscussion target=target client=connection/>
                        </li>}
                    }).collect_view())}</ul>
                    <p class="helper">"Sequence history is immutable. Comments and human review apply to each exact remote revision; cloning fetches its current head."</p>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||history.with(|h|h.as_ref().is_none_or(|h|h.offset==0)) on:click=move|_|if let Some(mut h)=history.get_untracked(){h.offset=h.offset.saturating_sub(100);read_history.run(h);}>"Previous"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||history.with(|h|h.as_ref().is_none_or(|h|h.next.is_none())) on:click=move|_|if let Some(mut h)=history.get_untracked(){if let Some(offset)=h.next{h.offset=offset;read_history.run(h);}}>"Next"</button>
                </details></Show>
                {move ||recent_local_copy.get().map(|(document, revision, updated)|view! {
                    <button class="text-tool" disabled=move ||busy.get()||locked.get() on:click=move |_|open_saved.run((document.clone(),Some(revision.clone())))>{if updated {"Open updated copy"} else {"Open local copy"}}</button>
                })}
                <Show when=move ||saved.with(Option::is_some)><details class="store-sync-controls"><summary>"Sync current document"</summary>
                    <p><strong>{move||saved.get().map(|s|s.name).unwrap_or_else(||"Select a saved local document.".into())}</strong></p>
                    <p class="library-status">{move ||saved.get().map(|saved| {
                        if saved.dirty { return "Local changes not saved".to_owned(); }
                        sync_note.with(|note|note.as_ref().filter(|(id, revision, _)|id==&saved.id&&revision==&saved.revision).map(|(_,_,label)|label.clone()).unwrap_or_else(||"Not checked".into()))
                    }).unwrap_or_default()}</p>
                    <Show when=move||saved.with(|s|s.as_ref().is_some_and(|s|s.dirty))><p class="helper">"Save local changes before syncing."</p></Show>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||saved.with(|s|s.as_ref().is_none_or(|s|s.dirty)) on:click=push>"Send changes"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||saved.with(|s|s.as_ref().is_none_or(|s|s.dirty)) on:click=pull>"Get latest"</button>
                    {move||review.get().map(|pinned|{
                        let can_checkout=history_conflict(&pinned.failure);
                        let conflict=match &pinned.failure {
                            wire::Failure::LocalConflict { .. } => "The local copy changed. Refresh it before trying again.".to_owned(),
                            _ => "Local and lab changes conflict. Your local history is preserved.".into(),
                        };
                        view!{<section class="library-revisions"><div class="library-heading"><strong>"Resolve sync conflict"</strong><button class="text-tool" on:click=move|_|{review.set(None);checkout.set(false);}>"Dismiss"</button></div>
                            <p class="library-status">{conflict}</p>
                            <p class="library-status">{format!("{} · {}",pinned.local.name,pinned.remote.name.as_str())}</p>
                            <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|on_local_change.run(())>"Refresh local copy"</button>
                            {can_checkout.then(||view!{
                                <label><input type="checkbox" prop:checked=move||checkout.get() on:change=move|e|checkout.set(event_target_checked(&e))/>"Keep my local history and use the latest lab version"</label>
                                <button class="text-tool" disabled=move||busy.get()||locked.get()||!checkout.get()||review.with(|r|r.as_ref().is_none_or(|r|!review_is_current(r,saved.get().as_ref(),selected.get().as_ref()))) on:click=move|_|accept_checkout.run(())>"Get lab version"</button>
                            })}
                        </section>}
                    })}
                    <p class="helper">"Get latest saves to the local library. Open that copy to view it."</p>
                </details></Show>
            </Show>
            <details class="store-transfer-history"><summary>"Transfers and history"</summary>
            <details><summary>"Saved versions before pull"</summary>
                <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{bookmark_offset.set(0);send.run(Action::command(wire::Command::ListBookmarks{page:wire::LocalPageRequest::default(),expected_checkpoint:None}));}>"Refresh"</button>
                <ul class="lab-library-entries">{move||bookmarks.get().map(|page|page.items.into_vec().into_iter().map(|bookmark|match bookmark{
                    wire::Bookmark::Snapshot{name,local_document,revision}=>view!{<li><div><strong>{name.into_string()}</strong><p class="library-status">"Saved before checkout"</p>
                        <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|open_saved.run((local_document.clone(),Some(revision.clone())))>"Open saved version"</button>
                    </div></li>}.into_any(),
                    wire::Bookmark::NativeBranch{name,local_document,local_revision,..}=>view!{<li><div><strong>{name.into_string()}</strong><p class="library-status">"Saved before incoming changes"</p>
                        <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|open_saved.run((local_document.clone(),Some(local_revision.clone())))>"Open saved version"</button>

                    </div></li>}.into_any(),
                }).collect_view())}</ul>
                <Show when=move||bookmarks.with(|p|p.as_ref().is_some_and(|p|p.items.is_empty()))><p class="helper">"No retained branch bookmarks in this repository."</p></Show>
                <div class="library-pages"><button class="text-tool" disabled=move||busy.get()||locked.get()||bookmark_offset.get()==0||bookmarks.with(Option::is_none) on:click=move|_|if let Some(page)=bookmarks.get_untracked(){let offset=bookmark_offset.get_untracked().saturating_sub(100);bookmark_offset.set(offset);send.run(Action::command(wire::Command::ListBookmarks{page:wire::LocalPageRequest{offset,limit:100},expected_checkpoint:page.checkpoint}));}>"Previous"</button>
                    <button class="text-tool" disabled=move||busy.get()||locked.get()||bookmarks.with(|p|p.as_ref().is_none_or(|p|p.next_offset.is_none())) on:click=move|_|if let Some(page)=bookmarks.get_untracked(){if let Some(offset)=page.next_offset{bookmark_offset.set(offset);send.run(Action::command(wire::Command::ListBookmarks{page:wire::LocalPageRequest{offset,limit:100},expected_checkpoint:page.checkpoint}));}}>"Next"</button></div>
            </details>
            <crate::platform::native_publication_view::NativePublicationControls client=client.get_value() saved selected destination locked busy on_queued=Callback::new(move|()|{pending_offset.set(0);send.run(Action::command(wire::Command::Pending{page:wire::LocalPageRequest::default()}));})/>
            <details><summary>"Pending pushes"</summary>
                <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{pending_offset.set(0);send.run(Action::command(wire::Command::Pending{page:wire::LocalPageRequest::default()}));}>"Refresh pending"</button>
                <ul class="lab-library-entries">{move||pending.get().into_iter().filter(|push|selected.with(|remote|remote.as_ref().is_some_and(|remote|remote.id==push.remote))).map(|p|{
                    let resume=p.job.clone();let cancel=p.job.clone();let discard=p.job.clone();
                    let can_cancel=!p.attempted;let rejected=p.rejection.is_some();
                    let target = p.target_name.as_ref().map(|name|name.as_str()).unwrap_or(match &p.target {wire::LocalTarget::Document(_)=>"Plasmid",wire::LocalTarget::Folder(_)=>"Folder",wire::LocalTarget::DeletedFolder(_)=>"Deleted folder"}).to_owned();
                    let database = remotes.with(|rows|rows.iter().find(|remote|remote.id==p.remote).map(|remote|remote.name.as_str().to_owned())).unwrap_or_else(||"Database".into());
                    let progress = if rejected {"Needs review"} else if p.attempted {"Confirmation needed"} else {"Ready to send"};
                    let reason=p.rejection.map(|rejection|rejection.message.into_string()).unwrap_or_default();
                    let open = match p.target {wire::LocalTarget::Document(id)=>Some((id,p.local_revision)),_=>None};
                    view!{<li><div><strong>{target}</strong><p class="library-status">{format!("{database} · {progress}")}</p><p class="helper">{reason}</p>
                        {open.map(|(id,revision)|view!{<button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|open_saved.run((id.clone(),revision.clone()))>"Review saved version"</button>})}
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||rejected on:click=move|_|send.run(Action::command(wire::Command::ResumePush{job:resume.clone()}))>{if can_cancel {"Send"} else {"Retry / confirm"}}</button>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||!can_cancel on:click=move|_|send.run(Action::command(wire::Command::CancelUnattempted{job:cancel.clone()}))>"Cancel"</button>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||!rejected on:click=move|_|send.run(Action::command(wire::Command::DiscardRejected{job:discard.clone()}))>"Dismiss rejected transfer"</button>
                    </div></li>}
                }).collect_view()}</ul>
                <p class="helper">"An interrupted request may already have committed remotely. Resume checks its durable receipt; attempted pushes cannot be cancelled."</p>
                <button class="text-tool" disabled=move||busy.get()||locked.get()||pending_offset.get()==0 on:click=move|_|{let offset=pending_offset.get_untracked().saturating_sub(100);pending_offset.set(offset);send.run(Action::command(wire::Command::Pending{page:wire::LocalPageRequest{offset,limit:100}}));}>"Previous"</button>
                <button class="text-tool" disabled=move||busy.get()||locked.get()||pending_next.get().is_none() on:click=move|_|if let Some(offset)=pending_next.get_untracked(){pending_offset.set(offset);send.run(Action::command(wire::Command::Pending{page:wire::LocalPageRequest{offset,limit:100}}));}>"Next"</button>
            </details>
            <details><summary>"Folder clones"</summary>
                <button class="text-tool" disabled=move||busy.get()||locked.get() on:click=move|_|{send.run(Action::command(clone_review.page_request(wire::LocalPageRequest::default())));}>"Refresh folder clones"</button>
                <ul class="lab-library-entries">{move||clone_review.trees.get().into_iter().filter(|tree|selected.with(|remote|remote.as_ref().is_some_and(|remote|remote.id==tree.remote))).map(|t|{
                    let resume=t.job.clone();let retry=t.job.clone();let restart=t.job.clone();let inspect=t.job.clone();let doc_metadata=t.job.clone();let folder_metadata=t.job.clone();
                    let stopped=matches!(t.phase,wire::TreePhase::Complete|wire::TreePhase::Blocked|wire::TreePhase::Invalidated);
                    let blocked=t.phase==wire::TreePhase::Blocked;
                    let restartable=matches!(t.phase,wire::TreePhase::Invalidated|wire::TreePhase::Blocked)&&t.folders_created==0&&t.documents_created==0;
                    let parent_changed=blocked&&matches!(&t.issue,Some(wire::TreeIssue::LocalParentChanged{..}));
                    let label=format!("{} · {} / {} entries copied",transfer_phase(t.phase),u32::from(t.folders_created)+u32::from(t.documents_created),t.scanned_nodes);
                    let issue=t.issue.as_ref().map(transfer_issue).unwrap_or_default();
                    view!{<li><span>{label}</span><p class="helper">{issue}</p><details><summary>"Clone actions"</summary>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||stopped on:click=move|_|send.run(Action::command(wire::Command::ResumeTreeClone{job:resume.clone(),max_steps:1}))>"Resume one step"</button>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||!blocked on:click=move|_|send.run(Action::command(wire::Command::RetryTreeClone{job:retry.clone()}))>"Retry blocked clone"</button>
                        <button class="text-tool" hidden=move||!restartable disabled=move||busy.get()||locked.get()||!restartable on:click=move|_|send.run(Action::command(wire::Command::RestartTreeClone{job:restart.clone()}))>"Restart unapplied scan from current remote catalog"</button>
                        <button class="text-tool" hidden=move||!parent_changed disabled=move||busy.get()||locked.get()||!parent_changed on:click=move|_|send.run(Action::command(wire::Command::InspectTreeParentChange{job:inspect.clone()}))>"Review changed local parent"</button>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||saved.with(|s|s.as_ref().is_none_or(|s|s.dirty)) on:click=move|_|if let Some(s)=saved.get_untracked(){if !s.dirty{send.run(Action::command(wire::Command::QueueTreeDocumentMetadata{job:doc_metadata.clone(),local_document:s.id}));}}>"Queue saved local plasmid metadata"</button>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||destination.get().is_none() on:click=move|_|if let Some(local_folder)=destination.get_untracked(){send.run(Action::command(wire::Command::QueueTreeFolderMetadata{job:folder_metadata.clone(),local_folder}));}>"Queue selected local folder metadata"</button>
                    </details></li>}
                }).collect_view()}</ul>
                {move||clone_review.parent.get().map(|value|{
                    let summary=format!("Destination: {}",value.folder.name.as_str());
                    view!{<div class="library-review"><p>{summary}</p>
                        <p class="helper">"This accepts the displayed local folder rename or placement for future descendant imports. Existing plasmids stay unchanged; acknowledgment does not resume the clone."</p>
                        <label><input type="checkbox" prop:checked=move||clone_review.acknowledged.get() on:change=move|event|clone_review.acknowledged.set(event_target_checked(&event))/>"I reviewed this exact local parent and want the clone to retain it."</label>
                        <button class="text-tool" disabled=move||busy.get()||locked.get()||!clone_review.acknowledged.get() on:click=move|_|{
                            match clone_review.acceptance() {
                                Ok(Some(command)) => send.run(Action::command(command)),
                                Ok(None) => {},
                                Err(message) => status.set(message.into()),
                            }
                        }>"Acknowledge reviewed parent"</button>
                        <button class="text-tool" disabled=move||busy.get() on:click=move|_|{clone_review.clear_parent();}>"Dismiss parent review"</button>
                    </div>}
                })}
                <p class="helper">"Clones preserve their scanned revisions and completed local edits. Metadata actions require membership in this clone and never turn its local mount into a remote move."</p>
                <button class="text-tool" disabled=move||busy.get()||locked.get()||clone_review.offset.get()==0 on:click=move|_|{let offset=clone_review.offset.get_untracked().saturating_sub(100);send.run(Action::command(clone_review.page_request(wire::LocalPageRequest{offset,limit:100})));}>"Previous"</button>
                <button class="text-tool" disabled=move||busy.get()||locked.get()||clone_review.next.get().is_none() on:click=move|_|if let Some(offset)=clone_review.next.get_untracked(){send.run(Action::command(clone_review.page_request(wire::LocalPageRequest{offset,limit:100})));}>"Next"</button>
            </details>
            </details>
            <p class="library-status" role="status" aria-live="polite">{move||status.get()}</p>
        </details>
        </Show>
    }
}

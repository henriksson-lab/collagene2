//! Native-generated protocol display with source-bound preview/export lifetimes.
use super::{
    protocol_model::{ProtocolSource, sandbox_document},
    view::Handle,
};
use crate::platform::analysis::{PreparedArtifact, prepare_artifact_cancellable};
use collagene_core::protocol::request::Request;
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone)]
struct Preview {
    session_epoch: u64,
    revision: u64,
    document: String,
}

#[derive(Default)]
struct ProtocolTask {
    alive: Option<Arc<AtomicBool>>,
    artifact: Option<PreparedArtifact>,
}
impl ProtocolTask {
    fn cancel(&mut self) {
        if let Some(alive) = self.alive.take() {
            alive.store(false, Ordering::Relaxed);
        }
        if let Some(artifact) = self.artifact.take() {
            artifact.cancel();
        }
    }
    fn start(&mut self, alive: Arc<AtomicBool>) {
        self.cancel();
        self.alive = Some(alive);
    }
}
fn capture(handle: Handle) -> Result<(u64, ProtocolSource), String> {
    if !untrack(crate::library::library_client::analysis_connection).1 {
        return Err("Signing in…".into());
    }
    handle.controller.entries.with_untracked(|entries| {
        let entry = entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .ok_or("Workflow is unavailable.")?;
        if let Some(error) = entry
            .primer_conditions_draft
            .as_ref()
            .and_then(|draft| draft.prepare().err())
        {
            return Err(error);
        }
        if entry.running {
            return Err("Updating protocol…".into());
        }
        ProtocolSource::capture(&entry.data, entry.assessment.as_ref())
            .map(|source| (entry.revision, source))
    })
}
fn guard(
    handle: Handle,
    revision: u64,
    source: &ProtocolSource,
    alive: &AtomicBool,
    connection: (u64, bool),
) -> Result<(), String> {
    if !alive.load(Ordering::Relaxed)
        || !connection.1
        || untrack(crate::library::library_client::analysis_connection) != connection
    {
        return Err("Protocol request cancelled.".into());
    }
    let current = handle
        .controller
        .entries
        .try_with_untracked(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .is_some_and(|entry| {
                    entry.revision == revision
                        && entry
                            .primer_conditions_draft
                            .as_ref()
                            .is_none_or(|draft| draft.prepare().is_ok())
                        && !entry.running
                        && ProtocolSource::is_ready(&entry.data, entry.assessment.as_ref())
                        && entry
                            .assessment
                            .as_ref()
                            .and_then(|assessment| assessment.protocol_target.as_ref())
                            .is_some_and(|target| target.revision() == source.target.revision())
                        && source.matches(&entry.data)
                })
        })
        .unwrap_or(false);
    if current {
        Ok(())
    } else {
        Err("Workflow changed before the protocol was ready.".into())
    }
}

#[component]
pub(super) fn ProtocolView(handle: Handle) -> impl IntoView {
    let preview = RwSignal::new(None::<Preview>);
    let notice = RwSignal::new(String::new());
    let preview_busy = RwSignal::new(false);
    let export_busy = RwSignal::new(false);
    let preview_task = StoredValue::new_local(ProtocolTask::default());
    let export_task = StoredValue::new_local(ProtocolTask::default());
    let export_key = StoredValue::new(None::<(bool, String)>);
    // Native resolution changes running/assessment without changing edit revision.
    let identity = Memo::new(move |_| {
        let connection = crate::library::library_client::analysis_connection();
        let entry = handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| {
                    (
                        entry.revision,
                        entry.running,
                        ProtocolSource::is_ready(&entry.data, entry.assessment.as_ref()),
                    )
                })
        });
        (connection, entry)
    });
    Effect::new(move |_| {
        let (connection, _) = identity.get();
        preview_task.update_value(ProtocolTask::cancel);
        export_task.update_value(ProtocolTask::cancel);
        export_key.set_value(None);
        preview.set(None);
        preview_busy.set(false);
        export_busy.set(false);
        if !connection.1 {
            notice.set("Signing in…".into());
            return;
        }
        let (revision, source) = match capture(handle) {
            Ok(source) => source,
            Err(error) => {
                notice.set(error);
                return;
            }
        };
        let alive = Arc::new(AtomicBool::new(true));
        preview_task.update_value(|task| task.start(alive.clone()));
        preview_busy.set(true);
        notice.set("Preparing protocol…".into());
        spawn_local(async move {
            let current = || guard(handle, revision, &source, &alive, connection);
            let result = async {
                let prepared = prepare_artifact_cancellable(
                    Request {
                        id: 0,
                        revision: source.fingerprint.clone(),
                        job: source.html_job(),
                    },
                    alive.clone(),
                )
                .await?;
                current()?;
                if prepared.metadata().source_revision.as_str() != source.fingerprint {
                    return Err("Protocol belongs to another product.".into());
                }
                preview_task.update_value(|task| task.artifact = Some(prepared.clone()));
                let document = prepared.preview_html(&current).await?;
                current()?;
                sandbox_document(document)
            }
            .await;
            if current().is_err() {
                return;
            }
            preview_busy.set(false);
            match result {
                Ok(document) => {
                    preview.set(Some(Preview {
                        session_epoch: connection.0,
                        revision,
                        document,
                    }));
                    notice.set(String::new());
                }
                Err(error) => notice.set(format!("Could not prepare protocol: {error}")),
            }
            preview_task.update_value(ProtocolTask::cancel);
        });
    });
    on_cleanup(move || {
        preview_task.update_value(ProtocolTask::cancel);
        export_task.update_value(ProtocolTask::cancel);
    });
    let export = Callback::new(move |pdf: bool| {
        if preview_busy.get_untracked() || export_busy.get_untracked() {
            return;
        }
        let (revision, source) = match capture(handle) {
            Ok(source) => source,
            Err(error) => {
                notice.set(error);
                return;
            }
        };
        let connection = untrack(crate::library::library_client::analysis_connection);
        // Preserve the prepared artifact's operation ID after an uncertain save
        // response. Retrying the same format/source repeats the exact commit.
        let key = (pdf, source.fingerprint.clone());
        let retry = (export_key.get_value().as_ref() == Some(&key))
            .then(|| export_task.with_value(|task| task.artifact.clone().zip(task.alive.clone())))
            .flatten();
        let (prepared_retry, alive) = match retry {
            Some((artifact, alive)) => (Some(artifact), alive),
            None => {
                let alive = Arc::new(AtomicBool::new(true));
                export_task.update_value(|task| task.start(alive.clone()));
                (None, alive)
            }
        };
        export_key.set_value(Some(key));
        export_busy.set(true);
        notice.set("Preparing export…".into());
        spawn_local(async move {
            let current = || guard(handle, revision, &source, &alive, connection);
            let result = async {
                let prepared = match prepared_retry {
                    Some(prepared) => prepared,
                    None => {
                        prepare_artifact_cancellable(
                            Request {
                                id: 0,
                                revision: source.fingerprint.clone(),
                                job: if pdf {
                                    source.pdf_job()
                                } else {
                                    source.html_job()
                                },
                            },
                            alive.clone(),
                        )
                        .await?
                    }
                };
                current()?;
                if prepared.metadata().source_revision.as_str() != source.fingerprint {
                    return Err("Protocol belongs to another product.".into());
                }
                export_task.update_value(|task| task.artifact = Some(prepared.clone()));
                prepared.save(&current).await
            }
            .await;
            if current().is_err() {
                return;
            }
            export_busy.set(false);
            let failed = result.is_err();
            notice.set(
                result
                    .err()
                    .map(|error| format!("Could not download protocol: {error}"))
                    .unwrap_or_default(),
            );
            if !failed || export_task.with_value(|task| task.artifact.is_none()) {
                export_task.update_value(ProtocolTask::cancel);
                export_key.set_value(None);
            }
        });
    });
    let unavailable = move || {
        let (connection, entry) = identity.get();
        !connection.1
            || preview_busy.get()
            || export_busy.get()
            || entry.is_none_or(|(_, running, assessed)| running || !assessed)
    };
    view! {
        <section class="wf-protocol" aria-label="Generated cloning protocol">
            <div class="wf-protocol-actions">
                <button class="button secondary" disabled=unavailable on:click=move |_|export.run(false)>"Download HTML"</button>
                <button class="button secondary" disabled=unavailable on:click=move |_|export.run(true)>"Download PDF"</button>
                <Show when=move ||!notice.get().is_empty()><span role="status">{move ||notice.get()}</span></Show>
            </div>
            <Show when=move ||preview.with(|preview|preview.as_ref().is_some_and(|preview|identity.get()==((preview.session_epoch,true),Some((preview.revision,false,true)))))>
                <iframe class="wf-protocol-frame" title="Cloning protocol" sandbox="" referrerpolicy="no-referrer" srcdoc=move ||preview.with(|preview|preview.as_ref().map(|preview|preview.document.clone()).unwrap_or_default())/>
            </Show>
        </section>
    }
}

//! Native archive export and atomic browser replacement with a recovery slot.
use crate::io::download::download;
use crate::platform::storage;
use crate::workspace::session::decode_workspace;
use crate::workspace::session::encode_workspace;
use collagene_core::documents::workspace::Workspace;
use leptos::{html, prelude::*};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use std::{cell::RefCell, rc::Rc};
use wasm_bindgen_futures::{JsFuture, spawn_local};

enum Replacement {
    Archive(Vec<u8>),
    CurrentDocuments,
}
#[component]
pub fn WorkspacePanel(
    snapshot: Callback<(), Result<Workspace, String>>,
    validate: Callback<Workspace, Result<(), String>>,
    on_restore: Callback<Workspace>,
    db: StoredValue<Option<crate::platform::storage::Database>, LocalStorage>,
    busy: RwSignal<bool>,
    loaded: RwSignal<bool>,
    recovery: RwSignal<bool>,
    save_generation: RwSignal<u64>,
    message: RwSignal<String>,
) -> impl IntoView {
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    let pending = StoredValue::new_local(Rc::new(RefCell::new(None::<storage::Transaction>)));
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(transaction) = pending.get_value().borrow().as_ref() {
            let _ = transaction.abort();
        }
    });
    let input = NodeRef::<html::Input>::new();
    let status = RwSignal::new(String::new());
    let exporting = RwSignal::new(false);
    let retained_original = RwSignal::new(false);
    // This callback locks editing before any await. Validate the new UI state
    // before changing either storage slot; commit both slots in one transaction.
    let replace_alive = alive.clone();
    let replace = Callback::new(move |replacement: Replacement| {
        if busy.get_untracked() {
            return;
        }
        let Some(database) = db.get_value() else {
            status.set("Local storage is unavailable.".into());
            return;
        };
        let recovering = !loaded.get_untracked();
        let backup = if !recovering || matches!(&replacement, Replacement::CurrentDocuments) {
            match snapshot.run(()) {
                Ok(frame) => Some(frame),
                Err(error) => {
                    status.set(error);
                    return;
                }
            }
        } else {
            None
        };
        busy.set(true);
        let generation = save_generation.get_untracked().wrapping_add(1);
        save_generation.set(generation);
        status.set("Checking workspace…".into());
        let alive = replace_alive.clone();
        let transaction = pending.get_value();
        spawn_local(async move {
            let guard = || -> Result<(), String> {
                if !alive.load(Ordering::Relaxed)
                    || save_generation.try_get_untracked() != Some(generation)
                {
                    return Err("Workspace replacement cancelled.".into());
                }
                Ok(())
            };
            let result = async {
                // Unsupported originals remain opaque. Never substitute the
                // in-memory example for the actual stored recovery body.
                let original = if recovering {
                    Some(
                        storage::load(&database)
                            .await?
                            .ok_or("The stored original is unavailable.")?,
                    )
                } else {
                    None
                };
                guard()?;
                let (frame, bytes) = match replacement {
                    Replacement::Archive(bytes) => {
                        let frame = decode_workspace(bytes.clone(), u32::MAX - 1).await?;
                        guard()?;
                        validate.run(frame.clone())?;
                        (frame, bytes)
                    }
                    Replacement::CurrentDocuments => {
                        let frame = backup
                            .as_ref()
                            .ok_or("Current documents are unavailable.")?
                            .clone();
                        validate.run(frame.clone())?;
                        let bytes = encode_workspace(frame.clone(), u32::MAX - 1).await?;
                        (frame, bytes)
                    }
                };
                guard()?;
                if let Some(original) = original {
                    storage::recover_workspace_cancellable(
                        &database,
                        &bytes,
                        &original,
                        transaction,
                    )
                    .await?;
                } else {
                    let previous = encode_workspace(
                        backup.ok_or("Previous workspace is unavailable.")?,
                        u32::MAX - 2,
                    )
                    .await?;
                    guard()?;
                    storage::replace_workspace_cancellable(
                        &database,
                        &bytes,
                        &previous,
                        transaction,
                    )
                    .await?;
                }
                Ok::<_, String>(frame)
            }
            .await;
            // A committed write reaches the App even if its modal has closed.
            // Disposed App signals are never accessed after an asynchronous wait.
            if save_generation.try_get_untracked().is_none() {
                return;
            }
            match result {
                Ok(frame) => {
                    loaded.set(true);
                    recovery.set(false);
                    on_restore.run(frame);
                    message.set(
                        if recovering {
                            "Original retained in Workspace recovery."
                        } else {
                            "Workspace restored."
                        }
                        .into(),
                    );
                    if alive.load(Ordering::Relaxed) {
                        retained_original.set(recovering);
                        status.set(String::new());
                    }
                }
                Err(error) => {
                    if alive.load(Ordering::Relaxed) {
                        status.set(format!("Workspace was not replaced. {error}"));
                    }
                }
            }
            busy.set(false);
        });
    });
    let open_alive = alive.clone();
    let open = move |event: web_sys::Event| {
        let target = event_target::<web_sys::HtmlInputElement>(&event);
        let file = target.files().and_then(|files| files.get(0));
        target.set_value("");
        let Some(file) = file else {
            return;
        };
        if file.size() > 64.0 * 1024.0 * 1024.0 {
            status.set("Workspace archive exceeds 64 MiB.".into());
            return;
        }
        let alive = open_alive.clone();
        spawn_local(async move {
            let result = JsFuture::from(file.array_buffer()).await;
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            match result {
                Ok(buffer) => replace.run(Replacement::Archive(
                    js_sys::Uint8Array::new(&buffer).to_vec(),
                )),
                Err(_) => status.set("Workspace file could not be read.".into()),
            }
        });
    };
    let export_alive = alive.clone();
    let export = move |_| {
        if exporting.get_untracked() || busy.get_untracked() {
            return;
        }
        let frame = match snapshot.run(()) {
            Ok(frame) => frame,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        exporting.set(true);
        status.set("Preparing workspace file…".into());
        let alive = export_alive.clone();
        spawn_local(async move {
            let encoded = encode_workspace(frame, u32::MAX - 3).await;
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            let result = match encoded {
                Ok(bytes) => {
                    download(
                        "collagene-workspace.cg2workspace",
                        "application/zip",
                        &bytes,
                    )
                    .await
                }
                Err(error) => Err(error),
            };
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            status.set(match result{Ok(())=>"Workspace file prepared with document history, candidates and original evidence.".into(),Err(error)=>error});
            exporting.set(false);
        });
    };
    let original_alive = alive.clone();
    let recover = move |_| {
        let Some(database) = db.get_value() else {
            status.set("Browser storage is unavailable.".into());
            return;
        };
        let alive = alive.clone();
        spawn_local(async move {
            let result = storage::load_previous(&database).await;
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            match result {
                Ok(Some(bytes)) => {
                    retained_original.set(true);
                    replace.run(Replacement::Archive(bytes));
                }
                Ok(None) => status.set("No previous workspace has been retained yet.".into()),
                Err(error) => status.set(error),
            }
        });
    };
    let save_original = move |_| {
        let Some(database) = db.get_value() else {
            status.set("Local storage is unavailable.".into());
            return;
        };
        if exporting.get_untracked() || busy.get_untracked() {
            return;
        }
        let current = recovery.get_untracked();
        let alive = original_alive.clone();
        exporting.set(true);
        spawn_local(async move {
            let bytes = if current {
                storage::load(&database).await
            } else {
                storage::load_previous(&database).await
            };
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            let result = match bytes {
                Ok(Some(bytes)) => {
                    download(
                        "collagene-original-workspace.cg2workspace",
                        "application/octet-stream",
                        &bytes,
                    )
                    .await
                }
                Ok(None) => Err("The original workspace is unavailable.".into()),
                Err(error) => Err(error),
            };
            if !alive.load(Ordering::Relaxed) {
                return;
            }
            exporting.set(false);
            status.set(result.err().unwrap_or_default());
        });
    };
    view! {
        <Show when=move ||recovery.get()><p>"The stored workspace could not be opened. The original is unchanged."</p></Show>
        <Show when=move ||recovery.get()||retained_original.get()>
            <button class="button secondary" disabled=move ||busy.get()||exporting.get() on:click=save_original.clone()>"Save original"</button>
        </Show>
        <Show when=move ||recovery.get()>
            <button class="button primary" disabled=move ||busy.get() on:click=move |_|replace.run(Replacement::CurrentDocuments)>"Use current documents"</button>
        </Show>
        <p>"Workspace files include documents, workflows and their history."</p>
        <button class="button primary" disabled=move||busy.get()||exporting.get() on:click=export>"Save workspace file"</button>
        <button class="button secondary" disabled=move||busy.get() on:click=move|_|if let Some(element)=input.get(){element.click();}>"Open workspace file"</button>
        <input node_ref=input type="file" accept=".cg2workspace,application/zip" style="display:none" on:change=open/>
        <button class="button secondary" disabled=move||busy.get() on:click=recover>"Restore previous workspace"</button>
        <p role="status">{move||status.get()}</p>
    }
}

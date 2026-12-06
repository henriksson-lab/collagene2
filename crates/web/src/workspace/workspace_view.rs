//! Explicit portable workspace archives; normal persistence belongs to individual records.
use crate::io::download::download;
use crate::workspace::session::{decode_workspace, encode_workspace};
use collagene_core::{
    documents::workspace::Workspace, material::lineage::workspace_receipt_fingerprint,
};
use leptos::{html, prelude::*};
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::{JsFuture, spawn_local};

#[component]
pub fn WorkspacePanel(
    snapshot: Callback<(), Result<Workspace, String>>,
    validate: Callback<Workspace, Result<(), String>>,
    on_restore: Callback<Workspace>,
    busy: RwSignal<bool>,
    message: RwSignal<String>,
) -> impl IntoView {
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let owns_lock = StoredValue::new_local(Rc::new(Cell::new(false)));
    on_cleanup(move || {
        alive.with_value(|alive| alive.set(false));
        generation.with_value(|generation| generation.set(generation.get().wrapping_add(1)));
        if owns_lock.with_value(|owns| owns.replace(false)) && busy.try_get_untracked().is_some() {
            busy.set(false);
        }
    });
    let input = NodeRef::<html::Input>::new();
    let status = RwSignal::new(String::new());
    let exporting = RwSignal::new(false);
    let open = move |event: web_sys::Event| {
        let target = event_target::<web_sys::HtmlInputElement>(&event);
        let file = target.files().and_then(|files| files.get(0));
        target.set_value("");
        let Some(file) = file else {
            return;
        };
        if busy.get_untracked() {
            return;
        }
        if file.size() > 64.0 * 1024.0 * 1024.0 {
            status.set("Workspace archive exceeds 64 MiB.".into());
            return;
        }
        let fingerprint = match snapshot.run(()).and_then(|frame| {
            workspace_receipt_fingerprint(&frame).map_err(|error| error.to_string())
        }) {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let alive = alive.get_value();
        let generation = generation.get_value();
        let owns_lock = owns_lock.get_value();
        let token = generation.get().wrapping_add(1);
        generation.set(token);
        owns_lock.set(true);
        busy.set(true);
        status.set("Opening workspace…".into());
        spawn_local(async move {
            let guard = || -> Result<(), String> {
                if !alive.get() || generation.get() != token {
                    return Err("Workspace import cancelled.".into());
                }
                if workspace_receipt_fingerprint(&snapshot.run(())?)
                    .map_err(|error| error.to_string())?
                    != fingerprint
                {
                    return Err("The workspace changed. Open the file again.".into());
                }
                Ok(())
            };
            let result = async {
                let buffer = JsFuture::from(file.array_buffer())
                    .await
                    .map_err(|_| "Workspace file could not be read.")?;
                guard()?;
                let frame =
                    decode_workspace(js_sys::Uint8Array::new(&buffer).to_vec(), u32::MAX - 1)
                        .await?;
                guard()?;
                validate.run(frame.clone())?;
                guard()?;
                on_restore.run(frame);
                Ok::<_, String>(())
            }
            .await;
            if !alive.get() || generation.get() != token {
                return;
            }
            if owns_lock.replace(false) {
                busy.set(false);
            }
            match result {
                Ok(()) => {
                    status.set(String::new());
                    message.set("Workspace opened.".into());
                }
                Err(error) => status.set(error),
            }
        });
    };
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
        let alive = alive.get_value();
        spawn_local(async move {
            let encoded = encode_workspace(frame, u32::MAX - 3).await;
            if !alive.get() {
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
            if !alive.get() {
                return;
            }
            exporting.set(false);
            status.set(result.err().unwrap_or_default());
        });
    };
    view! {
        <p>"Workspace files include documents, workflows and their history."</p>
        <button class="button primary" disabled=move ||busy.get()||exporting.get() on:click=export>"Save workspace file"</button>
        <button class="button secondary" disabled=move ||busy.get()||exporting.get() on:click=move |_|if let Some(element)=input.get(){element.click();}>"Open workspace file"</button>
        <input node_ref=input type="file" accept=".cg2workspace,application/zip" style="display:none" on:change=open/>
        <p role="status">{move ||status.get()}</p>
    }
}

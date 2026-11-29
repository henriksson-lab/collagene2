//! Exact-tenant read-only sequence import through the existing source route.
use collagene_core::formats::sequence::ImportReport;
use collagene_source_gateway::wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, Copy)]
enum Action {
    Connect,
    Import,
    Disconnect,
}
#[component]
pub(super) fn BenchlingImport(
    on_import: Callback<ImportReport, Result<(), String>>,
) -> impl IntoView {
    let client = StoredValue::new_local(crate::io::source_gateway_client::Client::new());
    let tenant = RwSignal::new(String::new());
    let secret = RwSignal::new(String::new());
    let use_token = RwSignal::new(false);
    let sequence_id = RwSignal::new(String::new());
    let rna = RwSignal::new(false);
    let connection = RwSignal::new(None::<wire::BenchlingConnection>);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u64);
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let invalidate = Callback::new(move |()| {
        generation.update(|value| *value = value.wrapping_add(1));
        client.with_value(|client| {
            if let Ok(client) = client {
                client.cancel_active();
            }
        });
        busy.set(false);
        status.set(String::new());
    });
    on_cleanup(move || {
        alive.with_value(|alive| alive.set(false));
        secret.try_set(String::new());
        client.with_value(|client| {
            if let Ok(client) = client {
                client.close();
            }
        });
    });
    let perform = Callback::new(move |action: Action| {
        if busy.get_untracked() && !matches!(action, Action::Disconnect) {
            return;
        }
        if !crate::io::source_gateway_client::credentials_enabled() {
            status.set("Use the desktop application or an HTTPS connection to your lab before connecting a private account.".into());
            return;
        }
        let client = match client.get_value() {
            Ok(client) => client,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let operation = match action {
            Action::Connect => {
                let credential = secret.get_untracked();
                if credential.is_empty() || credential.len() > 4096 {
                    status.set("Enter your Benchling API key or issued access token.".into());
                    return;
                }
                // Remove the UI-held value before awaiting transport. No browser
                // storage, document metadata or export retains this credential.
                secret.set(String::new());
                wire::Operation::ConnectBenchling {
                    tenant_origin: tenant.get_untracked(),
                    credential: if use_token.get_untracked() {
                        wire::BenchlingCredential::AccessToken(credential)
                    } else {
                        wire::BenchlingCredential::ApiKey(credential)
                    },
                }
            }
            Action::Import => {
                let Some(connection) = connection.get_untracked() else {
                    status.set("Connect your Benchling account first.".into());
                    return;
                };
                let id = sequence_id.get_untracked();
                if !id.starts_with("seq_")
                    || id.len() <= 4
                    || id.len() > 128
                    || !id
                        .bytes()
                        .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
                {
                    status.set("Enter the exact sequence API ID beginning with seq_.".into());
                    return;
                }
                wire::Operation::ImportBenchling {
                    connection: connection.handle,
                    kind: if rna.get_untracked() {
                        wire::SequenceKind::Rna
                    } else {
                        wire::SequenceKind::Dna
                    },
                    sequence_id: id,
                }
            }
            Action::Disconnect => {
                invalidate.run(());
                let Some(connection) = connection.get_untracked() else {
                    return;
                };
                wire::Operation::DisconnectBenchling {
                    connection: connection.handle,
                }
            }
        };
        let expected = generation.get_untracked();
        let expected_tenant = tenant.get_untracked();
        let alive = alive.get_value();
        busy.set(true);
        status.set(
            match action {
                Action::Connect => "Connecting private source session…",
                Action::Import => "Retrieving and validating sequence…",
                Action::Disconnect => "Disconnecting…",
            }
            .into(),
        );
        spawn_local(async move {
            let result = client.request(operation).await;
            if !alive.get() || expected != generation.get_untracked() {
                if let Ok(wire::Output::BenchlingConnected(value)) = result {
                    client.disconnect(value.handle);
                }
                return;
            }
            busy.set(false);
            match result {
                Ok(wire::Output::BenchlingConnected(value)) => {
                    let expected = web_sys::Url::new(&expected_tenant)
                        .ok()
                        .map(|url| url.href());
                    if expected.as_deref() != Some(value.tenant_origin.as_str()) {
                        client.disconnect(value.handle);
                        status.set(
                            "The connection belongs to a different tenant. Connect again.".into(),
                        );
                        return;
                    }
                    connection.set(Some(value));
                    status.set("Private connection ready. Credentials are checked by Benchling when a sequence is requested; this step does not test access.".into());
                }
                Ok(wire::Output::Imported(report)) => {
                    if let Err(error) = on_import.run(report) {
                        status.set(error);
                    }
                }
                Ok(wire::Output::BenchlingDisconnected { found }) => {
                    connection.set(None);
                    status.set(if found {
                        "Disconnected. The server released this session's credential."
                    } else {
                        "This connection is no longer available. An expired or replaced connection cannot be reused."
                    }.into());
                }
                Ok(_) => status.set("Unexpected source response. Try again.".into()),
                Err(error) => status.set(error),
            }
        });
    });
    view! {
        <details class="benchling-source-import">
            <summary>"Import a Benchling sequence"</summary>
            <p class="helper">"Read one DNA or RNA sequence by its API ID. Your account must have access to that sequence. This does not import projects, inventory or experimental history."</p>
            <Show when=move || !crate::io::source_gateway_client::credentials_enabled()>
                <p role="status">"Private account connections require the desktop application or an HTTPS lab connection."</p>
            </Show>
            <Show when=move || connection.get().is_none()>
                <label>"Tenant origin"<input type="url" aria-label="Benchling tenant origin" maxlength="256" placeholder="https://your-team.benchling.com" prop:value=move || tenant.get() on:input=move |event| {
                    invalidate.run(());
                    tenant.set(event_target_value(&event));
                }/></label>
                <label>"Credential type"<select aria-label="Benchling credential type" on:change=move |event| {
                    invalidate.run(());
                    use_token.set(event_target_value(&event) == "token");
                    secret.set(String::new());
                }><option value="key">"Personal API key"</option><option value="token">"Issued access token"</option></select></label>
                <label>"Private credential"<input type="password" autocomplete="off" aria-label="Benchling private credential" maxlength="4096" prop:value=move || secret.get() on:input=move |event| {
                    invalidate.run(());
                    secret.set(event_target_value(&event));
                }/></label>
                <p class="helper">"Kept only in the native session for up to 15 minutes. A new connection replaces your previous one. Closing this dialog requests disconnection; if interrupted, expiry still releases it. Not saved in documents or browser storage."</p>
                <button class="button secondary" disabled=move || busy.get() || !crate::io::source_gateway_client::credentials_enabled() on:click=move |_| perform.run(Action::Connect)>"Connect privately"</button>
            </Show>
            {move || connection.get().map(|value| view! {
                <p class="helper">{format!("Connected tenant: {}", value.tenant_origin)}</p>
                <label>"Sequence type"<select aria-label="Benchling sequence type" on:change=move |event| {
                    invalidate.run(());
                    rna.set(event_target_value(&event) == "rna");
                }><option value="dna">"DNA"</option><option value="rna">"RNA"</option></select></label>
                <label>"Sequence API ID"<input aria-label="Benchling sequence API ID" maxlength="128" placeholder="seq_…" prop:value=move || sequence_id.get() on:input=move |event| {
                    invalidate.run(());
                    sequence_id.set(event_target_value(&event));
                }/></label>
                <button class="button primary" disabled=move || busy.get() on:click=move |_| perform.run(Action::Import)>"Import sequence"</button>
                <button class="button secondary" on:click=move |_| perform.run(Action::Disconnect)>"Disconnect"</button>
            })}
            <p role="status">{move || status.get()}</p>
        </details>
    }
}

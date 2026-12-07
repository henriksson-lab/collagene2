//! Personal credentials stay native; the view receives only account labels.
use super::{
    client,
    settings::{ConnectionDraft, ConnectionEditor},
};
use collagene_chat_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::{JsFuture, spawn_local};

#[component]
pub(super) fn PersonalConnections() -> impl IntoView {
    let rows = RwSignal::new(Vec::<RwSignal<ConnectionDraft>>::new());
    let accounts = RwSignal::new(Vec::<wire::ChatGptAccount>::new());
    let catalog = RwSignal::new(wire::ModelCatalog {
        connections: vec![],
    });
    let default_connection = RwSignal::new(None::<String>);
    let enabled = RwSignal::new(true);
    let dirty = RwSignal::new(false);
    let busy = RwSignal::new(false);
    let local = RwSignal::new(crate::platform::desktop_rpc::is_desktop());
    let error = RwSignal::new(String::new());
    let notice = RwSignal::new(String::new());
    let auth_url = RwSignal::new(None::<String>);
    let attempt = RwSignal::new(None::<String>);
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let loaded = RwSignal::new(false);
    let request = StoredValue::new_local(None::<web_sys::AbortController>);
    on_cleanup(move || {
        alive.with_value(|alive| alive.set(false));
        request.with_value(|request| {
            if let Some(request) = request {
                request.abort();
            }
        });
        if let Some(attempt) = attempt.get_untracked() {
            spawn_local(async move {
                if let Ok(controller) = web_sys::AbortController::new() {
                    let _ =
                        client::ask(wire::Request::CancelChatGpt { attempt }, &controller, None)
                            .await;
                }
            });
        }
    });
    let apply = Callback::new(move |settings: wire::PersonalSettings| {
        loaded.set(true);
        rows.set(
            settings
                .connections
                .connections
                .into_iter()
                .map(|value| RwSignal::new(ConnectionDraft::from_settings(value)))
                .collect(),
        );
        accounts.set(settings.accounts);
        local.set(settings.local_sign_in);
        enabled.set(settings.connections.enabled);
        default_connection.set(settings.connections.default_connection);
        dirty.set(false);
        notice.set(settings.notice.unwrap_or_default());
    });
    let send = Callback::new(move |message: wire::Request| {
        if busy.get_untracked() {
            return;
        }
        let Ok(controller) = web_sys::AbortController::new() else {
            error.set("Cannot start AI settings request.".into());
            return;
        };
        request.set_value(Some(controller.clone()));
        busy.set(true);
        error.set(String::new());
        notice.set(String::new());
        generation.with_value(|value| value.set(value.get().wrapping_add(1)));
        let generation = generation.get_value();
        let current_generation = generation.get();
        let alive = alive.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let changes_settings = matches!(
            &message,
            wire::Request::ConfigurePersonal { .. }
                | wire::Request::StartChatGpt { .. }
                | wire::Request::DisconnectChatGpt { .. }
                | wire::Request::RemoveChatGpt { .. }
        );
        spawn_local(async move {
            let current = || {
                alive.get()
                    && generation.get() == current_generation
                    && untrack(crate::library::library_client::analysis_connection) == connection
            };
            let result = async {
                let mut response = client::ask(message, &controller, None).await?;
                if !current() {
                    return Ok(());
                }
                if let wire::Response::ChatGptSignIn { attempt: id, url } = response {
                    attempt.set(Some(id.clone()));
                    auth_url.set(Some(url.clone()));
                    if crate::platform::desktop_rpc::is_desktop() {
                        super::desktop_client::open_sign_in(&url).await?;
                    }
                    loop {
                        if !current() {
                            return Ok(());
                        }
                        let promise = js_sys::Promise::new(&mut |resolve, _| {
                            if let Some(window) = web_sys::window() {
                                let _ = window
                                    .set_timeout_with_callback_and_timeout_and_arguments_0(
                                        resolve.unchecked_ref(),
                                        1000,
                                    );
                            }
                        });
                        let _ = JsFuture::from(promise).await;
                        if controller.signal().aborted() {
                            return Err("Sign-in cancelled.".into());
                        }
                        response = client::ask(
                            wire::Request::PollChatGpt {
                                attempt: id.clone(),
                            },
                            &controller,
                            None,
                        )
                        .await?;
                        if !matches!(response, wire::Response::ChatGptPending) {
                            break;
                        }
                    }
                    if !current() {
                        return Ok(());
                    }
                    attempt.set(None);
                    auth_url.set(None);
                }
                match response {
                    wire::Response::PersonalSettings(settings) => {
                        apply.run(settings);
                        if changes_settings {
                            super::settings_changed();
                        }
                    }
                    wire::Response::ConnectionTest { message, .. } => {
                        notice.set(message);
                        return Ok(());
                    }
                    wire::Response::Models(models) => {
                        catalog.set(super::models::personal_catalog(models));
                        return Ok(());
                    }
                    _ => return Err("Unexpected AI settings response.".into()),
                }
                if let wire::Response::Models(models) = client::ask(
                    wire::Request::Models {
                        refresh: changes_settings,
                    },
                    &controller,
                    None,
                )
                .await?
                {
                    if !current() {
                        return Ok(());
                    }
                    catalog.set(super::models::personal_catalog(models));
                }
                Ok::<_, String>(())
            }
            .await;
            if !current() {
                return;
            }
            if let Err(message) = result {
                error.set(message);
            }
            busy.set(false);
            request.set_value(None);
        });
    });
    send.run(wire::Request::PersonalSettings);
    let cancel = Callback::new(move |()| {
        request.with_value(|request| {
            if let Some(request) = request {
                request.abort();
            }
        });
        busy.set(false);
        auth_url.set(None);
        if let Some(id) = attempt.get_untracked() {
            attempt.set(None);
            send.run(wire::Request::CancelChatGpt { attempt: id });
        }
    });
    let remove = Callback::new(move |id: String| {
        rows.update(|rows| rows.retain(|row| row.with_untracked(|row| row.input.id != id)));
        dirty.set(true);
        if default_connection.get_untracked().as_ref() == Some(&id) {
            default_connection.set(None);
        }
    });
    view! {
        <section class="ai-personal-connections">
            <Show when=move || !error.get().is_empty()>
                <p class="account-error" role="alert">{move || error.get()}</p>
            </Show>
            <Show when=move || !notice.get().is_empty()>
                <p class="ai-settings-status" role="status">{move || notice.get()}</p>
            </Show>
            <div class="ai-settings-actions">
                <button class="button secondary"
                    disabled=move || busy.get() || !loaded.get() || !local.get()
                    on:click=move |_| send.run(wire::Request::StartChatGpt { account: None })>
                    "Continue with ChatGPT"
                </button>
                <Show when=move || !local.get()>
                    <span class="ai-settings-status">
                        "ChatGPT sign-in is available in desktop and local installations. API keys work here."
                    </span>
                </Show>
            </div>
            <Show when=move || auth_url.get().is_some()>
                <div class="ai-settings-actions">
                    <a class="button primary" href=move || auth_url.get().unwrap_or_default()
                        target="_blank" rel="noopener noreferrer"
                        on:click=move |event| {
                            if crate::platform::desktop_rpc::is_desktop() {
                                event.prevent_default();
                                if let Some(url) = auth_url.get_untracked() {
                                    spawn_local(async move {
                                        if let Err(message) = super::desktop_client::open_sign_in(&url).await {
                                            error.set(message);
                                        }
                                    });
                                }
                            }
                        }>
                        "Open ChatGPT sign-in"
                    </a>
                    <button class="text-tool" on:click=move |_| cancel.run(())>"Cancel"</button>
                </div>
            </Show>
            <For each=move || accounts.get()
                key=|account| (account.id.clone(), account.connected, account.label.clone())
                children=move |account| {
                    let reconnect = account.id.clone();
                    let disconnect = account.id.clone();
                    let remove = account.id.clone();
                    let label = if account.connected {
                        account.label
                    } else {
                        format!("{} · Signed out", account.label)
                    };
                    view! {
                        <div class="ai-settings-actions">
                            <span>{label}</span>
                            <button class="text-tool" disabled=move || busy.get()
                                on:click=move |_| send.run(wire::Request::StartChatGpt {
                                    account: Some(reconnect.clone()),
                                })>"Reconnect"</button>
                            <button class="text-tool" disabled=move || busy.get()
                                on:click=move |_| send.run(wire::Request::DisconnectChatGpt {
                                    account: disconnect.clone(),
                                })>"Sign out"</button>
                            <button class="text-tool" disabled=move || busy.get()
                                on:click=move |_| send.run(wire::Request::RemoveChatGpt {
                                    account: remove.clone(),
                                })>"Remove"</button>
                        </div>
                    }
                }/>
            <form on:submit=move |event| {
                event.prevent_default();
                let connections = rows.with_untracked(|rows| {
                    rows.iter().map(|row| row.with_untracked(|row| row.input.clone())).collect()
                });
                rows.with_untracked(|rows| {
                    for row in rows {
                        row.update(|row| row.input.api_key = None);
                    }
                });
                send.run(wire::Request::ConfigurePersonal {
                    connections,
                    default_connection: default_connection.get_untracked(),
                    enabled: enabled.get_untracked(),
                });
            }>
                <For each=move || rows.get() key=|row| *row
                    children=move |row| view! {
                        <ConnectionEditor row catalog admin=Memo::new(|_| true)
                            busy dirty default_connection remove
                            on_test=Callback::new(move |mut selection: wire::ModelChoice| {
                                let Some(id) = wire::personal_connection_id(&selection.connection_id) else {
                                    error.set("Invalid personal connection.".into());
                                    return;
                                };
                                selection.connection_id = id;
                                send.run(wire::Request::TestConnection { selection });
                            })/>
                    }/>
                <div class="ai-settings-actions">
                    <button type="button" class="button secondary"
                        disabled=move || busy.get() || !loaded.get() || (rows.with(Vec::len) >= 8)
                        on:click=move |_| {
                            let id = (1..).map(|i| format!("connection-{i}")).find(|id| {
                                !rows.with_untracked(|rows| {
                                    rows.iter().any(|row| row.with_untracked(|row| &row.input.id == id))
                                })
                            }).expect("bounded connections");
                            rows.update(|rows| rows.push(RwSignal::new(ConnectionDraft {
                                input: wire::ConnectionInput {
                                    id,
                                    name: "OpenAI".into(),
                                    kind: wire::ConnectionKind::OpenAi,
                                    endpoint: "https://api.openai.com/v1".into(),
                                    default_model: String::new(),
                                    api_key: None,
                                    clear_api_key: true,
                                    enabled: true,
                                },
                                has_api_key: false,
                            })));
                            dirty.set(true);
                        }>"Add API connection"</button>
                    <button type="submit" class="button primary"
                        disabled=move || busy.get() || !loaded.get() || !dirty.get()>"Save"</button>
                    <button type="button" class="text-tool"
                        disabled=move || busy.get() || dirty.get()
                        on:click=move |_| send.run(wire::Request::Models { refresh: true })>
                        "Refresh models"
                    </button>
                </div>
            </form>
            <p class="ai-settings-status">
                "API keys use separate provider billing. ChatGPT sign-in uses your eligible plan; it never switches to API billing automatically."
            </p>
        </section>
    }
}

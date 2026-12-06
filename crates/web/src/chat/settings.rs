use super::client;
use collagene_chat_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(crate) fn AiSettings() -> impl IntoView {
    let context = expect_context::<crate::accounts::session::AccountContext>();
    let admin = Memo::new(move |_| context.is_administrator());
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let endpoint = RwSignal::new("https://openllm.scilifelab.se/api".to_owned());
    let model = RwSignal::new("Qwen3-235B-A22B".to_owned());
    let key = RwSignal::new(String::new());
    let enabled = RwSignal::new(true);
    let configured = RwSignal::new(false);
    let loaded = RwSignal::new(false);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let request = StoredValue::new_local(None::<web_sys::AbortController>);
    on_cleanup(move || {
        alive.with_value(|alive| alive.set(false));
        request.with_value(|request| {
            if let Some(controller) = request {
                controller.abort();
            }
        });
    });
    let send = Callback::new(move |message: wire::Request| {
        if busy.get_untracked() || desktop {
            return;
        }
        let Ok(controller) = web_sys::AbortController::new() else {
            error.set("Cannot start AI settings request.".into());
            return;
        };
        generation.with_value(|value| value.set(value.get().wrapping_add(1)));
        let current = generation.get_value().get();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let alive = alive.get_value();
        let generation = generation.get_value();
        request.update_value(|request| {
            if let Some(previous) = request.replace(controller.clone()) {
                previous.abort();
            }
        });
        let changed = matches!(&message, wire::Request::Configure { .. });
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = client::ask(message, &controller, None).await;
            if !alive.get()
                || generation.get() != current
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            busy.set(false);
            match result {
                Ok(wire::Response::Settings(value)) => {
                    endpoint.set(value.endpoint);
                    model.set(value.model);
                    enabled.set(value.enabled);
                    configured.set(value.configured);
                    loaded.set(true);
                    key.set(String::new());
                    if changed {
                        super::settings_changed();
                    }
                }
                Err(message) => error.set(message),
                _ => error.set("Could not load AI settings.".into()),
            }
        });
    });
    if !desktop {
        send.run(wire::Request::Settings);
    }
    view! {<section class="ai-settings">
        <h2>"AI"</h2>
        <Show when=move ||desktop fallback=move ||view!{
            <Show when=move ||!error.get().is_empty()><p class="account-error" role="alert">{move ||error.get()}</p></Show>
            <form on:submit=move |event|{
                event.prevent_default();
                if admin.get_untracked()&&!busy.get_untracked(){
                    let secret=key.get_untracked();
                    let api_key=if secret.is_empty(){None}else{Some(secret)};
                    key.set(String::new());
                    send.run(wire::Request::Configure{endpoint:endpoint.get_untracked(),model:model.get_untracked(),api_key,enabled:enabled.get_untracked()});
                }
            }>
                <p class="ai-settings-status" role="status">{move ||if busy.get(){"Loading…"}else if !loaded.get(){"Unavailable"}else if !enabled.get(){"Disabled"}else if configured.get(){"Configured"}else{"Not configured"}}</p>
                <label>"Endpoint"<input type="url" required prop:value=move ||endpoint.get() readonly=move ||!admin.get() disabled=move ||busy.get() on:input=move |event|endpoint.set(event_target_value(&event))/></label>
                <label>"Model"<input required maxlength="256" prop:value=move ||model.get() readonly=move ||!admin.get() disabled=move ||busy.get() on:input=move |event|model.set(event_target_value(&event))/></label>
                <Show when=move ||admin.get()>
                    <label>"API key"<input type="password" autocomplete="new-password" maxlength="8192" placeholder=move ||if configured.get(){"Leave blank to keep current key"}else{"API key"} prop:value=move ||key.get() disabled=move ||busy.get() on:input=move |event|key.set(event_target_value(&event))/></label>
                    <label class="checkbox-label"><input type="checkbox" prop:checked=move ||enabled.get() disabled=move ||busy.get() on:change=move |event|enabled.set(event_target_checked(&event))/>"Enable AI chat"</label>
                    <button class="button primary" type="submit" disabled=move ||busy.get()||!loaded.get()>"Save"</button>
                </Show>
            </form>
        }><p>"Connect to a lab server to use AI chat."</p></Show>
    </section>}
}

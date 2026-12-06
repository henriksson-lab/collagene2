//! Account-owned planning preferences, independent of administrator connections.
use super::client;
use collagene_chat_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(super) fn PlanningPreferences() -> impl IntoView {
    let context = expect_context::<crate::accounts::session::AccountContext>();
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let draft = RwSignal::new(wire::DEFAULT_PLANNING_INSTRUCTION.to_owned());
    let saved = RwSignal::new(None::<String>);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let request = StoredValue::new_local(None::<web_sys::AbortController>);
    on_cleanup(move || {
        alive.with_value(|value| value.set(false));
        request.with_value(|value| {
            if let Some(controller) = value {
                controller.abort();
            }
        });
    });
    let send = Callback::new(move |message: wire::Request| {
        let Ok(controller) = web_sys::AbortController::new() else {
            error.set("Cannot open personal AI settings.".into());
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
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = client::ask(message, &controller, None).await;
            if !alive.get()
                || generation.get() != current
                || (!desktop
                    && untrack(crate::library::library_client::analysis_connection) != connection)
            {
                return;
            }
            busy.set(false);
            match result {
                Ok(wire::Response::UserPreferences {
                    planning_instruction,
                }) => {
                    draft.set(planning_instruction.clone());
                    saved.set(Some(planning_instruction));
                }
                Err(message) => error.set(message),
                _ => error.set("Could not load personal AI settings.".into()),
            }
        });
    });
    Effect::new(move |_| {
        let _ = context.user.get();
        if !desktop {
            let _ = crate::library::library_client::analysis_connection();
        }
        saved.set(None);
        send.run(wire::Request::UserPreferences);
    });
    view! {<form class="ai-planning-preferences" on:submit=move |event| {
        event.prevent_default();
        if busy.get_untracked()||saved.get_untracked().is_none(){return;}
        let planning_instruction=draft.get_untracked();
        if wire::validate_planning_instruction(&planning_instruction).is_err(){error.set("Planning instructions are too long or contain invalid characters.".into());return;}
        send.run(wire::Request::SaveUserPreferences{planning_instruction});
    }>
        <label>"Your planning instructions"<textarea rows="5" maxlength=wire::MAX_PLANNING_INSTRUCTION_BYTES prop:value=move ||draft.get() disabled=move ||busy.get()||saved.get().is_none() on:input=move |event|draft.set(event_target_value(&event))/></label>
        <Show when=move ||!error.get().is_empty()><p class="account-error" role="alert">{move ||error.get()}</p></Show>
        <div class="ai-settings-actions">
            <button type="submit" class="button primary" disabled=move ||busy.get()||saved.with(|saved|saved.as_ref().is_none_or(|value|value==&draft.get()))>"Save instructions"</button>
            <button type="button" class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::SaveUserPreferences{planning_instruction:wire::DEFAULT_PLANNING_INSTRUCTION.into()})>"Reset to default"</button>
        </div>
    </form>}
}

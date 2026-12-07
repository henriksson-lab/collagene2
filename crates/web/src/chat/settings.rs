//! Administrator-owned connections; ordinary model selection stays in chat.
use super::client;
use collagene_chat_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone)]
pub(super) struct ConnectionDraft {
    pub(super) input: wire::ConnectionInput,
    pub(super) has_api_key: bool,
}
impl ConnectionDraft {
    pub(super) fn from_settings(value: wire::ConnectionSettings) -> Self {
        Self {
            input: wire::ConnectionInput {
                id: value.id,
                name: value.name,
                kind: value.kind,
                endpoint: value.endpoint,
                default_model: value.default_model,
                api_key: None,
                clear_api_key: false,
                enabled: value.enabled,
            },
            has_api_key: value.has_api_key,
        }
    }
}

#[component]
pub(crate) fn AiSettings() -> impl IntoView {
    let personal = RwSignal::new(true);
    view! {<section class="ai-settings"><h2>"AI"</h2><super::preferences::PlanningPreferences/>
    <nav class="ai-settings-actions"><button class="text-tool" aria-pressed=move||personal.get().to_string() on:click=move|_|personal.set(true)>"My connections"</button><button class="text-tool" aria-pressed=move||(!personal.get()).to_string() on:click=move|_|personal.set(false)>"Lab connections"</button></nav>
    <Show when=move||personal.get() fallback=move||view!{<LabConnections/>}><super::personal::PersonalConnections/></Show></section>}
}

#[component]
fn LabConnections() -> impl IntoView {
    let context = expect_context::<crate::accounts::session::AccountContext>();
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let admin = Memo::new(move |_| desktop || context.is_administrator());
    let connections = RwSignal::new(Vec::<RwSignal<ConnectionDraft>>::new());
    let default_connection = RwSignal::new(None::<String>);
    let catalog = RwSignal::new(wire::ModelCatalog {
        connections: Vec::new(),
    });
    let enabled = RwSignal::new(true);
    let loaded = RwSignal::new(false);
    let busy = RwSignal::new(false);
    let dirty = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let test_result = RwSignal::new(String::new());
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
        if busy.get_untracked() {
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
        test_result.set(String::new());
        spawn_local(async move {
            let result = client::ask(message, &controller, None).await;
            if !alive.get()
                || generation.get() != current
                || (!desktop
                    && untrack(crate::library::library_client::analysis_connection) != connection)
            {
                return;
            }
            match result {
                Ok(wire::Response::Settings(value)) => {
                    connections.set(
                        value
                            .connections
                            .into_iter()
                            .map(|value| RwSignal::new(ConnectionDraft::from_settings(value)))
                            .collect(),
                    );
                    default_connection.set(value.default_connection);
                    enabled.set(value.enabled);
                    loaded.set(true);
                    dirty.set(false);
                    if changed {
                        super::settings_changed();
                    }
                    let result = client::ask(
                        wire::Request::Models { refresh: changed },
                        &controller,
                        None,
                    )
                    .await;
                    if !alive.get()
                        || generation.get() != current
                        || (!desktop
                            && untrack(crate::library::library_client::analysis_connection)
                                != connection)
                    {
                        return;
                    }
                    match result {
                        Ok(wire::Response::Models(value)) => catalog.set(value),
                        Err(message) => error.set(message),
                        _ => error.set("Could not load models.".into()),
                    }
                }
                Ok(wire::Response::Models(value)) => catalog.set(value),
                Ok(wire::Response::ConnectionTest {
                    message,
                    tool_calling,
                }) => {
                    test_result.set(if tool_calling {
                        message
                    } else {
                        format!("{message} Tool calling is unavailable.")
                    });
                }
                Err(message) => error.set(message),
                _ => error.set("Could not load AI settings.".into()),
            }
            busy.set(false);
        });
    });
    send.run(wire::Request::Settings);
    let remove = Callback::new(move |id: String| {
        connections.update(|rows| rows.retain(|row| row.with_untracked(|row| row.input.id != id)));
        if default_connection.get_untracked().as_ref() == Some(&id) {
            default_connection.set(None);
        }
        dirty.set(true);
    });
    view! {<section class="ai-settings">
        <h3>"Connections"</h3>
        <Show when=move ||!error.get().is_empty()><p class="account-error" role="alert">{move ||error.get()}</p></Show>
        <Show when=move ||!test_result.get().is_empty()><p class="ai-settings-status" role="status">{move ||test_result.get()}</p></Show>
        <form on:submit=move |event| {
            event.prevent_default();
            if !admin.get_untracked()||busy.get_untracked(){return;}
            let rows=connections.with_untracked(|rows|rows.iter().map(|row|row.with_untracked(|draft|draft.input.clone())).collect());
            connections.with_untracked(|rows|for row in rows {row.update(|draft|draft.input.api_key=None);});
            send.run(wire::Request::Configure { connections:rows, default_connection:default_connection.get_untracked(), enabled:enabled.get_untracked() });
        }>
            <Show when=move ||admin.get()>
                <label class="checkbox-label"><input type="checkbox" prop:checked=move ||enabled.get() disabled=move ||busy.get() on:change=move |event|{enabled.set(event_target_checked(&event));dirty.set(true);}/>"Enable AI chat"</label>
            </Show>
            <Show when=move ||loaded.get()&&connections.with(Vec::is_empty)><p class="ai-settings-status">"No AI connections."</p></Show>
            <For each=move ||connections.get() key=|row|*row children=move |row|view!{
                <ConnectionEditor row catalog admin busy dirty default_connection remove on_test=Callback::new(move |selection|send.run(wire::Request::TestConnection { selection }))/>
            }/>
            <div class="ai-settings-actions">
                <Show when=move ||admin.get()>
                    <button class="button secondary" type="button" disabled=move ||busy.get()||!loaded.get()||(connections.with(Vec::len)>=wire::MAX_CONNECTIONS) on:click=move |_| {
                        let rows=connections.get_untracked();
                        let id=(1..).map(|index|format!("connection-{index}")).find(|id|!rows.iter().any(|row|row.with_untracked(|row|&row.input.id==id))).expect("bounded connections");
                        connections.update(|rows|rows.push(RwSignal::new(ConnectionDraft { input:wire::ConnectionInput { id,name:"Local models".into(),kind:wire::ConnectionKind::OpenAiCompatible,endpoint:"http://127.0.0.1:8000/v1".into(),default_model:String::new(),api_key:None,clear_api_key:true,enabled:true },has_api_key:false })));
                        dirty.set(true);
                    }>"Add connection"</button>
                    <button class="button primary" type="submit" disabled=move ||busy.get()||!loaded.get()||!dirty.get()>"Save"</button>
                </Show>
                <button class="text-tool" type="button" disabled=move ||busy.get()||dirty.get()||!loaded.get() on:click=move |_|send.run(wire::Request::Models { refresh:true })>"Refresh models"</button>
                <Show when=move ||busy.get()><span class="ai-settings-status" role="status">"Loading…"</span></Show>
            </div>
        </form>
        <p class="ai-settings-status">
            <a href="https://openllm.scilifelab.se/" target="_blank" rel="noopener noreferrer">"SciLifeLab Open LLM"</a>
            " provides hosted models. For local models, choose Hugging Face and similar, and connect to a running model server with tool calling."
        </p>
    </section>}
}

#[component]
pub(super) fn ConnectionEditor(
    row: RwSignal<ConnectionDraft>,
    catalog: RwSignal<wire::ModelCatalog>,
    admin: Memo<bool>,
    busy: RwSignal<bool>,
    dirty: RwSignal<bool>,
    default_connection: RwSignal<Option<String>>,
    remove: Callback<String>,
    on_test: Callback<wire::ModelChoice>,
) -> impl IntoView {
    let models = Memo::new(move |_| {
        catalog.with(|catalog| {
            row.with(|row| {
                catalog
                    .connections
                    .iter()
                    .find(|models| models.connection_id == row.input.id)
                    .map(|models| models.models.clone())
                    .unwrap_or_default()
            })
        })
    });
    let discovery_error = Memo::new(move |_| {
        catalog.with(|catalog| {
            row.with(|row| {
                catalog
                    .connections
                    .iter()
                    .find(|models| models.connection_id == row.input.id)
                    .and_then(|models| models.error.clone())
                    .unwrap_or_default()
            })
        })
    });
    let test_model = RwSignal::new(String::new());
    Effect::new(move |_| {
        let available = models.get();
        let current = test_model.get_untracked();
        if !available.contains(&current) {
            let preferred = row.with_untracked(|row| row.input.default_model.clone());
            test_model.set(
                available
                    .iter()
                    .find(|model| **model == preferred)
                    .or_else(|| available.first())
                    .cloned()
                    .unwrap_or_default(),
            );
        }
    });
    view! {<fieldset class="ai-connection">
        <legend>{move ||row.with(|row|row.input.name.clone())}</legend>
        <div class="ai-connection-fields">
            <label>"Name"<input maxlength="128" required prop:value=move ||row.with(|row|row.input.name.clone()) readonly=move ||!admin.get() disabled=move ||busy.get() on:input=move |event|{row.update(|row|row.input.name=event_target_value(&event));dirty.set(true);}/></label>
            <label>"Service"<select prop:value=move ||row.with(|row|match row.input.kind {wire::ConnectionKind::SciLifeLab=>"scilifelab",wire::ConnectionKind::OpenAiCompatible=>"local",wire::ConnectionKind::OpenAi=>"openai",wire::ConnectionKind::Anthropic=>"anthropic",wire::ConnectionKind::ChatGpt=>"chatgpt"}) disabled=move ||!admin.get()||busy.get() on:change=move |event| {
                let kind=match event_target_value(&event).as_str(){"scilifelab"=>wire::ConnectionKind::SciLifeLab,"openai"=>wire::ConnectionKind::OpenAi,"anthropic"=>wire::ConnectionKind::Anthropic,_=>wire::ConnectionKind::OpenAiCompatible};
                row.update(|row| {row.input.kind=kind;row.input.api_key=None;row.input.clear_api_key=true;row.has_api_key=false;row.input.endpoint=match kind {wire::ConnectionKind::SciLifeLab=>"https://openllm.scilifelab.se/api",wire::ConnectionKind::OpenAi=>"https://api.openai.com/v1",wire::ConnectionKind::Anthropic=>"https://api.anthropic.com/v1",_=>"http://127.0.0.1:8000/v1"}.into();row.input.default_model=if kind==wire::ConnectionKind::SciLifeLab {"Qwen3-235B-A22B".into()}else{String::new()};});dirty.set(true);
            }><option value="scilifelab">"SciLifeLab"</option><option value="local">"Hugging Face and similar"</option><option value="openai">"OpenAI"</option><option value="anthropic">"Anthropic"</option></select></label>
            <label class="ai-connection-wide">"Endpoint"<input type="url" required maxlength="2048" prop:value=move ||row.with(|row|row.input.endpoint.clone()) readonly=move ||!admin.get() disabled=move ||busy.get() on:input=move |event| {row.update(|row|{row.input.endpoint=event_target_value(&event);row.input.api_key=None;row.input.clear_api_key=true;row.has_api_key=false;});dirty.set(true);}/></label>
            <label>"Default model"<select prop:value=move ||row.with(|row|row.input.default_model.clone()) disabled=move ||!admin.get()||busy.get() on:change=move |event|{row.update(|row|row.input.default_model=event_target_value(&event));dirty.set(true);}>
                <option value="">"Automatic"</option>
                <Show when=move ||row.with(|row|!row.input.default_model.is_empty()&&!models.with(|models|models.contains(&row.input.default_model)))><option value=move ||row.with(|row|row.input.default_model.clone())>{move ||row.with(|row|format!("{} (unavailable)",row.input.default_model))}</option></Show>
                {move ||models.get().into_iter().map(|model|view!{<option value=model.clone()>{model.clone()}</option>}).collect_view()}
            </select></label>
            <Show when=move ||admin.get()><label>"API key"<input type="password" autocomplete="new-password" maxlength="8192" prop:value=move ||row.with(|row|row.input.api_key.clone().unwrap_or_default()) placeholder=move ||row.with(|row|if row.has_api_key&&!row.input.clear_api_key {"Keep current key"}else if row.input.kind!=wire::ConnectionKind::OpenAiCompatible {"API key"}else{"Optional"}) disabled=move ||busy.get() on:input=move |event| {let key=event_target_value(&event);row.update(|row|{row.input.api_key=(!key.is_empty()).then_some(key);if row.input.api_key.is_some(){row.input.clear_api_key=false;}});dirty.set(true);}/></label></Show>
        </div>
        <div class="ai-connection-options">
            <label class="checkbox-label"><input type="checkbox" prop:checked=move ||row.with(|row|row.input.enabled) disabled=move ||!admin.get()||busy.get() on:change=move |event|{row.update(|row|row.input.enabled=event_target_checked(&event));dirty.set(true);}/>"Enabled"</label>
            <label class="checkbox-label"><input type="radio" name="ai-default-connection" prop:checked=move ||row.with(|row|default_connection.get().as_ref()==Some(&row.input.id)) disabled=move ||!admin.get()||busy.get() on:change=move |_|{default_connection.set(Some(row.with_untracked(|row|row.input.id.clone())));dirty.set(true);}/>"Default connection"</label>
            <Show when=move ||admin.get()&&row.with(|row|row.has_api_key)><label class="checkbox-label"><input type="checkbox" prop:checked=move ||row.with(|row|row.input.clear_api_key) disabled=move ||busy.get() on:change=move |event|{row.update(|row|{row.input.clear_api_key=event_target_checked(&event);if row.input.clear_api_key{row.input.api_key=None;}});dirty.set(true);}/>"Remove saved key"</label></Show>
            <Show when=move ||admin.get()><button class="icon-button" type="button" title="Remove connection" aria-label="Remove connection" disabled=move ||busy.get() on:click=move |_|remove.run(row.with_untracked(|row|row.input.id.clone()))>"×"</button></Show>
        </div>
        <Show when=move ||!discovery_error.get().is_empty()><p class="account-error">{move ||discovery_error.get()}</p></Show>
        <Show when=move ||models.with(Vec::is_empty)&&discovery_error.with(String::is_empty)><p class="ai-settings-status">"No models available."</p></Show>
        <Show when=move ||admin.get()&&!models.with(Vec::is_empty)><div class="ai-connection-test"><select aria-label="Model to test" prop:value=move ||test_model.get() disabled=move ||busy.get()||dirty.get() on:change=move |event|test_model.set(event_target_value(&event))>{move ||models.get().into_iter().map(|model|view!{<option value=model.clone()>{model.clone()}</option>}).collect_view()}</select><button class="button secondary" type="button" disabled=move ||busy.get()||dirty.get()||test_model.with(String::is_empty) on:click=move |_|on_test.run(wire::ModelChoice { connection_id:row.with_untracked(|row|row.input.id.clone()),model:test_model.get_untracked() })>"Test connection"</button></div></Show>
    </fieldset>}
}

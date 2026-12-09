use super::client;
use collagene_chat_protocol as wire;
use collagene_model::Molecule;
use leptos::prelude::*;
use std::{
    cell::Cell,
    collections::BTreeSet,
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::spawn_local;

#[component]
pub(crate) fn ChatPanel(
    visible: RwSignal<bool>,
    molecule: Memo<Molecule>,
    selection: RwSignal<Option<(usize, usize)>>,
    selected_feature: RwSignal<Option<usize>>,
    identity: Memo<String>,
    source_options: Memo<Vec<super::sources::SourceOption>>,
    capture_source: Callback<(String, String), Result<Molecule, String>>,
    on_close: Callback<()>,
    workflows: crate::workflow::view::Controller,
) -> impl IntoView {
    let tools = RwSignal::new(Vec::<ToolTrace>::new());
    let tool_display = RwSignal::new(ToolDisplay::Off);
    let show_counter = RwSignal::new(false);
    let messages = RwSignal::new(Vec::<wire::Message>::new());
    let conversation_id = RwSignal::new(None::<String>);
    let draft = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let model_requests = RwSignal::new(0u32);
    let analysis_cancelled = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let pending_proposal = RwSignal::new(None::<Arc<wire::WorkflowProposal>>);
    let saved_proposal = RwSignal::new(None::<(String, u64)>);
    let importing_proposal = RwSignal::new(false);
    let proposal_run = StoredValue::new(None::<Arc<AtomicBool>>);
    let selected_model = RwSignal::new(None::<wire::ModelChoice>);
    let selected_sources = RwSignal::new(BTreeSet::<String>::new());
    let selected_roster = Memo::new(move |_| {
        source_options.with(|options| {
            selected_sources.with(|selected| super::sources::selected_options(options, selected))
        })
    });
    Effect::new(move |_| {
        let options = source_options.get();
        selected_sources.update(|selected| super::sources::retain_open_sources(&options, selected));
    });
    let catalog = RwSignal::new(wire::ModelCatalog {
        connections: Vec::new(),
    });
    let discovering = RwSignal::new(false);
    let opened = RwSignal::new(false);
    Effect::new(move |_| {
        if visible.get() && !opened.get_untracked() {
            opened.set(true);
        }
    });
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let settings = RwSignal::new(None::<wire::Settings>);
    let request = StoredValue::new_local(None::<web_sys::AbortController>);
    let settings_request = StoredValue::new_local(None::<web_sys::AbortController>);
    let settings_generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let transcript = NodeRef::<leptos::html::Div>::new();
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let generation = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let context = use_context::<crate::accounts::session::AccountContext>();
    let available_models = Memo::new(move |_| {
        settings.with(|settings| {
            settings
                .as_ref()
                .map(|settings| super::models::choices(settings, &catalog.get()))
                .unwrap_or_default()
        })
    });
    let reset_conversation = Callback::new(move |()| match client::new_conversation_id() {
        Ok(id) => conversation_id.set(Some(id)),
        Err(message) => {
            conversation_id.set(None);
            error.set(message);
        }
    });
    let cancel = Callback::new(move |()| {
        generation.with_value(|value| value.set(value.get().wrapping_add(1)));
        request.update_value(|request| {
            if let Some(controller) = request.take() {
                controller.abort();
            }
        });
        proposal_run.update_value(|run| {
            if let Some(run) = run.take() {
                run.store(false, Ordering::Relaxed);
            }
        });
        importing_proposal.set(false);
        busy.set(false);
    });
    on_cleanup(move || {
        alive.with_value(|alive| alive.set(false));
        proposal_run.with_value(|run| {
            if let Some(run) = run {
                run.store(false, Ordering::Relaxed);
            }
        });
        request.with_value(|request| {
            if let Some(controller) = request {
                controller.abort();
            }
        });
        settings_request.with_value(|request| {
            if let Some(controller) = request {
                controller.abort();
            }
        });
    });
    Effect::new(move |_| {
        let _ = messages.with(Vec::len);
        let _ = tools.with(Vec::len);
        let _ = busy.get();
        let follow = transcript.get().is_none_or(|element| {
            element.scroll_height() - element.scroll_top() - element.client_height() < 96
        });
        if !follow {
            return;
        }
        if let Some(window) = web_sys::window() {
            let alive = alive.get_value();
            let frame = wasm_bindgen::closure::Closure::once_into_js(move || {
                if alive.get() {
                    if let Some(transcript) = transcript.get() {
                        transcript.set_scroll_top(transcript.scroll_height());
                    }
                }
            });
            let _ = window.request_animation_frame(frame.unchecked_ref());
        }
    });
    Effect::new(move |_| {
        let _ = identity.get();
        let _ = selected_roster.get();
        let connection = if desktop {
            (0, true)
        } else {
            crate::library::library_client::analysis_connection()
        };
        cancel.run(());
        messages.set(Vec::new());
        pending_proposal.set(None);
        saved_proposal.set(None);
        tools.set(Vec::new());
        model_requests.set(0);
        analysis_cancelled.set(false);
        draft.set(String::new());
        error.set(String::new());
        reset_conversation.run(());
        if !desktop && !connection.1 {
            error.set("Connect to the lab to use AI chat.".into());
        }
    });
    let load_models = Callback::new(move |refresh: bool| {
        let connection = untrack(crate::library::library_client::analysis_connection);
        settings_generation.with_value(|value| value.set(value.get().wrapping_add(1)));
        settings_request.update_value(|request| {
            if let Some(controller) = request.take() {
                controller.abort();
            }
        });
        cancel.run(());
        tools.update(|tools| ToolTrace::stop(tools, "Stopped."));
        messages.update(|messages| {
            if messages
                .last()
                .is_some_and(|message| message.role == wire::Role::User)
            {
                if let Some(message) = messages.pop() {
                    draft.set(message.content);
                }
            }
        });
        if !desktop && !connection.1 {
            settings.set(None);
            catalog.set(wire::ModelCatalog {
                connections: Vec::new(),
            });
            selected_model.set(None);
            discovering.set(false);
            return;
        }
        let Ok(controller) = web_sys::AbortController::new() else {
            return;
        };
        let current = settings_generation.get_value().get();
        let alive = alive.get_value();
        let settings_generation = settings_generation.get_value();
        settings_request.set_value(Some(controller.clone()));
        discovering.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = async {
                let settings =
                    match client::ask(wire::Request::AvailableSettings, &controller, None).await? {
                        wire::Response::Settings(value) => value,
                        _ => return Err("Could not load AI settings.".to_owned()),
                    };
                let catalog = match client::ask(
                    wire::Request::Models { refresh },
                    &controller,
                    None,
                )
                .await?
                {
                    wire::Response::Models(value) => value,
                    _ => return Err("Could not load models.".to_owned()),
                };
                Ok((settings, catalog))
            }
            .await;
            if !alive.get()
                || settings_generation.get() != current
                || (!desktop
                    && untrack(crate::library::library_client::analysis_connection) != connection)
            {
                return;
            }
            discovering.set(false);
            match result {
                Ok((value, discovered)) => {
                    let available = super::models::choices(&value, &discovered);
                    let previous = selected_model.get_untracked();
                    let chosen = match previous {
                        Some(previous) => Some(previous),
                        None => super::models::default_choice(&value, &available),
                    };
                    selected_model.set(chosen);
                    settings.set(Some(value));
                    catalog.set(discovered);
                }
                Err(message) => {
                    catalog.set(wire::ModelCatalog {
                        connections: Vec::new(),
                    });
                    error.set(message);
                }
            }
        });
    });
    Effect::new(move |_| {
        if !opened.get() {
            return;
        }
        let _ = super::settings_revision();
        if !desktop {
            let _ = crate::library::library_client::analysis_connection();
        }
        load_models.run(false);
    });
    let import_proposal = Callback::new(move |()| {
        if importing_proposal.get_untracked() || saved_proposal.get_untracked().is_some() {
            return;
        }
        let Some(proposal) = pending_proposal.get_untracked() else {
            return;
        };
        let task = match workflows.begin_import() {
            Ok(task) => task,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        let source = identity.get_untracked();
        let roster = selected_roster.get_untracked();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let alive = alive.get_value();
        let generation = generation.get_value();
        let current = generation.get();
        proposal_run.set_value(Some(task.cancellation()));
        importing_proposal.set(true);
        error.set(String::new());
        spawn_local(async move {
            let current = || {
                alive.get()
                    && generation.get() == current
                    && identity.try_get_untracked().as_ref() == Some(&source)
                    && selected_roster.try_get_untracked().as_ref() == Some(&roster)
                    && (desktop
                        || untrack(crate::library::library_client::analysis_connection)
                            == connection)
            };
            let result = task
                .load(
                    proposal.workflow.clone(),
                    crate::workflow::view::ImportDisposition::KeepCurrent,
                    current,
                )
                .await;
            if !current() {
                return;
            }
            importing_proposal.set(false);
            proposal_run.set_value(None);
            if !task.current() {
                return;
            }
            match result {
                Ok(Some(id)) => {
                    saved_proposal.set(Some((proposal.name.clone(), id)));
                    pending_proposal.set(None);
                }
                Ok(None) => {}
                Err(message) => error.set(format!("Could not save workflow: {message}")),
            }
        });
    });
    let send = Callback::new(move |()| {
        let question = draft.get_untracked().trim().to_owned();
        if question.is_empty()
            || busy.get_untracked()
            || importing_proposal.get_untracked()
            || discovering.get_untracked()
        {
            return;
        }
        let Some(current_conversation_id) = conversation_id.get_untracked() else {
            error.set("Secure randomness is unavailable. Start a new chat to retry.".into());
            return;
        };
        let Some(selection_model) = selected_model.get_untracked().filter(|selected| {
            available_models
                .with_untracked(|available| available.iter().any(|(choice, _)| choice == selected))
        }) else {
            error.set("Choose an available model.".into());
            return;
        };
        if question.len() > 8192 {
            error.set("Keep the question below 8,192 bytes.".into());
            return;
        }
        let current_molecule = molecule.get_untracked();
        let roster = selected_roster.get_untracked();
        let sources = roster
            .iter()
            .map(|source| {
                capture_source
                    .run((source.id.clone(), source.revision.clone()))
                    .map(|molecule| wire::Source {
                        alias: super::sources::alias(source),
                        molecule,
                    })
            })
            .collect::<Result<Vec<_>, _>>();
        let sources = match sources {
            Ok(sources) => sources,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        if wire::validate_sources(&current_molecule, &sources).is_err() {
            error.set("The selected plasmids exceed the AI source limit.".into());
            return;
        }
        let Ok(controller) = web_sys::AbortController::new() else {
            error.set("Cannot start AI request.".into());
            return;
        };
        cancel.run(());
        let current = generation.get_value().get();
        let source = identity.get_untracked();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let mut history = messages.get_untracked();
        if history.len() > 10 {
            history.drain(..history.len() - 10);
        }
        while !history.is_empty()
            && history
                .iter()
                .map(|message| message.content.len())
                .sum::<usize>()
                + question.len()
                > 32_768
        {
            history.drain(..2);
        }
        history.push(wire::Message {
            role: wire::Role::User,
            content: question.clone(),
        });
        let outgoing = wire::Request::Chat {
            conversation_id: current_conversation_id,
            molecule: current_molecule,
            sources,
            selection: selection.get_untracked(),
            selected_feature: selected_feature.get_untracked(),
            messages: history.clone(),
            selection_model,
        };
        tools.set(Vec::new());
        model_requests.set(0);
        analysis_cancelled.set(false);
        messages.set(history);
        draft.set(String::new());
        busy.set(true);
        error.set(String::new());
        request.set_value(Some(controller.clone()));
        let expected_source = source.clone();
        let expected_roster = roster.clone();
        let progress = Callback::new(move |event: wire::Progress| {
            if !alive.try_with_value(|value| value.get()).unwrap_or(false)
                || generation.try_with_value(|value| value.get()) != Some(current)
                || identity.try_get_untracked().as_ref() != Some(&expected_source)
                || selected_roster.try_get_untracked().as_ref() != Some(&expected_roster)
                || (!desktop
                    && untrack(crate::library::library_client::analysis_connection) != connection)
            {
                return;
            }
            match event {
                wire::Progress::ModelRequestStarted { count } => model_requests.set(count),
                wire::Progress::ToolCall(call) => {
                    tools.update(|tools| ToolTrace::record(tools, call))
                }
            }
        });
        let alive = alive.get_value();
        let generation = generation.get_value();
        spawn_local(async move {
            let result = client::ask(outgoing, &controller, Some(progress)).await;
            if !alive.get()
                || generation.get() != current
                || identity.get_untracked() != source
                || selected_roster.get_untracked() != roster
                || (!desktop
                    && untrack(crate::library::library_client::analysis_connection) != connection)
            {
                return;
            }
            request.set_value(None);
            busy.set(false);
            match result {
                Ok(wire::Response::Answer {
                    message, proposal, ..
                }) => {
                    messages.update(|messages| {
                        messages.push(wire::Message {
                            role: wire::Role::Assistant,
                            content: message,
                        })
                    });
                    if let Some(proposal) = proposal {
                        pending_proposal.set(Some(Arc::new(proposal)));
                        saved_proposal.set(None);
                        import_proposal.run(());
                    }
                }
                Ok(wire::Response::NativeProposal { proposal, .. }) => {
                    messages.update(|messages| {
                        messages.push(wire::Message {
                            role: wire::Role::Assistant,
                            content: "Workflow proposal available. AI summary unavailable.".into(),
                        })
                    });
                    pending_proposal.set(Some(Arc::new(proposal)));
                    saved_proposal.set(None);
                    import_proposal.run(());
                }
                outcome => {
                    tools.update(|tools| ToolTrace::stop(tools, "Analysis did not finish."));
                    messages.update(|messages| {
                        messages.pop();
                    });
                    if draft.get_untracked().is_empty() {
                        draft.set(question);
                    }
                    error.set(match outcome {
                        Err(message) => message,
                        _ => "Could not get an AI answer.".into(),
                    });
                }
            }
        });
    });
    let clear = Callback::new(move |()| {
        cancel.run(());
        messages.set(Vec::new());
        pending_proposal.set(None);
        saved_proposal.set(None);
        tools.set(Vec::new());
        model_requests.set(0);
        analysis_cancelled.set(false);
        draft.set(String::new());
        error.set(String::new());
        reset_conversation.run(());
    });
    view! {
        <section
            class="ai-chat"
            aria-label="AI chat"
            on:contextmenu=move |event: web_sys::MouseEvent| event.stop_propagation()
        >
            <header class="ai-chat-heading">
                <h2>"AI"</h2>
                <super::sources::SourceChooser
                    current_name=Memo::new(move |_| molecule.with(|molecule| molecule.name.clone()))
                    options=source_options
                    selected=selected_sources
                    busy
                />
                <div class="ai-model-controls">
                    <select
                        aria-label="AI model"
                        disabled=move || {
                            busy.get() || discovering.get() || available_models.with(Vec::is_empty)
                        }
                        prop:value=move || {
                            selected_model
                                .with(|selected| {
                                    available_models
                                        .with(|available| {
                                            available
                                                .iter()
                                                .position(|(choice, _)| Some(choice) == selected.as_ref())
                                                .map(|index| index.to_string())
                                                .unwrap_or_default()
                                        })
                                })
                        }
                        on:change=move |event| {
                            let chosen = event_target_value(&event)
                                .parse::<usize>()
                                .ok()
                                .and_then(|index| {
                                    available_models
                                        .with_untracked(|available| {
                                            available.get(index).map(|(choice, _)| choice.clone())
                                        })
                                });
                            selected_model.set(chosen);
                        }
                    >
                        <option value="" disabled>
                            {move || {
                                if discovering.get() {
                                    "Loading models…"
                                } else if available_models.with(Vec::is_empty) {
                                    "No models available"
                                } else if selected_model.with(|model|model.is_some()) {
                                    "Selected model unavailable"
                                } else {
                                    "Choose model"
                                }
                            }}
                        </option>
                        {move || {
                            available_models
                                .get()
                                .into_iter()
                                .enumerate()
                                .map(|(index, (_, label))| {
                                    view! { <option value=index.to_string()>{label}</option> }
                                })
                                .collect_view()
                        }}
                    </select>
                    <button
                        class="text-tool"
                        title="Refresh models"
                        aria-label="Refresh models"
                        disabled=move || busy.get() || discovering.get()
                        on:click=move |_| load_models.run(true)
                    >
                        "↻"
                    </button>
                </div>
                <div class="ai-tool-controls">
                    <label>
                        "Tool calls "
                        <select
                            aria-label="AI tool-call display"
                            prop:value=move || tool_display.get().value()
                            on:change=move |event| {
                                tool_display
                                    .set(ToolDisplay::from_value(&event_target_value(&event)))
                            }
                        >
                            <option value="off">"Off"</option>
                            <option value="brief">"Brief"</option>
                            <option value="detailed">"Detailed"</option>
                        </select>
                    </label>
                    <label>
                        <input
                            type="checkbox"
                            prop:checked=move || show_counter.get()
                            on:change=move |event| show_counter.set(event_target_checked(&event))
                        />
                        " Counter"
                    </label>
                </div>
                <button
                    class="text-tool"
                    disabled=move || {
                        messages.with(Vec::is_empty) && !busy.get()
                            && conversation_id.get().is_some()
                    }
                    on:click=move |_| clear.run(())
                >
                    "New chat"
                </button>
                <button
                    class="icon-button"
                    aria-label="Close AI chat"
                    title="Close AI chat"
                    on:click=move |_| on_close.run(())
                >
                    "×"
                </button>
            </header>
            <div
                class="ai-conversation"
                node_ref=transcript
                role="log"
                aria-live="polite"
                aria-busy=move || busy.get().to_string()
            >
                {move || {
                    messages
                        .get()
                        .into_iter()
                        .map(|message| {
                            let user = message.role == wire::Role::User;
                            let content = if user {
                                view! { <div class="ai-message-content">{message.content}</div> }
                                    .into_any()
                            } else {
                                view! {
                                    <div
                                        class="ai-message-content ai-markdown"
                                        inner_html=super::markdown::render(&message.content)
                                    />
                                }
                                    .into_any()
                            };
                            view! {
                                <article class="ai-message" class:ai-user=user>
                                    <span class="ai-message-author">
                                        {if user { "You" } else { "AI" }}
                                    </span>
                                    {content}
                                </article>
                            }
                        })
                        .collect_view()
                }}
                <ToolActivity tools display=tool_display counter=show_counter />
                <Show when=move || { busy.get() || analysis_cancelled.get() || model_requests.get() > 0 }>
                    <p class="ai-chat-progress" role="status">
                        {move || {
                            let count = model_requests.get();
                            let requests = if count == 1 { "1 model request".to_owned() } else { format!("{count} model requests") };
                            if analysis_cancelled.get() {
                                format!("Analysis canceled · {requests}")
                            } else if busy.get() {
                                format!("Analyzing… · {requests}")
                            } else {
                                requests
                            }
                        }}
                    </p>
                </Show>
            </div>
            <Show when=move || !error.get().is_empty() || conversation_id.get().is_none()>
                <p class="ai-chat-error" role="alert">
                    {move || {
                        if conversation_id.get().is_none() {
                            "Secure randomness is unavailable. Start a new chat to retry."
                                .to_owned()
                        } else {
                            error.get()
                        }
                    }}
                </p>
            </Show>
            <Show when=move || saved_proposal.get().is_some()>
                <div class="ai-workflow-proposal">
                    <span>{move || saved_proposal.get().map(|(name, _)| name)}</span>
                    <button
                        class="text-tool"
                        on:click=move |_| {
                            if let Some((_, id)) = saved_proposal.get_untracked() {
                                if let Err(message) = workflows.open_existing(id) {
                                    error.set(message);
                                }
                            }
                        }
                    >
                        "Open workflow"
                    </button>
                </div>
            </Show>
            <Show when=move || pending_proposal.get().is_some()>
                <div class="ai-workflow-proposal">
                    <span>
                        {move || pending_proposal.get().map(|proposal| proposal.name.clone())}
                    </span>
                    <button
                        class="text-tool"
                        disabled=move || importing_proposal.get()
                        on:click=move |_| import_proposal.run(())
                    >
                        {move || {
                            if importing_proposal.get() {
                                "Saving workflow…"
                            } else {
                                "Retry save"
                            }
                        }}
                    </button>
                </div>
            </Show>
            <Show when=move || {
                settings
                    .with(|value| {
                        value
                            .as_ref()
                            .is_some_and(|value| !value.enabled || value.connections.is_empty())
                    })
            }>
                <div class="ai-chat-unconfigured">
                    <span>
                        {move || {
                            settings
                                .with(|value| {
                                    if value.as_ref().is_some_and(|value| !value.enabled) {
                                        "AI is disabled."
                                    } else {
                                        "No AI connections."
                                    }
                                })
                        }}
                    </span>
                    <button
                        class="text-tool"
                        on:click=move |_| {
                            if let Some(context) = context {
                                context.settings.set(Some(crate::accounts::settings::Section::Ai));
                            }
                        }
                    >
                        "AI settings"
                    </button>
                </div>
            </Show>
            <form
                class="ai-composer"
                on:submit=move |event| {
                    event.prevent_default();
                    send.run(());
                }
            >
                <textarea
                    aria-label="Message to AI"
                    placeholder="Ask about this plasmid…"
                    maxlength="8192"
                    rows="3"
                    prop:value=move || draft.get()
                    on:input=move |event| draft.set(event_target_value(&event))
                    on:keydown=move |event: web_sys::KeyboardEvent| {
                        if event.key() == "Enter" && !event.shift_key() && !event.is_composing() {
                            event.prevent_default();
                            send.run(());
                        }
                    }
                />
                <div class="ai-composer-actions">
                    <Show
                        when=move || busy.get()
                        fallback=move || {
                            view! {
                                <button
                                    class="button primary"
                                    type="submit"
                                    disabled=move || {
                                        draft.get().trim().is_empty() || importing_proposal.get()
                                            || discovering.get() || selected_model.get().is_none()
                                            || conversation_id.get().is_none()
                                    }
                                >
                                    "Send"
                                </button>
                            }
                        }
                    >
                        <button
                            class="button secondary"
                            type="button"
                            on:click=move |_| {
                                if busy.get_untracked() {
                                    cancel.run(());
                                    tools.set(Vec::new());
                                    analysis_cancelled.set(true);
                                    messages.update(|messages| {
                                        if messages.last().is_some_and(|message| message.role == wire::Role::User) {
                                            if let Some(message) = messages.pop() {
                                                if draft.get_untracked().is_empty() {
                                                    draft.set(message.content);
                                                }
                                            }
                                        }
                                    });
                                }
                            }
                        >
                            "Cancel analysis"
                        </button>
                    </Show>
                </div>
            </form>
        </section>
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ToolDisplay {
    Off,
    Brief,
    Detailed,
}
impl ToolDisplay {
    fn value(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::Brief => "brief",
            Self::Detailed => "detailed",
        }
    }
    fn from_value(value: &str) -> Self {
        match value {
            "off" => Self::Off,
            "detailed" => Self::Detailed,
            _ => Self::Brief,
        }
    }
}
#[derive(Clone)]
struct ToolTrace {
    index: u32,
    name: String,
    arguments: String,
    result: String,
    stage: wire::ToolStage,
}
impl ToolTrace {
    fn record(tools: &mut Vec<Self>, call: wire::ToolCall) {
        if call.stage == wire::ToolStage::Started {
            tools.push(Self {
                index: call.index,
                name: call.name,
                arguments: call.details,
                result: String::new(),
                stage: call.stage,
            });
        } else if let Some(tool) = tools.iter_mut().find(|tool| tool.index == call.index) {
            tool.stage = call.stage;
            tool.result = call.details;
        }
    }
    fn stop(tools: &mut [Self], message: &str) {
        for tool in tools {
            if tool.stage == wire::ToolStage::Started {
                tool.stage = wire::ToolStage::Failed;
                tool.result = message.into();
            }
        }
    }
    fn status(&self) -> &'static str {
        match self.stage {
            wire::ToolStage::Started => "Running",
            wire::ToolStage::Completed => "Done",
            wire::ToolStage::Failed => "Failed",
        }
    }
}
#[component]
fn ToolActivity(
    tools: RwSignal<Vec<ToolTrace>>,
    display: RwSignal<ToolDisplay>,
    counter: RwSignal<bool>,
) -> impl IntoView {
    view! {
        <Show when=move || {
            tools.with(|tools| !tools.is_empty())
                && (counter.get() || display.get() != ToolDisplay::Off)
        }>
            <section class="ai-tool-activity" aria-label="AI tool calls">
                <Show when=move || counter.get()>
                    <div class="ai-tool-counter" role="status">
                        {move || {
                            tools
                                .with(|tools| {
                                    format!(
                                        "Tool calls: {} · {} complete",
                                        tools.len(),
                                        tools
                                            .iter()
                                            .filter(|tool| tool.stage != wire::ToolStage::Started)
                                            .count(),
                                    )
                                })
                        }}
                    </div>
                </Show>
                <Show when=move || {
                    display.get() != ToolDisplay::Off
                }>
                    {move || {
                        tools
                            .get()
                            .into_iter()
                            .map(|tool| {
                                let status = tool.status();
                                let has_result = !tool.result.is_empty();
                                let arguments = StoredValue::new(tool.arguments);
                                let result = StoredValue::new(tool.result);
                                view! {
                                    <div
                                        class="ai-tool-call"
                                        class:ai-tool-failed=tool.stage == wire::ToolStage::Failed
                                    >
                                        <div class="ai-tool-name">
                                            <span>{tool.name}</span>
                                            <span>{status}</span>
                                        </div>
                                        <Show when=move || display.get() == ToolDisplay::Detailed>
                                            <div class="ai-tool-details">
                                                <strong>"Arguments"</strong>
                                                <pre>{move || arguments.get_value()}</pre>
                                                <Show when=move || has_result>
                                                    <strong>"Result"</strong>
                                                    <pre>{move || result.get_value()}</pre>
                                                </Show>
                                            </div>
                                        </Show>
                                    </div>
                                }
                            })
                            .collect_view()
                    }}
                </Show>
            </section>
        </Show>
    }
}

//! One confirmed database session for the browser; desktop stays local and offline.
use super::{
    client,
    lifecycle::{Actor, Owner, WorkspaceLifecycle},
};
use crate::library::library_client::{LibraryClient, analysis_connection, browser_session};
use collagene_account_protocol as wire;
use leptos::{html, prelude::*};
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, Copy)]
pub(crate) struct AccountContext {
    pub config: RwSignal<Option<wire::Config>>,
    pub user: RwSignal<Option<wire::User>>,
    pub settings: RwSignal<Option<super::settings::Section>>,
    pub start_sso: StoredValue<Option<Callback<String>>>,
    pub notice: RwSignal<String>,
    pub busy: RwSignal<bool>,
    workspace: RwSignal<WorkspaceLifecycle>,
}
impl AccountContext {
    pub fn is_administrator(self) -> bool {
        self.config
            .with(|value| value.as_ref().is_some_and(|config| config.development))
            || self.user.with(|value| {
                value
                    .as_ref()
                    .is_some_and(|user| user.role == wire::Role::Administrator)
            })
    }
    pub fn is_development(self) -> bool {
        self.config
            .with(|value| value.as_ref().is_some_and(|config| config.development))
    }
}

/// The session cookie is revoked by the native host; hiding a pane is unrelated.
pub(crate) fn sign_out_action() -> Callback<()> {
    let context = use_context::<AccountContext>();
    Callback::new(move |()| {
        if let Some(context) = context {
            if context.busy.get_untracked() {
                return;
            }
            context.busy.set(true);
            // Explicit logout retires the actor-owned view immediately, even
            // when the network response is interrupted. Component cleanup
            // cancels chat and calculation callbacks before another login.
            context.workspace.update(WorkspaceLifecycle::sign_out);
            context.user.set(None);
            context.settings.set(None);
        }
        browser_session().disconnect();
        spawn_local(async move {
            let result = client::ask(wire::Request::Logout)
                .await
                .and_then(client::checked);
            match result {
                Ok(wire::Response::SignedOut) => {
                    if let Some(context) = context {
                        context.user.set(None);
                        context.settings.set(None);
                        context.notice.set(String::new());
                    }
                    browser_session().disconnect();
                }
                Ok(_) => {
                    if let Some(context) = context {
                        context.notice.set("Could not sign out.".into());
                    }
                }
                Err(error) => {
                    if let Some(context) = context {
                        context.notice.set(error);
                    }
                }
            }
            if let Some(context) = context {
                context.busy.set(false);
            }
        });
    })
}

async fn open_database() -> Result<(), String> {
    let session = browser_session();
    session.begin();
    let reply = session
        .request(collagene_library_protocol::Request::Browse {
            parent: None,
            page: collagene_library_protocol::PageRequest {
                offset: 0,
                limit: 1,
                expected_catalog_generation: None,
            },
        })
        .await?;
    match reply.outcome {
        collagene_library_protocol::Outcome::Success(
            collagene_library_protocol::Success::Browsed(_),
        ) if session.context().is_some() => Ok(()),
        collagene_library_protocol::Outcome::Failure(failure) => Err(failure.message.into_string()),
        _ => Err("Could not open the lab database.".into()),
    }
}

#[component]
pub(crate) fn ServerApplication() -> impl IntoView {
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let workspace = RwSignal::new(if desktop {
        WorkspaceLifecycle::desktop()
    } else {
        WorkspaceLifecycle::default()
    });
    let connected = Memo::new(move |_| {
        workspace.with(WorkspaceLifecycle::connected) && (desktop || analysis_connection().1)
    });
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    on_cleanup(move || alive.with_value(|alive| alive.set(false)));
    let busy = RwSignal::new(!desktop);
    let error = RwSignal::new(String::new());
    let username = NodeRef::<html::Input>::new();
    let password = NodeRef::<html::Input>::new();
    let context = AccountContext {
        config: RwSignal::new(None),
        user: RwSignal::new(None),
        settings: RwSignal::new(None),
        start_sso: StoredValue::new(None),
        notice: RwSignal::new(String::new()),
        busy,
        workspace,
    };
    provide_context(context);
    Effect::new(move |_| {
        if !desktop && !analysis_connection().1 {
            workspace.update(WorkspaceLifecycle::freeze);
            context.settings.set(None);
        }
    });
    let connect = Callback::new(move |request: wire::Request| {
        busy.set(true);
        error.set(String::new());
        context.notice.set(String::new());
        let ticket = workspace
            .try_update(WorkspaceLifecycle::begin_connection)
            .expect("account owner is mounted");
        let alive = alive.get_value();
        browser_session().disconnect();
        let server = browser_session().remote_key();
        spawn_local(async move {
            let current = || {
                alive.get()
                    && workspace
                        .try_with_untracked(|state| state.is_current(ticket))
                        .unwrap_or(false)
            };
            let result = async {
                let config = match client::ask(wire::Request::Config)
                    .await
                    .and_then(client::checked)?
                {
                    wire::Response::Config(config) => config,
                    _ => return Err("Could not load sign-in settings.".into()),
                };
                if !current() {
                    return Ok(());
                }
                context.config.set(Some(config.clone()));
                let response = client::ask(request).await.and_then(client::checked)?;
                if !current() {
                    return Ok(());
                }
                let (actor, user) = match response {
                    wire::Response::Development if config.development => (Actor::Development, None),
                    wire::Response::SignedIn(session) => (
                        Actor::User(session.user.id.as_str().to_owned()),
                        Some(session.user),
                    ),
                    wire::Response::SignedOut => {
                        context.user.set(None);
                        return Ok(());
                    }
                    _ => return Err("Could not sign in.".into()),
                };
                workspace.update(|state| {
                    state.prepare_actor(ticket, &server, &actor);
                });
                context.user.set(user);
                open_database().await?;
                if !current() {
                    return Ok(());
                }
                let lab = browser_session()
                    .context()
                    .ok_or("Could not confirm the lab database.")?
                    .lab_id
                    .as_str()
                    .to_owned();
                workspace.update(|state| {
                    state.confirm(ticket, Owner { server, lab, actor });
                });
                Ok::<(), String>(())
            }
            .await;
            if !current() {
                return;
            }
            if let Err(message) = result {
                error.set(message);
            }
            busy.set(false);
        });
    });
    let popup = StoredValue::new_local(super::popup::PopupLogin::default());
    on_cleanup(move || popup.with_value(|popup| popup.stop()));
    let sso_login = Callback::new(move |url: String| {
        if busy.get_untracked() {
            return;
        }
        busy.set(true);
        error.set(String::new());
        context.notice.set(String::new());
        let done = Callback::new(move |()| {
            busy.set(false);
            connect.run(wire::Request::Session);
        });
        let failed = Callback::new(move |message: String| {
            busy.set(false);
            context.notice.set(message.clone());
            error.set(message);
        });
        let linking = url
            .split_once('?')
            .filter(|(_, query)| query.split('&').any(|value| value == "link=1"))
            .and_then(|_| context.user.get_untracked())
            .map(|user| (user.id.as_str().to_owned(), user.identities.into_vec()));
        if let Err(message) = popup.with_value(|popup| popup.start(&url, linking, done, failed)) {
            busy.set(false);
            error.set(message);
        }
    });
    context.start_sso.set_value(Some(sso_login));
    if !desktop {
        connect.run(wire::Request::Session);
    }
    let submit = move |event: web_sys::SubmitEvent| {
        event.prevent_default();
        if busy.get_untracked() {
            return;
        }
        if context
            .config
            .with_untracked(|config| config.as_ref().is_none_or(|config| config.development))
        {
            connect.run(wire::Request::Session);
            return;
        }
        let (Some(name), Some(secret)) = (username.get(), password.get()) else {
            return;
        };
        let value = secret.value();
        secret.set_value("");
        let request = collagene_library_protocol::Text::new(name.value())
            .map_err(|error| error.to_string())
            .and_then(|username| {
                wire::Secret::new(value)
                    .map(|password| wire::Request::Login { username, password })
                    .map_err(|error| error.to_string())
            });
        match request {
            Ok(request) => connect.run(request),
            Err(message) => error.set(message),
        }
    };
    view! {
        <For
            each=move || {
                workspace.with(|state| state.mount().cloned().into_iter().collect::<Vec<_>>())
            }
            key=|mount| mount.generation
            children=move |_| {
                view! {
                    <div class="authenticated-application" inert=move || !connected.get()>
                        <div class="account-workspace">
                            <crate::app::App />
                        </div>
                    </div>
                }
            }
        />
        <Show when=move || !connected.get()>
            <main class="server-sign-in" aria-label="Sign in to Collagene">
                <form on:submit=submit>
                    <img
                        src="/branding/collagene-logo.png"
                        alt="Collagene"
                        width="96"
                        height="96"
                    />
                    <h1>
                        {move || {
                            if context.is_development() {
                                "Collagene"
                            } else {
                                "Sign in to Collagene"
                            }
                        }}
                    </h1>
                    <Show when=move || {
                        context
                            .config
                            .with(|config| {
                                config
                                    .as_ref()
                                    .is_some_and(|config| {
                                        !config.development
                                            && (config.password_login
                                                || config.directory_login.is_some())
                                    })
                            })
                    }>
                        <label>
                            "Username"
                            <input
                                node_ref=username
                                aria-label="Username"
                                autocomplete="username"
                                maxlength="64"
                                required
                                disabled=move || busy.get()
                            />
                        </label>
                        <label>
                            "Password"
                            <input
                                node_ref=password
                                aria-label="Password"
                                type="password"
                                autocomplete="current-password"
                                maxlength="1024"
                                required
                                disabled=move || busy.get()
                            />
                        </label>
                    </Show>
                    <Show when=move || !error.get().is_empty()>
                        <p role="alert">{move || error.get()}</p>
                    </Show>
                    <Show when=move || {
                        busy.get()
                            || context
                                .config
                                .with(|config| {
                                    config
                                        .as_ref()
                                        .is_none_or(|config| {
                                            config.development || config.password_login
                                                || config.directory_login.is_some()
                                        })
                                })
                    }>
                        <button class="button primary" type="submit" disabled=move || busy.get()>
                            {move || {
                                if busy.get() {
                                    "Connecting…"
                                } else if context.is_development() {
                                    "Retry"
                                } else {
                                    "Sign in"
                                }
                            }}
                        </button>
                    </Show>
                    {move || {
                        context
                            .config
                            .get()
                            .and_then(|config| config.sso)
                            .filter(|info| {
                                info.login_url.as_str().starts_with('/')
                                    && !info.login_url.as_str().starts_with("//")
                            })
                            .map(|info| {
                                view! {
                                    <button
                                        type="button"
                                        class="button secondary"
                                        disabled=move || busy.get()
                                        on:click=move |_| {
                                            sso_login.run(info.login_url.as_str().to_owned())
                                        }
                                    >
                                        {format!("Sign in with {}", info.label.as_str())}
                                    </button>
                                }
                            })
                    }}
                </form>
            </main>
        </Show>
    }
}

#[component]
pub(crate) fn AccountMenu() -> impl IntoView {
    let context = use_context::<AccountContext>();
    let logout = sign_out_action();
    let menu = NodeRef::<html::Details>::new();
    view! {
        {context
            .map(|context| {
                view! {
                    <details
                        class="account-menu toolbar-action-menu"
                        data-transient-menu=""
                        node_ref=menu
                    >
                        <summary title="Account and settings" aria-label="Account and settings">
                            <img
                                src="/branding/collagene-mark.svg"
                                width="30"
                                height="30"
                                alt="Collagene"
                            />
                        </summary>
                        <div class="toolbar-action-menu-content">
                            <strong>
                                {move || {
                                    if crate::platform::desktop_rpc::is_desktop() {
                                        "Local desktop".to_owned()
                                    } else {
                                        context
                                            .user
                                            .with(|user| {
                                                user
                                                    .as_ref()
                                                    .map(|user| user.display_name.as_str().to_owned())
                                                    .unwrap_or_else(|| {
                                                        if context.is_development() {
                                                            "Development server".into()
                                                        } else {
                                                            "Account".into()
                                                        }
                                                    })
                                            })
                                    }
                                }}
                            </strong>
                            <button
                                class="text-tool"
                                on:click=move |_| {
                                    context
                                        .settings
                                        .set(
                                            Some(
                                                if crate::platform::desktop_rpc::is_desktop() {
                                                    super::settings::Section::Storage
                                                } else if context.is_administrator() {
                                                    super::settings::Section::Users
                                                } else {
                                                    super::settings::Section::Access
                                                },
                                            ),
                                        );
                                    if let Some(menu) = menu.get() {
                                        menu.set_open(false);
                                    }
                                }
                            >
                                "Settings…"
                            </button>
                            <Show when=move || {
                                !crate::platform::desktop_rpc::is_desktop()
                                    && context.user.with(Option::is_some)
                            }>
                                <button
                                    class="text-tool"
                                    disabled=move || context.busy.get()
                                    on:click=move |_| {
                                        if let Some(menu) = menu.get() {
                                            menu.set_open(false);
                                        }
                                        logout.run(());
                                    }
                                >
                                    "Sign out"
                                </button>
                            </Show>
                            <Show when=move || !context.notice.get().is_empty()>
                                <span role="alert">{move || context.notice.get()}</span>
                            </Show>
                        </div>
                    </details>
                }
            })}
    }
}

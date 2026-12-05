//! Dedicated settings navigation. Account authority and live configuration remain native.
use super::{client, session::AccountContext};
use collagene_account_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Section {
    General,
    Users,
    Access,
    Usage,
}
impl Section {
    fn label(self) -> &'static str {
        match self {
            Self::General => "Configuration",
            Self::Users => "Users",
            Self::Access => "Access",
            Self::Usage => "Usage",
        }
    }
}

fn size(bytes: u64) -> String {
    if bytes >= 1 << 30 {
        format!("{:.1} GiB", bytes as f64 / (1u64 << 30) as f64)
    } else if bytes >= 1 << 20 {
        format!("{:.1} MiB", bytes as f64 / (1u64 << 20) as f64)
    } else if bytes >= 1 << 10 {
        format!("{:.1} KiB", bytes as f64 / (1u64 << 10) as f64)
    } else {
        format!("{bytes} bytes")
    }
}

#[component]
fn IdentityRequest(
    request: wire::PendingIdentityLink,
    users: RwSignal<Vec<wire::User>>,
    busy: RwSignal<bool>,
    send: Callback<wire::Request>,
) -> impl IntoView {
    let chosen = RwSignal::new(String::new());
    let approve_id = request.id.clone();
    let reject_id = request.id.clone();
    view! {<li class="identity-link-request">
        <div><strong>{request.identity.subject.into_string()}</strong><p>{request.identity.issuer.into_string()}</p></div>
        <label>"Registered user"<select aria-label="User for verified SSO identity" prop:value=move ||chosen.get() disabled=move ||busy.get() on:change=move |event|chosen.set(event_target_value(&event))>
            <option value="">"Choose user"</option>
            {move ||users.with(|users|users.iter().filter(|user|user.enabled).map(|user|view!{<option value=user.id.as_str().to_owned()>{format!("{} ({})",user.display_name.as_str(),user.username.as_str())}</option>}).collect_view())}
        </select></label>
        <button class="button secondary" disabled=move ||busy.get()||chosen.get().is_empty() on:click=move |_|{
            if let Some(user)=users.with_untracked(|users|users.iter().find(|user|user.id.as_str()==chosen.get_untracked()).cloned()){
                send.run(wire::Request::ApproveIdentityLink{request_id:approve_id.clone(),user_id:user.id,expected_generation:user.generation});
            }
        }>"Link account"</button>
        <button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::RejectIdentityLink{request_id:reject_id.clone()})>"Reject"</button>
    </li>}
}

#[component]
pub(crate) fn SettingsPage(
    editor_view: RwSignal<&'static str>,
    documents_visible: RwSignal<bool>,
    document_count: Memo<usize>,
    workflow_count: Memo<usize>,
    on_databases: Callback<()>,
) -> impl IntoView {
    let context = expect_context::<AccountContext>();
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let admin = RwSignal::new(None::<wire::AdminView>);
    let users = RwSignal::new(Vec::<wire::User>::new());
    let busy = RwSignal::new(false);
    let notice = RwSignal::new(String::new());
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    on_cleanup(move || alive.with_value(|alive| alive.set(false)));
    let send = Callback::new(move |request: wire::Request| {
        if desktop || busy.get_untracked() {
            return;
        }
        busy.set(true);
        notice.set(String::new());
        let alive = alive.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        spawn_local(async move {
            let response = client::ask(request).await.and_then(client::checked);
            if !alive.get()
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            let outcome = async {
                let view = match response? {
                    wire::Response::Administration(view) => view,
                    wire::Response::User(user) => {
                        users.update(|users| {
                            if let Some(current) =
                                users.iter_mut().find(|current| current.id == user.id)
                            {
                                *current = user;
                            } else {
                                users.push(user);
                            }
                        });
                        match client::ask(wire::Request::Administration)
                            .await
                            .and_then(client::checked)?
                        {
                            wire::Response::Administration(view) => view,
                            _ => return Err("Could not refresh account settings.".to_owned()),
                        }
                    }
                    _ => return Err("Unexpected settings response.".to_owned()),
                };
                if !alive.get()
                    || untrack(crate::library::library_client::analysis_connection) != connection
                {
                    return Ok(());
                }
                context.config.update(|config| {
                    if let Some(config) = config {
                        config.password_login = view.settings.password_login;
                        config.directory_login = view.directory_login.clone();
                        config.sso = view.sso.clone();
                    }
                });
                admin.set(Some(view));
                if let wire::Response::Users(rows) = client::ask(wire::Request::ListUsers)
                    .await
                    .and_then(client::checked)?
                {
                    if alive.get()
                        && untrack(crate::library::library_client::analysis_connection)
                            == connection
                    {
                        users.set(rows.into_vec());
                    }
                }
                Ok::<_, String>(())
            }
            .await;
            if !alive.get()
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            busy.set(false);
            if let Err(message) = outcome {
                notice.set(message);
            }
        });
    });
    if !desktop && context.is_administrator() {
        send.run(wire::Request::Administration);
    }
    let section = Memo::new(move |_| {
        let chosen = context.settings.get().unwrap_or(Section::General);
        if !desktop
            && !context.is_administrator()
            && matches!(chosen, Section::Users | Section::Usage)
        {
            Section::General
        } else {
            chosen
        }
    });
    view! {<section class="settings-page" aria-label="Settings">
        <header class="settings-heading"><img src="/branding/collagene-mark.svg" width="30" height="30" alt="Collagene"/><h1>"Settings"</h1><button class="button secondary" on:click=move |_|context.settings.set(None)>"Back to workspace"</button></header>
        <div class="settings-layout">
            <nav aria-label="Settings sections">{[Section::General,Section::Users,Section::Access,Section::Usage].into_iter().map(|item|view!{
                <Show when=move ||item!=Section::Users&&item!=Section::Usage || !desktop&&context.is_administrator() || desktop&&item==Section::Usage>
                    <button class="settings-nav-item" class:active=move ||section.get()==item aria-current=move ||if section.get()==item{"page"}else{"false"} on:click=move |_|context.settings.set(Some(item))>{item.label()}</button>
                </Show>
            }).collect_view()}</nav>
            <main class="settings-content">
                <Show when=move ||!context.notice.get().is_empty()><p role="alert" class="account-error">{move ||context.notice.get()}</p></Show>
                <Show when=move ||!notice.get().is_empty()><p role="alert" class="account-error">{move ||notice.get()}</p></Show>
                <Show when=move ||section.get()==Section::General>
                    <h2>"Configuration"</h2>
                    <label class="settings-field">"Sequence display"<select prop:value=move ||editor_view.get() on:change=move |event|editor_view.set(match event_target_value(&event).as_str(){"sequence"=>"sequence","map"=>"map",_=>"split"})><option value="split">"Sequence and map"</option><option value="sequence">"Sequence"</option><option value="map">"Map"</option></select></label>
                    <label class="checkbox-label"><input type="checkbox" prop:checked=move ||documents_visible.get() on:change=move |event|documents_visible.set(event_target_checked(&event))/>"Show document library"</label>
                    <Show when=move ||desktop><p>"Local desktop"</p><button class="button secondary" on:click=move |_|{context.settings.set(None);on_databases.run(());}>"Database connections and local storage"</button></Show>
                    {move ||admin.get().map(|view|view!{<dl class="settings-summary"><dt>"Server"</dt><dd>{view.origin.into_string()}</dd></dl>})}
                </Show>
                <Show when=move ||section.get()==Section::Users&&!desktop&&context.is_administrator()><super::view::UsersView/></Show>
                <Show when=move ||section.get()==Section::Access>
                    <h2>"Access"</h2>
                    <Show when=move ||desktop><p>"Desktop documents are stored locally. Configure a database connection to share them."</p><button class="button secondary" on:click=move |_|{context.settings.set(None);on_databases.run(());}>"Database connections"</button></Show>
                    <Show when=move ||!desktop>
                        {move ||context.user.get().map(|user|view!{<dl class="settings-summary"><dt>"Signed in"</dt><dd>{format!("{} ({})",user.display_name.as_str(),user.username.as_str())}</dd><dt>"Role"</dt><dd>{super::view::role_label(user.role)}</dd></dl>})}
                        <Show when=move ||context.is_development()><p>"Authentication is disabled for this development server."</p></Show>
                        {move ||context.config.get().and_then(|config|config.directory_login).map(|directory|view!{<p>{format!("Directory login: {}",directory.as_str())}</p>})}
                        {move ||context.config.get().and_then(|config|config.sso).filter(|sso|sso.login_url.as_str().starts_with('/')&&!sso.login_url.as_str().starts_with("//")).map(|sso|{
                            let label=sso.label.into_string();let path=StoredValue::new(sso.login_url.into_string());
                            view!{<p>{format!("Single sign-on: {label}")}</p><Show when=move ||context.user.with(Option::is_some)><button class="button secondary" disabled=move ||context.busy.get() on:click=move |_|if let Some(start)=context.start_sso.get_value(){let path=path.get_value();start.run(format!("{path}{}link=1",if path.contains('?'){"&"}else{"?"}));}>"Link my SSO account"</button></Show>}
                        })}
                        <Show when=move ||context.is_administrator()>
                            {move ||admin.get().map(|view|{
                                let generation=view.settings.generation;let password_login=view.settings.password_login;let sso_only=view.settings.sso_only;let has_sso=view.sso.is_some();
                                view!{<label class="checkbox-label"><input type="checkbox" disabled=move ||busy.get()||!has_sso prop:checked=sso_only on:change=move |event|send.run(wire::Request::UpdateSettings{expected_generation:generation,password_login,sso_only:event_target_checked(&event)})/>"Require SSO"</label>
                                <label class="checkbox-label"><input type="checkbox" disabled=move ||busy.get()||sso_only prop:checked=password_login on:change=move |event|send.run(wire::Request::UpdateSettings{expected_generation:generation,password_login:event_target_checked(&event),sso_only})/>"Allow local password login"</label>}
                            })}
                            <h3>"Verified SSO account requests"</h3>
                            <ul class="identity-link-requests">{move ||admin.get().map(|view|view.identity_links.into_vec().into_iter().map(|request|view!{<IdentityRequest request users busy send/>}).collect_view())}</ul>
                            <button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::Administration)>"Refresh access settings"</button>
                        </Show>
                    </Show>
                </Show>
                <Show when=move ||section.get()==Section::Usage>
                    <h2>"Usage"</h2>
                    <Show when=move ||desktop><dl class="settings-summary"><dt>"Open sequences"</dt><dd>{move ||document_count.get()}</dd><dt>"Cloning workflows"</dt><dd>{move ||workflow_count.get()}</dd></dl></Show>
                    {move ||admin.get().map(|view|view!{<dl class="settings-summary"><dt>"Saved documents"</dt><dd>{view.usage.documents}</dd><dt>"Folders"</dt><dd>{view.usage.folders}</dd><dt>"Revisions"</dt><dd>{view.usage.revisions}</dd><dt>"Archive storage"</dt><dd>{size(view.usage.archive_bytes)}</dd><dt>"Enabled users"</dt><dd>{format!("{} / {}",view.usage.enabled_users,view.usage.users)}</dd></dl>})}
                    <Show when=move ||!desktop&&context.is_administrator()><button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::Administration)>"Refresh usage"</button></Show>
                </Show>
            </main>
        </div>
    </section>}
}

//! Account administration uses typed native requests; no passwords or hashes in lists.
use super::{client, editor::UserEditor, session::AccountContext};
use collagene_account_protocol as wire;
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

pub(super) fn role_label(role: wire::Role) -> &'static str {
    match role {
        wire::Role::Reader => "Reader",
        wire::Role::Contributor => "Contributor",
        wire::Role::Administrator => "Administrator",
    }
}

#[component]
pub(super) fn UsersPanel(on_close: Callback<()>) -> impl IntoView {
    let users = RwSignal::new(Vec::<wire::User>::new());
    let selected = RwSignal::new(None::<Option<String>>);
    let busy = RwSignal::new(false);
    let notice = RwSignal::new(String::new());
    let issued_key = RwSignal::new(None::<String>);
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    on_cleanup(move || alive.with_value(|life| life.set(false)));
    let context = use_context::<AccountContext>();
    let send = Callback::new(move |request: wire::Request| {
        if busy.get_untracked() {
            return;
        }
        busy.set(true);
        notice.set(String::new());
        issued_key.set(None);
        let alive = alive.get_value();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let changes_credentials = matches!(
            &request,
            wire::Request::ResetPassword { .. } | wire::Request::UnlinkIdentity { .. }
        );
        spawn_local(async move {
            let response = client::ask(request).await;
            if !alive.get()
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            busy.set(false);
            let response = match response {
                Ok(wire::Response::Failure {
                    code: wire::ErrorCode::Unauthenticated,
                    ..
                }) => {
                    crate::library::library_client::browser_session().disconnect();
                    return;
                }
                Ok(response) => client::checked(response),
                Err(error) => Err(error),
            };
            let mut replace = None;
            match response {
                Ok(wire::Response::Users(rows)) => users.set(rows.into_vec()),
                Ok(wire::Response::User(user)) => replace = Some(user),
                Ok(wire::Response::ApiKeyIssued { user, key }) => {
                    issued_key.set(Some(key.expose().to_owned()));
                    replace = Some(user);
                }
                Ok(_) => notice.set("Unexpected account response.".into()),
                Err(error) => notice.set(error),
            }
            if let Some(user) = replace {
                let updated_user = user.clone();
                selected.set(Some(Some(user.id.as_str().to_owned())));
                users.update(|rows| {
                    if let Some(current) = rows.iter_mut().find(|current| current.id == user.id) {
                        *current = user;
                    } else {
                        rows.push(user);
                    }
                    rows.sort_by(|a, b| a.username.cmp(&b.username));
                });
                // Publish global account changes last: role loss can unmount
                // this panel immediately, while revocation returns to sign-in.
                if let Some(context) = context {
                    let current = context.user.get_untracked();
                    if let Some(current) = current.filter(|current| current.id == updated_user.id) {
                        let revoked = changes_credentials
                            || current.role != updated_user.role
                            || current.enabled != updated_user.enabled;
                        context.user.set(Some(updated_user));
                        if revoked {
                            crate::library::library_client::browser_session().disconnect();
                        }
                    }
                }
            }
        });
    });
    send.run(wire::Request::ListUsers);
    view! {
        <div class="account-panel-backdrop">
            <section class="account-panel" role="dialog" aria-modal="true" aria-label="Users" on:keydown=move |event:web_sys::KeyboardEvent|if event.key()=="Escape"{on_close.run(());}>
                <header><h2>"Users"</h2><button class="icon-button" autofocus aria-label="Close users" on:click=move |_|on_close.run(())>"×"</button></header>
                <div class="account-panel-actions">
                    <button class="button secondary" disabled=move ||busy.get() on:click=move |_|{selected.set(Some(None));notice.set(String::new());issued_key.set(None);}>"Add user"</button>
                    <button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::ListUsers)>"Refresh"</button>
                    <Show when=move ||busy.get()><span role="status">"Saving…"</span></Show>
                </div>
                <Show when=move ||!notice.get().is_empty()><p role="alert" class="account-error">{move ||notice.get()}</p></Show>
                <div class="account-table-scroll"><table class="account-table">
                    <thead><tr><th>"Username"</th><th>"Name"</th><th>"Role"</th><th>"Status"</th><th></th></tr></thead>
                    <tbody><For each=move ||users.get() key=|user|(user.id.as_str().to_owned(),user.generation) children=move |user| {
                        let id=user.id.as_str().to_owned();
                        view! {<tr><td>{user.username.into_string()}</td><td>{user.display_name.into_string()}</td><td>{role_label(user.role)}</td><td>{if user.enabled{"Enabled"}else{"Disabled"}}</td><td><button class="text-tool" disabled=move ||busy.get() on:click=move |_|{selected.set(Some(Some(id.clone())));issued_key.set(None);}>"Edit"</button></td></tr>}
                    }/></tbody>
                </table></div>
                {move ||selected.get().and_then(|id|match id {
                    None=>Some(None),
                    Some(id)=>users.with(|rows|rows.iter().find(|user|user.id.as_str()==id).cloned()).map(Some),
                }).map(|user|view! {<UserEditor user busy send notice/>})}
                <Show when=move ||issued_key.with(Option::is_some)>
                    <label class="account-issued-key">"New API key"<input type="text" readonly autocomplete="off" aria-label="New API key" prop:value=move ||issued_key.get().unwrap_or_default()/></label>
                </Show>
            </section>
        </div>
    }
}

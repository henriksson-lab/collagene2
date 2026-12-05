//! One user's editable profile and deliberately separate credential actions.
use super::view::role_label;
use collagene_account_protocol as wire;
use collagene_library_protocol::Text;
use leptos::{html, prelude::*};

fn text<const N: usize>(value: impl AsRef<str>) -> Result<Text<N>, String> {
    Text::new(value).map_err(|error| error.to_string())
}

fn confirmed_password(
    password: NodeRef<html::Input>,
    confirmation: NodeRef<html::Input>,
    minimum: usize,
    optional: bool,
) -> Result<Option<wire::Secret>, String> {
    let input = password.get().ok_or("Password field is unavailable.")?;
    let repeated = confirmation
        .get()
        .ok_or("Password confirmation is unavailable.")?;
    let value = input.value();
    if value != repeated.value() {
        return Err("Passwords do not match.".into());
    }
    let secret = if optional && value.is_empty() {
        None
    } else {
        if value.chars().count() < minimum {
            return Err(format!("Use a password of at least {minimum} characters."));
        }
        Some(wire::Secret::new(value).map_err(|error| error.to_string())?)
    };
    input.set_value("");
    repeated.set_value("");
    Ok(secret)
}

#[component]
pub(super) fn UserEditor(
    user: Option<wire::User>,
    busy: RwSignal<bool>,
    send: Callback<wire::Request>,
    notice: RwSignal<String>,
) -> impl IntoView {
    let original = StoredValue::new(user.clone());
    let username = RwSignal::new(
        user.as_ref()
            .map(|user| user.username.as_str().to_owned())
            .unwrap_or_default(),
    );
    let name = RwSignal::new(
        user.as_ref()
            .map(|user| user.display_name.as_str().to_owned())
            .unwrap_or_default(),
    );
    let role = RwSignal::new(
        user.as_ref()
            .map(|user| user.role)
            .unwrap_or(wire::Role::Contributor),
    );
    let enabled = RwSignal::new(user.as_ref().is_none_or(|user| user.enabled));
    let password = NodeRef::<html::Input>::new();
    let confirmation = NodeRef::<html::Input>::new();
    let context = expect_context::<super::session::AccountContext>();
    let minimum = move || {
        context.config.with(|config| {
            config
                .as_ref()
                .map(|config| config.minimum_password_length)
                .unwrap_or(wire::DEFAULT_MINIMUM_PASSWORD_LENGTH)
        })
    };
    let label = RwSignal::new(String::new());
    let is_new = user.is_none();
    let save = move |event: web_sys::SubmitEvent| {
        event.prevent_default();
        let request = (|| {
            let display_name = text(name.get_untracked())?;
            if let Some(user) = original.get_value() {
                Ok(wire::Request::UpdateUser(wire::UpdateUser {
                    user_id: user.id,
                    expected_generation: user.generation,
                    display_name,
                    role: role.get_untracked(),
                    enabled: enabled.get_untracked(),
                }))
            } else {
                let username = text(username.get_untracked())?;
                let password = confirmed_password(password, confirmation, minimum(), true)?;
                Ok(wire::Request::CreateUser(wire::CreateUser {
                    username,
                    display_name,
                    password,
                    role: role.get_untracked(),
                }))
            }
        })();
        match request {
            Ok(request) => send.run(request),
            Err(error) => notice.set(error),
        }
    };
    let reset_password = move |_| {
        let Some(user) = original.get_value() else {
            return;
        };
        match confirmed_password(password, confirmation, minimum(), false) {
            Ok(Some(password)) => send.run(wire::Request::ResetPassword {
                user_id: user.id,
                expected_generation: user.generation,
                password,
            }),
            Ok(None) => unreachable!("Password reset requires a password"),
            Err(error) => notice.set(error),
        }
    };
    let issue_key = move |_| {
        let Some(user) = original.get_value() else {
            return;
        };
        match text(label.get_untracked()) {
            Ok(label) => send.run(wire::Request::IssueApiKey {
                user_id: user.id,
                expected_generation: user.generation,
                label,
                expires_at: None,
            }),
            Err(error) => notice.set(error),
        }
    };
    view! {
        <section class="account-editor">
            <h3>{if is_new{"Add user"}else{"Edit user"}}</h3>
            <form on:submit=save>
                <div class="account-fields">
                    <label>"Username"<input aria-label="Account username" autocomplete="off" required maxlength="64" disabled=move ||busy.get()||!is_new prop:value=move ||username.get() on:input=move |event|username.set(event_target_value(&event))/></label>
                    <label>"Name"<input aria-label="Account display name" required maxlength="256" disabled=move ||busy.get() prop:value=move ||name.get() on:input=move |event|name.set(event_target_value(&event))/></label>
                    <label>"Role"<select aria-label="Account role" disabled=move ||busy.get() prop:value=move ||match role.get(){wire::Role::Reader=>"reader",wire::Role::Contributor=>"contributor",wire::Role::Administrator=>"administrator"} on:change=move |event|role.set(match event_target_value(&event).as_str(){"reader"=>wire::Role::Reader,"administrator"=>wire::Role::Administrator,_=>wire::Role::Contributor})>
                        {[wire::Role::Reader,wire::Role::Contributor,wire::Role::Administrator].into_iter().map(|role|view!{<option value=match role{wire::Role::Reader=>"reader",wire::Role::Contributor=>"contributor",wire::Role::Administrator=>"administrator"}>{role_label(role)}</option>}).collect_view()}
                    </select></label>
                    <Show when=move ||!is_new><label class="account-enabled"><input type="checkbox" disabled=move ||busy.get() prop:checked=move ||enabled.get() on:change=move |event|enabled.set(event_target_checked(&event))/>"Enabled"</label></Show>
                    <Show when=move ||is_new><label>"Password (optional for SSO)"<input node_ref=password aria-label="Account password" type="password" autocomplete="new-password" minlength=move ||minimum().to_string() maxlength="1024" disabled=move ||busy.get()/></label><label>"Confirm password"<input node_ref=confirmation aria-label="Confirm account password" type="password" autocomplete="new-password" minlength=move ||minimum().to_string() maxlength="1024" disabled=move ||busy.get()/></label></Show>
                </div>
                <button class="button primary" type="submit" disabled=move ||busy.get()>{if is_new{"Create user"}else{"Save user"}}</button>
            </form>
            {user.map(|user|{
                let identities=user.identities.into_vec();let keys=user.api_keys.into_vec();
                view! {
                    <details><summary>"Password"</summary><div class="account-credential-row"><label>"New password"<input node_ref=password type="password" aria-label="New account password" autocomplete="new-password" minlength=move ||minimum().to_string() maxlength="1024" disabled=move ||busy.get()/></label><label>"Confirm password"<input node_ref=confirmation type="password" aria-label="Confirm new account password" autocomplete="new-password" minlength=move ||minimum().to_string() maxlength="1024" disabled=move ||busy.get()/></label><button class="button secondary" disabled=move ||busy.get() on:click=reset_password>"Set password"</button></div></details>
                    <details><summary>"SSO identities"</summary>
                        <ul>{identities.into_iter().map(|identity|{let id=user.id.clone();let generation=user.generation;let remove=identity.clone();view!{<li><span>{identity.issuer.into_string()}" · "{identity.subject.into_string()}</span><button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::UnlinkIdentity {user_id:id.clone(),expected_generation:generation,identity:remove.clone()})>"Unlink"</button></li>}}).collect_view()}</ul>
                    </details>
                    <details><summary>"API keys"</summary>
                        <ul>{keys.into_iter().map(|key|{let id=user.id.clone();let generation=user.generation;let key_id=key.id;view!{<li><span>{key.label.into_string()}</span><button class="text-tool" disabled=move ||busy.get() on:click=move |_|send.run(wire::Request::RevokeApiKey {user_id:id.clone(),expected_generation:generation,key_id:key_id.clone()})>"Revoke"</button></li>}}).collect_view()}</ul>
                        <div class="account-credential-row"><input placeholder="Key name" aria-label="API key name" maxlength="128" prop:value=move ||label.get() on:input=move |event|label.set(event_target_value(&event))/><button class="button secondary" disabled=move ||busy.get() on:click=issue_key>"Create key"</button></div>
                    </details>
                }
            })}
        </section>
    }
}

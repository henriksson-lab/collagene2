//! Browser server mode has one application session, independent of sidebar lifetime.
use super::library_client::{analysis_connection, browser_session};
use collagene_library_protocol as wire;
use leptos::{html, prelude::*};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(crate) fn ServerApplication() -> impl IntoView {
    let desktop = crate::platform::desktop_rpc::is_desktop();
    let connected = Memo::new(move |_| desktop || analysis_connection().1);
    // Keep an opened workspace mounted behind the sign-in screen if its session
    // expires. Signing in again must not discard unsaved documents or workflows.
    let started = RwSignal::new(desktop);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let key = NodeRef::<html::Input>::new();
    Effect::new(move |_| {
        if connected.get() {
            started.set(true);
        }
    });
    let sign_in = move |event: web_sys::SubmitEvent| {
        event.prevent_default();
        if busy.get_untracked() {
            return;
        }
        let Some(input) = key.get() else { return };
        let value = input.value();
        input.set_value("");
        let session = browser_session();
        if let Err(message) = session.connect(value) {
            error.set(message);
            return;
        }
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let result = session
                .request(wire::Request::Browse {
                    parent: None,
                    page: wire::PageRequest {
                        offset: 0,
                        limit: 1,
                        expected_catalog_generation: None,
                    },
                })
                .await;
            match result {
                Ok(reply) => match reply.outcome {
                    wire::Outcome::Success(wire::Success::Browsed(_))
                        if session.context().is_some() => {}
                    wire::Outcome::Failure(failure) => error.set(failure.message.into_string()),
                    _ => error.set("Could not open the lab database.".into()),
                },
                Err(message) => error.set(message),
            }
            busy.set(false);
        });
    };
    view! {
        <Show when=move ||started.get()>
            <div class="authenticated-application" inert=move ||!connected.get()>
                <crate::app::App/>
            </div>
        </Show>
        <Show when=move ||!connected.get()>
            <main class="server-sign-in" aria-label="Sign in to Collagene">
                <form on:submit=sign_in>
                    <img src="/branding/collagene-logo.png" alt="Collagene" width="96" height="96"/>
                    <h1>"Sign in to Collagene"</h1>
                    <label>"Member access key"
                        <input node_ref=key type="password" aria-label="Member access key"
                            autocomplete="off" required maxlength="64" disabled=move ||busy.get()/>
                    </label>
                    <Show when=move ||!error.get().is_empty()>
                        <p role="alert">{move ||error.get()}</p>
                    </Show>
                    <button class="button primary" type="submit" disabled=move ||busy.get()>
                        {move ||if busy.get() {"Connecting…"} else {"Sign in"}}
                    </button>
                </form>
            </main>
        </Show>
    }
}

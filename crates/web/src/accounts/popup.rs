//! OIDC navigation stays outside the workspace so unsaved workflow tabs survive.
use super::client;
use collagene_account_protocol as wire;
use leptos::prelude::*;
use std::{cell::RefCell, rc::Rc};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::spawn_local;

#[derive(Default)]
struct State {
    popup: Option<web_sys::Window>,
    timer: Option<(i32, Closure<dyn FnMut()>)>,
    started: f64,
    polling: bool,
    stopped: bool,
    generation: u64,
}
#[derive(Clone, Default)]
pub(super) struct PopupLogin(Rc<RefCell<State>>);
impl PopupLogin {
    pub fn stop(&self) {
        let (popup, timer) = {
            let mut state = self.0.borrow_mut();
            state.stopped = true;
            state.generation = state.generation.wrapping_add(1);
            (state.popup.take(), state.timer.take())
        };
        if let Some((id, _callback)) = timer {
            if let Some(window) = web_sys::window() {
                window.clear_interval_with_handle(id);
            }
        }
        if let Some(popup) = popup {
            let _ = popup.close();
        }
    }
    pub fn start(
        &self,
        url: &str,
        linking: Option<(String, Vec<wire::Identity>)>,
        done: Callback<()>,
        failed: Callback<String>,
    ) -> Result<(), String> {
        self.stop();
        if !url.starts_with('/') || url.starts_with("//") {
            return Err("Invalid sign-in address.".into());
        }
        let window = web_sys::window().ok_or("No browser window")?;
        let popup = window
            .open_with_url_and_target_and_features(
                url,
                "collagene-sign-in",
                "popup,width=560,height=760",
            )
            .map_err(|_| "Could not open sign-in window.")?
            .ok_or("Allow pop-ups to sign in.")?;
        {
            let mut state = self.0.borrow_mut();
            state.popup = Some(popup);
            state.started = js_sys::Date::now();
            state.polling = false;
            state.stopped = false;
        }
        let generation = self.0.borrow().generation;
        let login = self.clone();
        let callback = Closure::<dyn FnMut()>::new(move || {
            let (closing, pending_approval) = {
                let mut state = login.0.borrow_mut();
                if state.stopped || state.generation != generation {
                    return;
                }
                if state.polling {
                    return;
                }
                state.polling = true;
                let pending = state
                    .popup
                    .as_ref()
                    .and_then(|popup| popup.location().pathname().ok())
                    .is_some_and(|path| path == "/auth/identity/pending");
                (
                    state
                        .popup
                        .as_ref()
                        .is_none_or(|popup| popup.closed().unwrap_or(true))
                        || js_sys::Date::now() - state.started > 600_000.0,
                    pending,
                )
            };
            if pending_approval {
                login.stop();
                failed.run(
                    "Ask an administrator to link your sign-in to your registered account.".into(),
                );
                return;
            }
            let login = login.clone();
            let linking = linking.clone();
            spawn_local(async move {
                let response = client::ask(wire::Request::Session).await;
                {
                    let mut state = login.0.borrow_mut();
                    if state.stopped || state.generation != generation {
                        return;
                    }
                    state.polling = false;
                }
                match response {
                    Ok(wire::Response::SignedIn(session))
                        if linking.as_ref().is_none_or(|(user, identities)| {
                            session.user.id.as_str() == user
                                && session.user.identities.as_slice() != identities.as_slice()
                        }) =>
                    {
                        login.stop();
                        done.run(());
                    }
                    Ok(_) if closing => {
                        login.stop();
                        failed.run("Sign-in was cancelled or timed out.".into());
                    }
                    Ok(_) => {}
                    Err(message) => {
                        login.stop();
                        failed.run(message);
                    }
                }
            });
        });
        match window.set_interval_with_callback_and_timeout_and_arguments_0(
            callback.as_ref().unchecked_ref(),
            750,
        ) {
            Ok(id) => {
                self.0.borrow_mut().timer = Some((id, callback));
                Ok(())
            }
            Err(_) => {
                self.stop();
                Err("Could not wait for sign-in.".into())
            }
        }
    }
}

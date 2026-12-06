//! Same-origin shared-library transport using the application session cookie.
//! Signing out aborts pending requests and invalidates their eventual replies.
use collagene_library_protocol as wire;
use leptos::prelude::{ArcRwSignal, Get, Update};
use std::{cell::RefCell, collections::BTreeMap, rc::Rc};
use std::{future::Future, pin::Pin};
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::JsFuture;

const ENDPOINT: &str = "/api/library";
const REQUEST_TIMEOUT_MS: i32 = 60_000;
const MAX_FRAME_BYTES: usize = wire::HEADER_BYTES + wire::MAX_MESSAGE_BYTES;

/// The folder UI consumes this boundary. Browser requests use the configured
/// server; Tauri dispatches to its embedded library without a network login.
pub trait LibraryClient {
    fn is_local(&self) -> bool {
        false
    }
    fn remote_key(&self) -> String;
    fn context(&self) -> Option<wire::LabContext>;
    /// Changes whenever this login is invalidated, including a reconnect to the same lab.
    fn publication_epoch(&self) -> u64;
    fn disconnect(&self);
    fn request(
        &self,
        operation: wire::Request,
    ) -> Pin<Box<dyn Future<Output = Result<wire::ResponseEnvelope, String>> + '_>>;
}

pub type Client = Rc<dyn LibraryClient>;
thread_local! {
    // One app-scoped database context; source import and library panes share it.
    static BROWSER_SESSION: Rc<Session> = Rc::new(Session::default());
}
pub(crate) fn browser_session() -> Rc<Session> {
    BROWSER_SESSION.with(Clone::clone)
}
pub fn browser() -> Client {
    if crate::platform::desktop_rpc::is_desktop() {
        Rc::new(DesktopSession::default())
    } else {
        browser_session()
    }
}

#[derive(Clone)]
pub struct Session(Rc<RefCell<State>>, ArcRwSignal<u64>);
impl Default for Session {
    fn default() -> Self {
        Self(Rc::new(RefCell::new(State::default())), ArcRwSignal::new(0))
    }
}
/// Automatic viewer work observes confirmed login changes. Ordinary actions stay
/// explicit; connecting never replays their earlier requests.
pub(crate) fn analysis_connection() -> (u64, bool) {
    if crate::platform::desktop_rpc::is_desktop() {
        return (0, true);
    }
    let session = browser_session();
    (session.1.get(), session.context().is_some())
}

#[derive(Default)]
struct State {
    epoch: u64,
    next_request: u64,
    context: Option<wire::LabContext>,
    pending: BTreeMap<u64, web_sys::AbortController>,
}

impl LibraryClient for Session {
    fn remote_key(&self) -> String {
        web_sys::window()
            .and_then(|window| window.location().origin().ok())
            .unwrap_or_default()
    }
    fn context(&self) -> Option<wire::LabContext> {
        Session::context(self)
    }
    fn publication_epoch(&self) -> u64 {
        self.0.borrow().epoch
    }
    fn disconnect(&self) {
        Session::disconnect(self);
    }
    fn request(
        &self,
        operation: wire::Request,
    ) -> Pin<Box<dyn Future<Output = Result<wire::ResponseEnvelope, String>> + '_>> {
        Box::pin(Session::request(self, operation))
    }
}

enum Call {
    Library(wire::Request),
    Discussion(wire::discussion::Request),
}
enum Reply {
    Library(wire::ResponseEnvelope),
    Discussion(wire::discussion::ResponseEnvelope),
}

struct BinaryProfile {
    path: &'static str,
    media: &'static str,
    request_limit: usize,
    response_limit: usize,
    timeout_ms: i32,
}

impl Session {
    /// Reopen the configured database using the host's session cookie (or its
    /// explicit development mode). Only a successful reply confirms the context.
    pub fn begin(&self) {
        self.disconnect();
    }

    pub fn disconnect(&self) {
        let pending = {
            let mut state = self.0.borrow_mut();
            state.epoch = state.epoch.wrapping_add(1);
            state.context = None;
            std::mem::take(&mut state.pending)
        };
        for (_, controller) in pending {
            controller.abort();
        }
        self.1
            .update(|revision| *revision = revision.wrapping_add(1));
    }

    pub fn context(&self) -> Option<wire::LabContext> {
        self.0.borrow().context.clone()
    }

    pub async fn source_request(
        &self,
        bytes: &[u8],
        external: &web_sys::AbortSignal,
    ) -> Result<Vec<u8>, String> {
        use collagene_source_gateway::wire as source;
        if bytes.get(..4) != Some(b"CGSQ".as_slice()) {
            return Err("Invalid source request.".into());
        }
        self.binary_request(
            bytes,
            external,
            BinaryProfile {
                path: "/api/source-import/v1",
                media: "application/vnd.collagene.source+postcard",
                request_limit: source::MAX_REQUEST,
                response_limit: source::MAX_RESPONSE,
                timeout_ms: 90_000,
            },
        )
        .await
    }
    pub async fn analysis_request(
        &self,
        request: &collagene_analysis_transport::Request,
        external: &web_sys::AbortSignal,
    ) -> Result<collagene_analysis_transport::Response, String> {
        use collagene_analysis_transport as analysis;
        let bytes = analysis::encode_request(request).map_err(|e| e.to_string())?;
        let response = self
            .binary_request(
                &bytes,
                external,
                BinaryProfile {
                    path: analysis::PATH,
                    media: analysis::MEDIA_TYPE,
                    request_limit: analysis::MAX_REQUEST_BYTES,
                    response_limit: analysis::MAX_RESPONSE_BYTES,
                    timeout_ms: 60_000,
                },
            )
            .await?;
        analysis::decode_response_for(&response, request).map_err(|e| e.to_string())
    }
    /// Stable, durable mutations use their separate receipt-bearing namespace.
    pub async fn sync_request(
        &self,
        request: &collagene_library_sync::RequestEnvelope,
        external: &web_sys::AbortSignal,
    ) -> Result<collagene_library_sync::ResponseEnvelope, String> {
        use collagene_library_sync as sync;
        let bytes = sync::encode_request(request).map_err(|error| error.to_string())?;
        let response = self
            .binary_request(
                &bytes,
                external,
                BinaryProfile {
                    path: sync::ENDPOINT,
                    media: sync::MEDIA_TYPE,
                    request_limit: sync::HEADER_BYTES + sync::MAX_MESSAGE_BYTES,
                    response_limit: sync::HEADER_BYTES + sync::MAX_RESPONSE_BYTES,
                    timeout_ms: 60_000,
                },
            )
            .await?;
        sync::decode_response_for(&response, request).map_err(|error| error.to_string())
    }
    async fn binary_request(
        &self,
        bytes: &[u8],
        external: &web_sys::AbortSignal,
        profile: BinaryProfile,
    ) -> Result<Vec<u8>, String> {
        if bytes.len() > profile.request_limit {
            return Err("Request exceeds its size limit.".into());
        }
        if external.aborted() {
            return Err("Request cancelled.".into());
        }
        let controller =
            web_sys::AbortController::new().map_err(|_| "Cannot start server request")?;
        let (id, epoch, context) = {
            let mut state = self.0.borrow_mut();
            let context = state
                .context
                .clone()
                .ok_or("Connect to the lab to run this action.")?;
            state.next_request = state
                .next_request
                .checked_add(1)
                .ok_or("Library request IDs exhausted; reload the app.")?;
            let id = state.next_request;
            state.pending.insert(id, controller.clone());
            (id, state.epoch, context)
        };
        let mut lifetime = RequestLifetime {
            state: self.0.clone(),
            request_id: id,
            controller: controller.clone(),
            timeout: None,
        };
        let abort = controller.clone();
        let listener = Closure::<dyn FnMut()>::new(move || abort.abort());
        external
            .add_event_listener_with_callback("abort", listener.as_ref().unchecked_ref())
            .map_err(|_| "Cannot attach request cancellation")?;
        let _external = ExternalAbort {
            signal: external.clone(),
            listener,
        };
        if external.aborted() {
            controller.abort();
        }
        let abort = controller.clone();
        let timeout = Closure::<dyn FnMut()>::new(move || abort.abort());
        let window = web_sys::window().ok_or("No browser window")?;
        let timer = window
            .set_timeout_with_callback_and_timeout_and_arguments_0(
                timeout.as_ref().unchecked_ref(),
                profile.timeout_ms,
            )
            .map_err(|_| "Cannot bound request duration")?;
        lifetime.timeout = Some((timer, timeout));
        let init = web_sys::RequestInit::new();
        init.set_method("POST");
        init.set_mode(web_sys::RequestMode::SameOrigin);
        init.set_credentials(web_sys::RequestCredentials::SameOrigin);
        init.set_redirect(web_sys::RequestRedirect::Error);
        init.set_signal(Some(&controller.signal()));
        init.set_body(&js_sys::Uint8Array::from(bytes));
        let http = web_sys::Request::new_with_str_and_init(profile.path, &init)
            .map_err(|_| "Cannot prepare server request")?;
        http.headers()
            .set("Content-Type", profile.media)
            .map_err(|_| "Cannot set server content type")?;
        http.headers()
            .set("Accept", profile.media)
            .map_err(|_| "Cannot set server response type")?;
        http.headers()
            .set(wire::EXPECTED_LAB_HEADER, context.lab_id.as_str())
            .map_err(|_| "Cannot pin server lab")?;
        let response = JsFuture::from(window.fetch_with_request(&http))
            .await
            .map_err(|_| "Server request interrupted or timed out.")?
            .dyn_into::<web_sys::Response>()
            .map_err(|_| "Invalid server response")?;
        if self.0.borrow().epoch != epoch {
            return Err("The library login changed; server response discarded.".into());
        }
        match response.status() {
            401 | 412 => {
                self.disconnect();
                return Err(
                    "The lab login or database changed. Reconnect to the lab library first.".into(),
                );
            }
            403 => return Err("This action is not permitted by the lab server.".into()),
            404 | 405 => return Err("This action is not enabled on this server.".into()),
            413 => return Err("Server request exceeds its limit.".into()),
            429 | 503 => return Err("Server is busy; wait briefly before retrying.".into()),
            _ if !response.ok() => {
                return Err("Server request failed.".into());
            }
            _ => {}
        }
        if response
            .headers()
            .get("content-type")
            .ok()
            .flatten()
            .is_none_or(|s| s.split(';').next().unwrap_or("").trim() != profile.media)
        {
            return Err("Unexpected server response type.".into());
        }
        let bytes = crate::platform::http::read_bounded(&response, profile.response_limit)
            .await
            .map_err(|_| "Server response was interrupted or exceeded its limit.")?;
        if self.0.borrow().epoch != epoch || external.aborted() {
            return Err("Server response discarded after cancellation or login change.".into());
        }
        Ok(bytes)
    }

    pub async fn request(
        &self,
        operation: wire::Request,
    ) -> Result<wire::ResponseEnvelope, String> {
        crate::library::library_capture::ensure_public_document_request(&operation)?;
        match self.exchange(Call::Library(operation)).await? {
            Reply::Library(reply) => Ok(reply),
            _ => unreachable!("matched request domain"),
        }
    }
    pub async fn discussion(
        &self,
        operation: wire::discussion::Request,
    ) -> Result<wire::discussion::ResponseEnvelope, String> {
        match self.exchange(Call::Discussion(operation)).await? {
            Reply::Discussion(reply) => Ok(reply),
            _ => unreachable!("matched request domain"),
        }
    }
    async fn exchange(&self, operation: Call) -> Result<Reply, String> {
        let controller =
            web_sys::AbortController::new().map_err(|_| "Cannot start a library request")?;
        let (request_id, epoch, context) = {
            let mut state = self.0.borrow_mut();
            let mutation = match &operation {
                Call::Discussion(_) => true,
                Call::Library(request) => request.is_mutation(),
            };
            if mutation && state.context.is_none() {
                return Err("Load and review the selected lab before sending changes.".into());
            }
            state.next_request = state.next_request.checked_add(1).ok_or(
                "This library session has exhausted its request identifiers; reload the app.",
            )?;
            let id = state.next_request;
            state.pending.insert(id, controller.clone());
            (id, state.epoch, state.context.clone())
        };
        let mut lifetime = RequestLifetime {
            state: self.0.clone(),
            request_id,
            controller: controller.clone(),
            timeout: None,
        };
        let abort = controller.clone();
        let on_timeout = Closure::<dyn FnMut()>::new(move || abort.abort());
        let window = web_sys::window().ok_or("No browser window")?;
        let timeout = window
            .set_timeout_with_callback_and_timeout_and_arguments_0(
                on_timeout.as_ref().unchecked_ref(),
                REQUEST_TIMEOUT_MS,
            )
            .map_err(|_| "Cannot bound the library request duration")?;
        lifetime.timeout = Some((timeout, on_timeout));
        let (request, discussion_request, bytes, endpoint, media, max_response) = match operation {
            Call::Library(operation) => {
                let request = wire::RequestEnvelope {
                    request_id,
                    request: operation,
                };
                let bytes = wire::encode_request(&request).map_err(|e| e.to_string())?;
                (
                    Some(request),
                    None,
                    bytes,
                    ENDPOINT,
                    wire::MEDIA_TYPE,
                    MAX_FRAME_BYTES,
                )
            }
            Call::Discussion(operation) => {
                let request = wire::discussion::RequestEnvelope {
                    request_id,
                    request: operation,
                };
                let bytes =
                    wire::discussion::encode_request(&request).map_err(|e| e.to_string())?;
                (
                    None,
                    Some(request),
                    bytes,
                    wire::discussion::ENDPOINT,
                    wire::discussion::MEDIA_TYPE,
                    wire::discussion::MAX_RESPONSE_BYTES,
                )
            }
        };
        let body = js_sys::Uint8Array::from(bytes.as_slice());
        let init = web_sys::RequestInit::new();
        init.set_method("POST");
        init.set_mode(web_sys::RequestMode::SameOrigin);
        init.set_credentials(web_sys::RequestCredentials::SameOrigin);
        init.set_redirect(web_sys::RequestRedirect::Error);
        init.set_signal(Some(&controller.signal()));
        init.set_body(&body);
        let http = web_sys::Request::new_with_str_and_init(endpoint, &init)
            .map_err(|_| "Cannot prepare the library request")?;
        http.headers()
            .set("Content-Type", media)
            .map_err(|_| "Cannot prepare the library content type")?;
        http.headers()
            .set("Accept", media)
            .map_err(|_| "Cannot prepare the library response type")?;
        if let Some(context) = &context {
            http.headers()
                .set(wire::EXPECTED_LAB_HEADER, context.lab_id.as_str())
                .map_err(|_| "Cannot pin the requested lab database")?;
        }
        let response = JsFuture::from(window.fetch_with_request(&http))
            .await
            .map_err(|_| "Library request interrupted or timed out; local work is unchanged.")?
            .dyn_into::<web_sys::Response>()
            .map_err(|_| "Invalid library response")?;
        if self.0.borrow().epoch != epoch {
            return Err("The library session changed; this reply was discarded.".into());
        }
        match response.status() {
            401 => {
                self.disconnect();
                return Err("Your session has ended. Sign in again.".into());
            }
            403 => return Err("Your current member role does not permit this operation.".into()),
            412 => {
                self.disconnect();
                return Err("The server's lab changed. Reconnect and review the selected database before saving.".into());
            }
            428 => {
                return Err(
                    "The server requires a database identity pin. Reload this app before saving."
                        .into(),
                );
            }
            404 | 405 => return Err("Shared library access is not enabled on this server.".into()),
            413 => return Err("The document exceeds this server's library size limit.".into()),
            429 | 503 => {
                return Err(
                    "The library server is busy. Retry without changing your local work.".into(),
                );
            }
            _ if !response.ok() => {
                return Err(format!(
                    "Library request failed (HTTP {}); local work is unchanged.",
                    response.status()
                ));
            }
            _ => {}
        }
        if response
            .headers()
            .get("content-type")
            .ok()
            .flatten()
            .is_none_or(|value| value.split(';').next().unwrap_or("").trim() != media)
        {
            return Err("The server returned an unexpected library response type.".into());
        }
        let bytes = crate::platform::http::read_bounded(&response, max_response).await?;
        let (reply, reply_context) = if let Some(request) = request {
            let reply = wire::decode_response_for(&bytes, &request)
                .map_err(|e| format!("Library reply was rejected: {e}"))?;
            if let Some(context) = &context {
                reply
                    .validate_for_in_context(&request, &context.lab_id)
                    .map_err(|_| "The server's lab changed; reconnect before continuing.")?;
            }
            let context = reply.context.clone();
            (Reply::Library(reply), context)
        } else {
            let request = discussion_request.ok_or("Missing discussion request")?;
            let context = context
                .as_ref()
                .ok_or("Connect to the lab library first.")?;
            let reply = wire::discussion::decode_response(&bytes).map_err(|e| e.to_string())?;
            reply
                .validate_for(&request, &context.lab_id)
                .map_err(|_| "Discussion reply does not match this exact request and lab.")?;
            let context = Some(reply.context.clone());
            (Reply::Discussion(reply), context)
        };
        let mut state = self.0.borrow_mut();
        if state.epoch != epoch {
            return Err("The library session changed; this reply was discarded.".into());
        }
        // A typed server failure can carry the lab identity without granting a
        // confirmed application session. Only a successful initial reply opens it.
        if state.context.is_none()
            && matches!(&reply, Reply::Library(envelope) if matches!(&envelope.outcome, wire::Outcome::Failure(_)))
        {
            return Ok(reply);
        }
        let established = state.context.is_none() && reply_context.is_some();
        if let Some(previous) = &state.context {
            if reply_context
                .as_ref()
                .is_none_or(|context| context.lab_id != previous.lab_id)
            {
                return Err("The server's lab changed; reconnect before continuing.".into());
            }
        } else if let Some(context) = &reply_context {
            state.context = Some(context.clone());
        }
        drop(state);
        if established {
            self.1
                .update(|revision| *revision = revision.wrapping_add(1));
        }
        Ok(reply)
    }
}

struct RequestLifetime {
    state: Rc<RefCell<State>>,
    request_id: u64,
    controller: web_sys::AbortController,
    timeout: Option<(i32, Closure<dyn FnMut()>)>,
}
struct ExternalAbort {
    signal: web_sys::AbortSignal,
    listener: Closure<dyn FnMut()>,
}
impl Drop for ExternalAbort {
    fn drop(&mut self) {
        let _ = self
            .signal
            .remove_event_listener_with_callback("abort", self.listener.as_ref().unchecked_ref());
    }
}
impl Drop for RequestLifetime {
    fn drop(&mut self) {
        self.controller.abort();
        self.state.borrow_mut().pending.remove(&self.request_id);
        if let Some((id, _)) = self.timeout.take() {
            if let Some(window) = web_sys::window() {
                window.clear_timeout_with_handle(id);
            }
        }
    }
}

/// Offline local catalog. The native shell supplies repository authority; no
/// lab access key or network endpoint is accepted by this adapter.
#[derive(Default)]
struct DesktopSession {
    context: RefCell<Option<wire::LabContext>>,
    epoch: std::cell::Cell<u64>,
}
impl LibraryClient for DesktopSession {
    fn is_local(&self) -> bool {
        true
    }
    fn remote_key(&self) -> String {
        "collagene-desktop://local".into()
    }
    fn context(&self) -> Option<wire::LabContext> {
        self.context.borrow().clone()
    }
    fn publication_epoch(&self) -> u64 {
        self.epoch.get()
    }
    fn disconnect(&self) {
        self.epoch.set(self.epoch.get().wrapping_add(1));
    }
    fn request(
        &self,
        operation: wire::Request,
    ) -> Pin<Box<dyn Future<Output = Result<wire::ResponseEnvelope, String>> + '_>> {
        Box::pin(async move {
            use collagene_desktop_protocol as desktop;
            let epoch = self.epoch.get();
            if self.context.borrow().is_none() {
                let bootstrap =
                    crate::platform::desktop_rpc::call(desktop::Command::Bootstrap).await?;
                if epoch != self.epoch.get() {
                    return Err("Local library view closed".into());
                }
                match bootstrap {
                    desktop::Success::Bootstrap(b) => {
                        *self.context.borrow_mut() = Some(b.library_context.ok_or(
                            "The local library is paused. Check its recovery status and export unsaved changes before restarting."
                        )?)
                    }
                    _ => return Err("Unexpected local library bootstrap".into()),
                }
            }
            let request =
                crate::platform::desktop_rpc::request(desktop::Command::Library(operation))?;
            let outcome = crate::platform::desktop_rpc::dispatch(&request).await?;
            if epoch != self.epoch.get() {
                return Err("Local library view closed".into());
            }
            let outcome = match outcome {
                desktop::Outcome::Success(desktop::Success::Library(success)) => {
                    wire::Outcome::Success(success)
                }
                desktop::Outcome::Failure(desktop::Failure::Library(failure)) => {
                    wire::Outcome::Failure(failure)
                }
                desktop::Outcome::Failure(failure) => {
                    return Err(crate::platform::desktop_rpc::failure(&failure));
                }
                _ => return Err("Unexpected local library response".into()),
            };
            Ok(wire::ResponseEnvelope {
                request_id: request.request_id,
                context: self.context(),
                outcome,
            })
        })
    }
}

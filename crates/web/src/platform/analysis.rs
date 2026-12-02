//! Native calculation sessions. Rendering and small local calculations stay in WASM.
use collagene_analysis_transport as wire;
use collagene_core::protocol::{request::Request, response::Response};
use futures_channel::oneshot;
use std::{
    cell::{Cell, RefCell},
    future::Future,
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen::{JsCast, closure::Closure};

fn session_id() -> Result<wire::SessionId, String> {
    let random = js_sys::Uint8Array::new_with_length(16);
    let window = web_sys::window().ok_or("No browser window")?;
    let crypto = js_sys::Reflect::get(&window, &"crypto".into())
        .map_err(|_| "Secure randomness unavailable")?;
    let get = js_sys::Reflect::get(&crypto, &"getRandomValues".into())
        .map_err(|_| "Secure randomness unavailable")?
        .dyn_into::<js_sys::Function>()
        .map_err(|_| "Secure randomness unavailable")?;
    get.call1(&crypto, &random)
        .map_err(|_| "Cannot create calculation session")?;
    let mut bytes = [0; 16];
    random.copy_to(&mut bytes);
    wire::SessionId::new(bytes).map_err(|e| e.to_string())
}
async fn dispatch(
    request: &wire::Request,
    abort: &web_sys::AbortSignal,
) -> Result<wire::Response, String> {
    if crate::platform::desktop_rpc::is_desktop() {
        crate::platform::desktop_rpc::analysis_request(request).await
    } else {
        crate::library::library_client::browser_session()
            .analysis_request(request, abort)
            .await
    }
}
fn failure(code: wire::ErrorCode) -> String {
    match code {
        wire::ErrorCode::Invalid => "Invalid calculation request.",
        wire::ErrorCode::Busy => "Calculation service is busy. Try again.",
        wire::ErrorCode::Limit => "Calculation exceeds the available resources.",
        wire::ErrorCode::Expired => "Calculation session expired. Reopen this view.",
        wire::ErrorCode::Cancelled => "Calculation cancelled.",
        wire::ErrorCode::Unavailable => "Calculation service is unavailable.",
    }
    .into()
}
struct SessionState {
    id: wire::SessionId,
    next: Cell<u64>,
    closed: Cell<bool>,
    busy: Cell<bool>,
    sent: Cell<bool>,
    heartbeat: RefCell<Option<(i32, Closure<dyn FnMut()>)>>,
    pending: RefCell<Option<web_sys::AbortController>>,
}
impl SessionState {
    fn request(&self, command: wire::Command) -> Result<wire::Request, String> {
        let id = self
            .next
            .get()
            .checked_add(1)
            .ok_or("Calculation request IDs exhausted")?;
        self.next.set(id);
        Ok(wire::Request {
            request_id: id,
            session: self.id,
            command,
        })
    }
    fn close(&self) {
        if self.closed.replace(true) {
            return;
        }
        if let Some((id, _)) = self.heartbeat.borrow_mut().take() {
            if let Some(window) = web_sys::window() {
                window.clear_interval_with_handle(id);
            }
        }
        if let Some(abort) = self.pending.borrow().as_ref() {
            abort.abort();
        }
        if !self.sent.get() {
            return;
        }
        let Ok(request) = self.request(wire::Command::Close) else {
            return;
        };
        wasm_bindgen_futures::spawn_local(async move {
            if let Ok(abort) = web_sys::AbortController::new() {
                let _ = dispatch(&request, &abort.signal()).await;
            }
        });
    }
}
impl Drop for SessionState {
    fn drop(&mut self) {
        self.close();
    }
}

/// One retained native source/session; one request at a time, matching its owner.
pub struct NativeAnalysisSession {
    state: Rc<SessionState>,
}
impl NativeAnalysisSession {
    pub fn new() -> Result<Self, String> {
        let state = Rc::new(SessionState {
            id: session_id()?,
            next: Cell::new(0),
            closed: Cell::new(false),
            busy: Cell::new(false),
            sent: Cell::new(false),
            pending: RefCell::new(None),
            heartbeat: RefCell::new(None),
        });
        let weak = Rc::downgrade(&state);
        let tick = Closure::<dyn FnMut()>::new(move || {
            let Some(state) = weak.upgrade() else {
                return;
            };
            if !state.sent.get() || state.closed.get() || state.busy.get() {
                return;
            }
            let Ok(request) = state.request(wire::Command::KeepAlive) else {
                return;
            };
            wasm_bindgen_futures::spawn_local(async move {
                let Ok(abort) = web_sys::AbortController::new() else {
                    return;
                };
                if let Ok(reply) = dispatch(&request, &abort.signal()).await {
                    if matches!(
                        reply.outcome,
                        wire::Outcome::Failed(wire::ErrorCode::Expired)
                    ) {
                        state.close();
                    }
                }
            });
        });
        let window = web_sys::window().ok_or("No browser window")?;
        let id = window
            .set_interval_with_callback_and_timeout_and_arguments_0(
                tick.as_ref().unchecked_ref(),
                120_000,
            )
            .map_err(|_| "Cannot maintain calculation session")?;
        *state.heartbeat.borrow_mut() = Some((id, tick));
        Ok(Self { state })
    }
    pub fn close(&self) {
        self.state.close();
    }
    async fn command(
        &self,
        command: wire::Command,
        alive: Option<Arc<AtomicBool>>,
    ) -> Result<wire::Outcome, String> {
        let request = self.state.request(command)?;
        self.exchange(&request, alive).await
    }
    async fn exchange(
        &self,
        request: &wire::Request,
        alive: Option<Arc<AtomicBool>>,
    ) -> Result<wire::Outcome, String> {
        if self.state.closed.get() {
            return Err("Calculation session is closed.".into());
        }
        if self.state.busy.replace(true) {
            return Err("A calculation is already running in this view.".into());
        }
        let mut pending = match PendingRequest::new(
            self.state.clone(),
            alive,
            !matches!(request.command, wire::Command::CommitArtifact { .. }),
        ) {
            Ok(value) => value,
            Err(error) => {
                self.state.busy.set(false);
                return Err(error);
            }
        };
        let signal = pending.abort.signal();
        self.state.sent.set(true);
        let reply = pending.run(dispatch(request, &signal)).await?;
        reply.validate_for(request).map_err(|e| e.to_string())?;
        match reply.outcome {
            wire::Outcome::Failed(code) => Err(failure(code)),
            wire::Outcome::Rejected { message, .. } => Err(message.as_str().into()),
            other => Ok(other),
        }
    }
    pub async fn ask(&self, request: Request) -> Result<Response, String> {
        self.ask_inner(request, None).await
    }
    /// Native publication preparation uses its domain's current binary schema.
    pub async fn library(&self, frame: Vec<u8>) -> Result<Vec<u8>, String> {
        let frame = collagene_library_protocol::Blob::new(frame)
            .map_err(|_| "Publication request exceeds its size limit")?;
        match self.command(wire::Command::Library { frame }, None).await? {
            wire::Outcome::Executed(bytes) => Ok(bytes.into_vec()),
            _ => Err("Unexpected publication response.".into()),
        }
    }
    async fn ask_inner(
        &self,
        request: Request,
        alive: Option<Arc<AtomicBool>>,
    ) -> Result<Response, String> {
        let id = request.id;
        let revision = request.revision.clone();
        let frame = request.encode().map_err(|e| e.to_string())?;
        let frame = collagene_library_protocol::Blob::new(frame)
            .map_err(|_| "Calculation input exceeds its limit")?;
        let outcome = self
            .command(wire::Command::Execute { frame }, alive)
            .await?;
        let wire::Outcome::Executed(bytes) = outcome else {
            return Err("Unexpected calculation response.".into());
        };
        let response = Response::decode(bytes.as_slice()).map_err(|e| e.to_string())?;
        if response.id != id || response.revision != revision {
            return Err("Calculation response belongs to another request.".into());
        }
        Ok(response)
    }
}
impl Drop for NativeAnalysisSession {
    fn drop(&mut self) {
        self.state.close();
    }
}
pub async fn analyze(request: Request) -> Result<Response, String> {
    let session = NativeAnalysisSession::new()?;
    session.ask(request).await
}
pub async fn analyze_cancellable(
    request: Request,
    alive: Arc<AtomicBool>,
) -> Result<Response, String> {
    let session = NativeAnalysisSession::new()?;
    session.ask_inner(request, Some(alive)).await
}

/// Owns browser cancellation hooks; native close also releases retained source data.
struct PendingRequest {
    state: Rc<SessionState>,
    abort: web_sys::AbortController,
    cancelled: Option<oneshot::Receiver<()>>,
    listener: Closure<dyn FnMut()>,
    timeout: Option<(i32, Closure<dyn FnMut()>)>,
    poll: Option<(i32, Closure<dyn FnMut()>)>,
    timed_out: Rc<Cell<bool>>,
    close_on_abort: bool,
}
impl PendingRequest {
    fn new(
        state: Rc<SessionState>,
        alive: Option<Arc<AtomicBool>>,
        close_on_abort: bool,
    ) -> Result<Self, String> {
        let abort = web_sys::AbortController::new().map_err(|_| "Cannot start calculation")?;
        let (sender, cancelled) = oneshot::channel();
        let sender = Rc::new(RefCell::new(Some(sender)));
        let listener = Closure::<dyn FnMut()>::new(move || {
            if let Some(sender) = sender.borrow_mut().take() {
                let _ = sender.send(());
            }
        });
        abort
            .signal()
            .add_event_listener_with_callback("abort", listener.as_ref().unchecked_ref())
            .map_err(|_| "Cannot register calculation cancellation")?;
        let timed_out = Rc::new(Cell::new(false));
        let mut value = Self {
            state,
            abort,
            cancelled: Some(cancelled),
            listener,
            timeout: None,
            poll: None,
            timed_out,
            close_on_abort,
        };
        *value.state.pending.borrow_mut() = Some(value.abort.clone());
        let window = web_sys::window().ok_or("No browser window")?;
        let controller = value.abort.clone();
        let flag = value.timed_out.clone();
        let timeout = Closure::<dyn FnMut()>::new(move || {
            flag.set(true);
            controller.abort();
        });
        let id = window
            .set_timeout_with_callback_and_timeout_and_arguments_0(
                timeout.as_ref().unchecked_ref(),
                30_000,
            )
            .map_err(|_| "Cannot set calculation timeout")?;
        value.timeout = Some((id, timeout));
        if let Some(alive) = alive {
            let controller = value.abort.clone();
            if !alive.load(Ordering::Relaxed) {
                controller.abort();
            }
            let poll = Closure::<dyn FnMut()>::new(move || {
                if !alive.load(Ordering::Relaxed) {
                    controller.abort();
                }
            });
            let id = window
                .set_interval_with_callback_and_timeout_and_arguments_0(
                    poll.as_ref().unchecked_ref(),
                    40,
                )
                .map_err(|_| "Cannot monitor calculation cancellation")?;
            value.poll = Some((id, poll));
        }
        Ok(value)
    }
    async fn run<T>(
        &mut self,
        future: impl Future<Output = Result<T, String>>,
    ) -> Result<T, String> {
        let cancelled = self.cancelled.take().ok_or("Calculation already awaited")?;
        match futures_util::future::select(Box::pin(future), Box::pin(cancelled)).await {
            futures_util::future::Either::Left((result, _)) => {
                if self.abort.signal().aborted() {
                    if self.close_on_abort {
                        self.state.close();
                    }
                    return Err(if self.timed_out.get() {
                        "Calculation timed out."
                    } else {
                        "Calculation cancelled."
                    }
                    .into());
                }
                result
            }
            futures_util::future::Either::Right(_) => {
                if self.close_on_abort {
                    self.state.close();
                }
                Err(if self.timed_out.get() {
                    "Calculation timed out."
                } else {
                    "Calculation cancelled."
                }
                .into())
            }
        }
    }
}
impl Drop for PendingRequest {
    fn drop(&mut self) {
        let _ = self
            .abort
            .signal()
            .remove_event_listener_with_callback("abort", self.listener.as_ref().unchecked_ref());
        if let Some(window) = web_sys::window() {
            if let Some((id, _)) = self.timeout.take() {
                window.clear_timeout_with_handle(id);
            }
            if let Some((id, _)) = self.poll.take() {
                window.clear_interval_with_handle(id);
            }
        }
        self.abort.abort();
        self.state.pending.borrow_mut().take();
        self.state.busy.set(false);
    }
}

/// A native-owned generated file. Downloads and bounded HTML previews fetch payloads.
#[derive(Clone)]
pub struct PreparedArtifact {
    inner: Rc<PreparedArtifactState>,
}
struct PreparedArtifactState {
    session: NativeAnalysisSession,
    metadata: wire::ArtifactMetadata,
    commit_request: wire::Request,
}
impl PreparedArtifact {
    pub fn metadata(&self) -> &wire::ArtifactMetadata {
        &self.inner.metadata
    }
    pub fn cancel(&self) {
        self.inner.session.close();
    }
    async fn fetch_bytes(&self) -> Result<Vec<u8>, String> {
        let meta = self.metadata();
        let result = self
            .inner
            .session
            .command(
                wire::Command::FetchArtifact {
                    artifact: meta.id.clone(),
                },
                None,
            )
            .await?;
        let wire::Outcome::ArtifactBytes { artifact, bytes } = result else {
            return Err("Unexpected export response.".into());
        };
        if artifact != meta.id
            || bytes.len() as u64 != meta.bytes
            || blake3::hash(bytes.as_slice()).to_hex().as_str() != meta.content_hash.as_str()
        {
            return Err("Downloaded export does not match the prepared file.".into());
        }
        Ok(bytes.into_vec())
    }
    /// A preview is display data from the same native HTML export owner. PDF and
    /// other generated files continue to save directly through native Tauri IPC.
    pub async fn preview_html(
        &self,
        guard: impl Fn() -> Result<(), String>,
    ) -> Result<String, String> {
        guard()?;
        let meta = self.metadata();
        if meta.mime.as_str() != "text/html" {
            return Err("Protocol preview is not HTML.".into());
        }
        if meta.bytes > 4 * 1024 * 1024 {
            return Err("Protocol is too large to preview. Download HTML instead.".into());
        }
        let bytes = self.fetch_bytes().await?;
        guard()?;
        String::from_utf8(bytes).map_err(|_| "Protocol preview is not valid text.".into())
    }
    pub async fn save(&self, guard: impl Fn() -> Result<(), String>) -> Result<String, String> {
        let meta = self.metadata();
        guard()?;
        if crate::platform::desktop_rpc::is_desktop() {
            let wire::Command::CommitArtifact { operation_id, .. } =
                &self.inner.commit_request.command
            else {
                return Err("Invalid export commit.".into());
            };
            let expected =
                collagene_desktop_protocol::export_file_name(operation_id, meta.filename.as_str())
                    .map_err(|e| e.to_string())?;
            let result = self
                .inner
                .session
                .exchange(&self.inner.commit_request, None)
                .await?;
            match result {
                wire::Outcome::Saved {
                    artifact,
                    name,
                    hash,
                    bytes,
                } if artifact == meta.id
                    && name == expected
                    && hash == meta.content_hash
                    && bytes == meta.bytes =>
                {
                    Ok(name.as_str().into())
                }
                _ => Err("Native export receipt does not match the prepared file.".into()),
            }
        } else {
            let bytes = self.fetch_bytes().await?;
            guard()?;
            crate::io::download::download_guarded(
                meta.filename.as_str(),
                meta.mime.as_str(),
                &bytes,
                guard,
            )
            .await?;
            Ok(meta.filename.as_str().into())
        }
    }
}
pub async fn prepare_artifact(request: Request) -> Result<PreparedArtifact, String> {
    prepare_artifact_inner(request, None).await
}
pub async fn prepare_artifact_cancellable(
    request: Request,
    alive: Arc<AtomicBool>,
) -> Result<PreparedArtifact, String> {
    prepare_artifact_inner(request, Some(alive)).await
}
async fn prepare_artifact_inner(
    request: Request,
    alive: Option<Arc<AtomicBool>>,
) -> Result<PreparedArtifact, String> {
    let revision = request.revision.clone();
    let frame = collagene_library_protocol::Blob::new(request.encode().map_err(|e| e.to_string())?)
        .map_err(|_| "Export request exceeds its size limit")?;
    let session = NativeAnalysisSession::new()?;
    let outcome = session
        .command(wire::Command::PrepareArtifact { frame }, alive)
        .await?;
    let wire::Outcome::Prepared(metadata) = outcome else {
        return Err("Unexpected prepared export response.".into());
    };
    metadata.validate().map_err(|e| e.to_string())?;
    if metadata.context_revision.as_str() != revision {
        return Err("Prepared export belongs to another request.".into());
    }
    let commit_request = session.state.request(wire::Command::CommitArtifact {
        artifact: metadata.id.clone(),
        operation_id: crate::platform::desktop_rpc::new_operation_id()?,
    })?;
    Ok(PreparedArtifact {
        inner: Rc::new(PreparedArtifactState {
            session,
            metadata,
            commit_request,
        }),
    })
}

//! Same-origin binary chat transport, pinned to the confirmed lab session.
use collagene_chat_protocol as wire;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::JsFuture;

/// Reuse the native bridge's cryptographic 128-bit identity generator in both
/// browser and desktop views. A missing random source never gets a weak fallback.
pub(super) fn new_conversation_id() -> Result<String, String> {
    crate::platform::desktop_rpc::new_operation_id()
        .map(|id| id.as_str().to_owned())
        .map_err(|_| {
            "Secure randomness is unavailable. Reopen the application to start AI chat.".into()
        })
}

pub(super) async fn ask(
    request: wire::Request,
    controller: &web_sys::AbortController,
    progress: Option<leptos::prelude::Callback<wire::Progress>>,
) -> Result<wire::Response, String> {
    if crate::platform::desktop_rpc::is_desktop() {
        return super::desktop_client::ask(request, controller, progress).await;
    }
    let session = crate::library::library_client::browser_session();
    let context = session
        .context()
        .ok_or("Connect to the lab to use AI chat.")?;
    let connection = leptos::prelude::untrack(crate::library::library_client::analysis_connection);
    let streaming = matches!(request, wire::Request::Chat { .. });
    let bytes = wire::encode_request(&request).map_err(|error| error.to_string())?;
    let abort = controller.clone();
    let timeout = wasm_bindgen::closure::Closure::<dyn FnMut()>::new(move || abort.abort());
    let window = web_sys::window().ok_or("No browser window")?;
    let timer = window
        .set_timeout_with_callback_and_timeout_and_arguments_0(
            timeout.as_ref().unchecked_ref(),
            270_000,
        )
        .map_err(|_| "Cannot start AI request")?;
    let result = async {
        if controller.signal().aborted() {
            return Err("AI request cancelled.".into());
        }
        let init = web_sys::RequestInit::new();
        init.set_method("POST");
        init.set_mode(web_sys::RequestMode::SameOrigin);
        init.set_credentials(web_sys::RequestCredentials::SameOrigin);
        init.set_redirect(web_sys::RequestRedirect::Error);
        init.set_signal(Some(&controller.signal()));
        init.set_body(&js_sys::Uint8Array::from(bytes.as_slice()));
        let http = web_sys::Request::new_with_str_and_init(wire::PATH, &init)
            .map_err(|_| "Cannot prepare AI request")?;
        for name in ["Content-Type", "Accept"] {
            http.headers()
                .set(
                    name,
                    if name == "Accept" && streaming {
                        wire::STREAM_MEDIA_TYPE
                    } else {
                        wire::MEDIA_TYPE
                    },
                )
                .map_err(|_| "Cannot set AI message type")?;
        }
        http.headers()
            .set(
                collagene_library_protocol::EXPECTED_LAB_HEADER,
                context.lab_id.as_str(),
            )
            .map_err(|_| "Cannot pin server lab")?;
        let response = JsFuture::from(window.fetch_with_request(&http))
            .await
            .map_err(|_| "AI request interrupted or timed out.")?
            .dyn_into::<web_sys::Response>()
            .map_err(|_| "Invalid AI response")?;
        if leptos::prelude::untrack(crate::library::library_client::analysis_connection)
            != connection
        {
            return Err("The lab connection changed; AI response discarded.".into());
        }
        match response.status() {
            401 | 412 => return Err("Reconnect to the lab to use AI chat.".into()),
            403 => return Err("This AI action is not permitted by the lab server.".into()),
            404 | 405 => return Err("AI chat is not available on this server.".into()),
            413 => return Err("The plasmid or conversation is too large for AI chat.".into()),
            429 | 503 => return Err("AI is busy. Try again shortly.".into()),
            _ if !response.ok() => {
                return Err(format!("AI request failed (HTTP {}).", response.status()));
            }
            _ => {}
        }
        if response
            .headers()
            .get("content-type")
            .ok()
            .flatten()
            .is_none_or(|value| {
                value.split(';').next().unwrap_or("").trim()
                    != if streaming {
                        wire::STREAM_MEDIA_TYPE
                    } else {
                        wire::MEDIA_TYPE
                    }
            })
        {
            return Err("Unexpected AI response type.".into());
        }
        if streaming {
            return read_conversation(&response, progress, connection).await;
        }
        let data = crate::platform::http::read_bounded(&response, wire::MAX_RESPONSE_BYTES).await?;
        match wire::decode_response(&data).map_err(|error| error.to_string())? {
            wire::Response::Failed { message } => Err(message),
            response => Ok(response),
        }
    }
    .await;
    window.clear_timeout_with_handle(timer);
    if result.is_err() {
        controller.abort();
    }
    result
}

async fn read_conversation(
    response: &web_sys::Response,
    progress: Option<leptos::prelude::Callback<wire::Progress>>,
    connection: (u64, bool),
) -> Result<wire::Response, String> {
    use leptos::prelude::*;
    let reader = response
        .body()
        .ok_or("Missing AI response")?
        .get_reader()
        .dyn_into::<web_sys::ReadableStreamDefaultReader>()
        .map_err(|_| "Cannot read AI response")?;
    let result = async {
        let mut decoder = wire::StreamDecoder::default();
        let mut terminal = None;
        loop {
            let chunk = JsFuture::from(reader.read())
                .await
                .map_err(|_| "AI response interrupted.")?;
            if untrack(crate::library::library_client::analysis_connection) != connection {
                return Err("The lab connection changed; AI response discarded.".to_owned());
            }
            if js_sys::Reflect::get(&chunk, &"done".into())
                .ok()
                .and_then(|value| value.as_bool())
                == Some(true)
            {
                break;
            }
            let value = js_sys::Reflect::get(&chunk, &"value".into())
                .map_err(|_| "Invalid AI response chunk")?;
            let bytes = js_sys::Uint8Array::new(&value);
            if bytes.length() as usize > wire::MAX_STREAM_BYTES {
                return Err("AI response exceeds its size limit.".into());
            }
            for event in decoder
                .push(&bytes.to_vec())
                .map_err(|error| error.to_string())?
            {
                match event {
                    wire::Response::Progress(event) => {
                        if let Some(progress) = progress {
                            progress.run(event);
                        }
                    }
                    wire::Response::Failed { message } => return Err(message),
                    response => terminal = Some(response),
                }
            }
        }
        decoder
            .finish()
            .map_err(|_| "AI response ended before the answer arrived.")?;
        terminal.ok_or("AI returned no answer.".to_owned())
    }
    .await;
    if result.is_err() {
        let _ = reader.cancel();
    }
    reader.release_lock();
    result
}

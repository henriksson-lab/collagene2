//! Bounded same-origin account messages. Session credentials stay in HttpOnly cookies.
use collagene_account_protocol as wire;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::JsFuture;

pub(super) async fn ask(request: wire::Request) -> Result<wire::Response, String> {
    let bytes = wire::encode_request(&request).map_err(|error| error.to_string())?;
    let controller = web_sys::AbortController::new().map_err(|_| "Cannot start account request")?;
    let abort = controller.clone();
    let timeout = wasm_bindgen::closure::Closure::<dyn FnMut()>::new(move || abort.abort());
    let window = web_sys::window().ok_or("No browser window")?;
    let timer = window
        .set_timeout_with_callback_and_timeout_and_arguments_0(
            timeout.as_ref().unchecked_ref(),
            60_000,
        )
        .map_err(|_| "Cannot bound account request")?;
    let result = async {
        let init = web_sys::RequestInit::new();
        init.set_method("POST");
        init.set_mode(web_sys::RequestMode::SameOrigin);
        init.set_credentials(web_sys::RequestCredentials::SameOrigin);
        init.set_redirect(web_sys::RequestRedirect::Error);
        init.set_signal(Some(&controller.signal()));
        init.set_body(&js_sys::Uint8Array::from(bytes.as_slice()));
        let http = web_sys::Request::new_with_str_and_init(wire::PATH, &init)
            .map_err(|_| "Cannot prepare account request")?;
        for name in ["Content-Type", "Accept"] {
            http.headers()
                .set(name, wire::MEDIA_TYPE)
                .map_err(|_| "Cannot set account message type")?;
        }
        let response = JsFuture::from(window.fetch_with_request(&http))
            .await
            .map_err(|_| "Could not reach the server.")?
            .dyn_into::<web_sys::Response>()
            .map_err(|_| "Invalid account response")?;
        if !response.ok() {
            return Err(format!(
                "Account request failed (HTTP {}).",
                response.status()
            ));
        }
        if response
            .headers()
            .get("content-type")
            .ok()
            .flatten()
            .is_none_or(|value| value.split(';').next().unwrap_or("").trim() != wire::MEDIA_TYPE)
        {
            return Err("Unexpected account response type.".into());
        }
        let data = crate::platform::http::read_bounded(&response, wire::MAX_RESPONSE_BYTES).await?;
        wire::decode_response(&data).map_err(|error| error.to_string())
    }
    .await;
    window.clear_timeout_with_handle(timer);
    controller.abort();
    result
}

pub(super) fn checked(response: wire::Response) -> Result<wire::Response, String> {
    match response {
        wire::Response::Failure { message, .. } => Err(message.into_string()),
        other => Ok(other),
    }
}

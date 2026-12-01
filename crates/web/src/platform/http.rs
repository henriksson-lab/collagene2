//! Bounded browser HTTP responses shared by native-host clients.
use wasm_bindgen::{JsCast, closure::Closure};
use wasm_bindgen_futures::JsFuture;

struct Deadline {
    controller: web_sys::AbortController,
    timer: i32,
    _callback: Closure<dyn FnMut()>,
}
impl Drop for Deadline {
    fn drop(&mut self) {
        self.controller.abort();
        if let Some(window) = web_sys::window() {
            window.clear_timeout_with_handle(self.timer);
        }
    }
}

/// Public, source-independent catalog data; credentials are never sent.
pub async fn get(path: &str, media: &str, limit: usize) -> Result<Vec<u8>, String> {
    let window = web_sys::window().ok_or("No browser window")?;
    let controller = web_sys::AbortController::new().map_err(|_| "Cannot load catalogs")?;
    let abort = controller.clone();
    let callback = Closure::<dyn FnMut()>::new(move || abort.abort());
    let timer = window
        .set_timeout_with_callback_and_timeout_and_arguments_0(
            callback.as_ref().unchecked_ref(),
            20_000,
        )
        .map_err(|_| "Cannot set catalog download timeout")?;
    let _deadline = Deadline {
        controller: controller.clone(),
        timer,
        _callback: callback,
    };
    let init = web_sys::RequestInit::new();
    init.set_method("GET");
    init.set_mode(web_sys::RequestMode::SameOrigin);
    init.set_credentials(web_sys::RequestCredentials::Omit);
    init.set_redirect(web_sys::RequestRedirect::Error);
    init.set_signal(Some(&controller.signal()));
    let request = web_sys::Request::new_with_str_and_init(path, &init)
        .map_err(|_| "Cannot prepare catalog download")?;
    request
        .headers()
        .set("Accept", media)
        .map_err(|_| "Cannot request catalogs")?;
    let response = JsFuture::from(window.fetch_with_request(&request))
        .await
        .map_err(|_| "Catalog download interrupted")?
        .dyn_into::<web_sys::Response>()
        .map_err(|_| "Invalid catalog response")?;
    if !response.ok()
        || response
            .headers()
            .get("content-type")
            .ok()
            .flatten()
            .is_none_or(|value| value.split(';').next().unwrap_or("").trim() != media)
    {
        return Err("Cannot load the server catalogs. Reload to try again.".into());
    }
    read_bounded(&response, limit).await
}

pub async fn read_bounded(response: &web_sys::Response, limit: usize) -> Result<Vec<u8>, String> {
    if response
        .headers()
        .get("content-length")
        .ok()
        .flatten()
        .and_then(|value| value.parse::<usize>().ok())
        .is_some_and(|size| size > limit)
    {
        return Err("Server response exceeds its size bound.".into());
    }
    let reader = response
        .body()
        .ok_or("Server response has no body")?
        .get_reader()
        .dyn_into::<web_sys::ReadableStreamDefaultReader>()
        .map_err(|_| "Cannot read server response")?;
    let mut bytes = Vec::new();
    loop {
        let result = JsFuture::from(reader.read())
            .await
            .map_err(|_| "Server response was interrupted; local work is unchanged.")?;
        if js_sys::Reflect::get(&result, &"done".into())
            .ok()
            .and_then(|value| value.as_bool())
            .unwrap_or(false)
        {
            break;
        }
        let value = js_sys::Reflect::get(&result, &"value".into())
            .map_err(|_| "Invalid server response chunk")?;
        let chunk = js_sys::Uint8Array::new(&value);
        if chunk.length() as usize > limit.saturating_sub(bytes.len()) {
            let _ = reader.cancel();
            return Err("Server response exceeds its size bound.".into());
        }
        bytes.extend(chunk.to_vec());
    }
    reader.release_lock();
    Ok(bytes)
}

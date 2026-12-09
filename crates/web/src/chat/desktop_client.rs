//! Binary native chat IPC with ordered tool events and explicit cancellation.
use collagene_chat_protocol as wire;
use leptos::prelude::*;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::{JsFuture, spawn_local};
thread_local! { static NEXT: Cell<u64> = const { Cell::new(0) }; }
pub(super) async fn open_sign_in(url: &str) -> Result<(), String> {
    let window = web_sys::window().ok_or("No desktop window.")?;
    let tauri = js_sys::Reflect::get(&window, &"__TAURI__".into())
        .map_err(|_| "Desktop bridge unavailable.")?;
    let core =
        js_sys::Reflect::get(&tauri, &"core".into()).map_err(|_| "Desktop bridge unavailable.")?;
    let args = js_sys::Object::new();
    js_sys::Reflect::set(&args, &"url".into(), &url.into())
        .map_err(|_| "Could not prepare sign-in.")?;
    let result = method(&core, "invoke")?
        .call2(&core, &"collagene_chat_open_sign_in".into(), &args)
        .map_err(|_| "Could not open sign-in.")?;
    JsFuture::from(js_sys::Promise::resolve(&result))
        .await
        .map_err(|_| "Could not open your browser for sign-in.".to_owned())?;
    Ok(())
}
fn method(object: &JsValue, name: &str) -> Result<js_sys::Function, String> {
    js_sys::Reflect::get(object, &name.into())
        .map_err(|_| "Desktop AI IPC unavailable")?
        .dyn_into()
        .map_err(|_| "Desktop AI IPC unavailable".into())
}
pub(super) async fn ask(
    request: wire::Request,
    controller: &web_sys::AbortController,
    progress: Option<Callback<wire::Progress>>,
) -> Result<wire::Response, String> {
    if controller.signal().aborted() {
        return Err("AI request cancelled.".into());
    }
    let window = web_sys::window().ok_or("No application window")?;
    let tauri = js_sys::Reflect::get(&window, &"__TAURI__".into())
        .map_err(|_| "Desktop AI IPC unavailable")?;
    let core =
        js_sys::Reflect::get(&tauri, &"core".into()).map_err(|_| "Desktop AI IPC unavailable")?;
    let invoke = method(&core, "invoke")?;
    let constructor = method(&core, "Channel")?;
    let channel = js_sys::Reflect::construct(&constructor, &js_sys::Array::new())
        .map_err(|_| "Cannot create AI event channel")?;
    let channel_id = method(&channel, "toJSON")?
        .call0(&channel)
        .map_err(|_| "Cannot identify AI event channel")?;
    let id = NEXT.with(|next| {
        let n = next.get().wrapping_add(1);
        next.set(n);
        format!("{}-{n}", js_sys::Date::now() as u64)
    });
    let headers = js_sys::Object::new();
    js_sys::Reflect::set(&headers, &"x-collagene-chat-channel".into(), &channel_id)
        .map_err(|_| "Cannot prepare AI channel")?;
    js_sys::Reflect::set(
        &headers,
        &"x-collagene-chat-request".into(),
        &id.clone().into(),
    )
    .map_err(|_| "Cannot prepare AI identity")?;
    let options = js_sys::Object::new();
    js_sys::Reflect::set(&options, &"headers".into(), &headers)
        .map_err(|_| "Cannot prepare AI headers")?;
    let streaming = matches!(request, wire::Request::Chat { .. });
    let bytes = wire::encode_request(&request).map_err(|error| error.to_string())?;
    let (sender, receiver) = futures_channel::oneshot::channel();
    let sender = Rc::new(RefCell::new(Some(sender)));
    let decoder = Rc::new(RefCell::new(wire::StreamDecoder::default()));
    let response_sender = sender.clone();
    let signal = controller.signal();
    let callback = Closure::<dyn FnMut(JsValue)>::new(move |value: JsValue| {
        if signal.aborted() || response_sender.borrow().is_none() {
            return;
        }
        let result = (|| -> Result<Option<wire::Response>, String> {
            if !value.is_instance_of::<js_sys::ArrayBuffer>() {
                return Err("Invalid native AI event.".into());
            }
            let bytes = js_sys::Uint8Array::new(&value);
            if bytes.length() as usize > wire::MAX_RESPONSE_BYTES + 4 {
                return Err("Native AI event exceeds its limit.".into());
            }
            if !streaming {
                return wire::decode_response(&bytes.to_vec())
                    .map(Some)
                    .map_err(|error| error.to_string());
            }
            for event in decoder
                .borrow_mut()
                .push(&bytes.to_vec())
                .map_err(|error| error.to_string())?
            {
                match event {
                    wire::Response::Progress(event) => {
                        if let Some(progress) = progress {
                            progress.run(event);
                        }
                    }
                    response => return Ok(Some(response)),
                }
            }
            Ok(None)
        })();
        let final_result = match result {
            Ok(None) => return,
            Ok(Some(wire::Response::Failed { message })) => Err(message),
            Ok(Some(response)) => {
                if streaming {
                    decoder
                        .borrow()
                        .finish()
                        .map(|_| response)
                        .map_err(|error| error.to_string())
                } else {
                    Ok(response)
                }
            }
            Err(error) => Err(error),
        };
        if let Some(sender) = response_sender.borrow_mut().take() {
            let _ = sender.send(final_result);
        }
    });
    // JS owns this closure until the native channel's ordered end marker retires it.
    js_sys::Reflect::set(&channel, &"onmessage".into(), &callback.into_js_value())
        .map_err(|_| "Cannot receive AI events")?;
    let cancel_core = core.clone();
    let cancel_invoke = invoke.clone();
    let cancel_id = id.clone();
    let abort_sender = sender.clone();
    let abort = Closure::<dyn FnMut()>::new(move || {
        if let Some(sender) = abort_sender.borrow_mut().take() {
            let _ = sender.send(Err("AI request cancelled.".into()));
        }
        if let Ok(promise) = cancel_invoke.call2(
            &cancel_core,
            &"collagene_chat_cancel".into(),
            &js_sys::Uint8Array::from(cancel_id.as_bytes()),
        ) {
            if let Ok(promise) = promise.dyn_into::<js_sys::Promise>() {
                spawn_local(async move {
                    let _ = JsFuture::from(promise).await;
                });
            }
        }
    });
    controller
        .signal()
        .set_onabort(Some(abort.as_ref().unchecked_ref()));
    let timeout_controller = controller.clone();
    let timeout = Closure::<dyn FnMut()>::new(move || timeout_controller.abort());
    let timer = window
        .set_timeout_with_callback_and_timeout_and_arguments_0(
            timeout.as_ref().unchecked_ref(),
            270_000,
        )
        .map_err(|_| "Cannot start AI timeout")?;
    let result = async {
        let promise = invoke
            .call3(
                &core,
                &"collagene_chat".into(),
                &js_sys::Uint8Array::from(bytes.as_slice()),
                &options,
            )
            .map_err(|_| "Cannot dispatch native AI request")?
            .dyn_into::<js_sys::Promise>()
            .map_err(|_| "Invalid native AI dispatch")?;
        let reply = async {
            receiver
                .await
                .map_err(|_| "Native AI reply interrupted.".to_owned())?
        };
        let dispatched = async {
            JsFuture::from(promise).await.map(|_| ()).map_err(|error| {
                error
                    .as_string()
                    .unwrap_or("Native AI request failed.".into())
            })
        };
        futures_util::pin_mut!(reply, dispatched);
        match futures_util::future::select(reply, dispatched).await {
            futures_util::future::Either::Left((result, _)) => result,
            futures_util::future::Either::Right((result, reply)) => {
                result?;
                reply.await
            }
        }
    }
    .await;
    window.clear_timeout_with_handle(timer);
    if result.is_err() {
        controller.abort();
    }
    controller.signal().set_onabort(None);
    // Retire channels also when native validation rejects before creating its channel.
    if let Ok(cleanup) = method(&channel, "cleanupCallback") {
        let _ = cleanup.call0(&channel);
    }
    result
}

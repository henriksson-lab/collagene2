#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "accounts/lifecycle.rs"]
mod account_lifecycle_tests;
#[cfg(target_arch = "wasm32")]
pub(crate) mod accounts;
pub(crate) mod ai;
#[cfg(target_arch = "wasm32")]
pub(crate) mod app;
pub(crate) mod assembly;
pub(crate) mod biology;
#[cfg(target_arch = "wasm32")]
pub(crate) mod chat;
#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "chat/markdown.rs"]
mod chat_markdown_tests;
#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "chat/models.rs"]
mod chat_model_tests;
#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "chat/sources.rs"]
mod chat_source_tests;
pub(crate) mod cloning;
pub(crate) mod genomes;
pub(crate) mod history;
pub(crate) mod io;
pub(crate) mod library;
pub(crate) mod platform;
pub(crate) mod primers;
pub(crate) mod protocol;
pub(crate) mod reads;
pub(crate) mod restriction;
pub(crate) mod sources;
pub(crate) mod viewer;
pub(crate) mod workflow;
pub(crate) mod workspace;

#[cfg(target_arch = "wasm32")]
fn main() {
    wasm_bindgen_futures::spawn_local(async {
        match platform::catalogs::initialize().await {
            Ok(()) => {
                leptos::mount::mount_to_body(accounts::session::ServerApplication);
                if let (Some(window), Ok(event)) = (
                    web_sys::window(),
                    web_sys::Event::new("CollageneApplicationReady"),
                ) {
                    let _ = window.dispatch_event(&event);
                }
            }
            Err(error) => {
                if let Some(loading) = web_sys::window()
                    .and_then(|window| window.document())
                    .and_then(|document| document.get_element_by_id("app-loading"))
                {
                    loading.set_text_content(Some(
                        "Could not load Collagene catalogs. Reload to try again.",
                    ));
                    web_sys::console::error_1(&error.into());
                }
            }
        }
    });
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    println!("Build the web application with trunk build, then serve dist with collagene-server.");
}

use leptos::prelude::*;

#[component]
pub(crate) fn ChatDivider(fraction: RwSignal<f64>) -> impl IntoView {
    let node = NodeRef::<leptos::html::Div>::new();
    let dragging = RwSignal::new(false);
    let move_to = Callback::new(move |x: f64| {
        if let Some(parent) = node.get().and_then(|node| node.parent_element()) {
            let rect = parent.get_bounding_client_rect();
            if rect.width() > 0.0 {
                fraction.set(((x - rect.left()) / rect.width()).clamp(0.3, 0.7));
            }
        }
    });
    view! {<div class="ai-chat-divider" node_ref=node role="separator" tabindex="0" aria-label="Resize AI chat" aria-orientation="vertical" aria-valuemin="30" aria-valuemax="70" aria-valuenow=move ||(fraction.get()*100.0).round().to_string()
        on:pointerdown=move |event:web_sys::PointerEvent|{
            if event.button()==0 {event.prevent_default();dragging.set(true);if let Some(node)=node.get(){let _=node.set_pointer_capture(event.pointer_id());}}
        }
        on:pointermove=move |event:web_sys::PointerEvent|if dragging.get_untracked(){move_to.run(event.client_x()as f64);}
        on:pointerup=move |_|dragging.set(false)
        on:pointercancel=move |_|dragging.set(false)
        on:lostpointercapture=move |_|dragging.set(false)
        on:keydown=move |event:web_sys::KeyboardEvent|{
            let delta=match event.key().as_str(){"ArrowLeft"=>-0.05,"ArrowRight"=>0.05,"Home"=>{event.prevent_default();fraction.set(0.5);return;},_=>return};
            event.prevent_default();fraction.update(|fraction|*fraction=(*fraction+delta).clamp(0.3,0.7));
        }
    />}
}

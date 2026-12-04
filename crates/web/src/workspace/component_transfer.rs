//! Whole-document transfer gestures. Drag data contains only a per-gesture token;
//! immutable source captures and library callbacks stay inside this application.
use crate::workflow::view::Controller;
use leptos::prelude::*;

const MIME: &str = "application/x-collagene-component";
#[derive(Clone)]
pub struct SendComponent(std::sync::Arc<dyn Fn(Option<u64>) + Send + Sync>);
impl SendComponent {
    pub fn new(send: impl Fn(Option<u64>) + Send + Sync + 'static) -> Self {
        Self(std::sync::Arc::new(send))
    }
    pub fn run(&self, destination: Option<u64>) {
        (self.0)(destination);
    }
}

#[derive(Clone)]
struct Popup {
    source: SendComponent,
    x: i32,
    y: i32,
}
#[derive(Clone, Copy)]
pub struct Transfer {
    menu: RwSignal<Option<Popup>>,
    drag: RwSignal<Option<(u64, SendComponent)>>,
    serial: StoredValue<u64>,
}
impl Transfer {
    pub fn new() -> Self {
        Self {
            menu: RwSignal::new(None),
            drag: RwSignal::new(None),
            serial: StoredValue::new(0),
        }
    }
    pub fn close(self) {
        self.menu.set(None);
    }
    pub fn open(self, event: web_sys::MouseEvent, source: SendComponent) {
        event.prevent_default();
        event.stop_propagation();
        self.end_drag();
        let window = web_sys::window();
        let width = window
            .as_ref()
            .and_then(|w| w.inner_width().ok()?.as_f64())
            .unwrap_or(1024.);
        let height = window
            .as_ref()
            .and_then(|w| w.inner_height().ok()?.as_f64())
            .unwrap_or(768.);
        self.menu.set(Some(Popup {
            source,
            x: event.client_x().clamp(0, (width as i32 - 230).max(0)),
            y: event.client_y().clamp(0, (height as i32 - 280).max(0)),
        }));
    }
    pub fn start_drag(self, event: web_sys::DragEvent, source: SendComponent) {
        self.close();
        self.end_drag();
        let Some(data) = event.data_transfer() else {
            return;
        };
        let serial = self.serial.get_value().wrapping_add(1);
        self.serial.set_value(serial);
        if data.set_data(MIME, &serial.to_string()).is_ok() {
            data.set_effect_allowed("copy");
            self.drag.set(Some((serial, source)));
        }
    }
    pub fn dragging(self) -> bool {
        self.drag.with(Option::is_some)
    }
    pub fn end_drag(self) {
        self.drag.set(None);
    }
    pub fn accepts(self, event: &web_sys::DragEvent) -> bool {
        self.drag.with_untracked(Option::is_some)
            && event.data_transfer().is_some_and(|data| {
                data.types()
                    .iter()
                    .any(|value| value.as_string().as_deref() == Some(MIME))
            })
    }
    pub fn over(self, event: web_sys::DragEvent) {
        if self.accepts(&event) {
            event.prevent_default();
            event.stop_propagation();
            if let Some(data) = event.data_transfer() {
                data.set_drop_effect("copy");
            }
        }
    }
    pub fn drop_on(self, event: web_sys::DragEvent, workflow: u64) {
        if !self.accepts(&event) {
            return;
        }
        event.prevent_default();
        event.stop_propagation();
        let token = event
            .data_transfer()
            .and_then(|data| data.get_data(MIME).ok());
        let pending = self.drag.get_untracked();
        self.end_drag();
        if let Some((_, source)) =
            pending.filter(|(serial, _)| token.as_deref() == Some(serial.to_string().as_str()))
        {
            source.run(Some(workflow));
        }
    }
}

#[component]
pub fn ComponentMenu(transfer: Transfer, workflows: Controller) -> impl IntoView {
    let send = move |destination| {
        let source = transfer.menu.get_untracked().map(|menu| menu.source);
        transfer.close();
        if let Some(source) = source {
            source.run(destination);
        }
    };
    view! {
        <div class="selection-context-shade" hidden=move ||transfer.menu.get().is_none()
            on:click=move |_|transfer.close()
            on:contextmenu=move |event|{event.prevent_default();transfer.close();}>
            <div class="selection-context component-context" role="menu" aria-label="Send to workflow"
                style=move ||transfer.menu.with(|menu|menu.as_ref().map(|menu|format!("left:{}px;top:{}px",menu.x,menu.y)).unwrap_or_default())
                on:click=move |event|event.stop_propagation()>
                <strong>"Send to workflow"</strong>
                <For each=move ||workflows.entries.with(|entries|entries.iter().map(|entry|(entry.id,entry.data.name.clone())).collect::<Vec<_>>())
                    key=|entry|entry.0 children=move |(id,name)|view! {
                        <button role="menuitem" on:click=move |_|send(Some(id))>{name}</button>
                    }/>
                <button role="menuitem" on:click=move |_|send(None)>"New cloning workflow…"</button>
            </div>
        </div>
    }
}

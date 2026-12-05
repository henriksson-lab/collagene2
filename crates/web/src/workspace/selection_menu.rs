//! Shared sequence/map context menu. Its action owners remain mounted when closed.
use crate::workflow::view::{Capture, Controller};
use leptos::{html, prelude::*};
use wasm_bindgen::JsCast;

#[derive(Clone)]
struct Context {
    capture: Option<Capture>,
    x: i32,
    y: i32,
    opens_left: bool,
    reference: Option<ReferenceContext>,
}
/// Exact displayed source pin for document-level context actions.
#[derive(Clone)]
pub struct ReferenceContext {
    pub document: String,
    pub event: String,
    pub revision: String,
    pub alphabet: collagene_model::Alphabet,
    pub topology: collagene_model::Topology,
    pub length: usize,
    pub boundary: Option<usize>,
}
#[derive(Clone, Copy)]
pub struct Menu {
    state: RwSignal<Option<Context>>,
}
impl Menu {
    pub fn new() -> Self {
        Self {
            state: RwSignal::new(None),
        }
    }
    pub fn close(self) {
        self.state.set(None);
    }
    pub fn open(
        self,
        event: web_sys::MouseEvent,
        capture: Result<Capture, String>,
        reference: Option<ReferenceContext>,
    ) {
        let canvas = event
            .target()
            .and_then(|t| t.dyn_into::<web_sys::Element>().ok())
            .is_some_and(|e| {
                e.tag_name().eq_ignore_ascii_case("canvas")
                    && e.closest(".sequence-panel, .map-panel")
                        .ok()
                        .flatten()
                        .is_some()
            });
        if !canvas {
            return;
        }
        event.prevent_default();
        event.stop_propagation();
        let (width, height) = web_sys::window()
            .and_then(|w| {
                Some((
                    w.inner_width().ok()?.as_f64()?,
                    w.inner_height().ok()?.as_f64()?,
                ))
            })
            .unwrap_or((1024., 768.));
        let x = event.client_x().min((width as i32 - 230).max(0)).max(0);
        let y = event.client_y().min((height as i32 - 360).max(0)).max(0);
        self.state.set(Some(Context {
            capture: capture.ok(),
            x,
            y,
            opens_left: x + 500 > width as i32,
            reference,
        }));
    }
    fn send(self, controller: Controller, destination: Option<u64>) {
        if let Some(capture) = self.state.get_untracked().and_then(|c| c.capture) {
            controller.send(destination, capture);
        }
        self.close();
    }
}
#[component]
pub fn SelectionMenu(
    menu: Menu,
    workflows: Controller,
    on_annotation: Callback<()>,
    on_pcr: Callback<()>,
    on_mutagenesis: Callback<Capture>,
    on_assembly: Callback<()>,
    on_reference_edit: Callback<(
        ReferenceContext,
        collagene_core::documents::reference_edit::Operation,
    )>,
    children: Children,
) -> impl IntoView {
    let clipboard = NodeRef::<html::Details>::new();
    let destination = NodeRef::<html::Details>::new();
    let create = NodeRef::<html::Details>::new();
    Effect::new(move |_| {
        let _ = menu.state.get();
        if let Some(node) = clipboard.get() {
            node.set_open(false);
        }
        if let Some(node) = destination.get() {
            node.set_open(false);
        }
        if let Some(node) = create.get() {
            node.set_open(false);
        }
    });
    let close_action = move |event: web_sys::MouseEvent| {
        event.stop_propagation();
        if event
            .target()
            .and_then(|t| t.dyn_into::<web_sys::Element>().ok())
            .is_some_and(|e| e.closest("button").ok().flatten().is_some())
        {
            menu.close();
        }
    };
    view! {
        <div class="selection-context-shade" hidden=move ||menu.state.get().is_none()
            on:click=move |_|menu.close() on:contextmenu=move |event|{event.prevent_default();menu.close();}>
            <div class="selection-context" role="menu" class:opens-left=move ||menu.state.with(|s|s.as_ref().is_some_and(|s|s.opens_left))
                style=move ||menu.state.with(|s|s.as_ref().map(|s|format!("left:{}px;top:{}px",s.x,s.y)).unwrap_or_default())
                on:click=close_action>
                <details class="context-submenu" node_ref=clipboard
                    on:mouseenter=move |_|{if let Some(node)=clipboard.get(){node.set_open(true);}if let Some(node)=destination.get(){node.set_open(false);}if let Some(node)=create.get(){node.set_open(false);}}
                    on:mouseleave=move |_|if let Some(node)=clipboard.get(){node.set_open(false);}>
                    <summary>"Clipboard"</summary>
                    <div class="context-submenu-actions">{children()}</div>
                </details>
                <details class="context-submenu" node_ref=create
                    on:mouseenter=move |_|{if let Some(node)=create.get(){node.set_open(true);}if let Some(node)=clipboard.get(){node.set_open(false);}if let Some(node)=destination.get(){node.set_open(false);}}
                    on:mouseleave=move |_|if let Some(node)=create.get(){node.set_open(false);}>
                    <summary>"Create"</summary>
                    <div class="context-submenu-actions">
                        <button role="menuitem" on:click=move |_|on_annotation.run(())>"Annotation…"</button>
                        <button role="menuitem" on:click=move |_|on_pcr.run(())>"PCR product…"</button>
                        <button role="menuitem"
                            disabled=move ||menu.state.with(|state|state.as_ref().and_then(|state|state.capture.as_ref()).is_none_or(|capture|capture.molecule.topology!=collagene_model::Topology::Circular))
                            on:click=move |_|{if let Some(capture)=menu.state.get_untracked().and_then(|state|state.capture){on_mutagenesis.run(capture);}}
                        >"PCR mutagenesis…"</button>
                        <button role="menuitem" on:click=move |_|on_assembly.run(())>"Assembly…"</button>
                    </div>
                </details>
                <button role="menuitem" disabled=move ||menu.state.with(|state|state.as_ref().and_then(|state|state.reference.as_ref()).is_none_or(|source|source.alphabet==collagene_model::Alphabet::Protein || source.length==0))
                    on:click=move |_|{if let Some(source)=menu.state.get_untracked().and_then(|state|state.reference){on_reference_edit.run((source,collagene_core::documents::reference_edit::Operation::ReverseComplement));}}>"Reverse complement"</button>
                <button role="menuitem" disabled=move ||menu.state.with(|state|state.as_ref().and_then(|state|state.reference.as_ref()).is_none_or(|source|source.topology!=collagene_model::Topology::Circular || source.alphabet!=collagene_model::Alphabet::Dna || source.boundary.is_none_or(|boundary|boundary>=source.length)))
                    on:click=move |_|{if let Some(source)=menu.state.get_untracked().and_then(|state|state.reference){if let Some(new_origin)=source.boundary{on_reference_edit.run((source,collagene_core::documents::reference_edit::Operation::RotateOrigin{new_origin}));}}}>"Set origin here"</button>
                <details class="context-submenu" node_ref=destination
                    on:mouseenter=move |_|{if let Some(node)=destination.get(){node.set_open(true);}if let Some(node)=clipboard.get(){node.set_open(false);}if let Some(node)=create.get(){node.set_open(false);}}
                    on:mouseleave=move |_|if let Some(node)=destination.get(){node.set_open(false);}
                    hidden=move ||menu.state.with(|s|s.as_ref().is_none_or(|s|s.capture.is_none()))>
                    <summary>"Send to workflow"</summary>
                    <div class="context-submenu-actions">
                        <For each=move ||workflows.entries.with(|es|es.iter().map(|e|(e.id,e.data.name.clone())).collect::<Vec<_>>())
                            key=|entry|entry.0 children=move |(id,name)|view! {<button role="menuitem" on:click=move |_|menu.send(workflows,Some(id))>{move || if workflows.destination.get() == Some(id) { format!("Current: {name}") } else { name.clone() }}</button>}/>
                        <button role="menuitem" on:click=move |_|menu.send(workflows,None)>"New cloning workflow…"</button>
                    </div>
                </details>
            </div>
        </div>
    }
}

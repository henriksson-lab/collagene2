use leptos::prelude::*;
use wasm_bindgen::JsCast;

pub(super) fn dismiss_viewer_menus(event: web_sys::MouseEvent) {
    let Some(target) = event
        .target()
        .and_then(|t| t.dyn_into::<web_sys::Element>().ok())
    else {
        return;
    };
    let menus =
        ".selection-action-menu,.toolbar-action-menu,.document-file-menu,.viewer-tools-menu";
    let clicked = target.closest(menus).ok().flatten();
    let summary = target.closest("summary").ok().flatten().is_some();
    if !summary
        && clicked
            .as_ref()
            .is_some_and(|menu| menu.has_attribute("data-menu-persistent"))
    {
        return;
    }
    if clicked.is_some() && !summary && target.closest("button").ok().flatten().is_none() {
        return;
    }
    if let Some(document) = web_sys::window().and_then(|w| w.document()) {
        if let Ok(open) = document.query_selector_all(".selection-action-menu[open],.toolbar-action-menu[open],.document-file-menu[open],.viewer-tools-menu[open]") {
            for i in 0..open.length() {
                if let Some(node) = open.item(i).and_then(|n| n.dyn_into::<web_sys::Element>().ok()) {
                    if summary && clicked.as_ref().is_some_and(|menu|menu.is_same_node(Some(&node))) {
                        continue;
                    }
                    let _ = node.remove_attribute("open");
                }
            }
        }
    }
}

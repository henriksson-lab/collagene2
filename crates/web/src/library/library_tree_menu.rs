//! Tree item menus reuse the application's transient-menu lifecycle.
use wasm_bindgen::JsCast;
use web_sys::{Element, Event, HtmlElement, KeyboardEvent, MouseEvent};

fn editable(target: &Element) -> bool {
    target
        .closest("input,textarea,select,[contenteditable='true']")
        .ok()
        .flatten()
        .is_some()
}

/// Open the existing row actions, preserving their source-specific callbacks.
pub(crate) fn open(event: MouseEvent) {
    let target = event
        .target()
        .and_then(|target| target.dyn_into::<Element>().ok());
    if target.as_ref().is_some_and(editable) {
        return;
    }
    let Some(row) = event
        .current_target()
        .and_then(|target| target.dyn_into::<Element>().ok())
        .and_then(|target| target.closest("li[role='treeitem']").ok().flatten())
    else {
        return;
    };
    let Some(menu) = row
        .query_selector("details.library-entry-menu")
        .ok()
        .flatten()
    else {
        return;
    };
    let Some(panel) = menu.query_selector(":scope > div").ok().flatten() else {
        return;
    };
    let Some(window) = web_sys::window() else {
        return;
    };
    event.prevent_default();
    event.stop_propagation();
    if let Some(document) = window.document() {
        if let Ok(open) = document.query_selector_all("details[data-transient-menu][open]") {
            for index in 0..open.length() {
                if let Some(other) = open
                    .item(index)
                    .and_then(|node| node.dyn_into::<Element>().ok())
                {
                    if other != menu {
                        let _ = other.remove_attribute("open");
                    }
                }
            }
        }
    }
    // Native summary handling also captures the source folder for row actions.
    if !menu.has_attribute("open") {
        if let Some(summary) = menu
            .query_selector(":scope > summary")
            .ok()
            .flatten()
            .and_then(|element| element.dyn_into::<HtmlElement>().ok())
        {
            summary.click();
        }
    }
    let _ = menu.set_attribute("open", "");
    let _ = menu.set_attribute("data-tree-context", "");
    let Some(html) = menu.dyn_ref::<HtmlElement>() else {
        return;
    };
    let style = html.style();
    let _ = style.set_property("--library-menu-x", "0px");
    let _ = style.set_property("--library-menu-y", "0px");
    let bounds = panel.get_bounding_client_rect();
    let width = window
        .inner_width()
        .ok()
        .and_then(|value| value.as_f64())
        .unwrap_or(1024.0);
    let height = window
        .inner_height()
        .ok()
        .and_then(|value| value.as_f64())
        .unwrap_or(768.0);
    let anchor = row.get_bounding_client_rect();
    let (x, y) = if event.client_x() == 0 && event.client_y() == 0 {
        (anchor.left() + 16.0, anchor.bottom())
    } else {
        (f64::from(event.client_x()), f64::from(event.client_y()))
    };
    let x = x.clamp(8.0, (width - bounds.width() - 8.0).max(8.0));
    let y = y.clamp(8.0, (height - bounds.height() - 8.0).max(8.0));
    let _ = style.set_property("--library-menu-x", &format!("{x}px"));
    let _ = style.set_property("--library-menu-y", &format!("{y}px"));
    if let Some(action) = panel
        .query_selector("button:not(:disabled)")
        .ok()
        .flatten()
        .and_then(|element| element.dyn_into::<HtmlElement>().ok())
    {
        let _ = action.focus();
    }
}

/// Escape/outside clicks are handled centrally; clear their temporary placement.
pub(crate) fn reset_closed(event: Event) {
    let Some(menu) = event
        .target()
        .and_then(|target| target.dyn_into::<HtmlElement>().ok())
    else {
        return;
    };
    if menu.has_attribute("open") {
        return;
    }
    let _ = menu.remove_attribute("data-tree-context");
    let _ = menu.style().remove_property("--library-menu-x");
    let _ = menu.style().remove_property("--library-menu-y");
}

fn primary(row: &Element) -> Option<HtmlElement> {
    row.query_selector(":scope > button.library-entry-name:not(:disabled)")
        .ok()
        .flatten()
        .and_then(|element| element.dyn_into::<HtmlElement>().ok())
}
fn level(row: &Element) -> usize {
    row.get_attribute("aria-level")
        .and_then(|level| level.parse().ok())
        .unwrap_or(1)
}
fn toggle(row: &Element) {
    if let Some(button) = row
        .query_selector(":scope > button.tree-expander:not(:disabled)")
        .ok()
        .flatten()
        .and_then(|element| element.dyn_into::<HtmlElement>().ok())
        .or_else(|| primary(row))
    {
        button.click();
    }
}

/// Keyboard navigation follows the visible, flattened depth-first tree rows.
pub(crate) fn keyboard(event: KeyboardEvent) {
    let Some(target) = event
        .target()
        .and_then(|target| target.dyn_into::<Element>().ok())
    else {
        return;
    };
    if editable(&target)
        || target
            .closest("details.library-entry-menu")
            .ok()
            .flatten()
            .is_some()
    {
        return;
    }
    let Some(tree) = event
        .current_target()
        .and_then(|target| target.dyn_into::<Element>().ok())
    else {
        return;
    };
    let Some(current) = target.closest("li[role='treeitem']").ok().flatten() else {
        return;
    };
    let Ok(nodes) = tree.query_selector_all(":scope > li[role='treeitem']") else {
        return;
    };
    let rows = (0..nodes.length())
        .filter_map(|index| nodes.item(index)?.dyn_into::<Element>().ok())
        .collect::<Vec<_>>();
    let Some(index) = rows.iter().position(|row| row == &current) else {
        return;
    };
    let selected = match event.key().as_str() {
        "ArrowUp" => index.checked_sub(1),
        "ArrowDown" => (index + 1 < rows.len()).then_some(index + 1),
        "Home" => Some(0),
        "End" => rows.len().checked_sub(1),
        "ArrowRight" => {
            if current.get_attribute("aria-expanded").as_deref() == Some("false") {
                toggle(&current);
                None
            } else {
                (index + 1 < rows.len() && level(&rows[index + 1]) > level(&current))
                    .then_some(index + 1)
            }
        }
        "ArrowLeft" => {
            if current.get_attribute("aria-expanded").as_deref() == Some("true") {
                toggle(&current);
                None
            } else {
                (0..index)
                    .rev()
                    .find(|index| level(&rows[*index]) < level(&current))
            }
        }
        _ => return,
    };
    event.prevent_default();
    event.stop_propagation();
    if let Some(button) = selected.and_then(|index| rows.get(index)).and_then(primary) {
        let _ = button.focus();
    }
}

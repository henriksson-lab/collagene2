//! A rejected controlled edit restores the accepted display before another action.
pub(crate) fn control_result(result: Result<(), String>, restore: impl FnOnce()) -> bool {
    match result {
        Ok(()) => true,
        Err(_) => {
            restore();
            false
        }
    }
}
#[cfg(target_arch = "wasm32")]
pub(crate) fn change_control(
    event: &web_sys::Event,
    accepted: impl ToString,
    result: Result<(), String>,
) {
    control_result(result, || restore_control(event, accepted));
}
#[cfg(target_arch = "wasm32")]
pub(crate) fn restore_control(event: &web_sys::Event, accepted: impl ToString) {
    let Some(target) = event.target() else { return };
    let checkbox = js_sys::Reflect::get(target.as_ref(), &"type".into())
        .ok()
        .and_then(|kind| kind.as_string())
        .is_some_and(|kind| matches!(kind.as_str(), "checkbox" | "radio"));
    let (property, value) = if checkbox {
        (
            "checked",
            wasm_bindgen::JsValue::from_bool(accepted.to_string() == "true"),
        )
    } else {
        (
            "value",
            wasm_bindgen::JsValue::from_str(&accepted.to_string()),
        )
    };
    let _ = js_sys::Reflect::set(target.as_ref(), &property.into(), &value);
}
#[cfg(test)]
mod tests {
    use super::*;
    use reactive_graph::{computed::Memo, owner::Owner, signal::RwSignal, traits::*};
    use std::cell::Cell;
    #[test]
    fn rejected_control_restores_even_when_an_equal_memo_does_not_notify() {
        let owner = Owner::new();
        owner.with(|| {
            let accepted = RwSignal::new("ATGC".to_owned());
            let memo = Memo::new(move |_| accepted.get());
            let displayed = Cell::new("ATGCA".to_owned());
            assert!(!control_result(Err("Workspace full".into()), || displayed
                .set(memo.get_untracked())));
            assert_eq!(displayed.take(), "ATGC");
            assert_eq!(accepted.get_untracked(), "ATGC");
            let followed_up = Cell::new(false);
            if control_result(Err("Rejected".into()), || {}) {
                followed_up.set(true);
            }
            assert!(!followed_up.get());
            assert!(control_result(Ok(()), || panic!(
                "Accepted input must not reset"
            )));
        });
    }
}

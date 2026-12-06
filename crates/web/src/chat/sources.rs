//! Explicit donor choices; available open documents are not automatically shared.
#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
use std::collections::BTreeSet;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SourceOption {
    pub id: String,
    pub name: String,
    pub revision: String,
}

/// The alias stays stable across renames and revisions. The native session binds
/// it to the exact submitted snapshot; it is never a substitute for that binding.
pub(super) fn alias(source: &SourceOption) -> String {
    format!(
        "source_{}",
        &blake3::hash(source.id.as_bytes()).to_hex()[..24]
    )
}

pub(super) fn selected_options(
    options: &[SourceOption],
    selected: &BTreeSet<String>,
) -> Vec<SourceOption> {
    let mut sources = options
        .iter()
        .filter(|option| selected.contains(&option.id))
        .cloned()
        .collect::<Vec<_>>();
    sources.sort_by(|left, right| left.id.cmp(&right.id));
    sources
}

pub(super) fn retain_open_sources(options: &[SourceOption], selected: &mut BTreeSet<String>) {
    selected.retain(|id| options.iter().any(|option| &option.id == id));
}

#[cfg(target_arch = "wasm32")]
#[component]
pub(super) fn SourceChooser(
    current_name: Memo<String>,
    options: Memo<Vec<SourceOption>>,
    selected: RwSignal<BTreeSet<String>>,
    busy: RwSignal<bool>,
) -> impl IntoView {
    view! {
        <details class="ai-source-chooser toolbar-action-menu" data-transient-menu="">
            <summary>
                {move || format!("Sources ({}) ▾", selected.with(BTreeSet::len) + 1)}
            </summary>
            <div class="toolbar-action-menu-content ai-source-options">
                <label>
                    <input type="checkbox" checked disabled />
                    <span>{move || format!("{} (current)", current_name.get())}</span>
                </label>
                <For
                    each=move || options.get()
                    key=|option| (option.id.clone(), option.revision.clone())
                    children=move |option| {
                        let id = StoredValue::new(option.id);
                        view! {
                            <label>
                                <input
                                    type="checkbox"
                                    prop:checked=move || {
                                        selected.with(|selected| selected.contains(&id.get_value()))
                                    }
                                    disabled=move || {
                                        busy.get()
                                            || selected
                                                .with(|selected| {
                                                    !selected.contains(&id.get_value())
                                                        && selected.len()
                                                            >= collagene_chat_protocol::MAX_SOURCES - 1
                                                })
                                    }
                                    on:change=move |event| {
                                        let checked = event_target_checked(&event);
                                        selected
                                            .update(|selected| {
                                                if checked {
                                                    if selected.len() < collagene_chat_protocol::MAX_SOURCES - 1
                                                    {
                                                        selected.insert(id.get_value());
                                                    }
                                                } else {
                                                    selected.remove(&id.get_value());
                                                }
                                            });
                                    }
                                />
                                <span>{option.name}</span>
                            </label>
                        }
                    }
                />
            </div>
        </details>
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn option(id: &str, revision: &str) -> SourceOption {
        SourceOption {
            id: id.into(),
            name: format!("Plasmid {id}"),
            revision: revision.into(),
        }
    }
    #[test]
    fn open_sources_are_not_selected_implicitly() {
        let options = vec![option("a", "one"), option("b", "two")];
        assert!(selected_options(&options, &BTreeSet::new()).is_empty());
    }
    #[test]
    fn selection_is_order_independent_and_unselected_edits_do_not_change_it() {
        let selected = BTreeSet::from(["b".into(), "a".into()]);
        let first = selected_options(
            &[option("a", "one"), option("b", "two"), option("c", "three")],
            &selected,
        );
        let second = selected_options(
            &[
                option("c", "edited"),
                option("b", "two"),
                option("a", "one"),
            ],
            &selected,
        );
        assert_eq!(first, second);
        assert_ne!(
            first,
            selected_options(&[option("a", "changed"), option("b", "two")], &selected)
        );
    }
    #[test]
    fn closing_a_source_prunes_it_without_adding_newly_opened_documents() {
        let mut selected = BTreeSet::from(["a".into(), "b".into()]);
        retain_open_sources(&[option("b", "two"), option("c", "three")], &mut selected);
        assert_eq!(selected, BTreeSet::from(["b".into()]));
    }
    #[test]
    fn aliases_are_stable_across_source_renames_and_revisions() {
        let source = option("a", "one");
        let mut changed = option("a", "two");
        changed.name = "Renamed plasmid".into();
        assert_eq!(alias(&source), alias(&changed));
        assert_ne!(alias(&source), alias(&option("b", "one")));
        assert_ne!(alias(&source), "current");
        assert!(collagene_chat_protocol::valid_source_alias(&alias(&source)));
    }
}

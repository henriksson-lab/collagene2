//! Shared enzyme selection for the map and virtual digest.
use super::restriction_view::Restrictions;
use collagene_core::cloning::restriction::catalog;
use leptos::prelude::*;

#[component]
pub(crate) fn EnzymePicker(state: Restrictions, on_change: Callback<()>) -> impl IntoView {
    let search = RwSignal::new(String::new());
    let choices = Signal::derive(move || {
        let needle = search.get().trim().to_ascii_lowercase();
        state
            .catalog
            .get_value()
            .into_iter()
            .filter(|enzyme| {
                (enzyme.name.to_ascii_lowercase().contains(&needle)
                    || enzyme.recognition.to_ascii_lowercase().contains(&needle))
                    && state.accepts(&enzyme.name)
            })
            .collect::<Vec<_>>()
    });
    let references = StoredValue::new(catalog::builtin_catalog().ok());
    view! {
        <section class="enzyme-picker" aria-label="Enzyme selection">
            <h3>{move || format!("Selected enzymes ({})", state.names.with(Vec::len))}</h3>
            <div class="restriction-selected-list">
                {move || state.names.get().into_iter().map(|name| {
                    let remove = name.clone();
                    let remove_label = format!("Remove {name}");
                    view! {
                        <button
                            class="restriction-selected-enzyme"
                            aria-label=remove_label
                            on:click=move |_| {
                                on_change.run(());
                                state.names.update(|names| names.retain(|name| name != &remove));
                            }
                        >
                            {name}<span aria-hidden="true">" ×"</span>
                        </button>
                    }
                }).collect_view()}
            </div>
            <Show when=move || state.names.with(Vec::is_empty)>
                <p class="helper">"No enzymes selected. Add enzymes below."</p>
            </Show>
            <label>"Find an enzyme"
                <input
                    aria-label="Find restriction enzyme"
                    placeholder="Name or recognition sequence"
                    maxlength="128"
                    prop:value=move || search.get()
                    on:input=move |event| search.set(event_target_value(&event))
                />
            </label>
            <label>"Reference site count"
                <select
                    aria-label="Restriction site count"
                    prop:value=move || state.count_filter.get()
                    on:change=move |event| {
                        state.count_filter.set(match event_target_value(&event).as_str() {
                            "0" => "0",
                            "1" => "1",
                            "2" => "2",
                            "many" => "many",
                            "uncertain" => "uncertain",
                            _ => "all",
                        });
                    }
                >
                    <option value="all">"All counts"</option>
                    <option value="0">"0 sites"</option>
                    <option value="1">"1 site"</option>
                    <option value="2">"2 sites"</option>
                    <option value="many">"3+ sites"</option>
                    <option value="uncertain">"Uncertain / incomplete"</option>
                </select>
            </label>
            <p class="helper">{move || state.region_status.get()}</p>
            <div class="restriction-picker-actions">
                <button class="text-tool" on:click=move |_| {
                    on_change.run(());
                    let shown = choices.get_untracked();
                    state.names.update(|names| {
                        for enzyme in shown {
                            if !names.contains(&enzyme.name) {
                                names.push(enzyme.name);
                            }
                        }
                    });
                }>"Add shown"</button>
                <button class="text-tool" on:click=move |_| {
                    on_change.run(());
                    state.names.set(Vec::new());
                }>"Clear selected"</button>
                <button
                    class="text-tool"
                    disabled=move || state.busy.get()
                    on:click=move |_| state.refresh.update(|value| *value = value.wrapping_add(1))
                >"Rescan"</button>
            </div>
            <div class="restriction-enzyme-list">
                {move || choices.get().into_iter().map(|enzyme| {
                    let name = enzyme.name.clone();
                    let change = name.clone();
                    let select_label = format!("Select enzyme {name}");
                    let count = name.clone();
                    view! {
                        <label class="restriction-enzyme">
                            <input
                                type="checkbox"
                                aria-label=select_label
                                prop:checked=move || state.names.with(|names| names.contains(&name))
                                on:change=move |event| {
                                    let checked = event_target_checked(&event);
                                    on_change.run(());
                                    state.names.update(|names| {
                                        names.retain(|name| name != &change);
                                        if checked {
                                            names.push(change.clone());
                                        }
                                    });
                                }
                            />
                            <span><strong>{enzyme.name}</strong><small>{enzyme.recognition}</small><small>{crate::restriction::cut_display::mechanism(&enzyme.mechanism)}</small></span>
                            <span class="restriction-count">{move || state.count(&count).label()}</span>
                        </label>
                    }
                }).collect_view()}
            </div>
            <Show when=move || choices.with(Vec::is_empty)>
                <p class="helper">"No enzymes match. Uncertain counts are excluded from exact-count filters."</p>
            </Show>
            <p class="helper">"Counts use the displayed reference. Example-only specificity stays incomplete; exact-count filters exclude it. Filters preserve selected enzymes."</p>
            <details class="restriction-enzyme-sources">
                <summary>"Enzyme references"</summary>
                {move || references.with_value(|catalog| {
                    let names = state.names.get();
                    catalog.as_ref().map(|catalog| {
                        catalog.edition().enzymes.iter()
                            .filter(|enzyme| names.contains(&enzyme.name))
                            .map(|enzyme| {
                                let mut sources = enzyme.citations.iter()
                                    .filter_map(|citation| catalog.edition().sources.iter().find(|source| source.id == citation.source))
                                    .collect::<Vec<_>>();
                                sources.sort_by(|left, right| left.url.cmp(&right.url));
                                sources.dedup_by(|left, right| left.url == right.url);
                                view! {
                                    <div><strong>{enzyme.name.clone()}</strong>
                                        <ul>{sources.into_iter().map(|source| view! {
                                            <li><a href=source.url.clone() target="_blank" rel="noopener noreferrer">{source.publisher.clone()}</a></li>
                                        }).collect_view()}</ul>
                                    </div>
                                }
                            }).collect_view()
                    })
                })}
            </details>
        </section>
    }
}

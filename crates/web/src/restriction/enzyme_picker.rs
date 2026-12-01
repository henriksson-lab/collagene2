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
    let references = StoredValue::new(catalog::browsing_catalog().ok());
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
            <Show when=move || !state.region_status.get().is_empty()>
                <p class="helper">{move || state.region_status.get()}</p>
            </Show>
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
                    let reference_name = name.clone();
                    let sources = references.with_value(|catalog| {
                        catalog.as_ref().and_then(|catalog| {
                            catalog.edition().enzymes.iter()
                                .find(|enzyme| enzyme.name == name)
                                .map(|enzyme| {
                                    let mut sources = enzyme.citations.iter()
                                        .filter_map(|citation| catalog.edition().sources.iter().find(|source| source.id == citation.source))
                                        .map(|source| (source.url.clone(), source.publisher.clone()))
                                        .collect::<Vec<_>>();
                                    sources.sort_by(|left, right| left.0.cmp(&right.0));
                                    sources.dedup_by(|left, right| left.0 == right.0);
                                    sources
                                })
                        }).unwrap_or_default()
                    });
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
                            <span class="restriction-enzyme-reference">{sources.into_iter().map(|(url, publisher)| {
                                let label = format!("{reference_name} reference: {publisher}");
                                view! {
                                    <a class="text-tool restriction-enzyme-reference-link" href=url
                                        aria-label=label.clone() title=label target="_blank" rel="noopener noreferrer">"↗"</a>
                                }
                            }).collect_view()}</span>
                        </label>
                    }
                }).collect_view()}
            </div>
            <Show when=move || choices.with(Vec::is_empty)>
                <p class="helper">"No enzymes match. Uncertain counts are excluded from exact-count filters."</p>
            </Show>
        </section>
    }
}

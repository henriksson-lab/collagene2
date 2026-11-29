use super::model::{ContextDraft, Draft, ItemDraft};
use collagene_core::cloning::assembly::standards::ProfileSummary;
use leptos::prelude::*;

#[component]
pub(super) fn Controls(
    draft: RwSignal<Draft>,
    profiles: StoredValue<Vec<ProfileSummary>>,
    source_length: Memo<usize>,
) -> impl IntoView {
    let item_page = RwSignal::new(0usize);
    view! {
        <label>"Profile"
            <select prop:value=move || draft.with(|d| d.profile.clone())
                on:change=move |e| draft.update(|d| {
                    d.profile = event_target_value(&e);
                    d.phase.clear();
                    d.contexts.clear();
                    for row in &mut d.items {
                        row.slot.clear();
                        row.body_start.clear();
                        row.body_end.clear();
                    }
                })>
                <option value = "">"Choose profile…"</option>
                {profiles.with_value(|p| p.iter().map(|p| view! {
                    <option value = p.profile_id.clone()> {p.name.clone()}</option>
                }).collect_view())}
            </select>
        </label>
        <label>"Phase"
            <select prop:value=move || draft.with(|d| d.phase.clone())
                on:change=move |e| draft.update(|d| {
                    d.phase = event_target_value(&e);
                    d.contexts.clear();
                    for row in &mut d.items {
                        row.slot.clear();
                        row.body_start.clear();
                        row.body_end.clear();
                    }
                })>
                <option value = "">"Choose phase…"</option>
                {move || profiles.with_value(|profiles| draft.with(|d| {
                    profiles.iter().find(|p| p.profile_id == d.profile)
                        .map(|p| p.definition.phases.iter()
                        .map(|phase| view! {
                        <option value = phase.id.clone()> {phase.name.clone()}</option>
                    }).collect_view())
                }))}
            </select>
        </label>
        {move || profiles.with_value(|profiles| draft.with(|d| {
            profiles.iter().find(|p| p.profile_id == d.profile).and_then(|p| {
                p.definition.phases.iter().find(|phase| phase.id == d.phase).map(|phase| view! {
                    <p class = "helper"> {phase.scope.clone()}</p>
                    <details><summary>"Sources and scope"</summary>
                        <p> {format!("{} · {} · {}", p.profile_id, p.profile_identity, phase.id)}</p>
                        {phase.unresolved_facts.iter().map(|s| view! { <p> {s.clone()}</p> }).collect_view()}
                        {p.definition.sources.iter().map(|s| view! { <p> {format!("{} · {} · {}", s.url, s.revision, s.locator)}</p> }).collect_view()}
                    </details>
                })
            })
        }))}
        <p class = "helper">"All parts below use the active source. Coordinates are zero-based; body end is exclusive and indexes the oriented interval. Parts remain in the declared order."</p>
        <For each = move || draft.with(|d| d.items.iter().enumerate().skip(item_page.get()*8).take(8)
                .map(|(i, row)|(i, row.id.clone())).collect::<Vec<_>>())
            key = |(index, id)|(*index, id.clone()) children = move |(index, id)| {
                view! {
                    <details class = "assembly-source-details">
                        <summary> {id}</summary>
                        <label>"Slot"
                            <select prop:value=move || draft.with(|d| d.items.get(index)
                                .map(|r| r.slot.clone()).unwrap_or_default())
                                on:change=move |e| draft.update(|d| if let Some(row) = d.items.get_mut(index) {
                                    row.slot = event_target_value(&e);
                                })>
                                <option value = "">"Choose slot…"</option>
                                {move || profiles.with_value(|profiles| draft.with(|d| profiles.iter()
                                    .find(|p| p.profile_id == d.profile)
                                        .and_then(|p| p.definition.phases.iter().find(|p| p.id == d.phase))
                                    .map(|p| p.grammar.slots.iter().map(|slot| view! {
                                        <option value = slot.id.clone()> {slot.interface.as_ref()
                                            .map(|fusion| format!("{} · {} → {}", slot.name,
                                            fusion.left_overhang, fusion.right_overhang)).unwrap_or_else( || slot.name.clone())}</option>
                                    }).collect_view()))) }
                            </select>
                        </label>
                        {
                            [("Source start", 0), ("Interval length", 1), ("Body start", 2), ("Body end (exclusive)", 3)].into_iter()
                                .map(move |(label, field)| view! {
                                <label> {label}<input inputmode = "numeric" maxlength = "20"
                                prop:value=move || draft.with(|d| d.items.get(index).map(|r| match field {
                                    0 => r.start.clone(), 1 => r.length.clone(), 2 => r.body_start.clone(), _ => r.body_end.clone()
                                }).unwrap_or_default())
                                on:input=move |e| draft.update(|d| if let Some(r) = d.items.get_mut(index) {
                                    let value = event_target_value(&e);
                                    match field {0 => r.start = value, 1 => r.length = value, 2 => r.body_start = value, _ => r.body_end = value}
                                })/>
                            </label>
                            }).collect_view()
                        }
                        <label><input type = "checkbox"
                            prop:checked=move || draft.with(|d| d.items.get(index)
                                .is_some_and(|r| r.reverse))
                            on:change=move |e| draft.update(|d| if let Some(r) = d.items.get_mut(index) {
                                r.reverse = event_target_checked(&e);
                                r.body_start.clear();
                                r.body_end.clear();
                            })/>"Reverse complement this interval"</label>
                        <button class = "text-tool" on:click=move |_| draft.update(|d| {
                            if index<d.items.len() {
                                d.items.remove(index);
                            }
                        })>"Remove part"</button>
                    </details>
                }
            }/>
        <button class = "text-tool" disabled = move || item_page.get() == 0
            on:click=move |_| item_page.update(|p| *p = p.saturating_sub(1))>"Previous parts"</button>
        <button class = "text-tool" disabled = move || draft.with(|d|(item_page.get() + 1)*8 >= d.items.len())
            on:click=move |_| item_page.update(|p| *p += 1)>"Next parts"</button>
        <button class = "text-tool" disabled = move || draft.with(|d| d.items.len() >= 128)
            on:click=move |_| draft.update(|d| {
                if d.items.len() < 128 {
                    d.items.push(ItemDraft::new(format!("part-{}", d.next_id), source_length.get_untracked()));
                    d.next_id += 1;
                }
            })>"Add declared part"</button>
        <details>
            <summary>"Contexts (explicit layout)"</summary>
            <p class = "helper">"Declare the actual source interval and comma-separated part IDs for each required context. A full-circle layout is checked only when explicitly declared on an actual circular source."</p>
            <For each = move || draft.with(|d|(0..d.contexts.len())
                .collect::<Vec<_>>()) key = |i| *i children = move |index| view! {
                <details><summary> {format!("Context {}", index + 1)}</summary>
                    <label>"Context class"
                        <select prop:value=move || draft.with(|d| d.contexts.get(index)
                            .map(|r| r.class_id.clone()).unwrap_or_default())
                            on:change=move |e| draft.update(|d| if let Some(r) = d.contexts.get_mut(index) {
                                r.class_id = event_target_value(&e);
                            })>
                            <option value = "">"Choose context…"</option>
                            {move || profiles.with_value(|profiles| draft.with(|d| profiles.iter().find(|p| p.profile_id == d.profile)
                                .and_then(|p| p.definition.phases.iter().find(|p| p.id == d.phase))
                                .map(|p| p.contexts.iter().map(|c| view! {
                                    <option value = c.id.clone()> {format!("{} · {:?} · {:?}", c.id, c.topology, c.coverage)}</option>
                                }).collect_view())))}
                        </select>
                    </label>
                    <label><input type = "checkbox"
                        prop:checked=move || draft.with(|d| d.contexts.get(index)
                            .is_some_and(|r| r.whole_axis))
                        on:change=move |e| draft.update(|d| if let Some(r) = d.contexts.get_mut(index) {
                            r.whole_axis = event_target_checked(&e);
                        })/>
                        "Declare the entire active source as this context"</label>
                    {[("Context start", true), ("Context length", false)].into_iter()
                        .map(move |(label, start)| view! {
                        <label> {label}<input inputmode = "numeric" maxlength = "20"
                            disabled = move || draft.with(|d| d.contexts.get(index)
                                .is_some_and(|r| r.whole_axis))
                            prop:value=move || draft.with(|d| d.contexts.get(index)
                                .map(|r| if start {r.start.clone()} else {r.length.clone()}).unwrap_or_default())
                            on:input=move |e| draft.update(|d| if let Some(r) = d.contexts.get_mut(index) {
                                if start {r.start = event_target_value(&e)} else {r.length = event_target_value(&e)}
                            })/></label>
                    }).collect_view()}
                    <label>"Member part IDs, in declared order"
                        <input maxlength = "16512" prop:value=move || draft.with(|d| d.contexts.get(index)
                            .map(|r| r.members.clone()).unwrap_or_default())
                            on:input=move |e| draft.update(|d| if let Some(r) = d.contexts.get_mut(index) {
                                r.members = event_target_value(&e);
                            })/>
                    </label>
                    <label><input type = "checkbox" prop:checked=move || draft.with(|d| d.contexts.get(index)
                        .is_some_and(|r| r.reverse))
                        on:change=move |e| draft.update(|d| if let Some(r) = d.contexts.get_mut(index) {
                            r.reverse = event_target_checked(&e);
                        }
                            )/>"Reverse context orientation"</label>
                    <button class = "text-tool" on:click=move |_| draft.update(|d| {
                        if index<d.contexts.len() {
                            d.contexts.remove(index);
                        }
                    })>"Remove context"</button>
                </details>
            }/>
            <button class = "text-tool" disabled = move || draft.with(|d| d.contexts.len() >= 16)
                on:click=move |_| draft.update(|d| if d.contexts.len() < 16 {
                    d.contexts.push(ContextDraft::default());
                })>"Add explicit context"</button>
        </details>
        <details><summary>"Analysis limit"</summary>
            <label>"Maximum comparisons"<input inputmode = "numeric" maxlength = "20"
                prop:value=move || draft.with(|d| d.comparisons.clone())
                on:input=move |e| draft.update(|d| d.comparisons = event_target_value(&e))/></label>
        </details>
    }
}

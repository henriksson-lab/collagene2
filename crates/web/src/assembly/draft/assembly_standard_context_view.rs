//! Explicit same-view layout and prior-phase choices in the existing wizard.
use super::{assembly_standard_model::ContextRow, model::Draft};
use collagene_core::cloning::assembly::standards::{
    ProfileSummary,
    declaration::{PriorBinding, ProducerBinding},
};
use leptos::prelude::*;

#[component]
pub(crate) fn Contexts(
    draft: RwSignal<Draft>,
    locked: Memo<bool>,
    review_index: RwSignal<usize>,
    catalogue: StoredValue<Result<Vec<ProfileSummary>, String>>,
) -> impl IntoView {
    let requirement = RwSignal::new(String::new());
    let consumer = RwSignal::new(String::new());
    let producer = RwSignal::new(String::new());
    let status = RwSignal::new(String::new());
    view! {
        <details class = "assembly-source-details">
            <summary>"Contexts and prior phases"</summary>
            <p class = "helper">"Contexts name one actual coordinate view and explicit member items. Declaring an entire product does not imply that assembly occurred or that a stock was isolated."</p>
            <For each = move || draft.with(|d| d.methods.standard.as_ref()
                .and_then(|s| s.reviews.get(review_index.get()))
                    .map(|r|(0..r.contexts.len()).collect::<Vec<_>>()).unwrap_or_default()) key = |i| *i children = move |index| view! {
                        <details><summary> {format!("Context {}", index + 1)}</summary>
                    <label>"Context class"
                        <select disabled = move || locked.get()
                            prop:value=move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.class_id.clone()).unwrap_or_default())
                            on:change=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                .and_then(|r| r.contexts.get_mut(index)) {
                                    c.class_id = event_target_value(&e);
                                })>
                            <option value = "">"Choose class…"</option>
                            {move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .map(|r|
                                catalogue.with_value(|profiles| profiles.as_ref().ok()
                                    .and_then(|profiles| profiles.iter().find(|p| p.profile_id == r.profile.profile_id))
                                    .and_then(|p| p.definition.phases.iter().find(|p| p.id == r.phase_id))
                                        .map(|p| p.contexts.iter()
                                        .map(|c| view! {
                                        <option value = c.id.clone()> {format!("{} · {:?} · {:?}", c.id, c.topology, c.coverage)}</option>
                                    }).collect_view()))))}
                        </select>
                    </label>
                    <label>"Actual coordinate view"
                        <select disabled = move || locked.get()
                            prop:value=move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.view_id.clone()).unwrap_or_default())
                            on:change=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                .and_then(|r| r.contexts.get_mut(index)) {
                                    c.view_id = event_target_value(&e);
                                    c.start.clear();
                                    c.length.clear();
                                    c.members.clear();
                                })>
                            <option value = "">"Choose view…"</option>
                            {
                                move || draft.with(|d| d.methods.standard.as_ref()
                                    .and_then(|s| s.reviews.get(review_index.get()))
                                    .map(|r| {
                                    let mut ids = r.rows.iter().filter(|r| r.included)
                                        .map(|r| r.view_id())
                                        .collect::<Vec<_>>();
                                    ids.sort();
                                    ids.dedup();
                                    ids.into_iter().map(|id| view! {<option value = id.clone()> {id.clone()}</option>}).collect_view()
                                }))
                            }
                        </select>
                    </label>
                    <label><input type = "checkbox" disabled = move || locked.get()
                        prop:checked=move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.whole_axis))
                        on:change=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                            .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                            .and_then(|r| r.contexts.get_mut(index)) {
                                c.whole_axis = event_target_checked(&e);
                                c.start.clear();
                                c.length.clear();
                            })/>
                        "Declare the entire actual view as this context"</label>
                    {[("Context start (zero-based)", true), ("Context length", false)].into_iter()
                        .map(move |(label, start)| view! {
                        <label> {label}<input maxlength = "20" inputmode = "numeric"
                            disabled = move || locked.get() || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.whole_axis))
                            prop:value=move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| if start {c.start.clone()} else {c.length.clone()}).unwrap_or_default())
                            on:input=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                .and_then(|r| r.contexts.get_mut(index)) {if start {c.start = event_target_value(&e)} else {c.length = event_target_value(&e)}})/>
                        </label>
                    }).collect_view()}
                    <label><input type = "checkbox" disabled = move || locked.get()
                        prop:checked=move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.reverse))
                        on:change=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                            .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                            .and_then(|r| r.contexts.get_mut(index)) {
                                c.reverse = event_target_checked(&e);
                            })/>"Reverse context orientation"</label>
                    <p class = "helper">"Member IDs, comma-separated in the declared order"</p>
                    <input maxlength = "16512" disabled = move || locked.get()
                        prop:value=move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).map(|c| c.members.join(", ")).unwrap_or_default())
                        on:input=move |e| draft.update(|d| if let Some(c) = d.methods.standard.as_mut()
                            .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                            .and_then(|r| r.contexts.get_mut(index)) {
                                c.members = event_target_value(&e).split(',')
                                    .map(str::trim)
                                    .filter(|s| !s.is_empty())
                                    .map(str::to_owned)
                                    .collect();
                            })/>
                    <button class = "text-tool" disabled = move || locked.get() on:click=move |_| draft.update(|d| {
                            if let Some(r) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                                if index<r.contexts.len() {
                                    r.contexts.remove(index);
                                }
                            }
                        })>"Remove context"</button>
                </details>
                    }/>
            <button class = "text-tool" disabled = move || locked.get() on:click=move |_| draft.update(|d| {
                if let Some(r) = d.methods.standard.as_mut().and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                    if r.contexts.len() < 16 {
                        r.contexts.push(ContextRow {
                            class_id: String::new(),
                            view_id: String::new(),
                            whole_axis: false,
                            start: String::new(),
                            length: String::new(),
                            reverse: false,
                            members: Vec::new()
                        });
                    }
                }
            })>"Add context"</button>
            <details><summary>"Required prior phase"</summary>
                <label>"Requirement"
                    <select prop:value=move || requirement.get() on:change=move |e| requirement.set(event_target_value(&e))>
                        <option value = "">"Choose requirement…"</option>
                        {move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .map(|r|
                            catalogue.with_value(|profiles| profiles.as_ref().ok()
                                .and_then(|profiles| profiles.iter().find(|p| p.profile_id == r.profile.profile_id))
                                .and_then(|p| p.definition.phases.iter().find(|p| p.id == r.phase_id))
                                    .map(|p| p.prior_requirements.iter()
                                    .map(|p| view! {
                                    <option value = p.id.clone()> {format!("{} · slot {}", p.id, p.consumer_slot)}</option>
                                }).collect_view()))))}
                    </select>
                </label>
                <label>"Consumer item"
                    <select prop:value=move || consumer.get() on:change=move |e| consumer.set(event_target_value(&e))>
                        <option value = "">"Choose item…"</option>
                        {move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .map(|r| r.rows.iter()
                            .filter(|r| r.included).map(|r| view! {<option value = r.id.clone()> {r.id.clone()}</option>}).collect_view()))}
                    </select>
                </label>
                <label>"Producer phase review"
                    <select prop:value=move || producer.get() on:change=move |e| producer.set(event_target_value(&e))>
                        <option value = "">"Choose review…"</option>
                        {move || draft.with(|d| d.methods.standard.as_ref()
                            .map(|s| s.reviews.iter()
                            .map(|r| view! {
                            <option value = r.id.clone()> {format!("{} · {}", r.id, r.phase_id)}</option>
                        }).collect_view()))}
                    </select>
                </label>
                <button class = "text-tool" disabled = move || locked.get() on:click=move |_| {
                    if requirement.get_untracked().is_empty() || consumer.get_untracked().is_empty() || producer.get_untracked().is_empty() {
                        status.set("Choose a requirement, consumer item and producer review.".into());
                        return;
                    }
                    draft.update(|d| if let Some(r) = d.methods.standard.as_mut()
                        .and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                        if r.prior_bindings.len() < 32 {
                            r.prior_bindings.push(PriorBinding {
                                requirement_id: requirement.get_untracked(),
                                consumer_item_id: consumer.get_untracked(),
                                producer: ProducerBinding::Review {
                                    review_id: producer.get_untracked()
                                }
                            });
                        }
                    });
                }>"Declare prior phase"</button>
                <p class = "helper">"A declaration is not proof. Only the same native execution can establish an exact producer occurrence and body projection; missing evidence remains unresolved."</p>
                {move || draft.with(|d| d.methods.standard.as_ref()
                    .and_then(|s| s.reviews.get(review_index.get()))
                    .map(|r|
                    r.prior_bindings.iter().map(|p| view! {<p> {format!("{} → {} · {:?}", p.requirement_id, p.consumer_item_id, p.producer)}</p>}).collect_view()))}
                <button class = "text-tool" disabled = move || locked.get() on:click=move |_| draft.update(|d|
                    if let Some(r) = d.methods.standard.as_mut().and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                        r.prior_bindings.clear();
                    }
                )>"Clear prior bindings"</button>
                <p role = "status"> {move || status.get()}</p>
            </details>
        </details>
    }
}

//! Explicit same-view layout and prior-phase choices in the existing wizard.
use super::{assembly_standard_model::ContextRow, model::Draft};
use collagene_core::cloning::assembly::standards::ProfileSummary;
use leptos::prelude::*;

#[component]
pub(crate) fn Contexts(
    draft: crate::workspace::drafts::State<Draft>,
    locked: Memo<bool>,
    review_index: RwSignal<usize>,
    catalogue: StoredValue<Result<Vec<ProfileSummary>, String>>,
) -> impl IntoView {
    let requirement = RwSignal::new(String::new());
    let consumer = RwSignal::new(String::new());
    let producer_path = RwSignal::new(String::new());
    let producer = RwSignal::new(String::new());
    let status = RwSignal::new(String::new());
    let retained = RwSignal::new(false);
    let saved_choice = RwSignal::new(String::new());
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
                            prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.class_id.clone()).unwrap_or_default())
                            on:change = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.class_id.clone()).unwrap_or_default())), |d| if let Some(c) = d.methods.standard.as_mut()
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
                            prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.view_id.clone()).unwrap_or_default())
                            on:change = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| c.view_id.clone()).unwrap_or_default())), |d| if let Some(c) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                .and_then(|r| r.contexts.get_mut(index)) {
                                    c.view_id = event_target_value(&e);
                                    c.start.clear();
                                    c.length.clear();
                                    c.members.clear();
                                })>
                            <option value = "">"Choose view…"</option>
                            {
                                move || draft.with(|draft| draft.methods.standard.as_ref().and_then(|standard| {
                                    let review = standard.reviews.get(review_index.get())?;
                                    let mut ids = review.rows.iter().filter(|row| row.included)
                                        .filter_map(|row| standard.source(&row.source_id).ok().map(|source| row.view_id(source)))
                                        .collect::<Vec<_>>();
                                    ids.sort();
                                    ids.dedup();
                                    Some(ids.into_iter().map(|id| view! {
                                        <option value = id.clone()> {id.clone()}</option>
                                    }).collect_view())
                                }))
                            }
                        </select>
                    </label>
                    <label><input type = "checkbox" disabled = move || locked.get()
                        prop:checked = move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.whole_axis))
                        on:change = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.whole_axis))), |d| if let Some(c) = d.methods.standard.as_mut()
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
                            prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| if start {c.start.clone()} else {c.length.clone()}).unwrap_or_default())
                            on:input = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                .and_then(|s| s.reviews.get(review_index.get()))
                                .and_then(|r| r.contexts.get(index))
                                    .map(|c| if start {c.start.clone()} else {c.length.clone()}).unwrap_or_default())), |d| if let Some(c) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                .and_then(|r| r.contexts.get_mut(index)) {if start {c.start = event_target_value(&e)} else {c.length = event_target_value(&e)}})/>
                        </label>
                    }).collect_view()}
                    <label><input type = "checkbox" disabled = move || locked.get()
                        prop:checked = move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.reverse))
                        on:change = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).is_some_and(|c| c.reverse))), |d| if let Some(c) = d.methods.standard.as_mut()
                            .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                            .and_then(|r| r.contexts.get_mut(index)) {
                                c.reverse = event_target_checked(&e);
                            })/>"Reverse context orientation"</label>
                    <p class = "helper">"Member IDs, comma-separated in the declared order"</p>
                    <input maxlength = "16512" disabled = move || locked.get()
                        prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).map(|c| c.members.join(", ")).unwrap_or_default())
                        on:input = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .and_then(|r| r.contexts.get(index)).map(|c| c.members.join(", ")).unwrap_or_default())), |d| if let Some(c) = d.methods.standard.as_mut()
                            .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                            .and_then(|r| r.contexts.get_mut(index)) {
                                c.members = event_target_value(&e).split(',')
                                    .map(str::trim)
                                    .filter(|s| !s.is_empty())
                                    .map(str::to_owned)
                                    .collect();
                            })/>
                    <button class = "text-tool" disabled = move || locked.get() on:click = move |_| { let _ = draft.edit(|d| {
                            if let Some(r) = d.methods.standard.as_mut()
                                .and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                                    if index<r.contexts.len() {
                                        r.contexts.remove(index);
                                    }
                                }
                        }); }>"Remove context"</button>
                </details>
                    }/>
            <button class = "text-tool" disabled = move || locked.get() on:click = move |_| { let _ = draft.edit(|d| {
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
            }); }>"Add context"</button>
            <details><summary>"Required prior phase"</summary>
                <label>"Requirement"
                    <select prop:value = move || requirement.get() on:change = move |e| {
                        requirement.set(event_target_value(&e));
                        producer_path.set(String::new());
                    }>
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
                <label>"Allowed producer path"
                    <select disabled=move || locked.get()
                        prop:value=move || producer_path.get()
                        on:change=move |event| producer_path.set(event_target_value(&event))>
                        <option value="">"Choose producer path…"</option>
                        {move || draft.with(|draft| {
                            let standard = draft.methods.standard.as_ref()?;
                            let review = standard.reviews.get(review_index.get())?;
                            catalogue.with_value(|profiles| {
                                let profile = profiles.as_ref().ok()?.iter().find(|profile| {
                                    profile.profile_id == review.profile.profile_id
                                        && profile.profile_identity == review.profile.profile_identity
                                })?;
                                let phase = profile.definition.phases.iter()
                                    .find(|phase| phase.id == review.phase_id)?;
                                let requirement = phase.prior_requirements.iter()
                                    .find(|prior| prior.id == requirement.get())?;
                                Some(requirement.producers.iter().enumerate().map(|(index, path)| {
                                    let selected = path.resolve(&review.profile.profile_id, &review.profile.profile_identity);
                                    view! {
                                        <option value=index.to_string()>
                                            {format!("{} · {} · {}", selected.profile_id, selected.phase_id, selected.output_context_id)}
                                        </option>
                                    }
                                }).collect_view())
                            })
                        })}
                    </select>
                </label>
                <label>"Consumer item"
                    <select prop:value = move || consumer.get() on:change = move |e| consumer.set(event_target_value(&e))>
                        <option value = "">"Choose item…"</option>
                        {move || draft.with(|d| d.methods.standard.as_ref()
                            .and_then(|s| s.reviews.get(review_index.get()))
                            .map(|r| r.rows.iter()
                            .filter(|r| r.included).map(|r| view! {<option value = r.id.clone()> {r.id.clone()}</option>}).collect_view()))}
                    </select>
                </label>
                <label>"Producer"
                    <select prop:value = move || if retained.get() { "saved" } else { "review" }
                        on:change = move |event| retained.set(event_target_value(&event) == "saved")>
                        <option value = "review">"Current phase review"</option>
                        <option value = "saved">"Selected saved source"</option>
                    </select>
                </label>
                <Show when = move || !retained.get()>
                    <label>"Producer phase review"
                        <select prop:value = move || producer.get()
                            on:change = move |event| producer.set(event_target_value(&event))>
                            <option value = "">"Choose review…"</option>
                            {move || draft.with(|draft| {
                                draft.methods.standard.as_ref().map(|standard| {
                                    standard.reviews.iter().map(|review| view! {
                                        <option value = review.id.clone()>
                                            {format!("{} · {}", review.id, review.phase_id)}
                                        </option>
                                    }).collect_view()
                                })
                            })}
                        </select>
                    </label>
                </Show>
                <Show when = move || retained.get()>
                    <label>"Saved source before preparation"
                        <select prop:value = move || saved_choice.get()
                            on:change = move |event| saved_choice.set(event_target_value(&event))>
                            <option value = "">"Choose selected saved source…"</option>
                            {move || draft.with(|draft| {
                                draft.methods.standard.as_ref()
                                    .and_then(|standard| {
                                        standard.retained_choices(draft, review_index.get()).ok()
                                    })
                                    .map(|choices| choices.into_iter().map(|choice| view! {
                                        <option value = choice.key> {choice.label}</option>
                                    }).collect_view())
                            })}
                        </select>
                    </label>
                    <p class = "helper">"First select a saved source in its part controls. Original references and unselected history records do not qualify."</p>
                </Show>
                <button class = "text-tool" disabled = move || locked.get() on:click = move |_| {
                    let result = draft.with_untracked(|draft| {
                        let standard = draft.methods.standard.as_ref()
                            .ok_or("Choose a standard review.")?;
                        let producer_index = producer_path.get_untracked().parse::<usize>()
                            .ok().filter(|index| *index < 4)
                            .ok_or("Choose an allowed producer path.")?;
                        if retained.get_untracked() {
                            catalogue.with_value(|profiles| {
                                let profiles = profiles.as_ref().map_err(Clone::clone)?;
                                standard.retained_prior(
                                    draft,
                                    review_index.get_untracked(),
                                    profiles,
                                    &requirement.get_untracked(),
                                    producer_index,
                                    &consumer.get_untracked(),
                                    &saved_choice.get_untracked(),
                                ).map(|(binding, view)|(binding, Some(view)))
                            })
                        } else {
                            catalogue.with_value(|profiles| {
                                let profiles = profiles.as_ref().map_err(Clone::clone)?;
                                standard.current_prior(
                                    draft,
                                    review_index.get_untracked(),
                                    profiles,
                                    &requirement.get_untracked(),
                                    producer_index,
                                    &consumer.get_untracked(),
                                    &producer.get_untracked(),
                                ).map(|binding| (binding, None))
                            })
                        }
                    });
                    match result {
                        Err(error) => status.set(error),
                        Ok((binding, view)) => {
                            let mut next = draft.get_untracked();
                            let result = next.methods.standard.as_mut()
                                .and_then(|standard| standard.reviews.get_mut(review_index.get_untracked()))
                                .ok_or("The standard review is unavailable.".to_owned())
                                .and_then(|review| review.set_prior(binding, view))
                                .and_then(|()| draft.replace(next));
                            match result {
                                Ok(()) => status.set("Prior phase declared; verification must establish its evidence.".into()),
                                Err(error) => status.set(error),
                            }
                        },
                    }
                }>"Declare prior phase"</button>
                <p class = "helper">"A declaration is not proof. Only the same native execution can establish an exact producer occurrence and body projection; missing evidence remains unresolved."</p>
                {move || draft.with(|d| d.methods.standard.as_ref()
                    .and_then(|s| s.reviews.get(review_index.get()))
                    .map(|r|
                    r.prior_bindings.iter().map(|p| view! {<p> {format!("{} → {} · selected path {} · {:?}", p.requirement_id, p.consumer_item_id, p.producer_index + 1, p.producer)}</p>}).collect_view()))}
                <button class = "text-tool" disabled = move || locked.get() on:click = move |_| { let _ = draft.edit(|d|
                    if let Some(r) = d.methods.standard.as_mut().and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                        r.prior_bindings.clear();
                        r.retained_views.clear();
                    }
                ); }>"Clear prior bindings"</button>
                <p role = "status"> {move || status.get()}</p>
            </details>
        </details>
    }
}

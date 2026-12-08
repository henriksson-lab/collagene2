use super::model::Form;
use crate::restriction::reaction_conditions_model::Draft;
use collagene_core::cloning::restriction::{
    catalog::{self, catalog::browsing::BrowsingCatalog},
    stages::Action,
};
use leptos::prelude::*;
use std::sync::Arc;

type Catalogue = StoredValue<Result<Arc<BrowsingCatalog>, String>>;
fn edit(form: RwSignal<Form>, index: usize, update: impl FnOnce(&mut super::model::Stage)) {
    form.update(|form| {
        if let Some(stage) = form.stages.get_mut(index) {
            update(stage);
        }
    });
}

#[component]
pub(super) fn StageFields(
    form: RwSignal<Form>,
    index: usize,
    catalogue: Catalogue,
) -> impl IntoView {
    let search = RwSignal::new(String::new());
    let add = RwSignal::new(String::new());
    let message = RwSignal::new(String::new());
    let selection = Memo::new(move |_| {
        catalogue.get_value().and_then(|catalogue| {
            form.with(|form| {
                let stage = form
                    .stages
                    .get(index)
                    .ok_or("Stage unavailable".to_string())?;
                catalog::select(&catalogue, &stage.enzyme_ids).map_err(|error| error.to_string())
            })
        })
    });
    let conditions = Signal::derive(move || {
        form.with(|form| {
            form.stages
                .get(index)
                .map(|stage| stage.conditions.clone())
                .unwrap_or_default()
        })
    });
    let update_conditions =
        Callback::new(move |conditions| edit(form, index, |stage| stage.conditions = conditions));
    view! {
        <section>
            <h4>{format!("Stage {} · entire incoming DNA pool", index + 1)}</h4>
            <label>"Find enzyme"<input maxlength = "128" prop:value = move || search.get() on:input = move |event| search.set(event_target_value(&event))/></label>
            <label>"Add active enzyme"<select prop:value = move || add.get() on:change = move |event| add.set(event_target_value(&event))>
                <option value = "">"Choose enzyme…"</option>
                {move || catalogue.with_value(|catalogue| catalogue.as_ref().ok().map(|catalogue| {
                    let needle = search.get().to_ascii_lowercase();
                    catalogue.edition().enzymes.iter().filter(|enzyme| enzyme.name.to_ascii_lowercase().contains(&needle)).map(|enzyme|view! {
                        <option value = enzyme.id.clone()>{format!("{} · {}", enzyme.name, enzyme.recognition)}</option>
                    }).collect_view()
                }))}
            </select></label>
            <button class = "text-tool" on:click = move |_| {
                let id = add.get_untracked();
                let available = catalogue.with_value(|catalogue| catalogue.as_ref().is_ok_and(|catalogue|
                    catalogue.edition().enzymes.iter().any(|enzyme| enzyme.id == id)));
                if !available {
                    message.set("Choose an available enzyme".into());
                    return;
                }
                edit(form, index, |stage| {
                    if stage.enzyme_ids.len() >= 12 {
                        message.set("At most 12 active enzymes per stage".into());
                    } else if !stage.enzyme_ids.contains(&id) {
                        stage.enzyme_ids.push(id);
                    }
                });
            }>"Add enzyme"</button>
            {move || form.with(|form| form.stages.get(index).map(|stage| stage.enzyme_ids.clone()).unwrap_or_default()).into_iter().map(|id| {
                let name = catalogue.with_value(|catalogue| catalogue.as_ref().ok()
                    .and_then(|catalogue| catalogue.edition().enzymes.iter().find(|enzyme| enzyme.id == id))
                    .map(|enzyme| enzyme.name.clone()).unwrap_or_else(|| "Unavailable enzyme".into()));
                view! {
                    <button class="text-tool" on:click=move |_| edit(form, index, |stage| stage.enzyme_ids.retain(|selected| selected != &id))>
                        {format!("{name} ×")}
                    </button>
                }
            }).collect_view()}
            <p class = "helper">"Include every carried enzyme unless an explicit supported removal action precedes this stage. Formulations are not interchangeable."</p>
            <ConditionsFields value = conditions change = update_conditions selection catalogue/>
            <details><summary>"After this stage"</summary>
                <p class = "helper">"These declared actions preserve every DNA fragment. They do not assert isolation, recovery or measured enzyme removal."</p>
                {move || catalogue.with_value(|catalogue|catalogue.as_ref().ok().map(|catalogue| {
                    let conditions = conditions.get();
                    selection.get().ok().map(|selection| selection.enzymes.into_iter().flat_map(|enzyme| {
                        let id = enzyme.id;
                        let selected = conditions.formulations.get(&id).cloned().flatten();
                        catalogue.edition().formulations.iter().filter(move |form|Some(&form.id)==selected.as_ref()).flat_map(move |stock| {
                            let id = id.clone();
                            stock.heat_inactivation.iter().enumerate().map(move |(instruction_index, instruction)| {
                                let action = Action::HeatInactivate { enzyme_id:id.clone(), instruction_index, temperature_milli_c:instruction.temperature_milli_c, minutes:instruction.minutes };
                                view! {<button class = "text-tool" on:click = move |_| edit(form, index, |stage| {
                                    if stage.after.len()<16 {
                                        stage.after.push(action.clone());
                                    } })>
                                    {format!("Declare {} heat treatment · {}°C / {} min", stock.name, crate::restriction::reaction_conditions_model::celsius(instruction.temperature_milli_c), instruction.minutes)}
                                </button>}
                            })
                        })
                    }).collect_view())
                }))}
                <CleanupFields form index catalogue/>
                {move || form.with(|form|form.stages.get(index).map(|stage|stage.after.clone()).unwrap_or_default()).into_iter().enumerate().map(|(action_index, action)| {
                    let label = match action {
                        Action::HeatInactivate {enzyme_id, temperature_milli_c, minutes, ..} => format!("Heat {}: {}°C / {minutes} min", catalogue.with_value(|catalogue|catalogue.as_ref().ok().and_then(|catalogue|catalogue.edition().enzymes.iter().find(|enzyme|enzyme.id==enzyme_id).map(|enzyme|enzyme.name.clone())).unwrap_or_else(||"selected enzyme".into())), crate::restriction::reaction_conditions_model::celsius(temperature_milli_c)),
                        Action::CleanupAndRebuffer {buffer, assumption, ..} => format!("Cleanup into {buffer}: {assumption}"),
                    };
                    view! {<p>{label}<button class = "text-tool" on:click = move |_| edit(form, index, |stage| {
                        if action_index<stage.after.len() {
                            stage.after.remove(action_index);
                        } })>"Remove action"</button></p>}
                }).collect_view()}
            </details>
            <p role = "status">{move || message.get()}</p>
        </section>
    }
}

#[component]
fn CleanupFields(form: RwSignal<Form>, index: usize, catalogue: Catalogue) -> impl IntoView {
    let buffer = RwSignal::new(String::new());
    let assumption = RwSignal::new(String::new());
    let guidance = RwSignal::new(String::new());
    view! {
        <details><summary>"Cleanup and buffer change"</summary>
            <label>"Source guidance"<select prop:value = move || guidance.get() on:change = move |event| guidance.set(event_target_value(&event))>
                <option value = "">"Choose cited guidance…"</option>
                {catalogue.with_value(|catalogue|catalogue.as_ref().ok().map(|catalogue|catalogue.edition().sequential_guidance.iter().enumerate().map(|(index, guidance)|view! {<option value = index.to_string()>{format!("{} · cleanup and rebuffer", guidance.vendor)}</option>}).collect_view()))}
            </select></label>
            <label>"Destination buffer"<input maxlength = "128" prop:value = move || buffer.get() on:input = move |event| buffer.set(event_target_value(&event))/></label>
            <label>"Explicit completion assumption"<input maxlength = "512" prop:value = move || assumption.get() on:input = move |event| assumption.set(event_target_value(&event))/></label>
            <button class = "text-tool" disabled = move || guidance.get().is_empty() || buffer.get().trim().is_empty() || assumption.get().trim().is_empty() on:click = move |_| {
                if let Ok(guidance_index) = guidance.get_untracked().parse::<usize>() {
                    edit(form, index, |stage| {
                        if stage.after.len()<16 {
                            stage.after.push(Action::CleanupAndRebuffer {guidance_index, buffer:buffer.get_untracked(), assumption:assumption.get_untracked()});
                        } });
                }
            }>"Add declared cleanup"</button>
        </details>
    }
}

#[component]
fn ConditionsFields(
    value: Signal<Draft>,
    change: Callback<Draft>,
    selection: Memo<Result<catalog::CatalogSelection, String>>,
    catalogue: Catalogue,
) -> impl IntoView {
    let update = Callback::new(move |(field, text): (u8, String)| {
        let mut next = value.get_untracked();
        match field {
            0 => next.buffer = text,
            1 => next.temperature = text,
            2 => next.minutes = text,
            3 => next.minimum = text,
            4 => next.activity_context = text,
            5 => next.temperature_context = text,
            _ => {}
        }
        change.run(next);
    });
    view! {
            <details><summary>"Formulations and reaction conditions"</summary>
                <label><input type = "checkbox" prop:checked = move || value.get().enabled on:change = move |event| {
                    let mut next = value.get_untracked();
     next.enabled = event_target_checked(&event);
     change.run(next);
                }/>"Declare conditions"</label>
                <Show when = move || value.get().enabled>
                    {move || selection.get().ok().map(|selection|selection.enzymes.into_iter().map(|enzyme| {
                        let id = StoredValue::new(enzyme.id.clone());
                        view! {<label>{format!("{} formulation", enzyme.enzyme.name)}<select prop:value = move || value.with(|value|value.formulations.get(&id.get_value()).cloned().flatten().unwrap_or_default()) on:change = move |event| {
                            let selected = event_target_value(&event);
                            let mut next = value.get_untracked();
    next.formulations.insert(id.get_value(), (!selected.is_empty()).then_some(selected));
    change.run(next);
                        }><option value = "">"Unknown / not selected"</option>
                        {catalogue.with_value(|catalogue|catalogue.as_ref().ok().map(|catalogue|catalogue.edition().formulations.iter().filter(|stock|stock.enzyme==enzyme.id).map(|stock|view! {<option value = stock.id.clone()>{format!("{} · {}", stock.name, stock.product_code)}</option>}).collect_view()))}
                        </select></label>}
                    }).collect_view())}
                    {[(0,"Buffer"), (1,"Temperature (°C)"), (2,"Incubation (minutes)"), (3,"Minimum recorded activity (%)")].into_iter().map(|(field, label)|view! {
                        <label>{label}<input maxlength = "128" prop:value = move || value.with(|value|match field {0 => value.buffer.clone(), 1 => value.temperature.clone(), 2 => value.minutes.clone(), _ => value.minimum.clone()}) on:input = move |event| update.run((field, event_target_value(&event)))/></label>
                    }).collect_view()}
                    {[(4,"Activity assay context", false), (5,"Temperature assay context", true)].into_iter().map(|(field, label, temperature)|view! {
                        <label>{label}<select prop:value = move || value.with(|value|if temperature {value.temperature_context.clone()}else{value.activity_context.clone()}) on:change = move |event| update.run((field, event_target_value(&event)))>
                            <option value = "">"Resolve only if unique"</option>
                            {move || catalogue.with_value(|catalogue|catalogue.as_ref().ok().and_then(|catalogue|selection.get().ok().map(|selection|value.get().contexts(catalogue, &selection, temperature))).unwrap_or_default().into_iter().map(|context|view! {<option value=context.clone()>{context.clone()}</option>}).collect_view())}
                        </select></label>
                    }).collect_view()}
                    <crate::restriction::reaction_setup::view::SetupEditor
                        value = Signal::derive(move || value.get().setup)
                        change = Callback::new(move |setup| {
                            let mut next = value.get_untracked();
    next.setup = setup;
    change.run(next);
    Ok(())
                        })
                        conditions = value selection catalog = catalogue/>
                </Show>
            </details>
        }
}

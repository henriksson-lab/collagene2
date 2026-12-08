//! Compact explicit quantity entry; the native owner performs all arithmetic.
use super::model::SetupDraft;
use crate::restriction::reaction_conditions_model::Draft;
use collagene_core::cloning::restriction::catalog::{CatalogSelection, catalog};
use leptos::prelude::*;
use std::sync::Arc;

fn edit(
    value: Signal<Option<SetupDraft>>,
    change: Callback<Option<SetupDraft>, Result<(), String>>,
    update: impl FnOnce(&mut SetupDraft),
) -> Result<(), String> {
    let mut next = value.get_untracked().unwrap_or_default();
    update(&mut next);
    change.run(Some(next))
}
fn control_result(
    event: &web_sys::Event,
    accepted: impl ToString,
    status: RwSignal<String>,
    result: Result<(), String>,
) {
    match result {
        Ok(()) => status.set(String::new()),
        Err(error) => {
            crate::workspace::form::restore_control(event, accepted);
            status.set(error);
        }
    }
}
#[component]
pub(crate) fn SetupEditor(
    value: Signal<Option<SetupDraft>>,
    change: Callback<Option<SetupDraft>, Result<(), String>>,
    conditions: Signal<Draft>,
    selection: Memo<Result<CatalogSelection, String>>,
    catalog: StoredValue<Result<Arc<catalog::browsing::BrowsingCatalog>, String>>,
) -> impl IntoView {
    let page = RwSignal::new(0usize);
    let enzyme = RwSignal::new(String::new());
    let status = RwSignal::new(String::new());
    let add_stock = Callback::new(move |()| {
        let result = (|| -> Result<(), String> {
            let id = enzyme.get_untracked();
            let selection = selection.get_untracked()?;
            let selected = selection
                .enzymes
                .iter()
                .find(|selected| selected.id == id)
                .ok_or("Choose a selected enzyme stock.")?;
            let form = conditions
                .get_untracked()
                .formulations
                .get(&id)
                .cloned()
                .flatten()
                .ok_or("Choose this enzyme's exact formulation above first.")?;
            let mut next = value.get_untracked().unwrap_or_default();
            next.add_component(Some((id, form, selected.enzyme.name.clone())))?;
            let next_page = next.components.len().saturating_sub(1) / 8;
            change.run(Some(next))?;
            page.set(next_page);
            Ok(())
        })();
        status.set(result.err().unwrap_or_default());
    });
    let add_other = Callback::new(move |()| {
        let result = (|| -> Result<(), String> {
            let mut next = value.get_untracked().unwrap_or_default();
            next.add_component(None)?;
            let next_page = next.components.len().saturating_sub(1) / 8;
            change.run(Some(next))?;
            page.set(next_page);
            Ok(())
        })();
        status.set(result.err().unwrap_or_default());
    });
    let count = Memo::new(move |_| value.get().map_or(0, |value| value.components.len()));
    let visible = Memo::new(move |_| {
        let pages = count.get().div_ceil(8).max(1);
        let current = page.get().min(pages - 1);
        value
            .get()
            .map(|value| {
                value
                    .components
                    .into_iter()
                    .skip(current * 8)
                    .take(8)
                    .map(|row| row.id)
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default()
    });
    view! {
        <details>
            <summary>"Reaction quantities (optional)"</summary>
            <label><input type="checkbox"
                prop:checked=move || value.get().is_some_and(|value| value.enabled)
                on:change=move |event| {
                    let accepted = value.get_untracked().is_some_and(|value| value.enabled);
                    let result = edit(value, change, |value| value.enabled=event_target_checked(&event));
                    control_result(&event, accepted, status, result);
                }/>
                "Include declared quantities in this assessment"</label>
            <Show when=move || value.get().is_some_and(|value| value.enabled)>
                <p class="helper">"Enter quantities you know. Leave unknown values blank. Stock strengths and glycerol fractions are never filled from vendor defaults."</p>
                <label>"Final reaction volume"
                    <input maxlength="64" inputmode="decimal" placeholder="Unknown"
                        prop:value=move || value.get().map(|value| value.final_volume).unwrap_or_default()
                        on:input=move |event| {
                            let accepted = value.get_untracked().map(|value|value.final_volume).unwrap_or_default();
                            let result = edit(value,change,|value|value.final_volume=event_target_value(&event));
                            control_result(&event, accepted, status, result);
                        }/>
                </label>
                <label>"Final volume unit"
                    <select prop:value=move || value.get().map(|value|value.final_volume_unit).unwrap_or_else(||"uL".into())
                        on:change=move |event| {
                            let accepted = value.get_untracked().map(|value|value.final_volume_unit).unwrap_or_else(||"uL".into());
                            let result = edit(value,change,|value|value.final_volume_unit=event_target_value(&event));
                            control_result(&event, accepted, status, result);
                        }>
                        <option value="nL">"nL"</option>
                    <option value="uL">"µL"</option>
                    <option value="mL">"mL"</option>
                    </select>
                </label>
                <label>"Enzyme stock to add"
                    <select prop:value=move || enzyme.get() on:change=move |event| enzyme.set(event_target_value(&event))>
                        <option value="">"Choose a selected enzyme…"</option>
                        {move || selection.get().ok().map(|selection| selection.enzymes.into_iter().map(|selected| {
                            view! { <option value=selected.id>{selected.enzyme.name}</option> }
                        }).collect_view())}
                    </select>
                </label>
                <button class="text-tool" on:click=move |_| add_stock.run(())>"Add exact selected stock"</button>
                <button class="text-tool" on:click=move |_| add_other.run(())>"Add another component"</button>
                <For each=move || visible.get() key=|id|id.clone() children=move |id|view!{
                    <ComponentEditor id value change conditions selection catalog status/>
                }/>
                {move || {
                    let pages = count.get().div_ceil(8).max(1);
                    let current = page.get().min(pages - 1);
                    view!{
                        <button class="text-tool" disabled=current==0 on:click=move |_| page.set(current.saturating_sub(1))>"Previous components"</button>
                        <span>{format!("Page {} of {pages}",current+1)}</span>
                        <button class="text-tool" disabled={current+1>=pages} on:click=move |_| page.set((current+1).min(pages-1))>"Next components"</button>
                    }
                }}
                <label><input type="checkbox"
                    prop:checked=move || value.get().is_some_and(|value|value.components_complete)
                    on:change=move |event| {
                        let accepted = value.get_untracked().is_some_and(|value|value.components_complete);
                        let result = edit(value,change,|value|value.components_complete=event_target_checked(&event));
                        control_result(&event, accepted, status, result);
                    }/>
                    "This list includes every reaction component"</label>
                <p class="helper">"Include buffer, water and other contributors when declaring a complete list. Enter 0 for a known absence of glycerol; blank means unknown."</p>
                <details><summary>"Declared substrate mass"</summary>
                    <label><input type="checkbox"
                        prop:checked=move || value.get().is_some_and(|value|value.substrate_enabled)
                        on:change=move |event| {
                            let accepted = value.get_untracked().is_some_and(|value|value.substrate_enabled);
                            let result = edit(value,change,|value|value.substrate_enabled=event_target_checked(&event));
                            control_result(&event, accepted, status, result);
                        }/>
                        "Declare a substrate for unit-to-mass arithmetic"</label>
                    <label>"Substrate description"
                        <input maxlength="256" prop:value=move || value.get().map(|value|value.substrate_description).unwrap_or_default()
                            on:input=move |event| {
                                let accepted = value.get_untracked().map(|value|value.substrate_description).unwrap_or_default();
                                let result = edit(value,change,|value|value.substrate_description=event_target_value(&event));
                                control_result(&event, accepted, status, result);
                            }/>
                    </label>
                    <label>"Mass (blank if unknown)"
                        <input maxlength="64" inputmode="decimal" prop:value=move || value.get().map(|value|value.substrate_mass).unwrap_or_default()
                            on:input=move |event| {
                                let accepted = value.get_untracked().map(|value|value.substrate_mass).unwrap_or_default();
                                let result = edit(value,change,|value|value.substrate_mass=event_target_value(&event));
                                control_result(&event, accepted, status, result);
                            }/>
                    </label>
                    <label>"Mass unit"
                        <select prop:value=move || value.get().map(|value|value.substrate_mass_unit).unwrap_or_else(||"ng".into())
                            on:change=move |event| {
                                let accepted = value.get_untracked().map(|value|value.substrate_mass_unit).unwrap_or_else(||"ng".into());
                                let result = edit(value,change,|value|value.substrate_mass_unit=event_target_value(&event));
                                control_result(&event, accepted, status, result);
                            }>
                            <option value="ng">"ng"</option>
                            <option value="ug">"µg"</option>
                        </select>
                    </label>
                </details>
            </Show>
            <p class="helper" role="status">{move ||status.get()}</p>
        </details>
    }
}

#[component]
fn ComponentEditor(
    id: String,
    value: Signal<Option<SetupDraft>>,
    change: Callback<Option<SetupDraft>, Result<(), String>>,
    conditions: Signal<Draft>,
    selection: Memo<Result<CatalogSelection, String>>,
    catalog: StoredValue<Result<Arc<catalog::browsing::BrowsingCatalog>, String>>,
    status: RwSignal<String>,
) -> impl IntoView {
    let id = StoredValue::new(id);
    let row = Memo::new(move |_| {
        value.get().and_then(|value| {
            value
                .components
                .into_iter()
                .find(|row| row.id == id.get_value())
        })
    });
    let binding = Memo::new(move |_| {
        row.get().and_then(|row| {
            row.enzyme.map(|stock| {
                let current = conditions
                    .get()
                    .formulations
                    .get(&stock.enzyme_id)
                    .cloned()
                    .flatten();
                let selected = selection.get().is_ok_and(|selection| {
                    selection
                        .enzymes
                        .iter()
                        .any(|enzyme| enzyme.id == stock.enzyme_id)
                });
                selected && current.as_ref() == Some(&stock.formulation_id)
            })
        })
    });
    let rebind = Callback::new(move |()| {
        let result = (|| -> Result<(), String> {
            let stock = row
                .get_untracked()
                .and_then(|row| row.enzyme)
                .ok_or("The component stock is unavailable.")?;
            let selected = selection
                .get_untracked()?
                .enzymes
                .iter()
                .any(|enzyme| enzyme.id == stock.enzyme_id);
            if !selected {
                return Err("Select this stock's enzyme first.".into());
            }
            let current = conditions
                .get_untracked()
                .formulations
                .get(&stock.enzyme_id)
                .cloned()
                .flatten()
                .ok_or("Choose this enzyme's exact formulation first.")?;
            edit(value, change, |value| {
                if let Some(row) = value
                    .components
                    .iter_mut()
                    .find(|row| row.id == id.get_value())
                {
                    if let Some(stock) = &mut row.enzyme {
                        stock.formulation_id = current;
                        stock.units_per_microliter.clear();
                        row.glycerol_fraction.clear();
                    }
                }
            })
        })();
        status.set(result.err().unwrap_or_default());
    });
    view! {
        <details>
            <summary>{move || row.get().map(|row| {
                if row.label.is_empty() {
                    "Unnamed component".into()
                } else {
                    row.label
                }
            }).unwrap_or_default()}</summary>
            <p class="helper">{format!("Component ID: {}",id.get_value())}</p>
            <label>"Component label"
                <input maxlength="256" prop:value=move ||row.get().map(|row|row.label).unwrap_or_default()
                    on:input=move |event| {
                        let accepted = row.get_untracked().map(|row|row.label).unwrap_or_default();
                        let result = edit(value, change, |value| {
                            if let Some(row) = value.components.iter_mut()
                                .find(|row| row.id == id.get_value())
                            {
                                row.label = event_target_value(&event);
                            }
                        });
                        control_result(&event, accepted, status, result);
                    }/>
            </label>
            <label>"Added volume"
                <input maxlength="64" inputmode="decimal" placeholder="Unknown"
                    prop:value=move ||row.get().map(|row|row.volume).unwrap_or_default()
                    on:input=move |event| {
                        let accepted = row.get_untracked().map(|row|row.volume).unwrap_or_default();
                        let result = edit(value, change, |value| {
                            if let Some(row) = value.components.iter_mut()
                                .find(|row| row.id == id.get_value())
                            {
                                row.volume = event_target_value(&event);
                            }
                        });
                        control_result(&event, accepted, status, result);
                    }/>
            </label>
            <label>"Volume unit"
                <select prop:value=move ||row.get().map(|row|row.volume_unit).unwrap_or_else(||"uL".into())
                    on:change=move |event| {
                        let accepted = row.get_untracked().map(|row|row.volume_unit).unwrap_or_else(||"uL".into());
                        let result = edit(value, change, |value| {
                            if let Some(row) = value.components.iter_mut()
                                .find(|row| row.id == id.get_value())
                            {
                                row.volume_unit = event_target_value(&event);
                            }
                        });
                        control_result(&event, accepted, status, result);
                    }>
                    <option value="nL">"nL"</option>
                    <option value="uL">"µL"</option>
                    <option value="mL">"mL"</option>
                </select>
            </label>
            <label>"Stock glycerol fraction (v/v, 0–1)"
                <input maxlength="64" inputmode="decimal" placeholder="Unknown; e.g. 0.5 or 1/2"
                    prop:value=move ||row.get().map(|row|row.glycerol_fraction).unwrap_or_default()
                    on:input=move |event| {
                        let accepted = row.get_untracked().map(|row|row.glycerol_fraction).unwrap_or_default();
                        let result = edit(value, change, |value| {
                            if let Some(row) = value.components.iter_mut()
                                .find(|row| row.id == id.get_value())
                            {
                                row.glycerol_fraction = event_target_value(&event);
                            }
                        });
                        control_result(&event, accepted, status, result);
                    }/>
            </label>
            <Show when=move ||row.get().is_some_and(|row|row.enzyme.is_some())>
                <p>{move ||row.get().and_then(|row|row.enzyme).map(|stock|{
                    catalog.with_value(|catalog| {
                        catalog.as_ref().ok().and_then(|catalog| {
                            catalog.edition().formulations.iter()
                                .find(|form| form.id == stock.formulation_id)
                                .map(|form| form.name.clone())
                        })
                    })
                        .unwrap_or(stock.formulation_id)
                }).unwrap_or_default()}</p>
                <Show when=move ||binding.get()==Some(false)>
                    <p class="helper">"This stock no longer matches the selected enzyme/formulation. Rebind or remove it."</p>
                    <button class="text-tool" on:click=move |_|rebind.run(())>"Rebind stock (clears strength and glycerol)"</button>
                </Show>
                <label>"Stock activity (units/µL)"
                    <input maxlength="64" inputmode="decimal" placeholder="Unknown"
                        prop:value=move ||row.get().and_then(|row|row.enzyme).map(|stock|stock.units_per_microliter).unwrap_or_default()
                        on:input=move |event| {
                            let accepted = row.get_untracked().and_then(|row|row.enzyme).map(|stock|stock.units_per_microliter).unwrap_or_default();
                            let result = edit(value, change, |value| {
                                if let Some(stock) = value.components.iter_mut()
                                    .find(|row| row.id == id.get_value())
                                    .and_then(|row| row.enzyme.as_mut())
                                {
                                    stock.units_per_microliter = event_target_value(&event);
                                }
                            });
                            control_result(&event, accepted, status, result);
                        }/>
                </label>
            </Show>
            <button class="text-tool" on:click=move |_| {
                let result = edit(value,change,|value|value.components.retain(|row|row.id!=id.get_value()));
                status.set(result.err().unwrap_or_default());
            }>"Remove component"</button>
        </details>
    }
}

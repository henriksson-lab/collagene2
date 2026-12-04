//! Display exact native partial/complete results without recomputing quantities.
use crate::protocol::protocol_quantities_model::amount;
use collagene_core::cloning::restriction::conditions::ConditionsReport;
use leptos::prelude::*;
use std::sync::Arc;

#[component]
pub(crate) fn SetupEvidence(report: Arc<ConditionsReport>) -> impl IntoView {
    let page = RwSignal::new(0usize);
    let saved = StoredValue::new(report);
    view! {
        {saved.with_value(|report|report.setup.as_ref().map(|setup|view!{
            <details open>
                <summary>"Declared reaction-quantity arithmetic"</summary>
                <p>{format!("Known listed-component volume: {} · complete {}",
                    amount(setup.component_volume.known),setup.component_volume.complete)}</p>
                <p>{format!("Known glycerol contribution: {} · complete {}",
                    amount(setup.glycerol_volume.known),setup.glycerol_volume.complete)}</p>
                <p>{format!("Known glycerol contribution / declared final volume (v/v): {}",
                    setup.known_glycerol_fraction.map(|value|value.to_string()).unwrap_or_else(||"Unknown".into()))}</p>
                <p>{format!("Complete final glycerol fraction (v/v): {}",
                    setup.final_glycerol_fraction.map(|value|value.to_string()).unwrap_or_else(||"Unknown".into()))}</p>
                {setup.enzymes.iter().map(|enzyme|{
                    let name = report.selection.enzymes.iter()
                        .find(|selected| selected.id == enzyme.enzyme_id)
                        .map(|selected| selected.enzyme.name.clone())
                        .unwrap_or_else(|| enzyme.enzyme_id.clone());
                    view!{
                        <article>
                            <strong>{name}</strong>
                            <p>{format!("Known stock-unit subtotal: {} U · complete {}",
                                enzyme.known_units,enzyme.complete)}</p>
                            <p>{format!("Units per declared substrate mass: {} U/µg",
                                enzyme.units_per_microgram.map(|value|value.to_string()).unwrap_or_else(||"Unknown".into()))}</p>
                            <details><summary>"Component and formulation bindings"</summary>
                                <p>{format!("Formulation {:?} · components {:?} · unknown contributions {:?}",
                                    enzyme.formulation_id,enzyme.component_ids,enzyme.missing_components)}</p>
                            </details>
                        </article>
                    }
                }).collect_view()}
                <p class="helper">{setup.statement.clone()}</p>
                <details><summary>"Unknown quantities and exact calculation context"</summary>
                    {move||saved.with_value(|report|report.setup.as_ref().map(|setup|{
                        let pages = setup.unknowns.len().div_ceil(20).max(1);
                        let current = page.get().min(pages - 1);
                        let rows = setup.unknowns.iter()
                            .skip(current * 20).take(20).cloned()
                            .map(|message| view! { <p>{message}</p> })
                            .collect_view();
                        view!{
                            {rows}
                            <button class="text-tool" disabled=current==0 on:click=move |_|page.set(current.saturating_sub(1))>"Previous unknowns"</button>
                            <span>{format!("Page {} of {pages}",current+1)}</span>
                            <button class="text-tool" disabled={current+1>=pages} on:click=move |_|page.set((current+1).min(pages-1))>"Next unknowns"</button>
                        }
                    }))}
                    <p>{format!("Context {} · report {} · component list complete {}",
                        setup.context_revision,setup.report_revision,setup.components_complete)}</p>
                </details>
            </details>
        }))}
    }
}

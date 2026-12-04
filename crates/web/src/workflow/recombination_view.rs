//! Gateway source/site choices and explicit adoption of their source fragments.
use super::view::Handle;
use collagene_core::cloning::recombination::reference::Reaction;
use collagene_core::planning::workflow::{
    BuilderChoices, BuilderMethod,
    recombination::{CandidateChoice, Choices, ProductChoice, ProposedPiece, Settings},
};
use leptos::prelude::*;

fn settings(handle: Handle) -> Option<Settings> {
    match handle.with(|workflow| workflow.builder.clone())?.method? {
        BuilderMethod::Recombination(settings) => Some(settings),
        _ => None,
    }
}
fn change(handle: Handle, edit: impl FnOnce(&mut Settings)) {
    handle.builder_apply(|workflow| {
        let Some(BuilderMethod::Recombination(settings)) = workflow
            .builder
            .as_mut()
            .and_then(|builder| builder.method.as_mut())
        else {
            return Err("Choose Gateway first.".into());
        };
        edit(settings);
        Ok(())
    });
}
fn choices(handle: Handle) -> Option<Choices> {
    handle.controller.entries.with(|entries| {
        let entry = entries.iter().find(|entry| entry.id == handle.id)?;
        if entry.running {
            return None;
        }
        match &entry.choices {
            Some(BuilderChoices::Recombination { choices, .. }) => choices.clone(),
            _ => None,
        }
    })
}
fn candidate(settings: &Settings, choices: &Choices) -> Option<CandidateChoice> {
    if let Some(id) = settings.candidate_id {
        choices
            .candidates
            .iter()
            .find(|candidate| candidate.id == id)
            .cloned()
    } else if let [candidate] = choices.candidates.as_slice() {
        Some(candidate.clone())
    } else {
        None
    }
}
fn selected(handle: Handle) -> Option<(Settings, Choices, CandidateChoice, ProductChoice)> {
    let settings = settings(handle)?;
    let choices = choices(handle)?;
    let candidate = candidate(&settings, &choices)?;
    let product = if let Some(id) = settings.component_id {
        candidate
            .products
            .iter()
            .find(|product| product.component_id == id)?
            .clone()
    } else {
        let circular = handle.with(|workflow| workflow.builder.clone())?.circular;
        let matching = candidate
            .products
            .iter()
            .filter(|product| (product.topology == collagene_model::Topology::Circular) == circular)
            .collect::<Vec<_>>();
        let [product] = matching.as_slice() else {
            return None;
        };
        (**product).clone()
    };
    Some((settings, choices, candidate, product))
}
fn describe_piece(handle: Handle, piece: &ProposedPiece) -> String {
    match piece {
        ProposedPiece::Spacer { bases } => format!("attB junction · {bases}"),
        ProposedPiece::Source {
            input_id,
            start,
            end,
            reverse,
        } => handle.with(|workflow| {
            let name = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == *input_id)
                .map(|input| input.molecule.name.clone())
                .unwrap_or_default();
            let length = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == *input_id)
                .map(|input| input.molecule.sequence.len())
                .unwrap_or(0);
            let range = if *end > length {
                format!("{}–{} / 1–{}", start + 1, length, end - length)
            } else {
                format!("{}–{}", start + 1, end)
            };
            format!(
                "{name} · {range}{}",
                if *reverse { " · reverse" } else { "" }
            )
        }),
    }
}

#[component]
fn SourceSelect(handle: Handle, index: usize) -> impl IntoView {
    let changed = move |event| {
        let value = event_target_value(&event);
        change(handle, move |settings| {
            let old = std::mem::replace(&mut settings.sources[index], value.clone());
            if !value.is_empty() && settings.sources[1 - index] == value {
                settings.sources[1 - index] = old;
            }
            settings.candidate_id = None;
            settings.component_id = None;
        });
    };
    view! {
        <label>
            {if index == 0 { "Insert / entry " } else { "Donor / destination " }}
            <select
                aria-label=if index == 0 { "Gateway insert source" } else { "Gateway vector source" }
                prop:value=move || settings(handle)
                    .map(|settings| settings.sources[index].clone()).unwrap_or_default()
                on:change=changed
            >
                <option value="">"Choose source"</option>
                {move || handle.component_labels().into_iter().map(|(id,label)|view! {
                    <option value=id>{label}</option>
                }).collect_view()}
            </select>
        </label>
    }
}

#[component]
pub(super) fn RecombinationControls(handle: Handle) -> impl IntoView {
    let reaction_changed = move |event| {
        let reaction = if event_target_value(&event) == "LR" {
            Reaction::LR
        } else {
            Reaction::BP
        };
        change(handle, move |settings| {
            settings.reaction = reaction;
            settings.candidate_id = None;
            settings.component_id = None;
            if reaction == Reaction::LR {
                settings.bp_pcr_annealing = None;
            }
        });
    };
    let pcr_changed = move |event| {
        let enabled = event_target_checked(&event);
        change(handle, move |settings| {
            settings.bp_pcr_annealing = enabled.then_some(20);
            settings.candidate_id = None;
            settings.component_id = None;
        });
    };
    let annealing_changed = move |event| match event_target_value(&event).parse::<usize>() {
        Ok(length) => change(handle, move |settings| {
            settings.bp_pcr_annealing = Some(length);
            settings.candidate_id = None;
            settings.component_id = None;
        }),
        Err(_) => handle.error("Choose 8–80 annealing bases.".into()),
    };
    let reverse_changed = move |event| {
        let reverse = event_target_checked(&event);
        change(handle, move |settings| {
            settings.bp_pcr_reverse = reverse;
            settings.candidate_id = None;
            settings.component_id = None;
        });
    };
    let candidate_changed = move |event| {
        let id = event_target_value(&event).parse().ok();
        change(handle, move |settings| {
            settings.candidate_id = id;
            settings.component_id = None;
        });
    };
    let product_changed = move |event| {
        let id = event_target_value(&event).parse().ok();
        change(handle, move |settings| settings.component_id = id);
    };
    view! {
        <section class="wf-method-settings wf-gateway-settings" aria-label="Gateway settings">
            <div class="wf-controls">
                <label>"Reaction "
                    <select aria-label="Gateway reaction" on:change=reaction_changed
                        prop:value=move || settings(handle).map(|settings| {
                            if settings.reaction == Reaction::BP { "BP" } else { "LR" }
                        }).unwrap_or("BP")
                    >
                        <option value="BP">"BP"</option>
                        <option value="LR">"LR"</option>
                    </select>
                </label>
                <SourceSelect handle index=0/>
                <SourceSelect handle index=1/>
            </div>
            <Show when=move || settings(handle)
                .is_some_and(|settings| settings.reaction == Reaction::BP)
            >
                <div class="wf-controls">
                    <label>
                        <input type="checkbox" aria-label="Add attB sites by PCR"
                            prop:checked=move || settings(handle)
                                .is_some_and(|settings| settings.bp_pcr_annealing.is_some())
                            on:change=pcr_changed
                        />
                        "Add attB sites by PCR"
                    </label>
                    <Show when=move || settings(handle)
                        .is_some_and(|settings| settings.bp_pcr_annealing.is_some())
                    >
                        <label>"Annealing bases "
                            <input type="number" min="8" max="80"
                                aria-label="Gateway PCR annealing length"
                                prop:value=move || settings(handle)
                                    .and_then(|settings| settings.bp_pcr_annealing)
                                    .unwrap_or(20).to_string()
                                on:change=annealing_changed
                            />
                        </label>
                        <label>
                            <input type="checkbox" aria-label="Reverse Gateway PCR insert"
                                prop:checked=move || settings(handle)
                                    .is_some_and(|settings| settings.bp_pcr_reverse)
                                on:change=reverse_changed
                            />
                            "Reverse insert"
                        </label>
                    </Show>
                </div>
            </Show>
            {move || choices(handle).map(|available| {
                let selected_candidate = settings(handle)
                    .and_then(|settings| candidate(&settings, &available));
                let selected_candidate_id = selected_candidate.as_ref()
                    .map(|candidate| candidate.id.to_string()).unwrap_or_default();
                let selected_product_id = selected(handle)
                    .map(|(_, _, _, product)| product.component_id.to_string())
                    .unwrap_or_default();
                view! {
                    <div class="wf-controls">
                        <label>"Attachment sites "
                            <select aria-label="Gateway attachment-site exchange"
                                prop:value=selected_candidate_id on:change=candidate_changed
                            >
                                <option value="">"Choose exchange"</option>
                                {available.candidates.into_iter().map(|candidate| view! {
                                    <option value=candidate.id.to_string()>{candidate.name}</option>
                                }).collect_view()}
                            </select>
                        </label>
                        <label>"Product "
                            <select aria-label="Gateway product" prop:value=selected_product_id
                                on:change=product_changed
                            >
                                <option value="">"Choose product"</option>
                                {selected_candidate.map(|candidate| candidate.products.into_iter()
                                    .map(|product| view! {
                                        <option value=product.component_id.to_string()>
                                            {product.name}
                                        </option>
                                    }).collect_view())}
                            </select>
                        </label>
                    </div>
                }
            })}
            {move || selected(handle).map(|(settings, choices, candidate, product)| {
                let revision = handle.with(|workflow|workflow.fingerprint().ok());
                let rows = product.proposed.iter()
                    .map(|piece| describe_piece(handle, piece)).collect::<Vec<_>>();
                let junctions = product.junctions.iter()
                    .map(|junction| format!("att{:?}{}", junction.family, junction.subtype))
                    .collect::<Vec<_>>().join(" · ");
                let candidate_id = candidate.id;
                let component_id = product.component_id;
                let apply = move |_| {
                    if revision.is_none() || handle.with(|workflow|workflow.fingerprint().ok()) != revision {
                        handle.error("Gateway choices changed. Choose the product again.".into());
                        return;
                    }
                    handle.builder_apply(|workflow| {
                        choices.apply_product(workflow, &settings, candidate_id, component_id)
                    });
                };
                view! {
                    <details class="wf-gateway-fragments">
                        <summary>{format!("Selected fragments · {} bp", product.length)}</summary>
                        <p>{junctions}</p>
                        <ol>{rows.into_iter().map(|row| view! { <li>{row}</li> }).collect_view()}</ol>
                        <div class="wf-controls">
                            <button class="button secondary" on:click=apply>
                                "Use selected fragments"
                            </button>
                            <span>"Replaces the construct arrangement."</span>
                        </div>
                    </details>
                }
            })}
            {move || handle.controller.entries.with(|entries| {
                entries.iter().find(|entry| entry.id == handle.id).and_then(|entry| {
                    match &entry.choices {
                        Some(BuilderChoices::Recombination { error, .. }) => error.clone(),
                        _ => None,
                    }
                })
            }).map(|error| view! { <span class="wf-method-error" role="status">{error}</span> })}
        </section>
    }
}

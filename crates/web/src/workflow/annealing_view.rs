//! Original-oligo selection and native pairing choices for the workflow builder.
use super::view::Handle;
use collagene_core::{
    chemistry::FivePrime,
    planning::workflow::{
        BuilderChoices, BuilderMethod, Placement,
        annealing::{PairingChoices, Settings},
    },
};
use leptos::prelude::*;

fn settings(handle: Handle) -> Option<Settings> {
    match handle
        .with(|workflow| workflow.builder.clone())
        .and_then(|builder| builder.method)
    {
        Some(BuilderMethod::Annealing(settings)) => Some(settings),
        _ => None,
    }
}
fn change(handle: Handle, edit: impl FnOnce(&mut Settings) -> Result<(), String>) {
    handle.builder_apply(|workflow| {
        let Some(BuilderMethod::Annealing(settings)) = workflow
            .builder
            .as_mut()
            .and_then(|builder| builder.method.as_mut())
        else {
            return Err("Choose oligo annealing first.".into());
        };
        edit(settings)?;
        settings.validate()
    });
}
fn choices(handle: Handle) -> Result<Option<PairingChoices>, String> {
    handle.controller.entries.with(|entries| {
        let Some(entry) = entries.iter().find(|entry| entry.id == handle.id) else {
            return Err("Workflow is unavailable.".into());
        };
        match &entry.choices {
            Some(BuilderChoices::Annealing { choices, error }) => match error {
                Some(error) => Err(error.clone()),
                None => Ok(choices.clone()),
            },
            _ => Ok(None),
        }
    })
}
fn select_source(handle: Handle, top: bool, selected: String) {
    handle.builder_apply(|workflow| {
        if !selected.is_empty() {
            workflow.component(&selected)?;
        }
        let builder = workflow
            .builder
            .as_mut()
            .ok_or("Add a workflow builder first.")?;
        let Some(BuilderMethod::Annealing(settings)) = &mut builder.method else {
            return Err("Choose oligo annealing first.".into());
        };
        let old_top = settings.top.clone();
        if top {
            if !selected.is_empty() && selected == settings.bottom {
                settings.bottom = std::mem::replace(&mut settings.top, selected);
            } else {
                settings.top = selected;
            }
        } else if !selected.is_empty() && selected == settings.top {
            settings.top = std::mem::replace(&mut settings.bottom, selected);
        } else {
            settings.bottom = selected;
        }
        settings.candidate_index = None;
        settings.validate()?;
        if top || settings.top != old_top {
            builder.arrangement = if settings.top.is_empty() {
                vec![]
            } else {
                vec![Placement::Component {
                    component: settings.top.clone(),
                    reverse: false,
                }]
            };
            builder.circular = false;
        }
        Ok(())
    });
}

#[component]
pub(super) fn AnnealingControls(handle: Handle) -> impl IntoView {
    let pairing = move |event| {
        let selected = event_target_value(&event);
        if selected.is_empty() {
            change(handle, |settings| {
                settings.candidate_index = None;
                Ok(())
            });
            return;
        }
        let result = (|| {
            let index = selected.parse::<usize>().map_err(|_| "Choose a pairing.")?;
            let workflow = handle.data();
            let Some(BuilderMethod::Annealing(current)) = workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.method.as_ref())
            else {
                return Err("Choose oligo annealing first.".to_string());
            };
            let menu = choices(handle)?.ok_or("Pairings are updating.")?;
            menu.validate_receipt(&workflow, current)?;
            if !menu.complete
                || !menu
                    .choices
                    .iter()
                    .any(|choice| choice.candidate_index == index)
            {
                return Err("Choose a current complete pairing.".into());
            }
            change(handle, |settings| {
                settings.candidate_index = Some(index);
                Ok(())
            });
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            handle.error(error);
        }
    };
    let length = move |event| {
        let value = event_target_value(&event)
            .parse::<usize>()
            .map_err(|_| "Enter a minimum paired length.");
        change(handle, |settings| {
            settings.options.min_paired_bases = value?;
            settings.candidate_index = None;
            Ok(())
        });
    };
    let error = move || {
        let Some(current) = settings(handle) else {
            return None;
        };
        if current.top.is_empty() {
            return Some("Choose the top oligo.".into());
        }
        if current.bottom.is_empty() {
            return Some("Choose the complementary oligo.".into());
        }
        match choices(handle) {
            Ok(Some(menu)) => menu.error,
            Err(error) => Some(error),
            _ => None,
        }
    };
    view! {
        <section class="wf-method-settings" aria-label="Oligo annealing settings">
            <div class="wf-controls">
                <OligoSource handle top=true/>
                <OligoSource handle top=false/>
                <label>"Minimum paired "<input type="number" min="1" max="10000" aria-label="Minimum oligo paired length"
                    prop:value=move ||settings(handle).map(|settings|settings.options.min_paired_bases).unwrap_or(12)
                    on:change=length/>" bp"</label>
                <Phosphorylation handle top=true/>
                <Phosphorylation handle top=false/>
            </div>
            <div class="wf-controls">
                <label>"Pairing "<select aria-label="Oligo pairing" on:change=pairing
                    prop:value=move ||settings(handle).and_then(|settings|settings.candidate_index).map(|index|index.to_string()).unwrap_or_default()
                    disabled=move ||choices(handle).ok().flatten().is_none_or(|menu|!menu.complete||menu.choices.is_empty())>
                    <option value="">"Choose pairing…"</option>
                    {move ||choices(handle).ok().flatten().map(|menu|menu.choices.into_iter().map(|choice|view! {
                        <option value=choice.candidate_index.to_string()>{choice.label}</option>
                    }).collect_view())}
                </select></label>
                {move ||error().map(|error|view!{<span class="error" role="status">{error}</span>})}
            </div>
        </section>
    }
}

#[component]
fn OligoSource(handle: Handle, top: bool) -> impl IntoView {
    view! {
        <label>{if top {"Top oligo "} else {"Complementary oligo "}}
            <select aria-label={if top {"Top oligo source"} else {"Complementary oligo source"}}
                prop:value=move ||settings(handle).map(|settings|if top {settings.top}else{settings.bottom}).unwrap_or_default()
                on:change=move |event|select_source(handle,top,event_target_value(&event))>
                <option value="">"Choose oligo…"</option>
                {move ||handle.component_labels().into_iter().map(|(id,label)|view! {
                    <option value=id>{label}</option>
                }).collect_view()}
            </select>
        </label>
    }
}

#[component]
fn Phosphorylation(handle: Handle, top: bool) -> impl IntoView {
    view! {
        <label><input type="checkbox" aria-label={if top {"Top oligo 5′ phosphorylation"} else {"Complementary oligo 5′ phosphorylation"}}
            prop:checked=move ||settings(handle).is_some_and(|settings| {
                let chemistry=if top {settings.options.top_chemistry}else{settings.options.bottom_chemistry};
                chemistry.five_prime==FivePrime::Phosphate
            })
            on:change=move |event| {
                let phosphate=event_target_checked(&event);
                change(handle,|settings| {
                    let chemistry=if top {&mut settings.options.top_chemistry}else{&mut settings.options.bottom_chemistry};
                    chemistry.five_prime=if phosphate {FivePrime::Phosphate}else{FivePrime::Hydroxyl};
                    settings.candidate_index=None;
                    Ok(())
                });
            }/>{if top {"Top 5′ phosphorylated"} else {"Complementary 5′ phosphorylated"}}
        </label>
    }
}

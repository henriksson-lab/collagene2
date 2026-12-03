//! Explicit edit declaration; primers and circularization remain native-owned.
use super::view::Handle;
use collagene_core::planning::workflow::BuilderMethod;
use leptos::prelude::*;

#[component]
pub(super) fn MutagenesisControls(handle: Handle) -> impl IntoView {
    let settings = move || match handle.data().builder.and_then(|builder| builder.method) {
        Some(BuilderMethod::Mutagenesis(settings)) => Some(settings),
        _ => None,
    };
    let source = move |event| {
        let component = event_target_value(&event);
        handle.builder_apply(|workflow| {
            if let Some(BuilderMethod::Mutagenesis(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            {
                settings.component = component.clone();
            }
            let builder = workflow.builder.as_mut().ok_or("No builder attached.")?;
            builder.arrangement = vec![collagene_core::planning::workflow::Placement::Component {
                component,
                reverse: false,
            }];
            builder.circular = true;
            Ok(())
        });
    };
    let use_complete = move |_| {
        handle.builder_apply(|workflow| {
            let id = match workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.method.as_ref())
            {
                Some(BuilderMethod::Mutagenesis(settings)) => settings.component.clone(),
                _ => return Err("Choose a mutagenesis template.".into()),
            };
            let source = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id)
                .ok_or("Choose a template.")?;
            if source.molecule.topology != collagene_model::Topology::Circular {
                return Err("Inverse PCR requires a circular template.".into());
            }
            let length = source.molecule.sequence.len();
            let name = source.molecule.name.clone();
            let component = workflow
                .components
                .iter_mut()
                .find(|component| component.id == id)
                .ok_or("Choose a template.")?;
            component.start = 0;
            component.end = length;
            component.label = name;
            let builder = workflow.builder.as_mut().unwrap();
            builder.circular = true;
            builder.arrangement = vec![collagene_core::planning::workflow::Placement::Component {
                component: id,
                reverse: false,
            }];
            Ok(())
        });
    };
    let needs_complete = move || {
        let workflow = handle.data();
        let Some(settings) = settings() else {
            return false;
        };
        let Some(component) = workflow
            .components
            .iter()
            .find(|component| component.id == settings.component)
        else {
            return false;
        };
        workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component.id)
            .is_some_and(|input| {
                input.molecule.topology == collagene_model::Topology::Circular
                    && (component.end - component.start != input.molecule.sequence.len()
                        || workflow.builder.as_ref().is_some_and(|builder| {
                            !builder.circular || builder.arrangement.len() != 1
                        }))
            })
    };
    let position = move |event| {
        let position = event_target_value(&event)
            .parse::<usize>()
            .ok()
            .and_then(|value| value.checked_sub(1));
        handle.builder_apply(|workflow| {
            if let Some(BuilderMethod::Mutagenesis(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            {
                let deleted = settings
                    .options
                    .edit_end
                    .saturating_sub(settings.options.edit_start);
                settings.options.edit_start = position.ok_or("Enter a source position.")?;
                settings.options.edit_end = settings
                    .options
                    .edit_start
                    .checked_add(deleted)
                    .ok_or("Edit interval is too large.")?;
            }
            Ok(())
        });
    };
    let remove = move |event| {
        let count = event_target_value(&event).parse::<usize>().ok();
        handle.builder_apply(|workflow| {
            if let Some(BuilderMethod::Mutagenesis(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            {
                settings.options.edit_end = settings
                    .options
                    .edit_start
                    .checked_add(count.ok_or("Enter a deletion length.")?)
                    .ok_or("Edit interval is too large.")?;
            }
            Ok(())
        });
    };
    let insert = move |event| {
        let raw = event_target_value(&event);
        let inserted = if raw.len() > 4096 {
            Err("Replacement limit: 1,024 bases.".into())
        } else if raw.trim().is_empty() {
            Ok(String::new())
        } else {
            collagene_model::Sequence::dna(&raw)
                .map(|bases| bases.as_str().to_string())
                .map_err(|error| error.to_string())
        };
        handle.builder_apply(|workflow| {
            if let Some(BuilderMethod::Mutagenesis(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            {
                settings.options.inserted = inserted?;
                settings.options.reverse_tail_bases = settings.options.inserted.len() / 2;
                settings.validate()?;
            }
            Ok(())
        });
    };
    let primer_length = move |forward: bool, value: String| {
        handle.builder_apply(|workflow| {
            let length = value
                .parse::<usize>()
                .map_err(|_| "Enter a primer length.")?;
            let Some(BuilderMethod::Mutagenesis(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            else {
                return Err("Choose mutagenesis.".into());
            };
            if forward {
                settings.options.forward_length = length;
            } else {
                settings.options.reverse_length = length;
            }
            settings.validate()
        })
    };
    view! {
        <section class="wf-method-settings">
            <div class="wf-controls">
                <label>"Forward annealing "<input type="number" min="8" max="80" aria-label="Mutagenesis forward annealing length"
                    prop:value=move ||settings().map(|settings|settings.options.forward_length).unwrap_or(20)
                    on:change=move |event|primer_length(true,event_target_value(&event))/></label>
                <label>"Reverse annealing "<input type="number" min="8" max="80" aria-label="Mutagenesis reverse annealing length"
                    prop:value=move ||settings().map(|settings|settings.options.reverse_length).unwrap_or(20)
                    on:change=move |event|primer_length(false,event_target_value(&event))/></label>
            </div>
            <div class="wf-controls">
                <label>"Template "
                    <select aria-label="Mutagenesis template" on:change=source
                        prop:value=move ||settings().map(|settings|settings.component).unwrap_or_default()>
                        <option value="">"Choose template…"</option>
                        {move ||handle.data().components.into_iter().map(|component|view! {
                            <option value=component.id>{component.label}</option>
                        }).collect_view()}
                    </select>
                </label>
                <label>"Position "
                    <input type="number" min="1" aria-label="Mutation position" on:change=position
                        prop:value=move ||settings().map(|settings|settings.options.edit_start+1).unwrap_or(1)/>
                </label>
                <label>"Remove "
                    <input type="number" min="0" aria-label="Bases to remove" on:change=remove
                        prop:value=move ||settings().map(|settings|settings.options.edit_end.saturating_sub(settings.options.edit_start)).unwrap_or(0)/>
                    " bp"
                </label>
                <label>"Insert "
                    <input type="text" spellcheck="false" aria-label="Mutation inserted sequence" on:change=insert
                        prop:value=move ||settings().map(|settings|settings.options.inserted).unwrap_or_default()/>
                </label>
            </div>
            <Show when=needs_complete>
                <button class="button secondary" on:click=use_complete>"Use complete template"</button>
            </Show>
        </section>
    }
}

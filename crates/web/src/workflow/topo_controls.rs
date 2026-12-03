//! Source declaration and native path selection for TOPO workflow building.
use super::view::Handle;
use crate::cloning::methods::topo_preparation::{self, Draft};
use collagene_core::{
    cloning::topo::preparation::{PreparationMode, PreparationSource},
    planning::{
        plan::{Source, TopoSource},
        workflow::{
            BuilderChoices, BuilderMethod,
            topo::{Choices, Settings},
        },
    },
};
use leptos::prelude::*;

fn settings(handle: Handle) -> Option<Settings> {
    match handle.data().builder.and_then(|builder| builder.method) {
        Some(BuilderMethod::Topo(settings)) => Some(settings),
        _ => None,
    }
}
fn draft(handle: Handle) -> Draft {
    let mut draft = Draft::default();
    let Some(settings) = settings(handle) else {
        return draft;
    };
    for binding in settings.sources {
        if let Source::Input(id) = binding.source {
            match binding.role.as_str() {
                "vector_top" => draft.vector_top = id,
                "vector_bottom" => draft.vector_bottom = id,
                "insert_template" => draft.insert_template = id,
                _ => (),
            }
        }
    }
    if let Some(preparation) = settings.preparation {
        draft.mode = preparation.mode;
        if let PreparationSource::Original { vector, insert } = preparation.source {
            draft.preparation_assumption = vector.assumption;
            draft.activation_confirmed = true;
            draft.forward_sequence = insert.forward.ordered_sequence();
            draft.forward_annealing = insert.forward.annealing.len();
            draft.reverse_sequence = insert.reverse.ordered_sequence();
            draft.reverse_annealing = insert.reverse.annealing.len();
            draft.add_a_tail = insert.tail.is_some();
        }
    }
    draft
}
fn choices(handle: Handle) -> Option<Choices> {
    handle.controller.entries.with(|entries| {
        entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .and_then(|entry| match &entry.choices {
                Some(BuilderChoices::Topo { choices, .. }) => choices.clone(),
                _ => None,
            })
    })
}
#[component]
pub(super) fn TopoControls(handle: Handle) -> impl IntoView {
    let draft = RwSignal::new(draft(handle));
    let apply = move |_| {
        let result = (|| {
            let mut draft = draft.get_untracked();
            let workflow = handle.data();
            let length = |id: &str| {
                workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == id)
                    .map(|input| input.molecule.sequence.len())
                    .ok_or("Choose all three TOPO sources.")
            };
            draft.vector_top_length = length(&draft.vector_top)?;
            draft.vector_bottom_length = length(&draft.vector_bottom)?;
            let (roles, preparation) = topo_preparation::preparation_request(&draft, None)?;
            let current = Settings {
                preparation: Some(preparation),
                sources: roles
                    .into_iter()
                    .map(|(role, id)| TopoSource {
                        role,
                        source: Source::Input(id),
                    })
                    .collect(),
                policy: settings(handle).map(|s| s.policy).unwrap_or_default(),
                ..Default::default()
            };
            current.validate()?;
            handle.builder_edit(|workflow| {
                let builder = workflow
                    .builder
                    .as_mut()
                    .ok_or("Add a workflow builder first.")?;
                builder.method = Some(BuilderMethod::Topo(current));
                Ok(())
            })?;
            handle.check();
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            handle.error(error);
        }
    };
    let choose = move |event| {
        let value = event_target_value(&event);
        let result = (|| {
            let slot = value.parse::<usize>().map_err(|_| "Choose a TOPO path.")?;
            let menu = choices(handle).ok_or("TOPO paths are updating.")?;
            let current = settings(handle).ok_or("Choose TOPO first.")?;
            menu.validate_receipt(&handle.data(), &current)?;
            let flattened = menu
                .choices
                .iter()
                .flat_map(|choice| {
                    choice
                        .seeds
                        .iter()
                        .map(move |seed| (choice.orientation, choice.component, *seed))
                })
                .collect::<Vec<_>>();
            let (orientation, component, seed) = flattened
                .get(slot)
                .copied()
                .ok_or("Choose an available TOPO product.")?;
            handle.builder_edit(|workflow| {
                let Some(BuilderMethod::Topo(settings)) = workflow
                    .builder
                    .as_mut()
                    .and_then(|builder| builder.method.as_mut())
                else {
                    return Err("Choose TOPO first.".into());
                };
                settings.orientation = Some(orientation);
                settings.component = Some(component);
                settings.seed = Some(seed);
                Ok(())
            })?;
            handle.check();
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            handle.error(error);
        }
    };
    view! {
        <section class="wf-method-controls">
            <details open=move||settings(handle).is_none_or(|settings|settings.preparation.is_none())>
                <summary>"TOPO preparation"</summary>
                <label>"Method"<select prop:value=move||if draft.with(|d|d.mode==PreparationMode::Ta){"ta"}else{"directional"}
                    on:change=move|event|{let ta=event_target_value(&event)=="ta";draft.update(|d|{d.mode=if ta{PreparationMode::Ta}else{PreparationMode::DirectionalCacc};d.add_a_tail=ta;});}>
                    <option value="ta">"TA TOPO"</option><option value="directional">"Directional CACC"</option>
                </select></label>
                <For each=||0..3 key=|i|*i children=move|slot|view!{
                    <label>{match slot{0=>"Vector top strand",1=>"Vector bottom strand",_=>"Insert template"}}
                        <select prop:value=move||draft.with(|d|match slot{0=>d.vector_top.clone(),1=>d.vector_bottom.clone(),_=>d.insert_template.clone()})
                            on:change=move|e|{let value=event_target_value(&e);draft.update(|d|match slot{0=>d.vector_top=value,1=>d.vector_bottom=value,_=>d.insert_template=value});}>
                            <option value="">"Choose source"</option>
                            {move||handle.data().components.into_iter().map(|component|view!{<option value=component.id>{component.label}</option>}).collect_view()}
                        </select>
                    </label>
                }/>
                <For each=||[true,false] key=|forward|*forward children=move|forward|view!{
                    <fieldset><legend>{if forward{"Forward primer"}else{"Reverse primer"}}</legend>
                        <label>"Ordered sequence"<input maxlength="1000" prop:value=move||draft.with(|d|if forward{d.forward_sequence.clone()}else{d.reverse_sequence.clone()})
                            on:change=move|e|{let value=event_target_value(&e);draft.update(|d|if forward{d.forward_sequence=value}else{d.reverse_sequence=value});}/></label>
                        <label>"Annealing length"<input type="number" min="1" max="1000" prop:value=move||draft.with(|d|if forward{d.forward_annealing}else{d.reverse_annealing})
                            on:change={move|e|match event_target_value(&e).parse::<usize>(){Ok(value)=>draft.update(|d|if forward{d.forward_annealing=value}else{d.reverse_annealing=value}),Err(_)=>handle.error("Enter an annealing length.".into())}}/></label>
                    </fieldset>
                }/>
                <label>"Vector preparation"<input maxlength="4096" prop:value=move||draft.with(|d|d.preparation_assumption.clone())
                    on:change=move|e|{let value=event_target_value(&e);draft.update(|d|d.preparation_assumption=value);}/></label>
                <label><input type="checkbox" prop:checked=move||draft.with(|d|d.activation_confirmed)
                    on:change=move|e|{let value=event_target_checked(&e);draft.update(|d|d.activation_confirmed=value);}/>"Vector has 5′ phosphates and activated 3′ termini"</label>
                <Show when=move||draft.with(|d|d.mode==PreparationMode::Ta)>
                    <label><input type="checkbox" prop:checked=move||draft.with(|d|d.add_a_tail) on:change=move|e|{let value=event_target_checked(&e);draft.update(|d|d.add_a_tail=value);}/>"Add A tails to PCR product"</label>
                </Show>
                <button class="button secondary" on:click=apply>"Set preparation"</button>
            </details>
            <label>"Product path"<select on:change=choose prop:value=move||{
                let current=settings(handle);
                let mut selected=String::new();
                if let (Some(menu),Some(current))=(choices(handle),current){
                    for (slot,(choice,seed)) in menu.choices.iter().flat_map(|choice|choice.seeds.iter().map(move|seed|(choice,seed))).enumerate(){
                        if current.orientation==Some(choice.orientation)&&current.component==Some(choice.component)&&current.seed==Some(*seed){selected=slot.to_string();break;}
                    }
                } selected
            }>
                <option value="">"Choose product"</option>
                {move||choices(handle).map(|menu|menu.choices.into_iter().flat_map(|choice|choice.seeds.clone().into_iter().map(move|seed|(choice.clone(),seed))).enumerate().map(|(slot,(choice,seed))|view!{
                    <option value=slot.to_string()>{format!("Path {} · component {} · {} bp · strand {}{}",choice.orientation+1,choice.component+1,choice.paired_bases,seed.strand+1,if choice.applied{""}else{" · transfers incomplete"})}</option>
                }).collect_view())}
            </select></label>
            <details open><summary>"Product options"</summary>
                <For each=||0..6 key=|slot|*slot children=move|slot|view!{
                    <label><input type="checkbox" prop:checked=move||settings(handle).is_some_and(|settings|match slot{0=>settings.policy.allow_nicks,1=>settings.policy.allow_unknown_terminal_chemistry,2=>settings.policy.allow_unapplied_steps,3=>settings.policy.allow_other_components,4=>settings.policy.allow_circular_rotation,_=>settings.policy.allow_reverse_complement})
                        on:change=move|e|{let value=event_target_checked(&e);handle.builder_apply(|workflow|{let Some(BuilderMethod::Topo(settings))=workflow.builder.as_mut().and_then(|b|b.method.as_mut())else{return Err("Choose TOPO first.".into());};match slot{0=>settings.policy.allow_nicks=value,1=>settings.policy.allow_unknown_terminal_chemistry=value,2=>settings.policy.allow_unapplied_steps=value,3=>settings.policy.allow_other_components=value,4=>settings.policy.allow_circular_rotation=value,_=>settings.policy.allow_reverse_complement=value}Ok(())});}/>
                        {match slot{0=>"Allow nicks",1=>"Allow unknown terminal chemistry",2=>"Allow unapplied transfers",3=>"Allow other components",4=>"Allow circular rotation",_=>"Allow reverse complement"}}
                    </label>
                }/>
            </details>
            {move||handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id).and_then(|entry|match &entry.choices{Some(BuilderChoices::Topo{error,..})=>error.clone(),_=>None})).map(|error|view!{<span class="wf-method-error" role="status">{error}</span>})}
        </section>
    }
}

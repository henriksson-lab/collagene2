use crate::{history::run_origin_model::PinnedOrigin, sources::identity::SourceInfo};
use collagene_core::{
    cloning::recombination::physical,
    material::{capsule, run::MaterialOrigin},
    planning::plan::PlanInput,
};

#[derive(Clone, PartialEq, Eq)]
pub(crate) struct Choice {
    pub event: collagene_core::material::lineage::EventBinding,
    pub origin: Option<PinnedOrigin>,
    pub epoch: u64,
}
impl Choice {
    pub fn prepare_sources(
        inputs: &[PlanInput],
        sources: &[SourceInfo],
        roles: &[String],
        choices: &[Self],
        epoch: u64,
    ) -> Result<
        (
            Vec<collagene_core::planning::plan::Operation>,
            Vec<collagene_core::planning::plan::TopoSource>,
        ),
        String,
    > {
        if !(2..=5).contains(&inputs.len())
            || inputs.len() != sources.len()
            || inputs.len() != roles.len()
            || choices.len() > 5
        {
            return Err("Choose 2–5 exact parent sources.".into());
        }
        let selected=sources.iter().map(|source|choices.iter().find(|choice|choice.epoch==epoch&&choice.event==source.binding)
            .ok_or("Inspect each physical parent's material choice, or explicitly declare an original-reference hypothesis."))
            .collect::<Result<Vec<_>,_>>()?;
        capsule::native_origins_preflight(selected.iter().filter_map(|choice| {
            choice.origin.as_ref().map(|origin| match origin.as_ref() {
                MaterialOrigin::Run(origin) => capsule::NativeOriginRef::Run(origin),
                MaterialOrigin::Derived(origin) => capsule::NativeOriginRef::Derived(origin),
            })
        }))
        .map_err(|error| error.to_string())?;
        for ((input, source), choice) in inputs.iter().zip(sources).zip(&selected) {
            if input.revision != source.binding.revision
                || input.molecule.revision() != input.revision
                || choice
                    .origin
                    .as_ref()
                    .is_some_and(|origin| origin.event() != &source.binding)
            {
                return Err("A physical parent's exact source/material event changed.".into());
            }
        }
        let parents = inputs
            .iter()
            .zip(roles)
            .zip(selected)
            .map(|((input, role), choice)| physical::plan::Parent {
                input_id: input.id.clone(),
                role: role.clone(),
                origin: choice.origin.as_ref().map(|origin| origin.as_ref().clone()),
                generation: None,
            })
            .collect::<Vec<_>>();
        physical::plan::prepare_sources(inputs, &parents).map_err(|error| error.to_string())
    }
}

#[cfg(target_arch = "wasm32")]
use crate::history::run_origin_view::SourceOriginPicker;
#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
#[cfg(target_arch = "wasm32")]
#[component]
pub(crate) fn PhysicalParents(
    sources: Memo<Vec<SourceInfo>>,
    choices: RwSignal<Vec<Choice>>,
    epoch: RwSignal<u64>,
    get_workspace: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
) -> impl IntoView {
    Effect::new(move |_| {
        let sources = sources.get();
        let now = epoch.get();
        choices.update(|choices| {
            choices.retain(|choice| {
                choice.epoch == now && sources.iter().any(|source| source.binding == choice.event)
            })
        });
    });
    view! {
        <details><summary>"Physical parent source assumptions"</summary>
            <p class="helper">"Inspect each saved material origin or explicitly choose an original-reference hypothesis. Unknown chemical calls remain unknown; no propagation or host modification is inferred."</p>
            <For each=move || {
                    let mut sources=sources.get();sources.sort_by(|a,b|a.binding.event_id.cmp(&b.binding.event_id));
                    sources.dedup_by(|a,b|a.binding==b.binding);sources
                } key=|source|format!("{}:{}",source.binding.document_id,source.binding.event_id)
                children=move |source| {
                    let source=StoredValue::new(source);
                    let info=Memo::new(move |_|Some(source.get_value()));
                    let selected=Memo::new(move |_|choices.with(|choices|choices.iter().find(|choice|choice.event==source.get_value().binding).and_then(|choice|choice.origin.clone())));
                    let original_selected=Memo::new(move |_|choices.with(|choices|choices.iter().any(|choice|choice.event==source.get_value().binding && choice.epoch==epoch.get() && choice.origin.is_none())));
                    let error=RwSignal::new(String::new());
                    let on_select=Callback::new(move |origin:Option<PinnedOrigin>| {
                        let event=source.get_value().binding;
                        if origin.as_ref().is_some_and(|origin|origin.event()!=&event){return Err("Selected material belongs to another source event.".into());}
                        choices.update(|choices|{choices.retain(|choice|choice.event!=event);choices.push(Choice{event,origin,epoch:epoch.get_untracked()});});
                        Ok(())
                    });
                    view! {
                        <section><strong>{source.with_value(|source|source.name.clone())}</strong>
                            <button class="button secondary" disabled=move || original_selected.get()
                                on:click=move |_| {
                                    error.set(on_select.run(None).err().unwrap_or_default());
                                }>"Use original-reference hypothesis"</button>
                            <Show when=move || original_selected.get()>
                                <p class="helper">"Original reference explicitly selected; chemical calls remain unknown."</p>
                            </Show>
                            <Show when=move || !error.get().is_empty()><p role="alert">{move || error.get()}</p></Show>
                            <SourceOriginPicker source=info selected epoch get_workspace on_select/>
                        </section>
                    }
                }/>
        </details>
    }
}

use super::method_view::MethodControls;
use super::{
    linear_map::{LinearMap, MapView},
    view::{Focus, Handle},
};
use collagene_core::planning::workflow::Placement;
use leptos::prelude::*;

#[component]
pub fn DesignView(handle: Handle, #[prop(optional)] children: Option<Children>) -> impl IntoView {
    let transfer = expect_context::<crate::workspace::component_transfer::Transfer>();
    let drop_hover = RwSignal::new(false);
    let relative_scale = RwSignal::new(handle.controller.entries.with_untracked(|entries| {
        entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .map(|entry| entry.relative_scale)
            .unwrap_or(true)
    }));
    let mounted_epoch = untrack(move || handle.controller.workspace_epoch());
    // Keep view preferences with this workflow across tab changes, without
    // publishing a presentation-only entries update on every input event.
    on_cleanup(move || {
        if mounted_epoch.is_none()
            || untrack(move || handle.controller.workspace_epoch()) != mounted_epoch
        {
            return;
        }
        let value = relative_scale.get_untracked();
        handle.controller.entries.try_update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == handle.id) {
                entry.relative_scale = value;
            }
        });
    });
    let scale_length = Signal::derive(move || {
        relative_scale.get().then(|| {
            let declared = handle.with(LinearMap::reference_length);
            let calculated = handle.controller.entries.with(|entries| {
                entries
                    .iter()
                    .find(|entry| entry.id == handle.id)
                    .and_then(|entry| entry.assessment.as_ref())
                    .and_then(|assessment| assessment.protocol_target.as_ref())
                    .map(|target| target.sequence.len())
                    .unwrap_or(0)
            });
            declared.max(calculated)
        })
    });
    let focus = Memo::new(move |_| handle.selected());
    let mutation = move || {
        matches!(
            handle
                .with(|workflow| workflow.builder.clone())
                .and_then(|builder| builder.method),
            Some(collagene_core::planning::workflow::BuilderMethod::Mutagenesis(_))
        )
    };
    let family_details = move || {
        handle.with(|workflow| {
            workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.method.as_ref())
                .is_some_and(|method| method.preparations().is_none())
        })
    };
    let change_topology = move |event| {
        let circular = event_target_checked(&event);
        handle.builder_apply(|workflow| {
            workflow.builder.as_mut().ok_or("No builder")?.circular = circular;
            Ok(())
        });
    };
    view! {
            <div class="wf-design-view">
                <Show when=mutation>
                    <section class="wf-mutation-source">
                        {move ||handle.with(|workflow|workflow.plan.inputs.first().map(|input|view! {
                            <strong>{input.molecule.name.clone()}</strong>
                            <MapView map=LinearMap::from_molecule(&input.molecule) label="Template".into() scale_length/>
                        }))}
                        <super::method_view::MethodDetails handle/>
                    </section>
                </Show>
                <Show when=move ||!mutation()>
                <div class="wf-workspace">
                    <section class="wf-builder" class:component-drag-active=move ||transfer.dragging() class:component-drop-target=move ||drop_hover.get() && transfer.dragging()
                        on:dragover=move |event|{drop_hover.set(transfer.accepts(&event));transfer.over(event);}
                        on:dragleave=move |_|drop_hover.set(false)
                        on:drop=move |event|{drop_hover.set(false);transfer.drop_on(event,handle.id);} id=format!("workflow-{}-components",handle.id)>
                        <Show when=move ||!handle.with(|workflow|workflow.available_components().is_empty())>
                            <details class="wf-collected" open=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().is_none_or(|builder|builder.arrangement.is_empty())>
                                <summary>"Collected components"</summary>
                                <Show when=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().is_some_and(|builder|builder.arrangement.is_empty())>
                                    <button class="button primary" on:click=move |_|handle.builder_apply(|workflow| {
                                        let ids=workflow.available_components().into_iter().map(|component|component.id.clone()).collect::<Vec<_>>();
                                        for id in ids {workflow.place_component(&id)?;}
                                        Ok(())
                                    })>"Add all components"</button>
                                </Show>
                                <For each={move ||handle.with(|workflow|workflow.available_components().into_iter().map(|component|component.id.clone()).collect::<Vec<_>>())}
                                    key=|id|id.clone() children=move |id|view! {<ComponentCard handle id scale_length/>}/>
                            </details>
                        </Show>
                        <ol class="wf-arrangement">
                            <For each=move ||0..handle.with(|workflow|workflow.builder.clone()).as_ref().map(|builder|builder.arrangement.len()).unwrap_or(0)
                                key=|index|*index children=move |index|view! {<PlacementRow handle index scale_length/>}/>
                        </ol>
                        <SpacerInput handle/>
                    </section>
                    <aside class="wf-inspector" aria-label="Selected component or junction">
                        <Show when=family_details><super::method_view::MethodDetails handle/></Show>
                        <Show when=move ||!family_details()>
                            <For each=move ||match focus.get() {Some(Focus::Component(id))=>vec![id],_=>vec![]}
                                key=|id|id.clone() children=move |id| {
                                    let selected=StoredValue::new(id);
                                    view! {
                                        <h3>{move ||handle.with(|workflow|workflow.component(&selected.get_value()).map(|component|component.label.clone()).unwrap_or_default())}</h3>
                                        <super::ligation_view::PartDetails handle id=selected.get_value()/>
                                    }
                                }/>
                            <For each=move ||match focus.get() {Some(Focus::Junction(index))=>vec![index],_=>vec![]}
                                key=|index|*index children=move |index|view! {<JunctionDetails handle index/>}/>
                        </Show>
                    </aside>
                </div>
                </Show>
                <section class="wf-result" id=format!("workflow-{}-result",handle.id)>
                    <div class="wf-map-summary">
                        <strong>"Construct"</strong>
                        {move || {
                            handle.with(|workflow| {
                            let map=if matches!(workflow.builder.as_ref().and_then(|builder|builder.method.as_ref()),Some(collagene_core::planning::workflow::BuilderMethod::Mutagenesis(_))) {
                                handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id)
                                    .and_then(|entry|entry.assessment.as_ref()).and_then(|assessment|assessment.protocol_target.as_ref()).map(LinearMap::from_molecule))
                            }else{
                                LinearMap::combined(&workflow)
                            };
                            map.map(|map|{
                                let length=map.length();
                                view! {<span class="wf-product-size">{format!("{length} bp")}</span>
                                    <MapView map label="Construct".into() scale_length
                                        on_junction=Callback::new(move |index|handle.focus(Focus::Junction(index)))/>
                                }
                            })
                        })
    }}
                    </div>
                <div class="wf-method-row" id=format!("workflow-{}-method",handle.id)>
                    <MethodControls handle/>
                    <Show when=move ||!mutation()>
                    <label><input type="checkbox" prop:checked=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().is_some_and(|builder|builder.circular)
                        on:change=change_topology/>"Circular product"</label>
                    <label><input type="checkbox" prop:checked=move ||relative_scale.get()
                        on:change=move |event|relative_scale.set(event_target_checked(&event))/>"Relative scale"</label>
                    </Show>
                </div>
                    <super::reagents::WorkflowReagents handle/>
                    {children.map(|children|children())}
                </section>
            </div>
        }
}

/// Intended sequence context only; native generation owns physical junction checks.
#[component]
fn JunctionDetails(handle: Handle, index: usize) -> impl IntoView {
    let sides = move || {
        handle.with(|workflow| {
            let builder = workflow.builder.as_ref()?;
            let count = builder.arrangement.len();
            if count == 0 || index >= count || index + 1 == count && !builder.circular {
                return None;
            }
            let placements = [
                &builder.arrangement[index],
                &builder.arrangement[(index + 1) % count],
            ];
            let mut sides = Vec::new();
            for placement in placements {
                let (label, bases, component) = match placement {
                    Placement::Component { component, reverse } => {
                        let core = workflow.piece(component, *reverse).ok()?;
                        let flanks = workflow.intended_flanks(component);
                        let prefix = flanks.map(|flanks| flanks.prefix.as_str()).unwrap_or("");
                        let suffix = flanks.map(|flanks| flanks.suffix.as_str()).unwrap_or("");
                        (
                            workflow.component(component).ok()?.label.clone(),
                            format!("{prefix}{core}{suffix}"),
                            Some(component.clone()),
                        )
                    }
                    Placement::Spacer { bases } => ("Spacer".into(), bases.clone(), None),
                };
                sides.push((label, bases, component));
            }
            Some(sides)
        })
    };
    view! {
            <h3>"Junction"</h3>
            {move ||sides().map(|sides| {
                let left=&sides[0]; let right=&sides[1];
                let heading=format!("{} → {}",left.0,right.0);
                let sequence=format!("{} | {}",&left.1[left.1.len().saturating_sub(24)..],&right.1[..right.1.len().min(24)]);
                handle.with(|workflow| {
                let overlap=workflow.builder.as_ref().and_then(|builder|builder.method.as_ref()).and_then(|method| {
                    let collagene_core::planning::workflow::BuilderMethod::Overlap(settings)=method else {return None;};
                    let extensions=sides.iter().enumerate().filter_map(|(side,(label,_,component))| {
                        let (_,prefix,suffix)=settings.component_flanks(&workflow,component.as_ref()?).ok()?;
                        let bases=if side==0 {suffix}else{prefix};
                        (!bases.is_empty()).then(||(format!("{label} {} extension",if side==0 {"3′"}else{"5′"}),bases))
                    }).collect::<Vec<_>>();
                    Some((settings.overlap,extensions))
                });
                view! {
                    <strong>{heading}</strong>
                    <label>"Construct sequence"<code class="wf-junction-sequence">{sequence}</code></label>
                    {overlap.map(|(length,extensions)|view! {
                        <p>{format!("Overlap: {length} bp")}</p>
                        {extensions.into_iter().map(|(label,bases)|view! {
                            <label>{label}<code class="wf-junction-sequence">{bases}</code></label>
                        }).collect_view()}
                    })}
                    {sides.into_iter().filter_map(|(label,_,component)|component.map(|id|view! {
                        <button class="text-tool" on:click=move |_|handle.focus(Focus::Component(id.clone()))>{format!("{label} preparation")}</button>
                    })).collect_view()}
                }
            })
    })}
        }
}

#[component]
fn ComponentCard(handle: Handle, id: String, scale_length: Signal<Option<usize>>) -> impl IntoView {
    let id = StoredValue::new(id);
    let rename = move |event| {
        let value = event_target_value(&event);
        handle.builder_apply(|w| {
            w.components
                .iter_mut()
                .find(|c| c.id == id.get_value())
                .ok_or("Component unavailable")?
                .label = value;
            Ok(())
        });
    };
    let reverse = move |event| {
        let reverse = event_target_checked(&event);
        handle.builder_apply(|w| {
            w.components
                .iter_mut()
                .find(|c| c.id == id.get_value())
                .ok_or("Component unavailable")?
                .reverse = reverse;
            Ok(())
        });
    };
    let arrange = move |_| handle.builder_apply(|w| w.place_component(&id.get_value()));
    view! {
        <article class="wf-component">
            <input aria-label="Component name" maxlength="512"
                prop:value=move || handle.with(|workflow|workflow.component(&id.get_value()).map(|c| c.label.clone()).unwrap_or_default())
                on:change=rename
            />
            <span>{move || handle.with(|workflow|workflow.component(&id.get_value())
                .map(|component|format!("{} bp · source {}–{}",component.end-component.start,component.start+1,component.end))
                .unwrap_or_default())}</span>
            <label>
                <input type="checkbox"
                    prop:checked=move || handle.with(|workflow|workflow.component(&id.get_value()).is_ok_and(|c| c.reverse))
                    on:change=reverse
                />
                "Reverse"
            </label>
            <button class="button secondary" disabled=move || !handle.with(|workflow|workflow.builder_enabled()) on:click=arrange>
                "Add to construct"
            </button>
            <button class="icon-button wf-remove" title="Remove component" aria-label="Remove component" on:click=move |_| handle.builder_apply(|w| w.remove_component(&id.get_value()))><TrashIcon/></button>
            <For each=move ||handle.with(|workflow|workflow.component(&id.get_value()).ok().map(|component|vec![(component.id.clone(),component.reverse)]).unwrap_or_default())
                key=|(id,reverse)|(id.clone(),*reverse)
                children=move |(id,reverse)|view! {<super::enzyme_view::ComponentMap handle id reverse scale_length/>}/>
        </article>
    }
}

const MAX_SPACER_BASES: usize = 1000;
fn remember_spacer_caret(
    input: &web_sys::HtmlInputElement,
    caret: StoredValue<Option<(u32, u32)>>,
) {
    caret.set_value(
        input
            .selection_start()
            .ok()
            .flatten()
            .zip(input.selection_end().ok().flatten()),
    );
}
/// Normalize complete edits; an invalid or oversized paste restores the previous draft.
fn update_spacer_input(
    input: &web_sys::HtmlInputElement,
    bases: RwSignal<String>,
    caret: StoredValue<Option<(u32, u32)>>,
    handle: Handle,
) {
    let raw = input.value();
    let previous = bases.get_untracked();
    let selection = input
        .selection_start()
        .ok()
        .flatten()
        .zip(input.selection_end().ok().flatten());
    let count = raw
        .bytes()
        .filter(|byte| !byte.is_ascii_whitespace())
        .take(MAX_SPACER_BASES + 1)
        .count();
    let normalized = if count > MAX_SPACER_BASES {
        Err("Spacer limit: 1,000 bases.".to_string())
    } else if count == 0 {
        Ok(String::new())
    } else {
        collagene_model::Sequence::dna(&raw)
            .map(|value| value.as_str().to_string())
            .map_err(|_| "Use IUPAC DNA bases (ACGTRYSWKMBDHVN).".to_string())
    };
    match normalized {
        Ok(value) => {
            input.set_value(&value);
            bases.set(value);
            if let Some((start, end)) = selection {
                let offset = |position| {
                    raw.bytes()
                        .take(position as usize)
                        .filter(|byte| !byte.is_ascii_whitespace())
                        .count() as u32
                };
                let _ = input.set_selection_range(offset(start), offset(end));
            }
            handle.controller.message.set(String::new());
        }
        Err(error) => {
            input.set_value(&previous);
            if let Some((start, end)) = caret.get_value() {
                let _ = input.set_selection_range(start, end);
            }
            handle.controller.message.set(error);
        }
    }
}

#[component]
fn SpacerInput(handle: Handle) -> impl IntoView {
    let retained = handle.controller.entries.with_untracked(|entries| {
        entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .map(|entry| (entry.spacer_open, entry.spacer_draft.clone()))
            .unwrap_or_default()
    });
    let show = RwSignal::new(retained.0);
    let bases = RwSignal::new(retained.1);
    let mounted_epoch = untrack(move || handle.controller.workspace_epoch());
    on_cleanup(move || {
        if mounted_epoch.is_none()
            || untrack(move || handle.controller.workspace_epoch()) != mounted_epoch
        {
            return;
        }
        let draft = bases.get_untracked();
        if draft.len() > MAX_SPACER_BASES {
            return;
        }
        let open = show.get_untracked();
        handle.controller.entries.try_update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == handle.id) {
                entry.spacer_draft = draft;
                entry.spacer_open = open;
            }
        });
    });
    let caret = StoredValue::new(None::<(u32, u32)>);
    let add = move |_| {
        if handle
            .builder_edit(|w| w.add_spacer(&bases.get_untracked()))
            .is_ok()
        {
            bases.set(String::new());
            show.set(false);
        }
    };
    view! {
        <button class="text-tool" on:click=move |_|show.update(|v|*v=!*v)>"+ Spacer sequence"</button>
        <Show when=move ||show.get()>
            <div class="wf-spacer-input">
                <input aria-label="New spacer sequence" placeholder="Spacer DNA" spellcheck="false" prop:value=move ||bases.get()
                    on:beforeinput=move |event|remember_spacer_caret(&event_target::<web_sys::HtmlInputElement>(&event),caret)
                    on:input=move |event|update_spacer_input(&event_target::<web_sys::HtmlInputElement>(&event),bases,caret,handle)/>
                <button class="button secondary" disabled=move ||bases.with(String::is_empty) on:click=add>"Add spacer"</button>
                <button class="text-tool" on:click=move |_|show.set(false)>"Cancel"</button>
            </div>
        </Show>
    }
}
#[component]
fn PlacementRow(
    handle: Handle,
    index: usize,
    scale_length: Signal<Option<usize>>,
) -> impl IntoView {
    let placement = move || {
        handle.with(|workflow| {
            workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.arrangement.get(index))
                .cloned()
        })
    };
    let reverse = move |event| {
        let value = event_target_checked(&event);
        handle.builder_apply(|w| {
            if let Some(Placement::Component { reverse, .. }) = w
                .builder
                .as_mut()
                .and_then(|i| i.arrangement.get_mut(index))
            {
                *reverse = value;
            }
            Ok(())
        });
    };
    let spacer_bases = RwSignal::new(match placement() {
        Some(Placement::Spacer { bases }) => bases,
        _ => String::new(),
    });
    let spacer_focused = RwSignal::new(false);
    let spacer_caret = StoredValue::new(None::<(u32, u32)>);
    Effect::new(move |_| {
        let saved = match placement() {
            Some(Placement::Spacer { bases }) => bases,
            _ => String::new(),
        };
        if !spacer_focused.get_untracked() && spacer_bases.get_untracked() != saved {
            spacer_bases.set(saved);
        }
    });
    let spacer = move |event| {
        let input = event_target::<web_sys::HtmlInputElement>(&event);
        update_spacer_input(&input, spacer_bases, spacer_caret, handle);
        let value = spacer_bases.get_untracked();
        let previous = match placement() {
            Some(Placement::Spacer { bases }) => bases,
            _ => String::new(),
        };
        if value.is_empty() {
            spacer_bases.set(previous.clone());
            input.set_value(&previous);
            handle
                .controller
                .message
                .set("Spacer cannot be empty.".into());
            return;
        }
        if value == previous {
            return;
        }
        handle.builder_apply(|w| {
            let Some(Placement::Spacer { bases }) = w
                .builder
                .as_mut()
                .and_then(|builder| builder.arrangement.get_mut(index))
            else {
                return Err("Spacer unavailable.".into());
            };
            *bases = value;
            Ok(())
        });
    };
    let shift = move |direction: i32| {
        handle.builder_apply(|w| {
            let arrangement = &mut w.builder.as_mut().ok_or("No builder")?.arrangement;
            let next = index.checked_add_signed(direction as isize);
            if let Some(next) = next.filter(|n| *n < arrangement.len()) {
                arrangement.swap(index, next);
            }
            Ok(())
        })
    };
    let remove = move |_| {
        handle.builder_apply(|w| {
            let entries = &mut w.builder.as_mut().ok_or("No builder")?.arrangement;
            if index < entries.len() {
                entries.remove(index);
            }
            Ok(())
        })
    };
    view! {
        <li class="wf-placement" class:selected=move ||matches!((handle.selected(),placement()),(Some(Focus::Component(id)),Some(Placement::Component {component,..})) if id==component)>
            <Show when=move ||matches!(placement(),Some(Placement::Component {..}))>
                <strong>{move || {
                    handle.with(|workflow|match placement(){Some(Placement::Component {component,..})=>workflow.component(&component).map(|component|component.label.clone()).unwrap_or_default(),_=>String::new()})
                }}</strong>
                <span class="wf-component-size">{move ||match placement(){Some(Placement::Component {component,..})=>handle.with(|workflow|workflow.component(&component).map(|component|format!("{} bp",component.end-component.start)).unwrap_or_default()),_=>String::new()}}</span>
                <Show when=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().and_then(|builder|builder.method.as_ref()).is_none_or(|method|method.preparations().is_some())>
                    <label><input type="checkbox" prop:checked=move ||matches!(placement(),Some(Placement::Component {reverse:true,..})) on:change=reverse/>"Reverse"</label>
                </Show>
            </Show>
            <Show when=move ||matches!(placement(),Some(Placement::Spacer {..}))>
                <label>"Spacer"<input class="wf-spacer-bases" aria-label="Spacer sequence" spellcheck="false" prop:value=move ||spacer_bases.get()
                    on:focus=move |_|spacer_focused.set(true)
                    on:beforeinput=move |event|remember_spacer_caret(&event_target::<web_sys::HtmlInputElement>(&event),spacer_caret)
                    on:input=move |event|update_spacer_input(&event_target::<web_sys::HtmlInputElement>(&event),spacer_bases,spacer_caret,handle)
                    on:change=spacer
                    on:blur=move |_|{spacer_focused.set(false);spacer_bases.set(match placement(){Some(Placement::Spacer {bases})=>bases,_=>String::new()});}/></label>
            </Show>
            <Show when=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().and_then(|builder|builder.method.as_ref()).is_none_or(|method|method.preparations().is_some())>
            <button class="text-tool" aria-label="Move component earlier" disabled=index==0 on:click=move |_|shift(-1)>"↑"</button>
            <button class="text-tool" aria-label="Move component later" disabled=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().is_none_or(|i|index+1>=i.arrangement.len()) on:click=move |_|shift(1)>"↓"</button>
            </Show>
            <button class="icon-button wf-remove" title="Remove component" aria-label="Remove component" on:click=remove><TrashIcon/></button>
            <For each=move ||match placement(){Some(Placement::Component {component,..})=>vec![component],_=>vec![]}
                key=|id|id.clone() children=move |id| {
                    let picked=StoredValue::new(id.clone());
                    view! {
                        <Show when=move ||handle.with(|workflow|workflow.builder.clone()).as_ref().and_then(|builder|builder.method.as_ref()).is_some_and(|method|method.preparations().is_some())>
                            <super::ligation_view::PartPreparation handle id=id.clone()/>
                        </Show>
                        <button class="text-tool wf-inspect" on:click=move |_|handle.focus(Focus::Component(picked.get_value()))>"Details"</button>
                    }
                }/>
            <For each=move ||match placement() {Some(Placement::Component {component,reverse})=>vec![(component,reverse)],_=>vec![]}
                key=|(id,reverse)|(id.clone(),*reverse)
                children=move |(id,reverse)| {
                    let picked=StoredValue::new(id.clone());
                    view! {<div class="wf-component-map" on:click=move |_|handle.focus(Focus::Component(picked.get_value()))>
                        <super::enzyme_view::ComponentMap handle id reverse scale_length/>
                    </div>}
                }/>
        </li>
    }
}

#[component]
pub(super) fn TrashIcon() -> impl IntoView {
    view! {<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M3 6h18M9 6V3h6v3M5 6l1 15h12l1-15M10 10v7M14 10v7"/></svg>}
}

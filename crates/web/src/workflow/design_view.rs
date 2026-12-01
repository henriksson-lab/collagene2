use super::{
    linear_map::{LinearMap, MapView},
    model::{BuilderMethod, Placement},
    view::Handle,
};
use leptos::prelude::*;

#[component]
pub fn DesignView(handle: Handle) -> impl IntoView {
    let change_topology = move |event| {
        let circular = event_target_checked(&event);
        handle.builder_apply(|w| {
            w.builder.as_mut().ok_or("No builder")?.circular = circular;
            Ok(())
        });
    };
    view! {
        <Show when=move || !handle.data().available_components().is_empty()>
            <section class="wf-components">
                <h2>"Collected components"</h2>
                <For
                    each={move || handle.data().available_components().into_iter().map(|c|c.id.clone()).collect::<Vec<_>>()}
                    key=|id|id.clone()
                    children=move |id|view! {<ComponentCard handle id/>}
                />
            </section>
        </Show>
        <section class="wf-builder">
            <h2>"Workflow builder"</h2>
            <Show when=move || handle.data().builder_enabled()>
                <div class="wf-controls">
                    <label>
                        <input type="checkbox"
                            prop:checked=move || handle.data().builder.as_ref().is_some_and(|i| i.circular)
                            on:change=change_topology
                        />
                        "Circular product"
                    </label>

                    <SpacerInput handle/>
                </div>
                <ol class="wf-arrangement">
                    <For
                        each=move || 0..handle.data().builder.as_ref().map(|i| i.arrangement.len()).unwrap_or(0)
                        key=|i| *i
                        children=move |index| view! { <PlacementRow handle index/> }
                    />
                </ol>
                {move || LinearMap::combined(&handle.data()).map(|map|view! {
                    <div class="wf-map-summary"><strong>"Result"</strong><MapView map label="Combined construct".into()/></div>
                })}
                <div class="wf-controls">
                    <Show when=move ||handle.data().builder.as_ref().is_some_and(|b|b.method.is_none())>
                        <button class="button primary" on:click=move |_|handle.generate()>"Build with PCR + HiFi"</button>
                    </Show>
                    <Show when=move ||handle.data().builder.as_ref().is_some_and(|b|matches!(b.method,Some(BuilderMethod::PcrHifi)))><span>"PCR + HiFi"</span></Show>
                </div>
            </Show>
        </section>
    }
}

#[component]
fn ComponentCard(handle: Handle, id: String) -> impl IntoView {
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
                prop:value=move || handle.data().component(&id.get_value()).map(|c| c.label.clone()).unwrap_or_default()
                on:change=rename
            />
            <span>{move || handle.data().component(&id.get_value())
                .map(|c| format!("{} bp · source {}–{}", c.end-c.start, c.start+1, c.end))
                .unwrap_or_default()}</span>
            <label>
                <input type="checkbox"
                    prop:checked=move || handle.data().component(&id.get_value()).is_ok_and(|c| c.reverse)
                    on:change=reverse
                />
                "Reverse"
            </label>
            <button class="button secondary" disabled=move || !handle.data().builder_enabled() on:click=arrange>
                "Add to construct"
            </button>
            <button class="icon-button wf-remove" title="Remove component" aria-label="Remove component" on:click=move |_| handle.builder_apply(|w| w.remove_component(&id.get_value()))><TrashIcon/></button>
            {move || {let w=handle.data();w.component(&id.get_value()).ok().and_then(|c|LinearMap::component(&w,&c.id,c.reverse)).map(|map|view! {<MapView map label="Component".into()/>})}}
        </article>
    }
}

#[component]
fn SpacerInput(handle: Handle) -> impl IntoView {
    let show = RwSignal::new(false);
    let bases = RwSignal::new(String::new());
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
                <input aria-label="New spacer sequence" placeholder="Spacer DNA" maxlength="1000" prop:value=move ||bases.get() on:input=move |e|bases.set(event_target_value(&e))/>
                <button class="button secondary" on:click=add>"Add spacer"</button>
                <button class="text-tool" on:click=move |_|show.set(false)>"Cancel"</button>
            </div>
        </Show>
    }
}
#[component]
fn PlacementRow(handle: Handle, index: usize) -> impl IntoView {
    let placement = move || {
        handle
            .data()
            .builder
            .as_ref()
            .and_then(|i| i.arrangement.get(index))
            .cloned()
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
    let spacer = move |event| {
        let value = collagene_model::Sequence::dna(&event_target_value(&event));
        handle.builder_apply(|w| {
            let value = value.map_err(|e| e.to_string())?;
            if value.is_empty() || value.len() > 1000 {
                return Err("Enter 1–1,000 spacer bases.".into());
            }
            if let Some(Placement::Spacer { bases }) = w
                .builder
                .as_mut()
                .and_then(|i| i.arrangement.get_mut(index))
            {
                *bases = value.as_str().into();
            }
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
        <li>
            <Show when=move ||matches!(placement(),Some(Placement::Component {..}))>
                <strong>{move || {
                    let w=handle.data();
                    match placement(){Some(Placement::Component {component,..})=>w.component(&component).map(|c|c.label.clone()).unwrap_or_default(),_=>String::new()}
                }}</strong>
                <label><input type="checkbox" prop:checked=move ||matches!(placement(),Some(Placement::Component {reverse:true,..})) on:change=reverse/>"Reverse"</label>
            </Show>
            <Show when=move ||matches!(placement(),Some(Placement::Spacer {..}))>
                <label>"Spacer"<input class="wf-spacer-bases" aria-label="Spacer sequence" maxlength="1000" prop:value=move ||match placement(){Some(Placement::Spacer {bases})=>bases,_=>String::new()} on:change=spacer/></label>
            </Show>
            <button class="text-tool" aria-label="Move component earlier" disabled=index==0 on:click=move |_|shift(-1)>"↑"</button>
            <button class="text-tool" aria-label="Move component later" disabled=move ||handle.data().builder.as_ref().is_none_or(|i|index+1>=i.arrangement.len()) on:click=move |_|shift(1)>"↓"</button>
            <button class="icon-button wf-remove" title="Remove component" aria-label="Remove component" on:click=remove><TrashIcon/></button>
            {move || match placement() {Some(Placement::Component {component,reverse})=>LinearMap::component(&handle.data(),&component,reverse).map(|map|view! {<MapView map label="Placed component".into()/>}),_=>None}}
        </li>
    }
}

#[component]
pub(super) fn TrashIcon() -> impl IntoView {
    view! {<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M3 6h18M9 6V3h6v3M5 6l1 15h12l1-15M10 10v7M14 10v7"/></svg>}
}

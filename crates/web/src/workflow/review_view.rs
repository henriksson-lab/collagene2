//! Product preview and the primary completion actions for a cloning workflow.
use super::{
    linear_map::{LinearMap, MapView},
    readiness::{Destination, Readiness},
    view::{CreatedProduct, Handle},
};
use collagene_core::planning::workflow::Workflow;
use leptos::prelude::*;

#[component]
pub(super) fn ReviewView(
    handle: Handle,
    on_product: Callback<(Workflow, bool)>,
    allow_incomplete: RwSignal<bool>,
) -> impl IntoView {
    let readiness = Memo::new(move |_| {
        handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| {
                    Readiness::current(
                        &entry.data,
                        entry.running,
                        &entry.error,
                        entry.assessment.as_ref(),
                    )
                })
                .unwrap_or(Readiness {
                    message: "Workflow unavailable.".into(),
                    action: "Components",
                    destination: Destination::Components,
                    ready: false,
                    unresolved: false,
                })
        })
    });
    let product = Memo::new(move |_| {
        handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .and_then(|entry| entry.assessment.as_ref())
                .and_then(|assessment| assessment.product.clone())
        })
    });
    let created = Memo::new(move |_| {
        handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .and_then(|entry| {
                    entry
                        .created
                        .as_ref()
                        .filter(|created| {
                            entry.data.fingerprint().ok().as_deref()
                                == Some(created.workflow_fingerprint.as_str())
                        })
                        .cloned()
                })
        })
    });
    let create = move |_| on_product.run((handle.data(), allow_incomplete.get_untracked()));
    let open = move |created: CreatedProduct| {
        handle
            .controller
            .tabs
            .update(|tabs| tabs.open(&created.event.document_id))
    };
    view! {
        <section class="wf-review">
            <div class="wf-product-card">
                <Show when=move ||!handle.data().builder_enabled()><div class="wf-product-preview">
                    {move ||product.get().map(|product|{
                        let description=format!("{} bp · {}",product.sequence.len(),if product.topology==collagene_model::Topology::Circular{"circular"}else{"linear"});
                        view!{
                            <strong>{product.name.clone()}</strong><span class="wf-product-size">{description}</span>
                            <MapView map=LinearMap::from_molecule(&product) label="Product preview".into()/>
                        }
                    })}
                    <Show when=move ||product.get().is_none()><div class="wf-product-empty">"Product preview"</div></Show>
                </div></Show>
                <div class="wf-product-actions">
                    {move ||created.get().map(|created|view!{
                        <strong class="wf-complete">"Product created"</strong>
                        <button class="button primary" on:click=move |_|open(created.clone())>"Open product"</button>
                        <button class="button secondary" on:click=move |_|handle.show_protocol(true)>"View protocol"</button>
                    })}
                    <Show when=move ||created.get().is_none()>
                        <Show when=move ||!readiness.get().ready&&!handle.data().plan.inputs.is_empty()>
                            <button class="text-tool" on:click=move |_|handle.scroll_to(readiness.get_untracked().destination.section())>{move ||readiness.get().message}</button>
                        </Show>
                        <Show when=move ||readiness.get().unresolved>
                            <label><input type="checkbox" prop:checked=move ||allow_incomplete.get() on:change=move |event|allow_incomplete.set(event_target_checked(&event))/>"Create with unresolved checks"</label>
                        </Show>
                        <button class="button primary wf-create-plasmid" on:click=create disabled=move ||!readiness.get().ready||handle.controller.workspace_busy()||readiness.get().unresolved&&!allow_incomplete.get()>
                            {move ||if handle.controller.workspace_busy(){"Creating product…"}else{"Create product"}}
                        </button>
                        <button class="text-tool" disabled=move ||handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id).is_none_or(|entry|entry.running||entry.data.plan.steps.is_empty()||entry.assessment.as_ref().is_none_or(|assessment|assessment.protocol_target.is_none()))) on:click=move |_|handle.show_protocol(true)>"View protocol"</button>
                        <Show when=move ||!handle.data().builder_enabled()&&!readiness.get().unresolved>
                            <details><summary>"Output options"</summary><label><input type="checkbox" prop:checked=move ||allow_incomplete.get() on:change=move |event|allow_incomplete.set(event_target_checked(&event))/>"Allow unresolved checks"</label></details>
                        </Show>
                    </Show>
                </div>
            </div>
            <Show when=move ||!handle.data().builder_enabled()&&product.get().is_some()>
                <details class="wf-calculated-product"><summary>"Sequence"</summary><pre class="wf-sequence">{move ||product.get().map(|product|product.sequence.as_str().to_owned()).unwrap_or_default()}</pre></details>
            </Show>
        </section>
    }
}

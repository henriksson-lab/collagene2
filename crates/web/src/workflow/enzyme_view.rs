//! Compact native enzyme shortlist and source-bound component map selection.
use super::{
    linear_map::{LinearMap, MapView},
    view::Handle,
};
use collagene_core::{
    planning::workflow::{
        enzyme_selection::{Report, Request as EnzymeRequest, Settings, Site},
        preparation::{ComponentPreparation, Preparation},
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(super) fn ComponentMap(
    handle: Handle,
    id: String,
    reverse: bool,
    #[prop(default=Signal::derive(||None))] scale_length: Signal<Option<usize>>,
) -> impl IntoView {
    let id = StoredValue::new(id);
    let report = RwSignal::new(None::<Report>);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let unique = RwSignal::new(false);
    let distance = RwSignal::new(100usize);
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let generation = RwSignal::new(0u64);
    let request = move || {
        EnzymeRequest::from_workflow(
            &handle.data(),
            &id.get_value(),
            reverse,
            Settings {
                unique_only: unique.get(),
                max_distance: distance.get(),
                ..Default::default()
            },
        )
    };
    let identity = Memo::new(move |_| {
        (
            crate::library::library_client::analysis_connection(),
            request().and_then(|r| r.fingerprint()),
        )
    });
    Effect::new(move |_| {
        let _ = identity.get();
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
        generation.update(|n| *n = n.wrapping_add(1));
        report.set(None);
        busy.set(false);
    });
    on_cleanup(move || {
        if let Some(alive) = task.get_value() {
            alive.store(false, Ordering::Relaxed);
        }
    });
    let inspect = move |_| {
        let source = match untrack(request) {
            Ok(r) => r,
            Err(e) => {
                error.set(e);
                return;
            }
        };
        let connection = untrack(crate::library::library_client::analysis_connection);
        if !connection.1 {
            error.set("Connecting…".into());
            return;
        }
        let fingerprint = match source.fingerprint() {
            Ok(f) => f,
            Err(e) => {
                error.set(e);
                return;
            }
        };
        if let Some(old) = task.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        let alive = Arc::new(AtomicBool::new(true));
        task.set_value(Some(alive.clone()));
        generation.update(|n| *n = n.wrapping_add(1));
        let ticket = generation.get_untracked();
        busy.set(true);
        error.set(String::new());
        spawn_local(async move {
            let response = crate::platform::analysis::analyze_cancellable(
                Request {
                    id: 0,
                    revision: fingerprint.clone(),
                    job: AnalysisJob::WorkflowEnzymes {
                        request: source.clone(),
                    },
                },
                alive.clone(),
            )
            .await;
            if !alive.load(Ordering::Relaxed)
                || generation.try_get_untracked() != Some(ticket)
                || untrack(crate::library::library_client::analysis_connection) != connection
                || untrack(request).and_then(|r| r.fingerprint()).ok().as_ref()
                    != Some(&fingerprint)
            {
                return;
            }
            busy.set(false);
            let result = response.and_then(|reply| match reply.result {
                AnalysisResult::WorkflowEnzymes(value) => {
                    value.validate_receipt_for(&source).map(|()| value)
                }
                AnalysisResult::Error(e) => Err(e),
                _ => Err("Unexpected enzyme response.".into()),
            });
            match result {
                Ok(value) => report.set(Some(value)),
                Err(e) => error.set(e),
            }
        });
    };
    let select = Callback::new(move |site: Site| {
        handle.builder_apply(|workflow| {
            let settings = workflow
                .builder
                .as_mut()
                .and_then(|b| b.method.as_mut())
                .and_then(|method| method.preparations_mut())
                .ok_or("Choose a cloning method with component preparation.")?;
            let component = id.get_value();
            let index = settings.iter().position(|row| row.component == component);
            if let Some(index) = index {
                if let Preparation::Digest {
                    enzymes,
                    fragment_index,
                    conditions,
                    ..
                } = &mut settings[index].preparation
                {
                    if !enzymes.contains(&site.enzyme_id) {
                        if enzymes.len() >= 64 {
                            return Err("Select at most 64 enzymes.".into());
                        }
                        enzymes.push(site.enzyme_id);
                        *fragment_index = 0;
                        *conditions = None;
                    }
                    return Ok(());
                }
            }
            let entry = ComponentPreparation {
                component,
                preparation: Preparation::Digest {
                    enzymes: vec![site.enzyme_id],
                    generation: None,
                    fragment_index: 0,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                },
            };
            if let Some(index) = index {
                settings[index] = entry;
            } else {
                settings.push(entry);
            }
            Ok(())
        });
    });
    view! {
        {move || {
            let workflow = handle.data();
            LinearMap::component(&workflow, &id.get_value(), reverse).map(|map| {
                let map = report.get().as_ref().map(|r|map.with_enzyme_sites(r));
                // Recreate the plain map when no native shortlist has been requested.
                let map = map.or_else(||LinearMap::component(&workflow,&id.get_value(),reverse)).unwrap();
                view! { <MapView map label=id.get_value() scale_length on_enzyme=select/> }
            })
        }}
        <Show when=move ||request().is_ok()>
        <details class="wf-enzyme-shortlist">
            <summary>"Restriction sites"</summary>
            <div class="wf-inline">
                <label><input type="checkbox" prop:checked=move||unique.get() on:change=move|event|unique.set(event_target_checked(&event))/>"Unique cutters"</label>
                <label>"Within "<input type="number" min="0" max="10000" prop:value=move||distance.get().to_string() on:change=move|event|{
                    if let Ok(value)=event_target_value(&event).parse::<usize>() { distance.set(value.min(10000)); }
                }/>" bp of ends"</label>
                <button class="text-tool" disabled=move||busy.get() on:click=inspect>{move||if busy.get(){"Finding…"}else{"Find enzymes"}}</button>
            </div>
            {move||report.get().map(|report|view!{
                {report.truncated.then(|| view!{<p>"Search limited. Reduce the distance or choose fewer enzymes."</p>})}
                <table><thead><tr><th>"Enzyme"</th><th>"5′ distance"</th><th>"3′ distance"</th><th>"Source cuts"</th></tr></thead>
                    <tbody>{report.sites.into_iter().map(|site| {
                        let picked=site.clone();
                        view!{<tr><td><button class="text-tool" on:click=move|_|select.run(picked.clone())>{site.enzyme.clone()}</button></td>
                            <td>{site.distance_5.map(|n|format!("{n:+}")).unwrap_or_else(||"—".into())}</td>
                            <td>{site.distance_3.map(|n|format!("{n:+}")).unwrap_or_else(||"—".into())}</td>
                            <td>{format!("{}{}",site.paired_breaks,if site.unique_count_complete{""}else{"+?"})}</td></tr>}
                    }).collect_view()}</tbody></table>
            })}
            <p class="error">{move||error.get()}</p>
        </details>
        </Show>
    }
}

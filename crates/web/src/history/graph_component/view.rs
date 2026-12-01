use super::model::{self, Capture, Draft};
use crate::{
    platform::analysis::NativeAnalysisSession,
    restriction::digest_product::{MaterialCreationSource, MaterialOpenRequest, MaterialOpener},
    sources::identity::SourceInfo,
};
use collagene_core::{
    cloning::topo::graph_history as graph,
    documents::workspace::Workspace,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use leptos::prelude::*;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(crate) fn GraphComponentPicker(
    source: Memo<Option<SourceInfo>>,
    epoch: RwSignal<u64>,
    get_workspace: Callback<(), Result<Workspace, String>>,
    locked: Memo<bool>,
) -> impl IntoView {
    let opener = expect_context::<MaterialOpener>();
    let draft = RwSignal::new(Draft::default());
    let records = RwSignal::new(Vec::<graph::Summary>::new());
    let inspection = RwSignal::new(None::<Arc<graph::Inspection>>);
    let pending = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let status = RwSignal::new(String::new());
    let graph_page = RwSignal::new(0usize);
    let page = RwSignal::new(0usize);
    let active = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(worker) = active.get_value() {
            worker.close();
        }
    });
    Effect::new(move |_| {
        let _ = (source.get(), epoch.get());
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(worker) = active.get_value() {
            worker.close();
        }
        active.set_value(None);
        pending.set(false);
        records.set(vec![]);
        inspection.set(None);
        draft.update(|draft| {
            draft.graph = None;
            draft.component = None;
            draft.anchor = None;
        });
    });
    let load_alive = alive.clone();
    let load = Callback::new(move |()| {
        if locked.get_untracked() || opener.locked.get_untracked() || pending.get_untracked() {
            return;
        }
        generation.update(|value| *value = value.wrapping_add(1));
        let capture = Capture {
            source: source.get_untracked(),
            epoch: epoch.get_untracked(),
            generation: generation.get_untracked(),
            draft: draft.get_untracked(),
        };
        let prepared = (|| -> Result<_, String> {
            let frame = get_workspace.run(())?;
            let revision = graph::list_revision(&frame).map_err(|error| error.to_string())?;
            let worker = Rc::new(NativeAnalysisSession::new()?);
            Ok((frame, revision, worker))
        })();
        let (frame, revision, worker) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        pending.set(true);
        active.set_value(Some(worker.clone()));
        let alive = load_alive.clone();
        spawn_local(async move {
            let result = async {
                let response = worker
                    .ask(Request {
                        id: capture.generation,
                        revision: revision.clone(),
                        job: AnalysisJob::ListTopoGraphs { workspace: frame },
                    })
                    .await?;
                if response.id != capture.generation || response.revision != revision {
                    return Err("Saved graph list response changed.".into());
                }
                let result = match response.result {
                    AnalysisResult::TopoGraphsListed(value) => value,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected saved graph list response.".into()),
                };
                result
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                Ok::<_, String>(result)
            }
            .await;
            worker.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != capture.generation {
                return;
            }
            pending.set(false);
            active.set_value(None);
            if let Err(error) = capture.current(
                &source.get_untracked(),
                epoch.get_untracked(),
                generation.get_untracked(),
                &draft.get_untracked(),
            ) {
                status.set(error);
                return;
            }
            if opener.locked.get_untracked() {
                status.set("The workspace is busy; inspect again when it is ready.".into());
                return;
            }
            match result {
                Ok(result) => {
                    records.set(result.entries);
                    status.set("Choose a saved graph, then inspect its components.".into());
                }
                Err(error) => status.set(error),
            }
        });
    });
    let inspect_alive = alive.clone();
    let inspect = Callback::new(move |()| {
        if locked.get_untracked() || opener.locked.get_untracked() || pending.get_untracked() {
            return;
        }
        let Some(selected) = draft.get_untracked().graph else {
            status.set("Choose a saved graph first.".into());
            return;
        };
        generation.update(|value| *value = value.wrapping_add(1));
        let capture = Capture {
            source: source.get_untracked(),
            epoch: epoch.get_untracked(),
            generation: generation.get_untracked(),
            draft: draft.get_untracked(),
        };
        let prepared = (|| -> Result<_, String> {
            let frame = get_workspace.run(())?;
            let revision =
                graph::inspect_revision(&frame, &selected).map_err(|error| error.to_string())?;
            let worker = Rc::new(NativeAnalysisSession::new()?);
            Ok((frame, revision, worker))
        })();
        let (frame, revision, worker) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        pending.set(true);
        active.set_value(Some(worker.clone()));
        let alive = inspect_alive.clone();
        spawn_local(async move {
            let result = async {
                let response = worker
                    .ask(Request {
                        id: capture.generation,
                        revision: revision.clone(),
                        job: AnalysisJob::InspectTopoGraph {
                            workspace: frame,
                            selection: selected.clone(),
                        },
                    })
                    .await?;
                if response.id != capture.generation || response.revision != revision {
                    return Err("Saved graph inspection response changed.".into());
                }
                let result = match response.result {
                    AnalysisResult::TopoGraphInspected(value) => value,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => return Err("Unexpected saved graph inspection response.".into()),
                };
                result
                    .validate_binding(&revision)
                    .map_err(|error| error.to_string())?;
                if result.selection != selected {
                    return Err("Inspected graph differs from the selected handle.".into());
                }
                Ok::<_, String>(result)
            }
            .await;
            worker.close();
            if !alive.load(Ordering::Relaxed) || generation.get_untracked() != capture.generation {
                return;
            }
            pending.set(false);
            active.set_value(None);
            if let Err(error) = capture.current(
                &source.get_untracked(),
                epoch.get_untracked(),
                generation.get_untracked(),
                &draft.get_untracked(),
            ) {
                status.set(error);
                return;
            }
            if opener.locked.get_untracked() {
                status.set("The workspace is busy; inspect again when it is ready.".into());
                return;
            }
            match result {
                Ok(result) => {
                    inspection.set(Some(Arc::new(result)));
                    status.set(
                        "Choose a component and a source interval for its orientation and origin."
                            .into(),
                    );
                }
                Err(error) => status.set(error),
            }
        });
    });
    let open_alive = alive.clone();
    let open = Callback::new(move |()| {
        if locked.get_untracked() || opener.locked.get_untracked() || pending.get_untracked() {
            return;
        }
        let result = (|| -> Result<(), String> {
            let report = inspection.get_untracked().ok_or("Inspect a graph first.")?;
            let current = draft.get_untracked();
            let choice = current.choice(&report)?;
            let capture = Capture {
                source: source.get_untracked(),
                epoch: epoch.get_untracked(),
                generation: generation.get_untracked(),
                draft: current,
            };
            let alive = open_alive.clone();
            let guard = Callback::new(move |()| {
                if !alive.load(Ordering::Relaxed) {
                    return Err("The graph component source panel was closed.".into());
                }
                capture.current(
                    &source.get_untracked(),
                    epoch.get_untracked(),
                    generation.get_untracked(),
                    &draft.get_untracked(),
                )
            });
            opener.open.run(MaterialOpenRequest {
                source: MaterialCreationSource::TopoGraphComponent {
                    graph: choice.graph,
                    selection: choice.selection,
                    options: choice.options,
                    name: choice.name,
                },
                epoch: epoch.get_untracked(),
                guard,
            })
        })();
        if let Err(error) = result {
            status.set(error);
        }
    });
    let selected_component = Memo::new(move |_| draft.with(|draft| draft.component));
    let anchor_choices = Memo::new(move |_| {
        let report = inspection.get()?;
        let component = selected_component.get()?;
        model::anchors(&report, component).ok()
    });
    let disabled = Memo::new(move |_| locked.get() || opener.locked.get() || pending.get());
    view! {
        <details class="assembly-fragment-options">
            <summary>"Create a source from a saved reaction graph"</summary>
            <p class="helper">
                "Choose a component explicitly. Fresh reconstruction preserves its ends and nicks; unsupported contours remain unavailable. Selection does not isolate it from the other components."
            </p>
            <button class="text-tool"
                disabled=move || { disabled.get() }
                on:click=move |_| load.run(())>
                "Load saved graphs"
            </button>
            <label>
                "Saved graph"
                <select
                    disabled=move || { disabled.get() }
                    prop:value=move || {
                        draft.with(|draft| {
                            draft.graph.as_ref()
                                .map(|graph| graph.record_hash.clone())
                                .unwrap_or_default()
                        })
                    }
                    on:change=move |event| {
                        let value = event_target_value(&event);
                        let selected = records.with_untracked(|records| {
                            records.iter()
                                .find(|record| record.selection.record_hash == value)
                                .map(|record| record.selection.clone())
                        });
                        draft.update(|draft| {
                            draft.graph = selected;
                            draft.component = None;
                            draft.anchor = None;
                        });
                        inspection.set(None);
                    }>
                    <option value="">"Choose a saved graph"</option>
                    {move || {
                        records.get().into_iter()
                            .skip(graph_page.get() * 100)
                            .take(100)
                            .map(|record| {
                                let label = format!(
                                    "{} · {} components · {}…",
                                    record.name,
                                    record.components,
                                    record.selection.record_hash.chars().take(10).collect::<String>(),
                                );
                                view! {
                                    <option value=record.selection.record_hash.clone()
                                        title=record.selection.record_hash.clone()>
                                        {label}
                                    </option>
                                }
                            }).collect_view()
                    }}
                </select>
            </label>
            <Show when=move || { records.with(Vec::len) > 100 }>
                <div class="button-row">
                    <button class="text-tool"
                        disabled=move || { disabled.get() || graph_page.get() == 0 }
                        on:click=move |_| {
                            graph_page.update(|page| *page = page.saturating_sub(1));
                            draft.update(|draft| {
                                draft.graph = None;
                                draft.component = None;
                                draft.anchor = None;
                            });
                            inspection.set(None);
                        }>
                        "Previous graphs"
                    </button>
                    <button class="text-tool"
                        disabled=move || {
                            disabled.get()
                                || (graph_page.get() + 1) * 100 >= records.with(Vec::len)
                        }
                        on:click=move |_| {
                            graph_page.update(|page| *page += 1);
                            draft.update(|draft| {
                                draft.graph = None;
                                draft.component = None;
                                draft.anchor = None;
                            });
                            inspection.set(None);
                        }>
                        "More graphs"
                    </button>
                </div>
            </Show>
            <button class="text-tool"
                disabled=move || {
                    disabled.get() || draft.with(|draft| draft.graph.is_none())
                }
                on:click=move |_| inspect.run(())>
                "Inspect components"
            </button>
            <Show when=move || { inspection.with(Option::is_some) }>
                <label>
                    "Component"
                    <select
                        disabled=move || { disabled.get() }
                        prop:value=move || {
                            draft.with(|draft| {
                                draft.component.map(|index| index.to_string()).unwrap_or_default()
                            })
                        }
                        on:change=move |event| {
                            let value = event_target_value(&event).parse::<usize>().ok();
                            draft.update(|draft| {
                                draft.component = value;
                                draft.anchor = None;
                                draft.offset = "0".into();
                            });
                            page.set(0);
                        }>
                        <option value="">"Choose a component"</option>
                        {move || {
                            inspection.get().map(|report| {
                                report.report.physical.product.components.iter().enumerate()
                                    .map(|(index, component)| {
                                        let label = format!(
                                            "Component {} · {} strands · {} paired calls · {} unpaired calls",
                                            index + 1,
                                            component.chains.len(),
                                            component.paired_nucleotides,
                                            component.unpaired_nucleotides,
                                        );
                                        view! { <option value=index.to_string()>{label}</option> }
                                    }).collect_view()
                            })
                        }}
                    </select>
                </label>
                <label>
                    "Source interval (orientation)"
                    <select
                        disabled=move || { disabled.get() }
                        prop:value=move || {
                            draft.with(|draft| {
                                draft.anchor.map(|index| index.to_string()).unwrap_or_default()
                            })
                        }
                        on:change=move |event| {
                            draft.update(|draft| {
                                draft.anchor = event_target_value(&event).parse::<usize>().ok();
                                draft.offset = "0".into();
                            });
                        }>
                        <option value="">"Choose a retained source interval"</option>
                        {move || {
                            anchor_choices.get().map(|anchors| {
                                anchors.into_iter().enumerate()
                                    .skip(page.get() * 100)
                                    .take(100)
                                    .map(|(index, anchor)| view! {
                                        <option value=index.to_string()>{anchor.label}</option>
                                    }).collect_view()
                            })
                        }}
                    </select>
                </label>
                <Show when=move || {
                    anchor_choices.with(|choices| {
                        choices.as_ref().is_some_and(|choices| choices.len() > 100)
                    })
                }>
                    <div class="button-row">
                        <button class="text-tool"
                            disabled=move || { disabled.get() || page.get() == 0 }
                            on:click=move |_| page.update(|page| *page = page.saturating_sub(1))>
                            "Previous intervals"
                        </button>
                        <button class="text-tool"
                            disabled=move || {
                                disabled.get() || anchor_choices.with(|choices| {
                                    choices.as_ref().is_none_or(|choices| {
                                        (page.get() + 1) * 100 >= choices.len()
                                    })
                                })
                            }
                            on:click=move |_| page.update(|page| *page += 1)>
                            "More intervals"
                        </button>
                    </div>
                </Show>
                <label>
                    "Offset from interval start (0 based)"
                    <input maxlength="16"
                        disabled=move || { disabled.get() }
                        prop:value=move || { draft.with(|draft| draft.offset.clone()) }
                        on:input=move |event| {
                            let value = event_target_value(&event);
                            if value.len() <= 16 {
                                draft.update(|draft| draft.offset = value);
                            }
                        }/>
                </label>
                <label>
                    "New source name"
                    <input maxlength="256"
                        disabled=move || { disabled.get() }
                        prop:value=move || { draft.with(|draft| draft.name.clone()) }
                        on:input=move |event| {
                            let value = event_target_value(&event);
                            if value.len() <= 256 {
                                draft.update(|draft| draft.name = value);
                            }
                        }/>
                </label>
                <details>
                    <summary>"Contour requirements"</summary>
                    <label>
                        <input type="checkbox"
                            disabled=move || { disabled.get() }
                            prop:checked=move || {
                                draft.with(|draft| draft.options.require_all_requested_steps_applied)
                            }
                            on:change=move |event| {
                                draft.update(|draft| {
                                    draft.options.require_all_requested_steps_applied = event_target_checked(&event);
                                });
                            }/>
                        "Require all declared processing steps to have applied"
                    </label>
                    <label>
                        <input type="checkbox"
                            disabled=move || { disabled.get() }
                            prop:checked=move || {
                                draft.with(|draft| draft.options.require_known_terminal_chemistry)
                            }
                            on:change=move |event| {
                                draft.update(|draft| {
                                    draft.options.require_known_terminal_chemistry = event_target_checked(&event);
                                });
                            }/>
                        "Require known terminal chemistry"
                    </label>
                    <p class="helper">
                        "The graph, source events and all other components stay in the saved recipe. Unknown internal modifications stay unknown. No repair, cleanup, linearization or target agreement is added. The graph and source models must fit the existing 8 MiB saved-source record limit."
                    </p>
                </details>
                <button class="button secondary"
                    disabled=move || { disabled.get() }
                    on:click=move |_| open.run(())>
                    "Review and save this source"
                </button>
                <p class="helper">
                    "After saving, choose the new source and its saved-material origin in the normal source controls. Existing preparations and the independent target are not replaced."
                </p>
            </Show>
            <p class="helper" role="status" aria-live="polite">{move || status.get()}</p>
        </details>
    }
}

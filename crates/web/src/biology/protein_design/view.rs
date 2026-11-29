use super::model::{self, Draft, Row, Variant};
use crate::{io::download::ExportArtifact, platform::worker::CachedWorker};
use collagene_core::{
    documents::workspace::Workspace,
    material::lineage::{self, EventBinding},
    protein::design as native,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::codon_design::hosts,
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
pub(crate) fn ProteinDesignPanel(
    get_workspace: Callback<(), Result<Workspace, String>>,
    on_restore: Callback<Workspace>,
    active: Memo<EventBinding>,
    selection: Memo<Option<(usize, usize)>>,
    workspace_identity: Memo<model::WorkspaceIdentity>,
    epoch: RwSignal<u64>,
    locked: RwSignal<bool>,
) -> impl IntoView {
    let captured = (|| -> Result<_, String> {
        if locked.get_untracked() {
            return Err("Wait for workspace restoration.".into());
        }
        let workspace = get_workspace.run(())?;
        let choices = model::choices(&workspace)?;
        let draft = Draft::new(&choices, &active.get_untracked(), selection.get_untracked())?;
        let fingerprint = lineage::workspace_fingerprint(&workspace).map_err(|e| e.to_string())?;
        Ok((Arc::new(workspace), choices, draft, fingerprint))
    })();
    let (workspace, choices, initial, fingerprint) = match captured {
        Ok(value) => value,
        Err(error) => return view! {<p role="alert">{error}</p>}.into_any(),
    };
    let workspace = StoredValue::new(workspace);
    let choices = StoredValue::new(choices);
    let catalogue = StoredValue::new(hosts::catalogue().unwrap_or_default());
    let fingerprint = StoredValue::new(fingerprint);
    let initial_identity = StoredValue::new(workspace_identity.get_untracked());
    let initial_epoch = epoch.get_untracked();
    let draft = RwSignal::new(initial);
    let next_row = RwSignal::new(2usize);
    let next_variant = RwSignal::new(2usize);
    let report = RwSignal::new(None::<Arc<native::Report>>);
    let busy = RwSignal::new(false);
    let message = RwSignal::new(String::new());
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<CachedWorker>>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(w) = worker.get_value() {
            w.close();
        }
    });
    let stale = Memo::new(move |_| {
        locked.get()
            || epoch.get() != initial_epoch
            || workspace_identity.get() != initial_identity.get_value()
    });
    Effect::new(move || {
        draft.with(|_| ());
        stale.get();
        generation.update(|n| *n = n.wrapping_add(1));
        report.set(None);
        busy.set(false);
        if let Some(w) = worker.get_value() {
            w.close();
        }
        worker.set_value(None);
    });
    let guard = Callback::new(move |()| -> Result<(), String> {
        if stale.get_untracked() {
            return Err("The workspace changed. Close and reopen this section to recapture exact source events.".into());
        }
        let current = get_workspace.run(())?;
        if lineage::workspace_fingerprint(&current).map_err(|e| e.to_string())?
            != fingerprint.get_value()
        {
            return Err("The workspace changed; this result is no longer current.".into());
        }
        Ok(())
    });
    let compile_alive = alive.clone();
    let compile = move |_| {
        if busy.get_untracked() {
            return;
        }
        let captured = (|| -> Result<_, String> {
            guard.run(())?;
            let request = draft.with_untracked(|d| {
                choices.with_value(|c| catalogue.with_value(|h| d.request(c, h)))
            })?;
            let context = workspace
                .with_value(|w| native::revision(w, &request))
                .map_err(|e| e.to_string())?;
            let w = Rc::new(CachedWorker::new()?);
            let frame = workspace.with_value(|w| w.as_ref().clone());
            Ok((request, context, w, frame))
        })();
        let (request, context, w, frame) = match captured {
            Ok(v) => v,
            Err(e) => {
                message.set(e);
                return;
            }
        };
        busy.set(true);
        report.set(None);
        if let Some(previous) = worker.get_value() {
            previous.close();
        }
        worker.set_value(Some(w.clone()));
        let nonce = generation.get_untracked();
        let live = compile_alive.clone();
        message
            .set("Compiling declared protein and independently checking coding candidates…".into());
        spawn_local(async move {
            let result = w
                .ask(Request {
                    id: 1,
                    revision: context.clone(),
                    job: AnalysisJob::CompileProteinDesign {
                        workspace: frame,
                        request,
                    },
                })
                .await;
            w.close();
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            busy.set(false);
            let result = (|| -> Result<_, String> {
                guard.run(())?;
                let response = result?;
                let value = match response.result {
                    AnalysisResult::ProteinDesign(value) => value,
                    AnalysisResult::Error(error) => return Err(error),
                    _ => {
                        return Err(
                            "Protein design worker did not return a source-bound result.".into(),
                        );
                    }
                };
                value
                    .validate_binding(&context)
                    .map_err(|e| e.to_string())?;
                workspace
                    .with_value(|w| value.validate_request(w, &value.request))
                    .map_err(|e| e.to_string())?;
                Ok(value)
            })();
            match result {
                Ok(value) => {
                    report.set(Some(Arc::new(value)));
                    message.set("Declared sequence intent ready for review; no physical assembly or expression is asserted.".into());
                }
                Err(e) => message.set(e),
            }
        });
    };
    let open = Callback::new(move |selection: native::OutputSelection| {
        let result = (|| -> Result<(), String> {
            guard.run(())?;
            let report = report
                .get_untracked()
                .ok_or("Compile the current design first.")?;
            let frame = workspace
                .with_value(|w| report.open_reference(w, &selection))
                .map_err(|e| e.to_string())?;
            guard.run(())?;
            on_restore.run(frame);
            Ok(())
        })();
        if let Err(error) = result {
            message.set(error);
        }
    });
    let export_alive = alive.clone();
    let export = Callback::new(move |format: native::ExportFormat| {
        if busy.get_untracked() {
            return;
        }
        let captured = (|| -> Result<_, String> {
            guard.run(())?;
            let report = report
                .get_untracked()
                .ok_or("Compile the current design first.")?;
            let context = workspace
                .with_value(|w| native::export_revision(w, &report, &format))
                .map_err(|e| e.to_string())?;
            Ok((report, context, Rc::new(CachedWorker::new()?)))
        })();
        let (held, context, w) = match captured {
            Ok(v) => v,
            Err(e) => {
                message.set(e);
                return;
            }
        };
        busy.set(true);
        if let Some(previous) = worker.get_value() {
            previous.close();
        }
        worker.set_value(Some(w.clone()));
        let nonce = generation.get_untracked();
        let live = export_alive.clone();
        spawn_local(async move {
            let result = w
                .ask(Request {
                    id: 2,
                    revision: context.clone(),
                    job: AnalysisJob::ExportProteinDesign {
                        workspace: workspace.with_value(|w| w.as_ref().clone()),
                        report: held.as_ref().clone(),
                        format,
                    },
                })
                .await;
            w.close();
            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce {
                return;
            }
            let result = (|| -> Result<_, String> {
                guard.run(())?;
                let response = result?;
                let AnalysisResult::ProteinDesignExport(value) = response.result else {
                    return Err("Unexpected protein export response.".into());
                };
                value
                    .validate_binding(&context)
                    .map_err(|e| e.to_string())?;
                ExportArtifact::prepare(&value.filename, &value.mime, value.text.as_bytes())
            })();
            let result = match result {
                Ok(artifact) => {
                    artifact
                        .save(move || {
                            if !live.load(Ordering::Relaxed) || generation.get_untracked() != nonce
                            {
                                return Err("The design changed before export.".into());
                            }
                            guard.run(())
                        })
                        .await
                }
                Err(e) => Err(e),
            };
            if !alive_signal(&generation, nonce) {
                return;
            }
            busy.set(false);
            message.set(match result {
                Ok(()) => "Protein-design export saved.".into(),
                Err(e) => e,
            });
        });
    });
    view! {
        <section class="protein-design">
            <p class="helper">"Select explicit amino-acid intervals and linkers. This declares protein sequence intent; it does not construct physical material or predict expression."</p>
            <Show when=move||stale.get()><p role="alert">"Source workspace changed. Close and reopen this section."</p></Show>
            <fieldset disabled=move||busy.get()||stale.get()>
                <label>"Target name"<input maxlength="256" prop:value=move||draft.with(|d|d.name.clone()) on:input=move|e|draft.update(|d|d.name=event_target_value(&e))/></label>
                <table><thead><tr><th>"Protein source"</th><th>"First AA (1-based)"</th><th>"Last AA (inclusive)"</th><th>"Literal linker after interval"</th><th>"Order"</th></tr></thead>
                    <tbody>
                        <For
                            each=move || draft.get().rows
                            key=|row| row.id
                            children=move |row| view! {
                                <SourceRowEditor draft id=row.id choices/>
                            }
                        />
                    </tbody>
                </table>
                <button disabled=move||draft.with(|d|d.rows.len()>=64) on:click=move|_|{
                    if let Some(choice) = choices.get_value().first() {
                        let id = next_row.get_untracked();
                        next_row.set(id + 1);
                        draft.update(|draft| draft.rows.push(Row::new(id, choice)));
                    }
                }>"Add source interval"</button>
                <label><input type="checkbox" prop:checked=move||draft.with(|d|d.terminal_stop) on:change=move|e|draft.update(|d|d.terminal_stop=event_target_checked(&e))/>{"Append one declared terminal stop"}</label>
                <h4>"Coding variants"</h4>
                <p class="helper">"Preferences are caller choices or pinned observed host usage, not an expression model. Each variant uses the existing bounded codon search and independent translation/constraint checker. Beam128, work20 million, maximum homopolymer12; constraints can yield no candidate."</p>
                <For each=move||draft.get().variants key=|v|v.id children=move|variant|view!{<VariantEditor draft id=variant.id catalogue message/>}/>
                <button disabled=move || draft.with(|draft| draft.variants.len() >= 4) on:click=move |_| {
                    let id = next_variant.get_untracked();
                    next_variant.set(id + 1);
                    draft.update(|draft| draft.variants.push(Variant::new(id)));
                }>"Add coding variant"</button>
                <button class="button" on:click=compile>"Compile and check design"</button>
            </fieldset>
            <p role="status">{move||message.get()}</p>
            {move||report.get().map(|held| {
                let target=held.target.sequence.as_str().chars().take(600).collect::<String>();
                view! {
                    <h4>"Declared target protein"</h4><pre>{target}</pre>
                    <p class="helper">{format!("{} AA symbols · {} source occurrences/linkers · {} projected annotations. Full sequence and mapping are exported without preview truncation.",held.target.sequence.len(),held.segments.len(),held.target.features.len())}</p>
                    <button disabled=move||stale.get()||busy.get() on:click=move|_|open.run(native::OutputSelection::TargetProtein)>"Open declared protein reference"</button>
                    <button on:click=move|_|export.run(native::ExportFormat::TargetFasta)>"Save target FASTA"</button>
                    <button on:click=move|_|export.run(native::ExportFormat::ReportJson)>"Save complete JSON"</button>
                    <button on:click=move|_|export.run(native::ExportFormat::MappingTsv)>"Save source mapping"</button>
                    <button on:click=move|_|export.run(native::ExportFormat::Html)>"Save printable HTML"</button>
                    {held.variants.iter().map(|variant| {
                        let id = variant.id.clone();
                        let export_id = id.clone();
                        let available=variant.design.candidate.is_some();
                        view!{<article><h5>{variant.id.clone()}</h5><p>{format!("{:?} · search complete {} · preference optimum proved {} · independent checker {:?}",variant.design.status,variant.design.search_complete,variant.design.optimality_proven,variant.design.candidate_check.as_ref().and_then(|c|c.satisfies))}</p>
                            <button disabled=move||!available||busy.get()||stale.get() on:click=move|_|open.run(native::OutputSelection::CodingVariant{variant_id:id.clone()})>"Open coding reference"</button>
                            <button disabled=!available on:click=move|_|export.run(native::ExportFormat::CodingVariantFasta{variant_id:export_id.clone()})>"Save coding FASTA"</button></article>}
                    }).collect_view()}
                }
            })}
        </section>
    }.into_any()
}
fn alive_signal(generation: &RwSignal<u64>, nonce: u64) -> bool {
    generation.try_get_untracked() == Some(nonce)
}

#[component]
fn SourceRowEditor(
    draft: RwSignal<Draft>,
    id: usize,
    choices: StoredValue<Vec<model::Choice>>,
) -> impl IntoView {
    let row =
        Memo::new(move |_| draft.with(|draft| draft.rows.iter().find(|row| row.id == id).cloned()));
    view! {
        <tr>
            <td>
                <select
                    prop:value=move || row.get().map(|row| row.source).unwrap_or_default()
                    on:change=move |event| draft.update(|draft| {
                        if let Some(row) = draft.rows.iter_mut().find(|row| row.id == id) {
                            row.source = event_target_value(&event);
                        }
                    })
                >
                    {choices.get_value().into_iter().map(|choice| view! {
                        <option value=choice.id>
                            {format!("{} ({} AA)", choice.name, choice.length)}
                        </option>
                    }).collect_view()}
                </select>
            </td>
            <td>
                <input maxlength="20"
                    prop:value=move || row.get().map(|row| row.start).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(row) = draft.rows.iter_mut().find(|row| row.id == id) {
                            row.start = event_target_value(&event);
                        }
                    })
                />
            </td>
            <td>
                <input maxlength="20"
                    prop:value=move || row.get().map(|row| row.end).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(row) = draft.rows.iter_mut().find(|row| row.id == id) {
                            row.end = event_target_value(&event);
                        }
                    })
                />
            </td>
            <td>
                <input maxlength="10000"
                    prop:value=move || row.get().map(|row| row.linker).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(row) = draft.rows.iter_mut().find(|row| row.id == id) {
                            row.linker = event_target_value(&event);
                        }
                    })
                />
            </td>
            <td>
                <button on:click=move |_| draft.update(|draft| {
                    if let Some(index) = draft.rows.iter().position(|row| row.id == id) {
                        if index > 0 { draft.rows.swap(index, index - 1); }
                    }
                })>"↑"</button>
                <button on:click=move |_| draft.update(|draft| {
                    if let Some(index) = draft.rows.iter().position(|row| row.id == id) {
                        if index + 1 < draft.rows.len() { draft.rows.swap(index, index + 1); }
                    }
                })>"↓"</button>
                <button on:click=move |_| draft.update(|draft| {
                    draft.rows.retain(|row| row.id != id);
                })>"Remove"</button>
            </td>
        </tr>
    }
}

#[component]
fn VariantEditor(
    draft: RwSignal<Draft>,
    id: usize,
    catalogue: StoredValue<Vec<hosts::Summary>>,
    message: RwSignal<String>,
) -> impl IntoView {
    let variant = Memo::new(move |_| {
        draft.with(|draft| {
            draft
                .variants
                .iter()
                .find(|variant| variant.id == id)
                .cloned()
        })
    });
    view! {
        <article>
            <label>"Variant name"
                <input maxlength="128"
                    prop:value=move || variant.get().map(|variant| variant.name).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(variant) = draft.variants.iter_mut().find(|variant| variant.id == id) {
                            variant.name = event_target_value(&event);
                        }
                    })
                />
            </label>
            <label>"Active codon preferences"
                <select
                    prop:value=move || variant.get().map(|variant| variant.preferences.key()).unwrap_or_default()
                    on:change=move |event| {
                        let key = event_target_value(&event);
                        draft.update(|draft| {
                            if let Some(variant) = draft.variants.iter_mut().find(|variant| variant.id == id) {
                                match catalogue.with_value(|hosts| variant.preferences.select(&key, hosts)) {
                                    Ok(Some(code)) => variant.code = code.to_string(),
                                    Ok(None) => (),
                                    Err(error) => message.set(error),
                                }
                            }
                        });
                    }
                >
                    <option value="uniform">"Uniform caller preferences"</option>
                    <option value="custom">"Explicit caller weights"</option>
                    {catalogue.get_value().into_iter().map(|host| view! {
                        <option value=format!("host:{}", host.reference.id)>
                            {format!("Observed {} · {}", host.organism, host.assembly)}
                        </option>
                    }).collect_view()}
                </select>
            </label>
            <label>"Ordinary genetic code"
                <input maxlength="3"
                    disabled=move || variant.get().is_some_and(|variant| variant.preferences.is_host())
                    prop:value=move || variant.get().map(|variant| variant.code).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(variant) = draft.variants.iter_mut().find(|variant| variant.id == id) {
                            variant.code = event_target_value(&event);
                        }
                    })
                />
            </label>
            <Show when=move || variant.get().is_some_and(|variant| variant.preferences.key() == "custom")>
                <label>"Codon and nonnegative integer weight, one per line"
                    <textarea maxlength="4096"
                        prop:value=move || variant.get().map(|variant| variant.preferences.custom).unwrap_or_default()
                        on:input=move |event| draft.update(|draft| {
                            if let Some(variant) = draft.variants.iter_mut().find(|variant| variant.id == id) {
                                variant.preferences.edit(event_target_value(&event));
                            }
                        })
                    />
                </label>
            </Show>
            <label>"Forbidden DNA motifs (space-separated; checked across codon junctions)"
                <input maxlength="8192"
                    prop:value=move || variant.get().map(|variant| variant.forbidden).unwrap_or_default()
                    on:input=move |event| draft.update(|draft| {
                        if let Some(variant) = draft.variants.iter_mut().find(|variant| variant.id == id) {
                            variant.forbidden = event_target_value(&event);
                        }
                    })
                />
            </label>
            <button on:click=move |_| draft.update(|draft| {
                draft.variants.retain(|variant| variant.id != id);
            })>"Remove coding variant"</button>
        </article>
    }
}

#[component]
pub(crate) fn ProteinDesignSection(
    get_workspace: Callback<(), Result<Workspace, String>>,
    on_restore: Callback<Workspace>,
    active: Memo<EventBinding>,
    selection: Memo<Option<(usize, usize)>>,
    workspace_identity: Memo<model::WorkspaceIdentity>,
    epoch: RwSignal<u64>,
    locked: RwSignal<bool>,
) -> impl IntoView {
    let expanded = RwSignal::new(false);
    view! {
        <details on:toggle=move|event:web_sys::Event| {
            use wasm_bindgen::JsCast;
            expanded.set(event.target().and_then(|t|t.dyn_into::<web_sys::Element>().ok()).is_some_and(|e|e.has_attribute("open")));
        }>
            <summary>"Protein design and host coding variants"</summary>
            <Show when=move||expanded.get()>
                <ProteinDesignPanel get_workspace on_restore active selection workspace_identity epoch locked/>
            </Show>
        </details>
    }
}

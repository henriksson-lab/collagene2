use super::model::{Capture, Form};
use crate::{assembly::draft::model::Draft, platform::analysis::NativeAnalysisSession};
use collagene_core::{
    documents::workspace::Workspace,
    formats::sbol::NativeExport,
    protocol::{request::Request, schema::AnalysisResult},
};
use leptos::prelude::*;
use std::{
    collections::BTreeSet,
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;
#[derive(Clone)]
struct Review {
    capture: Capture,
    export: Arc<NativeExport>,
}
#[component]
pub fn NativeSbolExport(
    draft: crate::workspace::drafts::State<Draft>,
    epoch: RwSignal<u64>,
    snapshot: Callback<(), Result<Workspace, String>>,
    guard: Callback<(), Result<(), String>>,
    document_id: String,
    workspace_busy: RwSignal<bool>,
) -> impl IntoView {
    let current_document_label = document_id.clone();
    let namespace = RwSignal::new(format!(
        "https://example.org/collagene/{}/",
        blake3::hash(document_id.as_bytes()).to_hex()
    ));
    let scope = RwSignal::new(String::new());
    let statement = RwSignal::new(String::new());
    let selected = RwSignal::new(BTreeSet::<String>::new());
    let page = RwSignal::new(0usize);
    let issue_page = RwSignal::new(0usize);
    let acknowledged = RwSignal::new(false);
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let review = RwSignal::new(None::<Arc<Review>>);
    let generation = RwSignal::new(0u64);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let form = move || Form {
        namespace: namespace.get_untracked(),
        scope: scope.get_untracked(),
        rows: selected.get_untracked(),
        statement: statement.get_untracked(),
    };
    let invalidate = Callback::new(move |()| {
        generation.update(|n| *n = n.wrapping_add(1));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        busy.set(false);
        review.set(None);
        acknowledged.set(false);
        issue_page.set(0);
    });
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(w) = worker.get_value() {
            w.close();
        }
    });
    Effect::new(move |_| {
        let _ = (
            namespace.get(),
            scope.get(),
            selected.get(),
            statement.get(),
            epoch.get(),
            workspace_busy.get(),
        );
        let _ =
            draft.with(crate::assembly::library::assembly_batch_projection::declaration_revision);
        invalidate.run(());
    });
    let rows = Memo::new(move |_| {
        draft.with(|d| {
            d.alternatives
                .as_ref()
                .map(|l| {
                    l.rows
                        .iter()
                        .map(|r| (r.id.clone(), r.edits.name.clone()))
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default()
        })
    });
    let prepare = {
        let alive = alive.clone();
        move |_| {
            let result = (|| -> Result<_, String> {
                guard.run(())?;
                if busy.get_untracked() || workspace_busy.get_untracked() {
                    return Err("Wait for the current workspace action.".into());
                }
                let frame = snapshot.run(())?;
                let (capture, job) = draft.with_untracked(|d| {
                    Capture::new(d, frame, &document_id, form(), epoch.get_untracked())
                })?;
                let service = Rc::new(NativeAnalysisSession::new()?);
                Ok((Arc::new(capture), job, service))
            })();
            let (capture, job, service) = match result {
                Ok(v) => v,
                Err(e) => {
                    status.set(e);
                    return;
                }
            };
            invalidate.run(());
            let token = generation.get_untracked();
            worker.set_value(Some(service.clone()));
            busy.set(true);
            status.set("Preparing exact native source export…".into());
            let alive = alive.clone();
            spawn_local(async move {
                let result = service
                    .ask(Request {
                        id: 1,
                        revision: capture.context.clone(),
                        job,
                    })
                    .await;
                if !alive.load(Ordering::Relaxed) || generation.get_untracked() != token {
                    service.close();
                    return;
                }
                let accepted = (|| -> Result<Arc<Review>, String> {
                    guard.run(())?;
                    let frame = snapshot.run(())?;
                    draft.with_untracked(|d| {
                        capture.current(d, &frame, &form(), epoch.get_untracked())
                    })?;
                    let response = result?;
                    if response.revision != capture.context {
                        return Err("SBOL response belongs to another exact source context.".into());
                    }
                    let AnalysisResult::SbolNativeExport(export) = response.result else {
                        return Err("Unexpected SBOL export reply.".into());
                    };
                    export
                        .validate_receipt(&capture.context)
                        .map_err(|e| e.to_string())?;
                    Ok(Arc::new(Review {
                        capture: (*capture).clone(),
                        export: Arc::new(export),
                    }))
                })();
                match accepted {
                    Ok(value) => {
                        review.set(Some(value));
                        status.set("Review the documentary limitations retained in the artifact before downloading.".into());
                    }
                    Err(e) => status.set(e),
                }
                busy.set(false);
                worker.set_value(None);
                service.close();
            });
        }
    };
    let download = move |_| {
        let result = (|| -> Result<(), String> {
            let saved = review
                .get_untracked()
                .ok_or("Prepare the exact source export first.")?;
            if !acknowledged.get_untracked() {
                return Err("Acknowledge the listed documentary limitations first.".into());
            }
            let check = move || -> Result<(), String> {
                guard.run(())?;
                if workspace_busy.get_untracked()
                    || !review
                        .with_untracked(|v| v.as_ref().is_some_and(|v| Arc::ptr_eq(v, &saved)))
                {
                    return Err("This export review changed or closed.".into());
                }
                let frame = snapshot.run(())?;
                draft.with_untracked(|d| {
                    saved
                        .capture
                        .current(d, &frame, &form(), epoch.get_untracked())
                })?;
                Ok(())
            };
            let bytes = review
                .get_untracked()
                .ok_or("Export review closed.")?
                .export
                .clone();
            check()?;
            let artifact = crate::io::download::ExportArtifact::prepare(
                "design.sbol.jsonld",
                "application/ld+json",
                &bytes.bytes,
            )?;
            let completed = check.clone();
            artifact.complete_guarded(check, move |result| {
                if status.try_get_untracked().is_some() && completed().is_ok() {
                    status.set(match result {
                        Ok(()) => {
                            "Saved documentary SBOL export; native sources are unchanged.".into()
                        }
                        Err(e) => e,
                    });
                }
            });
            Ok(())
        })();
        if let Err(e) = result {
            status.set(e);
        }
    };
    view! {
        <details>
            <summary>"Export native source library / declared Implementation"</summary>
            <p class="helper">
                "Source-choice designs and explicit physical-material declarations are documentary. No assembly result, experiment, success or fabrication is certified. Limitations remain inside the downloaded graph."
            </p>
            <label>
                "Export data"
                <select prop:value=move || scope.get()
                    on:change=move |event| scope.set(event_target_value(&event))>
                    <option value="">"Choose native data"</option>
                    <option value="selected">"Selected authored construct tuples"</option>
                    <option value="cartesian">"Full Cartesian source-choice domain"</option>
                    <option value="implementation">"Explicit current retained-event physical claim"</option>
                </select>
            </label>
            <label>
                "Namespace URL ending in /"
                <input type="text" maxlength=1024 prop:value=move || namespace.get()
                    on:input=move |event| namespace.set(event_target_value(&event))/>
            </label>
            <p class="helper">
                "Choose a namespace you control. The example namespace does not register a public identity. Real preparations, treatment, generation and saved material cannot be discarded by acknowledgment."
            </p>
            <Show when=move || scope.get() == "selected">
                <p>"Each chosen row remains one exact singleton derivation; unchosen cross-combinations are not invented."</p>
                {move || rows.get().into_iter().skip(page.get() * 20).take(20).map(|(id, name)| {
                    let chosen = id.clone();
                    let update = id.clone();
                    view! {
                        <label>
                            <input type="checkbox"
                                prop:checked=move || selected.with(|all| all.contains(&chosen))
                                on:change=move |event| {
                                    let checked = event_target_checked(&event);
                                    selected.update(|all| {
                                        if checked {
                                            all.insert(update.clone());
                                        } else {
                                            all.remove(&update);
                                        }
                                    });
                                }/>
                            {format!("{name} · {id}")}
                        </label>
                    }
                }).collect_view()}
                <button class="text-tool" disabled=move || page.get() == 0
                    on:click=move |_| page.update(|value| *value = value.saturating_sub(1))>
                    "Previous rows"
                </button>
                <button class="text-tool" disabled=move || { (page.get() + 1) * 20 >= rows.with(Vec::len) }
                    on:click=move |_| page.update(|value| *value += 1)>
                    "Next rows"
                </button>
            </Show>
            <Show when=move || scope.get() == "implementation">
                <p>{format!("Current exact retained document: {current_document_label}. The prepared review displays its event/revision.")}</p>
                <label>
                    "Explicit physical-material statement (unverified)"
                    <textarea maxlength=4096 prop:value=move || statement.get()
                        on:input=move |event| statement.set(event_target_value(&event))/>
                </label>
            </Show>
            <button class="button secondary" disabled=move || busy.get() || workspace_busy.get()
                on:click=prepare>
                "Prepare native SBOL export"
            </button>
            <button class="text-tool" disabled=move || !busy.get()
                on:click=move |_| invalidate.run(())>
                "Cancel export"
            </button>
            {move || review.get().map(|saved| {
                let total = saved.export.issues.len();
                view! {
                    <section>
                        <p>{format!("{} JSON-LD bytes · {} derivations · {} exact source events",
                            saved.export.bytes.len(), saved.export.derivations.len(), saved.export.source_events.len())}</p>
                        <details>
                            <summary>"Exact source-event bindings (first 20; all retained in artifact)"</summary>
                            {saved.export.source_events.iter().take(20).map(|event| view! {
                                <p style="overflow-wrap:anywhere">
                                    {format!("{} / {} / {}", event.document_id, event.event_id, event.revision)}
                                </p>
                            }).collect_view()}
                        </details>
                        {saved.export.issues.iter().skip(issue_page.get() * 20).take(20).map(|issue| view! {
                            <article>
                                <strong>{issue.code.clone()}</strong>
                                <p>{issue.message.clone()}</p>
                            </article>
                        }).collect_view()}
                        <button class="text-tool" disabled=move || issue_page.get() == 0
                            on:click=move |_| issue_page.update(|value| *value = value.saturating_sub(1))>
                            "Previous limitations"
                        </button>
                        <button class="text-tool" disabled=move || { (issue_page.get() + 1) * 20 >= total }
                            on:click=move |_| issue_page.update(|value| *value += 1)>
                            "Next limitations"
                        </button>
                        <label>
                            <input type="checkbox" prop:checked=move || acknowledged.get()
                                on:change=move |event| acknowledged.set(event_target_checked(&event))/>
                            "I understand these documentary limitations and the explicit unverified status of any physical claim."
                        </label>
                        <button class="button primary" disabled=move || !acknowledged.get() || workspace_busy.get()
                            on:click=download>
                            "Save reviewed native SBOL graph"
                        </button>
                    </section>
                }
            })}
            <p role="status">{move || status.get()}</p>
        </details>
    }
}

//! Reviewed file/folder batches use one private persistent native worker session.
use super::library;
use crate::platform::analysis::NativeAnalysisSession;
use collagene_core::{
    documents::workspace::Workspace,
    formats::migration as native,
    material::lineage,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::{Alphabet, Topology};
use leptos::prelude::*;
use std::rc::Rc;
use wasm_bindgen_futures::{JsFuture, spawn_local};

#[derive(Clone)]
struct Reviewed {
    inspection: native::Inspection,
    selected: bool,
    profile: String,
    needs_review: bool,
}
fn profile(key: &str) -> native::Profile {
    match key {
        "dna" => native::Profile::Fasta {
            alphabet: Alphabet::Dna,
        },
        "rna" => native::Profile::Fasta {
            alphabet: Alphabet::Rna,
        },
        "protein" => native::Profile::Fasta {
            alphabet: Alphabet::Protein,
        },
        "gcg-dna" => native::Profile::Gcg {
            alphabet: Alphabet::Dna,
        },
        "gcg-rna" => native::Profile::Gcg {
            alphabet: Alphabet::Rna,
        },
        "gcg-protein" => native::Profile::Gcg {
            alphabet: Alphabet::Protein,
        },
        "snapgene-linear" => native::Profile::SnapGene {
            topology: Topology::Linear,
        },
        "snapgene-circular" => native::Profile::SnapGene {
            topology: Topology::Circular,
        },
        "benchling" => native::Profile::BenchlingApiV2,
        "xml" => native::Profile::CollageneXml {
            allow_lower_only: false,
        },
        "xml-lower" => native::Profile::CollageneXml {
            allow_lower_only: true,
        },
        _ => native::Profile::Detect,
    }
}
#[component]
pub fn MigrationImport(
    snapshot: Callback<(), Result<Workspace, String>>,
    validate: Callback<Workspace, Result<(), String>>,
    on_restore: Callback<Workspace, Result<(), String>>,
    epoch: RwSignal<u64>,
    locked: Signal<bool>,
    destination: Signal<Option<collagene_library_protocol::FolderId>>,
) -> impl IntoView {
    let publish_library = RwSignal::new(false);
    let library_client = StoredValue::new_local(crate::library::library_client::browser());
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let lifetime = super::owner::MigrationOwner::new();
    let generation = RwSignal::new(0u32);
    let context = RwSignal::new(String::new());
    let base = StoredValue::new(None::<String>);
    let rows = RwSignal::new(Vec::<Reviewed>::new());
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let page = RwSignal::new(0usize);
    let cancel = Callback::new(move |()| {
        generation.update(|g| *g = g.wrapping_add(1));
        worker.update_value(|w| {
            if let Some(w) = w.take() {
                w.close();
            }
        });
        rows.set(vec![]);
        context.set(String::new());
        base.set_value(None);
        busy.set(false);
    });
    on_cleanup(move || {
        cancel.run(());
    });
    let opened_epoch = epoch.get_untracked();
    let guard = Callback::new(move |()| -> Result<(), String> {
        if !lifetime.active() || locked.get_untracked() || epoch.get_untracked() != opened_epoch {
            return Err("The workspace changed. Choose the files again.".into());
        }
        if let Some(expected) = base.get_value() {
            let current = snapshot.run(())?;
            if lineage::workspace_receipt_fingerprint(&current).map_err(|e| e.to_string())?
                != expected
            {
                return Err("The workspace changed. Choose the files again.".into());
            }
        }
        Ok(())
    });
    let choose = move |event: web_sys::Event| {
        let input = event_target::<web_sys::HtmlInputElement>(&event);
        let Some(files) = input.files() else {
            return;
        };
        if locked.get_untracked() {
            return;
        }
        cancel.run(());
        if files.length() == 0 {
            return;
        }
        if files.length() as usize > native::MAX_ENTRIES {
            status.set("Choose at most 1,000 files.".into());
            return;
        }
        let selected = (0..files.length())
            .filter_map(|i| files.get(i))
            .collect::<Vec<_>>();
        input.set_value("");
        let limits = native::Limits::default();
        if selected
            .iter()
            .try_fold(0u64, |sum, f| sum.checked_add(f.size() as u64))
            .is_none_or(|n| n > limits.max_source_bytes as u64)
            || selected
                .iter()
                .any(|f| f.size() == 0.0 || f.size() > (32 << 20) as f64)
        {
            status.set("Choose a batch of nonempty files up to 16 MiB in total.".into());
            return;
        }
        let frame = match snapshot.run(()) {
            Ok(w) => w,
            Err(e) => {
                status.set(e);
                return;
            }
        };
        let pin = match lineage::workspace_receipt_fingerprint(&frame) {
            Ok(p) => p,
            Err(e) => {
                status.set(e.to_string());
                return;
            }
        };
        base.set_value(Some(pin));
        let token = generation.get_untracked();
        busy.set(true);
        status.set("Reading selected files…".into());
        let task = lifetime.task();
        spawn_local(async move {
            let result = async {
                let check = || -> Result<(), String> {
                    if !task.active()
                        || generation.get_untracked() != token
                        || locked.get_untracked()
                        || epoch.get_untracked() != opened_epoch
                    {
                        return Err("Import cancelled or workspace changed.".into());
                    }
                    Ok(())
                };
                let mut entries = Vec::new();
                for (index, file) in selected.into_iter().enumerate() {
                    check()?;
                    let relative =
                        js_sys::Reflect::get(file.as_ref(), &"webkitRelativePath".into())
                            .ok()
                            .and_then(|s| s.as_string())
                            .filter(|s| !s.is_empty())
                            .unwrap_or_else(|| file.name());
                    let buffer = JsFuture::from(file.array_buffer())
                        .await
                        .map_err(|_| "Could not read a selected file.")?;
                    check()?;
                    entries.push(native::Entry {
                        id: format!("file-{index}"),
                        relative_name: relative,
                        bytes: js_sys::Uint8Array::new(&buffer).to_vec(),
                    });
                }
                guard.run(())?;
                let revision =
                    native::preflight(&frame, &entries, &limits).map_err(|e| e.to_string())?;
                let current = Rc::new(NativeAnalysisSession::new()?);
                worker.set_value(Some(current.clone()));
                let response = current
                    .ask(Request {
                        id: token,
                        revision: revision.clone(),
                        job: AnalysisJob::BeginSequenceMigration {
                            workspace: frame,
                            entries,
                            limits,
                        },
                    })
                    .await?;
                let AnalysisResult::SequenceMigrationProgress(progress) = response.result else {
                    return Err("Unexpected import response.".into());
                };
                progress
                    .validate_binding(&revision)
                    .map_err(|e| e.to_string())?;
                check()?;
                let mut reviewed = Vec::new();
                for index in 0..progress.total_entries {
                    check()?;
                    if generation.get_untracked() != token {
                        return Err("Import cancelled.".into());
                    }
                    current
                        .ask(Request {
                            id: token,
                            revision: revision.clone(),
                            job: AnalysisJob::AdvanceSequenceMigration {
                                context_revision: revision.clone(),
                                index,
                                profile: native::Profile::Detect,
                            },
                        })
                        .await?;
                    check()?;
                    let response = current
                        .ask(Request {
                            id: token,
                            revision: revision.clone(),
                            job: AnalysisJob::InspectSequenceMigration {
                                context_revision: revision.clone(),
                                index,
                            },
                        })
                        .await?;
                    check()?;
                    let AnalysisResult::SequenceMigrationInspection(inspection) = response.result
                    else {
                        return Err("Unexpected file review response.".into());
                    };
                    inspection
                        .validate_binding(&revision)
                        .map_err(|e| e.to_string())?;
                    reviewed.push(Reviewed {
                        inspection,
                        selected: false,
                        profile: "detect".into(),
                        needs_review: false,
                    });
                }
                Ok::<_, String>((revision, reviewed))
            }
            .await;
            if !task.active() || generation.get_untracked() != token {
                return;
            }
            busy.set(false);
            match result.and_then(|value| guard.run(()).map(|_| value)) {
                Ok((revision, reviewed)) => {
                    context.set(revision);
                    rows.set(reviewed);
                    page.set(0);
                    status.set("Review each file and select the records to import. Unselected files will be skipped.".into());
                }
                Err(e) => {
                    cancel.run(());
                    status.set(e);
                }
            }
        });
    };
    let reassess = Callback::new(move |index: usize| {
        if busy.get_untracked() {
            return;
        }
        if let Err(e) = guard.run(()) {
            status.set(e);
            return;
        }
        let Some(current) = worker.get_value() else {
            return;
        };
        let Some(row) = rows.with_untracked(|r| r.get(index).cloned()) else {
            return;
        };
        let revision = context.get_untracked();
        let token = generation.get_untracked();
        busy.set(true);
        let task = lifetime.task();
        spawn_local(async move {
            let result = async {
                current
                    .ask(Request {
                        id: token,
                        revision: revision.clone(),
                        job: AnalysisJob::AdvanceSequenceMigration {
                            context_revision: revision.clone(),
                            index,
                            profile: profile(&row.profile),
                        },
                    })
                    .await?;
                if !task.active() {
                    return Err("Import cancelled.".into());
                }
                let response = current
                    .ask(Request {
                        id: token,
                        revision: revision.clone(),
                        job: AnalysisJob::InspectSequenceMigration {
                            context_revision: revision.clone(),
                            index,
                        },
                    })
                    .await?;
                let AnalysisResult::SequenceMigrationInspection(inspection) = response.result
                else {
                    return Err("Unexpected file review response.".into());
                };
                inspection
                    .validate_binding(&revision)
                    .map_err(|e| e.to_string())?;
                Ok(inspection)
            }
            .await;
            if !task.active() || generation.get_untracked() != token {
                return;
            }
            busy.set(false);
            match result.and_then(|value| guard.run(()).map(|_| value)) {
                Ok(inspection) => rows.update(|r| {
                    if let Some(row) = r.get_mut(index) {
                        row.inspection = inspection;
                        row.selected = false;
                        row.needs_review = false;
                    }
                }),
                Err(e) => status.set(e),
            }
        });
    });
    let apply = move |_| {
        if busy.get_untracked() {
            return;
        }
        if let Err(e) = guard.run(()) {
            status.set(e);
            return;
        }
        let Some(current) = worker.get_value() else {
            return;
        };
        let frame = match snapshot.run(()) {
            Ok(w) => w,
            Err(e) => {
                status.set(e);
                return;
            }
        };
        let decisions = rows.with_untracked(|r| {
            r.iter()
                .map(|r| native::Decision {
                    entry_id: r.inspection.row.id.clone(),
                    entry_revision: r.inspection.row.entry_revision.clone(),
                    action: if r.selected && !r.needs_review {
                        native::Action::Import
                    } else {
                        native::Action::Skip
                    },
                })
                .collect()
        });
        let revision = context.get_untracked();
        let token = generation.get_untracked();
        // Successful publication may dispose this entire modal synchronously.
        // Keep the lifetime token outside the reactive owner for error handling.
        let apply_alive = lifetime.task();
        let publish = publish_library.get_untracked();
        let parent = destination.get_untracked();
        let client = library_client.get_value();
        let imported_epoch = epoch.get_untracked();
        busy.set(true);
        spawn_local(async move {
            let result = current
                .ask(Request {
                    id: token,
                    revision: revision.clone(),
                    job: AnalysisJob::ApplySequenceMigration {
                        workspace: frame,
                        context_revision: revision.clone(),
                        decisions,
                    },
                })
                .await;
            if !apply_alive.active() || generation.get_untracked() != token {
                return;
            }
            let result = async {
                guard.run(())?;
                let AnalysisResult::SequenceMigrationApplied(mut applied)=result?.result else {
                    return Err("Unexpected import application response.".into());
                };
                applied.validate_receipt(&revision).map_err(|e|e.to_string())?;
                validate.run(applied.workspace.clone())?;
                guard.run(())?;
                if publish {
                    let bindings=library::publish(&applied,client,parent.clone(),imported_epoch,
                        Callback::new(move |()|{
                            guard.run(())?;
                            if destination.get_untracked()!=parent{return Err("The library destination changed. Review the import again.".into());}
                            Ok(())
                        }),apply_alive.clone()).await?;
                    if !apply_alive.active(){return Ok(());}
                    for binding in bindings {
                        crate::library::library_documents::record_binding(&mut applied.workspace.attachments,binding)
                            .map_err(|error|format!("Library import completed. The local link could not be saved: {error}"))?;
                    }
                    if let Err(error)=guard.run(()) {
                        return Err(format!("Library import completed. The local workspace was not replaced: {error}"));
                    }
                }
                on_restore.run(applied.workspace).map_err(|error|if publish {
                    format!("Library import completed. The local workspace was not replaced: {error}")
                }else{error})?;
                Ok::<_,String>(())
            }.await;
            if !apply_alive.active() {
                return;
            }
            busy.set(false);
            match result {
                // Host publication owns navigation and may already have disposed
                // the child. Its cleanup hook closes the private worker.
                Ok(()) => return,
                Err(e) => {
                    if apply_alive.active() {
                        status.set(e);
                    }
                }
            }
        });
    };
    view! {<section class="migration-import">
        <h3>"Import a file batch"</h3>
        <p>"Review supported sequence files together. Nothing is added until you apply the reviewed selection."</p>
        <label>"Choose files"<input type="file" multiple disabled=move||busy.get()||locked.get() on:change=choose/></label>
        <label>"Choose a folder"<input type="file" multiple {..leptos::attr::custom::custom_attribute("webkitdirectory", "")} disabled=move||busy.get()||locked.get() on:change=choose/></label>
        <p role="status">{move||status.get()}</p>
        {move||rows.get().into_iter().enumerate().skip(page.get()*10).take(10).map(|(index,row)|{
            let ready=!row.needs_review && row.inspection.row.state==native::State::Ready;
            let needs_review=row.needs_review;
            let many_records=row.inspection.row.record_count>10;
            let label=match row.inspection.row.state {native::State::Pending=>"Not reviewed",native::State::NeedsOptions=>"Choose import options",native::State::Ready=>"Ready",native::State::Unsupported=>"Unsupported format",native::State::Invalid=>"Invalid file",native::State::NotEvaluatedLimit=>"Import limit reached"};
            view!{<article><h4>{row.inspection.row.relative_name}</h4><p>{format!("{label} · {} records",row.inspection.row.record_count)}</p>
                <Show when=move||needs_review><p>"Review the changed options before selecting this file."</p></Show>
                <Show when=move||many_records><p class="helper">"Showing the first 10 records. Selecting this file imports every record in it."</p></Show>
                {row.inspection.row.warnings.into_iter().take(10).map(|w|view!{<p class="helper">{w}</p>}).collect_view()}
                <label>"Import profile"<select disabled=move||busy.get()||locked.get() prop:value=row.profile on:change=move|e|{let value=event_target_value(&e);rows.update(|r|if let Some(row)=r.get_mut(index){row.profile=value;row.selected=false;row.needs_review=true;});}>
                    <option value="detect">"Detect format"</option><option value="dna">"FASTA DNA"</option><option value="rna">"FASTA RNA"</option><option value="protein">"FASTA protein"</option><option value="gcg-dna">"GCG DNA"</option><option value="gcg-rna">"GCG RNA"</option><option value="gcg-protein">"GCG protein"</option><option value="snapgene-linear">"SnapGene: linear DNA"</option><option value="snapgene-circular">"SnapGene: circular DNA"</option><option value="benchling">"Benchling sequence response"</option><option value="xml">"Original Collagene upper strand"</option><option value="xml-lower">"Original Collagene: allow lower-only references"</option>
                </select></label><button disabled=move||busy.get()||locked.get() on:click=move|_|reassess.run(index)>"Review with these options"</button>
                <label><input type="checkbox" checked=row.selected disabled=move||busy.get()||locked.get()||!ready on:change=move|e|{let yes=event_target_checked(&e);rows.update(|r|if let Some(row)=r.get_mut(index){row.selected=yes;});}/>"Import these records"</label>
                {row.inspection.records.into_iter().take(10).map(|r|view!{<p>{format!("{}{} · {} symbols",if r.folder_path.is_empty(){String::new()}else{format!("{}/",r.folder_path.join("/"))},r.name,r.length)}</p>}).collect_view()}
            </article>}
        }).collect_view()}
        <button disabled=move||page.get()==0 on:click=move|_|page.update(|p|*p=p.saturating_sub(1))>"Previous files"</button>
        <button disabled=move|| { (page.get()+1)*10>=rows.with(Vec::len) } on:click=move|_|page.update(|p|*p+=1)>"Next files"</button>
        <label><input type="checkbox" prop:checked=move||publish_library.get() disabled=move||busy.get()||locked.get() on:change=move|event|publish_library.set(event_target_checked(&event))/>"Import into the selected library folder"</label>
        <button disabled=move||busy.get()||locked.get()||rows.with(Vec::is_empty) on:click=apply>"Apply reviewed selection"</button>
        <button on:click=move|_|{cancel.run(());status.set("Import cancelled.".into());}>"Cancel"</button>
    </section>}
}

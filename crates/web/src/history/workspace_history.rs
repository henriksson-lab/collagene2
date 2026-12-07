//! Workspace history inspection and its retained source/run collections.
use crate::{
    io::controller::ImportState,
    protocol::controller::{PlanState, RunHistoryState},
    reads::controller::ReadArchiveState,
    workspace::{session::WorkspaceSession, shell_state::ShellState},
};
use collagene_core::formats::sequence::ImportReport;
use collagene_model::Molecule;
use leptos::prelude::*;

#[component]
pub(crate) fn WorkspaceHistory(
    session: WorkspaceSession,
    shell: ShellState,
    plan: PlanState,
    runs: RunHistoryState,
    reads: ReadArchiveState,
    imports: ImportState,
    molecule: Memo<Molecule>,
    has_open_document: Memo<bool>,
    selected_run: RwSignal<String>,
    on_restore_revision: Callback<String, Result<(), String>>,
    on_fork_revision: Callback<String, Result<(), String>>,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        active,
        workspace_restoring,
        ..
    } = session;
    let events = Memo::new_owning(move |_| {
        (
            documents.with(|documents| documents[active.get()].summaries()),
            true,
        )
    });
    let current_event = Memo::new(move |_| {
        documents.with(|documents| documents[active.get()].head_event().to_owned())
    });
    let navigation = Memo::new(move |_| {
        documents.with(|documents| documents[active.get()].navigation_event_ids())
    });
    let external_events = Memo::new(move |_| {
        documents.with(|documents| {
            documents
                .iter()
                .enumerate()
                .filter(|(index, _)| *index != active.get())
                .flat_map(|(_, document)| {
                    let label = document.molecule.name.chars().take(100).collect::<String>();
                    document
                        .summaries()
                        .into_iter()
                        .map(move |event| (event.event_id, label.clone(), event.revision))
                })
                .collect()
        })
    });
    let candidates = Memo::new(move |_| {
        let current = plan
            .candidate
            .get()
            .map(|candidate| candidate.plan_revision);
        plan.stored_candidates.with(|candidates| {
            candidates
                .iter()
                .map(|candidate| {
                    (
                        candidate.plan_revision.clone(),
                        candidate.plan.name.clone(),
                        candidate.plan.target_revision.clone(),
                        current.as_ref() == Some(&candidate.plan_revision),
                    )
                })
                .collect()
        })
    });
    let open_candidate = Callback::new(move |revision: String| {
        if workspace_restoring.get_untracked() {
            return;
        }
        let candidate = plan.stored_candidates.with_untracked(|candidates| {
            candidates
                .iter()
                .find(|candidate| candidate.plan_revision == revision)
                .cloned()
        });
        if let Some(candidate) = candidate {
            batch(|| {
                plan.candidate_events.set(None);
                plan.invalidate_evidence();
                plan.candidate.set(Some(candidate));
                shell.panel.set("plan");
            });
        }
    });
    let remove_candidate = Callback::new(move |revision: String| {
        if workspace_restoring.get_untracked() {
            return;
        }
        batch(|| {
            if plan.candidate.with_untracked(|candidate| {
                candidate
                    .as_ref()
                    .is_some_and(|candidate| candidate.plan_revision == revision)
            }) {
                plan.candidate_events.set(None);
                plan.candidate.set(None);
                plan.invalidate_evidence();
            }
            plan.stored_candidates.update(|candidates| {
                candidates.retain(|candidate| candidate.plan_revision != revision)
            });
        });
    });
    let collections = Memo::new(move |_| {
        imports.oligo_tables.with(|tables| {
            tables
                .iter()
                .enumerate()
                .map(|(index, table)| {
                    (
                        index,
                        format!("Oligo collection {}", index + 1),
                        table.records.len(),
                    )
                })
                .collect()
        })
    });
    let open_oligos = Callback::new(move |index: usize| {
        if let Some(table) = imports
            .oligo_tables
            .with_untracked(|tables| tables.get(index).cloned())
        {
            imports.existing_oligo.set(Some(table.as_ref().clone()));
            imports.pending_oligo.set(None);
            shell.modal_error.set(String::new());
            shell.modal.set("oligos");
        }
    });

    view! {
        <div class="inspector-content">
            <OriginalSnapGeneSource session shell molecule has_open_document />
            <SourceLibraries session shell imports />
            <super::history_view::HistoryPanel
                molecule
                events
                current_event
                navigation
                external_events
                on_restore_revision
                on_fork_revision
                candidates
                on_open_candidate=open_candidate
                on_remove_candidate=remove_candidate
                collections
                on_open_oligos=open_oligos
            />
            <RecordedRuns runs shell selected_run />
            <SavedAssemblies reads shell />
        </div>
    }
}

#[component]
fn OriginalSnapGeneSource(
    session: WorkspaceSession,
    shell: ShellState,
    molecule: Memo<Molecule>,
    has_open_document: Memo<bool>,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        active,
        workspace_restoring,
        workspace_epoch,
        ..
    } = session;
    view! {
        {move || {
            let expected_epoch = workspace_epoch.get();
            let source = documents
                .with(|documents| {
                    documents
                        .get(active.get())
                        .map(|document| (document.id.clone(), document.head_event().to_owned()))
                });
            let original = has_open_document.get()
                && molecule
                    .with(|molecule| {
                        molecule
                            .metadata
                            .contains_key(collagene_core::formats::snapgene::ORIGINAL_BASE64_KEY)
                    });
            if !original {
                return None;
            }
            source
                .map(|(document_id, event_id)| {
                    let guard = Callback::new(move |()| -> Result<(), String> {
                        if workspace_restoring.get_untracked()
                            || workspace_epoch.get_untracked() != expected_epoch
                            || !has_open_document.get_untracked()
                            || !documents
                                .with_untracked(|documents| {
                                    documents
                                        .get(active.get_untracked())
                                        .is_some_and(|document| {
                                            document.id == document_id
                                                && document.head_event() == event_id
                                        })
                                })
                        {
                            return Err(
                                "The source document changed. Read its original source again."
                                    .into(),
                            );
                        }
                        Ok(())
                    });
                    view! {
                        <details>
                            <summary>"Original SnapGene file"</summary>
                            <crate::io::snapgene_source::SnapGeneSourceInspector
                                snapshot=Callback::new(move |()| {
                                    guard.run(())?;
                                    Ok(molecule.get_untracked())
                                })
                                guard
                                on_import=Callback::new(move |
                                    report: ImportReport,
                                | -> Result<(), String> {
                                    guard.run(())?;
                                    report.validate_bounds().map_err(|error| error.to_string())?;
                                    let notice = report.warnings.join(" ");
                                    session.add_import(report)?;
                                    shell.message.set(notice);
                                    Ok(())
                                })
                            />
                        </details>
                    }
                })
        }}
    }
}

#[component]
fn SourceLibraries(
    session: WorkspaceSession,
    shell: ShellState,
    imports: ImportState,
) -> impl IntoView {
    let WorkspaceSession {
        attachments,
        workspace_restoring,
        ..
    } = session;
    let variants = Memo::new(move |_| {
        attachments.with(|assets| {
            assets
                .iter()
                .filter_map(|(hash, asset)| {
                    collagene_core::review::variants::archive::inspect(asset)
                        .ok()
                        .map(|info| (hash.clone(), info))
                })
                .collect()
        })
    });
    let open_variant = Callback::new(move |hash: String| {
        if workspace_restoring.get_untracked() {
            return;
        }
        let source = attachments.with_untracked(|assets| {
            assets.get(&hash).and_then(|asset| {
                collagene_core::review::variants::archive::inspect(asset)
                    .ok()
                    .map(|info| {
                        (
                            std::sync::Arc::new(asset.bytes.clone()),
                            info.format,
                            info.name,
                        )
                    })
            })
        });
        if let Some(source) = source {
            imports.pending_variants.set(Some(source));
            shell.modal_error.set(String::new());
            shell.modal.set("variants");
        }
    });
    let remove_variant = Callback::new(move |hash: String| {
        if !workspace_restoring.get_untracked() {
            attachments.update(|assets| {
                if assets.get(&hash).is_some_and(|asset| {
                    collagene_core::review::variants::archive::inspect(asset).is_ok()
                }) {
                    assets.remove(&hash);
                }
            });
        }
    });
    let reads = Memo::new(move |_| {
        attachments.with(|assets| {
            assets
                .iter()
                .filter_map(|(hash, asset)| {
                    collagene_core::review::reads::archive::inspect(asset)
                        .ok()
                        .map(|info| (hash.clone(), info))
                })
                .collect()
        })
    });
    let open_read = Callback::new(move |hash: String| {
        if workspace_restoring.get_untracked() {
            return;
        }
        let source = attachments.with_untracked(|assets| {
            assets.get(&hash).and_then(|asset| {
                collagene_core::review::reads::archive::inspect(asset)
                    .ok()
                    .map(|info| {
                        let format = match info.format {
                            collagene_core::review::reads::store::Format::Sam => {
                                collagene_core::review::reads::session::FileFormat::Sam
                            }
                            collagene_core::review::reads::store::Format::Bam => {
                                collagene_core::review::reads::session::FileFormat::Bam
                            }
                        };
                        (std::sync::Arc::new(asset.bytes.clone()), format, info.name)
                    })
            })
        });
        if let Some(source) = source {
            imports.pending_read_alignment.set(Some(source));
            shell.modal_error.set(String::new());
            shell.modal.set("read_alignments");
        }
    });
    let remove_read = Callback::new(move |hash: String| {
        if !workspace_restoring.get_untracked() {
            attachments.update(|assets| {
                if assets.get(&hash).is_some_and(|asset| {
                    collagene_core::review::reads::archive::inspect(asset).is_ok()
                }) {
                    assets.remove(&hash);
                }
            });
        }
    });
    let locked = Memo::new(move |_| workspace_restoring.get());
    view! {
        <crate::genomes::variant_source_library::VariantSourceLibrary
            entries=variants
            locked
            on_open=open_variant
            on_remove=remove_variant
        />
        <crate::reads::read_source_library::ReadSourceLibrary
            entries=reads
            locked
            on_open=open_read
            on_remove=remove_read
        />
    }
}

#[component]
fn RecordedRuns(
    runs: RunHistoryState,
    shell: ShellState,
    selected_run: RwSignal<String>,
) -> impl IntoView {
    let RunHistoryState {
        recorded_runs,
        run_page,
        ..
    } = runs;
    view! {
        <Show when=move || !recorded_runs.with(Vec::is_empty)>
            <section class="recorded-runs">
                <h3>"Recorded reconstructions"</h3>
                <p class="helper">
                    "Saved computational history. Each record needs a fresh replay before its verification can be used."
                </p>
                {move || {
                    recorded_runs
                        .with(|runs| {
                            runs.iter()
                                .skip(run_page.get() * 20)
                                .take(20)
                                .map(|run| {
                                    let id = run.run_id.clone();
                                    view! {
                                        <article class="run-product">
                                            <strong>{run.plan_name.clone()}</strong>
                                            <p class="helper">
                                                {format!(
                                                    "{} products · recorded {:?} · {} · unverified",
                                                    run.products.len(),
                                                    run.recorded_status,
                                                    run.recorded_engine,
                                                )}
                                            </p>
                                            <button
                                                class="button secondary"
                                                on:click=move |_| {
                                                    selected_run.set(id.clone());
                                                    shell.modal_error.set(String::new());
                                                    shell.modal.set("run_details");
                                                }
                                            >
                                                "View cloning run"
                                            </button>
                                        </article>
                                    }
                                })
                                .collect_view()
                        })
                }}
                <div class="pagination">
                    <button
                        class="button secondary"
                        disabled=move || run_page.get() == 0
                        on:click=move |_| {
                            run_page.update(|page| *page = page.saturating_sub(1));
                        }
                    >
                        "Previous records"
                    </button>
                    <button class="button secondary" disabled=move || (run_page.get() + 1) * 20>
                        = recorded_runs.with(Vec::len) on:click=move |_|
                        {
                            run_page.update(|page| *page += 1);
                        }
                        >
                        "Next records"
                    </button>
                </div>
            </section>
        </Show>
    }
}

#[component]
fn SavedAssemblies(reads: ReadArchiveState, shell: ShellState) -> impl IntoView {
    let ReadArchiveState {
        saved_assemblies,
        assembly_page,
        inspected_assembly,
        ..
    } = reads;
    view! {
        <Show when=move || !saved_assemblies.with(Vec::is_empty)>
            <section class="saved-assemblies">
                <h3>"Saved read assemblies"</h3>
                <p class="helper">
                    "Historical evidence only; replay exact retained reads before using a consensus."
                </p>
                {move || {
                    saved_assemblies
                        .with(|assemblies| {
                            assemblies
                                .iter()
                                .skip(assembly_page.get() * 20)
                                .take(20)
                                .map(|assembly| {
                                    let hash = assembly.attachment_hash.clone();
                                    view! {
                                        <article>
                                            <p>
                                                {format!(
                                                    "{} reads · {} contigs · recorded complete {} · {}",
                                                    assembly.read_count,
                                                    assembly.contig_count,
                                                    assembly.recorded_complete,
                                                    assembly.engine_version,
                                                )}
                                            </p>
                                            <button
                                                class="button secondary"
                                                on:click=move |_| {
                                                    inspected_assembly.set(hash.clone());
                                                    shell.modal_error.set(String::new());
                                                    shell.modal.set("saved_contig");
                                                }
                                            >
                                                "View saved read assembly"
                                            </button>
                                        </article>
                                    }
                                })
                                .collect_view()
                        })
                }}
                <button
                    class="button secondary"
                    disabled=move || assembly_page.get() == 0
                    on:click=move |_| {
                        assembly_page.update(|page| *page = page.saturating_sub(1));
                    }
                >
                    "Previous saved assemblies"
                </button>
                <button class="button secondary" disabled=move || (assembly_page.get() + 1) * 20>
                    = saved_assemblies.with(Vec::len) on:click=move |_|
                    {
                        assembly_page.update(|page| *page += 1);
                    }
                    >
                    "Next saved assemblies"
                </button>
            </section>
        </Show>
    }
}

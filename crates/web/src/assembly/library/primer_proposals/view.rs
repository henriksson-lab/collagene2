//! One live worker session; accepted raw changes publish with exact recovery.
use super::{
    details::ProposalDetails,
    model::{self, Capture, Choice},
};
use crate::{
    assembly::{
        draft::model::Draft,
        library::assembly_library_commit as bridge,
        primer_design::overlap_options::{model::Form, view::PrimerOptionsForm},
    },
    platform::{analysis::NativeAnalysisSession, commit_lease::CommitLease},
};
use collagene_core::{
    documents::workspace::Workspace,
    planning::combinatorial::primer_proposals as native,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    verification::evidence::Status,
};
use leptos::prelude::*;
use std::{
    cell::{Cell, RefCell},
    collections::BTreeSet,
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;

async fn ask(
    worker: &NativeAnalysisSession,
    id: u32,
    context: &str,
    job: AnalysisJob,
) -> Result<AnalysisResult, String> {
    let response = worker
        .ask(Request {
            id,
            revision: context.into(),
            job,
        })
        .await?;
    if response.id != id || response.revision != context {
        return Err("Primer response belongs to an earlier review.".into());
    }
    match response.result {
        AnalysisResult::Error(error) => Err(error),
        result => Ok(result),
    }
}

#[component]
pub(crate) fn LibraryPrimerProposals(
    draft: RwSignal<Draft>,
    epoch: RwSignal<u64>,
    snapshot: Callback<(), Result<Workspace, String>>,
    validate: Callback<Workspace, Result<(), String>>,
    on_restore: Callback<Workspace>,
    db: StoredValue<Option<crate::platform::storage::Database>, LocalStorage>,
    workspace_busy: RwSignal<bool>,
    loaded: RwSignal<bool>,
    save_generation: RwSignal<u64>,
    message: RwSignal<String>,
) -> impl IntoView {
    let selected = RwSignal::new(BTreeSet::<String>::new());
    let form = RwSignal::new(Form::default());
    let page = RwSignal::new(0usize);
    let review_page = RwSignal::new(0usize);
    let capture = RwSignal::new(None::<Arc<Capture>>);
    let rows = RwSignal::new(Vec::<native::Row>::new());
    let choices = RwSignal::new(Vec::<Choice>::new());
    let progress = RwSignal::new(None::<Arc<native::Progress>>);
    let inspection = RwSignal::new(None::<Arc<native::Inspection>>);
    let pending = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let nonce = StoredValue::new_local(Rc::new(Cell::new(0u32)));
    let lease = StoredValue::new_local(Rc::new(CommitLease::default()));
    let transaction = StoredValue::new_local(Rc::new(RefCell::new(
        None::<crate::platform::storage::Transaction>,
    )));
    let alive = Arc::new(AtomicBool::new(true));
    let guard = Callback::new(move |saved: Arc<Capture>| {
        draft.with_untracked(|draft| {
            saved.current(draft, epoch.get_untracked(), &form.get_untracked())
        })?;
        let roster = saved
            .request
            .matrix
            .rows
            .iter()
            .map(model::row_id)
            .map(String::from)
            .collect::<BTreeSet<_>>();
        if roster != selected.get_untracked() {
            return Err("Selected constructs changed; propose again.".into());
        }
        Ok(())
    });
    let cancel = Callback::new(move |()| {
        nonce.with_value(|n| n.set(n.get().wrapping_add(1)));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        if let Some(tx) = transaction.with_value(|t| t.borrow().clone()) {
            let _ = tx.abort();
        } else if lease.with_value(|l| l.cancel_unstarted()) {
            workspace_busy.set(false);
        }
        capture.set(None);
        review_page.set(0);
        rows.set(vec![]);
        choices.set(vec![]);
        progress.set(None);
        inspection.set(None);
        pending.set(false);
    });
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        cancel.run(());
    });
    Effect::new(move |_| {
        let _ = epoch.get();
        let _ = form.get();
        let _ = selected.get();
        draft.with(|_| ());
        if capture
            .get_untracked()
            .is_some_and(|saved| guard.run(saved).is_err())
        {
            cancel.run(());
            status.set("Library or settings changed; propose again.".into());
        }
    });
    let begin_alive = alive.clone();
    let begin = Callback::new(move |()| {
        if pending.get_untracked() || workspace_busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let frame = snapshot.run(())?;
            let saved = Arc::new(Capture::new(
                draft.get_untracked(),
                &frame,
                epoch.get_untracked(),
                form.get_untracked(),
                &selected.get_untracked(),
            )?);
            let live = Rc::new(NativeAnalysisSession::new()?);
            Ok::<_, String>((frame, saved, live))
        })();
        let (frame, saved, live) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        cancel.run(());
        let generation = nonce.get_value();
        generation.set(generation.get().wrapping_add(1));
        let token = generation.get();
        worker.set_value(Some(live.clone()));
        capture.set(Some(saved.clone()));
        pending.set(true);
        status.set("Proposing primers for the selected constructs…".into());
        let alive = begin_alive.clone();
        spawn_local(async move {
            let result = async {
                let first = ask(
                    &live,
                    token,
                    &saved.context,
                    AnalysisJob::BeginLibraryPrimerProposals {
                        workspace: frame,
                        request: saved.request.as_ref().clone(),
                    },
                )
                .await?;
                let AnalysisResult::LibraryPrimerProposalProgress(mut state) = first else {
                    return Err("Unexpected primer response.".into());
                };
                state
                    .validate_binding(&saved.context)
                    .map_err(|e| e.to_string())?;
                if state.total_rows != saved.request.matrix.rows.len()
                    || state.next_index != 0
                    || state.row.is_some()
                {
                    return Err("Primer review roster changed.".into());
                }
                loop {
                    if !alive.load(Ordering::Relaxed) || generation.get() != token {
                        return Err("Primer review cancelled.".into());
                    }
                    guard.run(saved.clone())?;
                    progress.set(Some(Arc::new(state.clone())));
                    if state.finished {
                        break;
                    }
                    let index = state.next_index;
                    let reply = ask(
                        &live,
                        token,
                        &saved.context,
                        AnalysisJob::AdvanceLibraryPrimerProposals {
                            context_revision: saved.context.clone(),
                            index,
                        },
                    )
                    .await?;
                    if !alive.load(Ordering::Relaxed) || generation.get() != token {
                        return Err("Primer review cancelled.".into());
                    }
                    guard.run(saved.clone())?;
                    let AnalysisResult::LibraryPrimerProposalProgress(next) = reply else {
                        return Err("Unexpected primer progress.".into());
                    };
                    next.validate_binding(&saved.context)
                        .map_err(|e| e.to_string())?;
                    let row = next.row.as_ref().ok_or("Primer row is missing.")?;
                    if next.total_rows != state.total_rows
                        || next.next_index != index + 1
                        || row.index != index
                        || row.construct_id != model::row_id(&saved.request.matrix.rows[index])
                    {
                        return Err("Primer response has a different construct order.".into());
                    }
                    rows.update(|rows| rows.push(row.clone()));
                    choices.update(|choices| choices.push(Choice::Unchosen));
                    state = next;
                }
                Ok::<_, String>(())
            }
            .await;
            if alive.load(Ordering::Relaxed) && generation.get() == token {
                pending.set(false);
                match result {
                    Ok(()) => {
                        status.set("Inspect each construct, then choose Accept or Skip.".into())
                    }
                    Err(error) => {
                        live.close();
                        worker.set_value(None);
                        status.set(error);
                    }
                }
            }
        });
    });
    let inspect_alive = alive.clone();
    let inspect = Callback::new(move |index: usize| {
        if pending.get_untracked() || workspace_busy.get_untracked() {
            return;
        }
        let Some(saved) = capture.get_untracked() else {
            return;
        };
        if let Err(error) = guard.run(saved.clone()) {
            status.set(error);
            return;
        }
        let Some(live) = worker.get_value() else {
            return;
        };
        let generation = nonce.get_value();
        let token = generation.get();
        let alive = inspect_alive.clone();
        pending.set(true);
        inspection.set(None);
        spawn_local(async move {
            let reply = ask(
                &live,
                token,
                &saved.context,
                AnalysisJob::InspectLibraryPrimerProposal {
                    context_revision: saved.context.clone(),
                    index,
                },
            )
            .await;
            if !alive.load(Ordering::Relaxed) || generation.get() != token {
                return;
            }
            pending.set(false);
            let result = (|| {
                guard.run(saved.clone())?;
                let AnalysisResult::LibraryPrimerProposalInspection(detail) = reply? else {
                    return Err("Unexpected inspection response.".into());
                };
                detail
                    .validate_binding(&saved.context)
                    .map_err(|e| e.to_string())?;
                let retained = rows.get_untracked();
                let row = retained
                    .get(index)
                    .ok_or("Construct is no longer available.")?;
                if detail.row.index != index
                    || detail.row.construct_id != row.construct_id
                    || detail.row.row_revision != row.row_revision
                {
                    return Err("Inspection belongs to another construct.".into());
                }
                Ok::<_, String>(detail)
            })();
            match result {
                Ok(detail) => inspection.set(Some(Arc::new(detail))),
                Err(error) => status.set(error),
            }
        });
    });
    let apply_alive = alive.clone();
    let apply = Callback::new(move |()| {
        if pending.get_untracked() || workspace_busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let saved = capture.get_untracked().ok_or("Propose primers first.")?;
            guard.run(saved.clone())?;
            if !progress.with_untracked(|p| p.as_ref().is_some_and(|p| p.finished)) {
                return Err("Wait for every selected construct.".into());
            }
            let decisions = model::decisions(&rows.get_untracked(), &choices.get_untracked())?;
            let frame = snapshot.run(())?;
            saved.workspace_current(&frame)?;
            let live = worker
                .get_value()
                .ok_or("Primer session expired; propose again.")?;
            let database = db
                .get_value()
                .ok_or("Browser recovery storage is unavailable.")?;
            Ok::<_, String>((saved, decisions, frame, live, database))
        })();
        let (saved, decisions, frame, live, database) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let generation = nonce.get_value();
        let token = generation.get();
        let alive = apply_alive.clone();
        pending.set(true);
        status.set("Checking accepted changes…".into());
        let lock = lease.get_value();
        let pending_transaction = transaction.get_value();
        spawn_local(async move {
            let result = async {
                let reply = ask(
                    &live,
                    token,
                    &saved.context,
                    AnalysisJob::ApplyLibraryPrimerProposals {
                        workspace: frame,
                        request: saved.request.as_ref().clone(),
                        context_revision: saved.context.clone(),
                        decisions,
                    },
                )
                .await?;
                if !alive.load(Ordering::Relaxed) || generation.get() != token {
                    return Err("Application cancelled.".into());
                }
                guard.run(saved.clone())?;
                if workspace_busy.get_untracked() {
                    return Err(
                        "Another workspace edit is pending; apply again after it finishes.".into(),
                    );
                }
                let AnalysisResult::LibraryPrimerProposalsApplied(applied) = reply else {
                    return Err("Unexpected application response.".into());
                };
                let previous = snapshot.run(())?;
                saved.workspace_current(&previous)?;
                let proposal =
                    model::Proposal::from_applied(&saved, &draft.get_untracked(), &applied)?;
                let staged = bridge::stage_primer_proposals(
                    &previous,
                    &draft.get_untracked(),
                    &proposal,
                    &saved.fingerprint,
                )?;
                let encoder = Rc::new(NativeAnalysisSession::new()?);
                lock.acquire(u64::from(token))?;
                workspace_busy.set(true);
                save_generation.update(|value| *value = value.wrapping_add(1));
                // Cancellation now aborts the same transaction as layout edits.
                worker.set_value(Some(encoder.clone()));
                let check = || {
                    if !alive.load(Ordering::Relaxed) || generation.get() != token {
                        return Err("Application cancelled.".into());
                    }
                    guard.run(saved.clone())?;
                    saved.workspace_current(&snapshot.run(())?)
                };
                let result = crate::workspace::workspace_commit::persist(
                    &database,
                    staged.workspace,
                    previous,
                    validate,
                    encoder.clone(),
                    check,
                    pending_transaction,
                )
                .await;
                encoder.close();
                if lock.release(u64::from(token)) {
                    workspace_busy.set(false);
                }
                result
            }
            .await;
            live.close();
            match result {
                Ok(frame) => {
                    loaded.set(true);
                    message.set("Reviewed library primers and exact recovery saved. Recheck the selected assemblies before use.".into());
                    on_restore.run(frame);
                }
                Err(error) => {
                    if alive.load(Ordering::Relaxed) && generation.get() == token {
                        status.set(error);
                    }
                }
            }
            if alive.load(Ordering::Relaxed) && generation.get() == token {
                pending.set(false);
                worker.set_value(None);
            }
        });
    });
    let choose = Callback::new(move |(index, choice): (usize, Choice)| {
        choices.update(|rows| {
            if let Some(row) = rows.get_mut(index) {
                *row = choice;
            }
        })
    });
    let roster = Memo::new(move |_| {
        draft.with(|draft| {
            draft
                .alternatives
                .as_ref()
                .map(|library| {
                    library
                        .rows
                        .iter()
                        .map(|row| (row.id.clone(), row.edits.name.clone()))
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default()
        })
    });
    view! {
        <details class="assembly-library-primer-proposals">
            <summary>"Propose overlap primers across constructs"</summary>
            <p class="helper">
                "Select constructs, inspect each proposal, then accept or skip. Existing construct overlaps and intended products are retained. Unsupported methods stay unchanged."
            </p>
            <fieldset disabled=move || pending.get() || workspace_busy.get()
                style="border:0;padding:0;min-width:0">
                <button class="button" on:click=move |_| {
                    selected.set(roster.get_untracked().into_iter().map(|row| row.0).collect());
                }>"Select all constructs"</button>
                <button class="button" on:click=move |_| selected.set(BTreeSet::new())>
                    "Clear selection"
                </button>
                <p>{move || format!(
                    "{} selected · showing constructs {}–{} of {}",
                    selected.with(|s| s.len()),
                    (page.get() * 20 + 1).min(roster.with(|r| r.len())),
                    ((page.get() + 1) * 20).min(roster.with(|r| r.len())),
                    roster.with(|r| r.len()),
                )}</p>
                <For
                    each={move || roster.get().into_iter().skip(page.get() * 20).take(20).collect::<Vec<_>>()}
                    key=|row| row.0.clone()
                    children=move |(id, name)| {
                        let key = StoredValue::new(id);
                        view! {
                            <label><input type="checkbox"
                                prop:checked=move || selected.with(|rows| rows.contains(&key.get_value()))
                                on:change=move |event| selected.update(|rows| {
                                    let id = key.get_value();
                                    if event_target_checked(&event) { rows.insert(id); }
                                    else { rows.remove(&id); }
                                })/>{name}
                            </label>
                        }
                    }
                />
                <button class="button" disabled=move || page.get() == 0
                    on:click=move |_| page.update(|p| *p = p.saturating_sub(1))>"Previous"</button>
                <button class="button" disabled=move || { (page.get() + 1) * 20 >= roster.with(|r| r.len()) }
                    on:click=move |_| page.update(|p| *p += 1)>"Next"</button>
                <details><summary>"Primer options"</summary><PrimerOptionsForm value=form/></details>
                <button class="button primary" on:click=move |_| begin.run(())>
                    "Propose selected primers"
                </button>
            </fieldset>
            <button class="button" on:click=move |_| cancel.run(())>"Cancel / clear review"</button>
            <p role="status">{move || status.get()}</p>
            {move || progress.get().map(|p| view! {
                <p class="helper">{format!(
                    "{} / {} constructs · primer work {} · materialized {} bytes · retained {} bytes.",
                    p.next_index, p.total_rows, p.work_used, p.materialized_bases, p.retained_report_bytes,
                )}</p>
                <p class="helper">{format!(
                    "Saved-source admissions: {} / 32, {} bytes / 32 MiB (separately bounded).",
                    p.saved_source_admissions, p.saved_source_bytes,
                )}</p>
            })}
            <p>{move || format!(
                "Reviewed rows {}–{} of {}",
                (review_page.get() * 20 + 1).min(rows.with(|r| r.len())),
                ((review_page.get() + 1) * 20).min(rows.with(|r| r.len())), rows.with(|r| r.len()),
            )}</p>
            <button class="button" disabled=move || review_page.get() == 0
                on:click=move |_| review_page.update(|p| *p = p.saturating_sub(1))>
                "Previous results"
            </button>
            <button class="button" disabled=move || { (review_page.get() + 1) * 20 >= rows.with(|r| r.len()) }
                on:click=move |_| review_page.update(|p| *p += 1)>"Next results"</button>
            <For
                each={move || rows.get().into_iter().skip(review_page.get() * 20).take(20).collect::<Vec<_>>()}
                key=|row| row.construct_id.clone()
                children=move |row| {
                    let index = row.index;
                    let name = row.name.clone();
                    let state = match row.state {
                        native::State::DraftError => "incomplete construct settings",
                        native::State::Unsupported => "method not supported here",
                        native::State::Failed => "no applicable proposal",
                        native::State::Proposed => "proposal available",
                        native::State::NotEvaluatedLimit => "not evaluated: limit reached",
                    };
                    let note = row.message.clone().unwrap_or_default();
                    view! {
                        <div class="library-primer-row">
                            <strong>{name}</strong>{format!(" · {state}")}<span>{note}</span>
                            <button class="button" disabled=move || pending.get() || workspace_busy.get()
                                on:click=move |_| inspect.run(index)>"Inspect"</button>
                            <button class="button" disabled=move || pending.get() || workspace_busy.get()
                                on:click=move |_| choose.run((index, Choice::Skip))>"Skip"</button>
                            <span>{move || choices.with(|rows| match rows.get(index) {
                                Some(Choice::Skip) => "Skipped",
                                Some(Choice::Accept { .. }) => "Accepted",
                                _ => "Needs a decision",
                            })}</span>
                        </div>
                    }
                }
            />
            {move || inspection.get().map(|detail| {
                let index = detail.row.index;
                let eligible = detail.row.state == native::State::Proposed
                    && detail.row.status != Some(Status::Invalid);
                let incomplete = detail.row.status == Some(Status::Incomplete);
                let acknowledged = RwSignal::new(false);
                view! {
                    <section>
                        <ProposalDetails inspection=detail/>
                        <Show when=move || eligible>
                            <Show when=move || incomplete>
                                <label><input type="checkbox" prop:checked=move || acknowledged.get()
                                    on:change=move |event| acknowledged.set(event_target_checked(&event))/>
                                    "I reviewed the incomplete diagnostic; retain its limitations."
                                </label>
                            </Show>
                            <button class="button"
                                disabled=move || pending.get() || workspace_busy.get() || (incomplete && !acknowledged.get())
                                on:click=move |_| choose.run((index, Choice::Accept {
                                    acknowledge_incomplete: acknowledged.get_untracked(),
                                }))>"Accept this proposal"</button>
                        </Show>
                    </section>
                }
            })}
            <button class="button primary"
                disabled=move || pending.get() || workspace_busy.get()
                    || !progress.with(|p| p.as_ref().is_some_and(|p| p.finished))
                on:click=move |_| apply.run(())>"Apply accepted primers and save recovery"</button>
        </details>
    }
}

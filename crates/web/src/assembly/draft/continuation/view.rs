use super::model::{Capture, Preparation, Settings};
use crate::{
    assembly::draft::{assembly_strategy_view::AssemblyStrategyPicker, model::Draft},
    cloning::preparation::cloning_methods_model::Mode,
    history::{run_origin_model::PinnedOrigin, run_origin_view::SourceOriginPicker},
    platform::{analysis::NativeAnalysisSession, commit_lease::CommitLease},
};
use collagene_core::{documents::workspace::Workspace, material::lineage::EventBinding};
use leptos::prelude::*;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;

#[component]
pub(crate) fn SavedProductContinuation(
    event: EventBinding,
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
    on_close: Callback<()>,
    on_started: Callback<()>,
) -> impl IntoView {
    let event = StoredValue::new(event);
    let capture = RwSignal::new(None::<Arc<Capture>>);
    let pin = RwSignal::new(None::<PinnedOrigin>);
    let settings = RwSignal::new(Settings {
        recovery_name: "Previous assembly draft".into(),
        ..Default::default()
    });
    let status = RwSignal::new(String::new());
    let pending = RwSignal::new(false);
    let nonce = StoredValue::new_local(Rc::new(Cell::new(0u64)));
    let lease = StoredValue::new_local(Rc::new(CommitLease::default()));
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let transaction = StoredValue::new_local(Rc::new(RefCell::new(
        None::<crate::platform::storage::Transaction>,
    )));
    let alive = Arc::new(AtomicBool::new(true));
    let cancel = Callback::new(move |()| {
        nonce.with_value(|value| value.set(value.get().wrapping_add(1)));
        if let Some(worker) = worker.get_value() {
            worker.close();
        }
        worker.set_value(None);
        if let Some(tx) = transaction.with_value(|tx| tx.borrow().clone()) {
            let _ = tx.abort();
        } else if lease.with_value(|lease| lease.cancel_unstarted()) {
            workspace_busy.set(false);
        }
        pending.set(false);
    });
    let refresh = Callback::new(move |()| {
        if workspace_busy.get_untracked() {
            return;
        }
        cancel.run(());
        pin.set(None);
        let result = snapshot.run(()).and_then(|frame| {
            Capture::new(
                &frame,
                draft.get_untracked(),
                &event.get_value(),
                epoch.get_untracked(),
            )
        });
        match result {
            Ok(value) => {
                capture.set(Some(Arc::new(value)));
                status.set(
                    "Select and inspect the saved material, then choose its next preparation."
                        .into(),
                );
            }
            Err(error) => {
                capture.set(None);
                status.set(error);
            }
        }
    });
    // Finalization publishes its exact event before releasing the global save
    // lease. Capture once after that save finishes; never snapshot per keystroke.
    let initialized = RwSignal::new(false);
    Effect::new(move |_| {
        if !workspace_busy.get() && !initialized.get_untracked() {
            initialized.set(true);
            refresh.run(());
        }
    });
    let source = Memo::new(move |_| {
        capture.with(|value| value.as_ref().map(|value| value.source.source.clone()))
    });
    let selected = Memo::new(move |_| pin.get());
    let select_pin = Callback::new(move |selected: Option<PinnedOrigin>| {
        let saved = capture
            .get_untracked()
            .ok_or("Refresh the saved product first.")?;
        let frame = snapshot.run(())?;
        draft.with_untracked(|draft| saved.current(&frame, draft, epoch.get_untracked()))?;
        if selected
            .as_ref()
            .is_some_and(|pin| pin.event() != &saved.source.source.binding)
        {
            return Err("The material selection belongs to another saved product.".into());
        }
        pin.set(selected);
        Ok(())
    });
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        cancel.run(());
    });
    Effect::new(move |_| {
        let now = epoch.get();
        let valid = draft.with(|draft| {
            capture.with_untracked(|capture| {
                capture
                    .as_ref()
                    .is_none_or(|capture| capture.current_draft(draft, now).is_ok())
            })
        });
        if !valid {
            cancel.run(());
            pin.set(None);
            capture.set(None);
            status.set("The workspace or working draft changed. Refresh to inspect this exact saved event again.".into());
        }
    });
    // Any change to method, prep, name, or selected native origin cancels a
    // pending transaction before its commit point, without modifying the draft.
    Effect::new(move |_| {
        let _ = settings.get();
        let _ = pin.get();
        cancel.run(());
    });
    let start_alive = alive.clone();
    let start = Callback::new(move |()| {
        if pending.get_untracked() || workspace_busy.get_untracked() {
            return;
        }
        let prepared = (|| {
            let saved = capture
                .get_untracked()
                .ok_or("Refresh the saved product first.")?;
            let frame = snapshot.run(())?;
            draft.with_untracked(|draft| saved.current(&frame, draft, epoch.get_untracked()))?;
            let selected = pin
                .get_untracked()
                .ok_or("Choose an inspected saved-material origin.")?;
            let declared = settings.get_untracked();
            let handoff = saved.prepare(selected.clone(), declared.clone())?;
            let staged = draft
                .with_untracked(|draft| handoff.stage(&frame, draft, epoch.get_untracked()))?;
            let database = db.get_value().ok_or(
                "Browser recovery storage is unavailable; the current draft was not replaced.",
            )?;
            let encoder = Rc::new(NativeAnalysisSession::new()?);
            Ok::<_, String>((saved, selected, declared, frame, staged, database, encoder))
        })();
        let (saved, selected, declared, previous, staged, database, encoder) = match prepared {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let generation = nonce.get_value();
        generation.set(generation.get().wrapping_add(1));
        let token = generation.get();
        let lock = lease.get_value();
        if let Err(error) = lock.acquire(token) {
            status.set(error);
            return;
        }
        workspace_busy.set(true);
        save_generation.update(|value| *value = value.wrapping_add(1));
        worker.set_value(Some(encoder.clone()));
        pending.set(true);
        status.set("Saving the current draft and next assembly together…".into());
        let recovery_name = staged.recovery.name.clone();
        let alive = start_alive.clone();
        let pending_transaction = transaction.get_value();
        spawn_local(async move {
            let guard = || {
                if !alive.load(Ordering::Relaxed)
                    || generation.get() != token
                    || settings.get_untracked() != declared
                    || pin.get_untracked().as_ref() != Some(&selected)
                {
                    return Err("Continuation was cancelled or its choices changed.".into());
                }
                let current = snapshot.run(())?;
                draft.with_untracked(|draft| saved.current(&current, draft, epoch.get_untracked()))
            };
            let result = crate::workspace::workspace_commit::persist(
                &database,
                staged.workspace,
                previous,
                validate,
                encoder.clone(),
                guard,
                pending_transaction,
            )
            .await;
            match result {
                Ok(frame) => {
                    // Durable success outlives this panel's owner/visibility.
                    loaded.set(true);
                    message.set(format!("Previous raw design saved as ‘{recovery_name}’. Review preparation, additional sources and an independent intended construct for the next assembly."));
                    on_restore.run(frame);
                    on_started.run(());
                }
                Err(error) => {
                    if alive.load(Ordering::Relaxed) && generation.get() == token {
                        status.set(error);
                    }
                }
            }
            encoder.close();
            if lock.release(token) {
                workspace_busy.set(false);
            }
            if alive.load(Ordering::Relaxed) && generation.get() == token {
                pending.set(false);
                worker.set_value(None);
            }
        });
    });
    view! {
        <section class="assembly-continuation" aria-label="Continue with a saved product">
            <h3>"Use a saved product in another assembly"</h3>
            <p class="helper">"The current draft stays unchanged until you start. Its full editable state will be saved under the name below."</p>
            <button class="button" disabled=move || workspace_busy.get()
                on:click=move |_| refresh.run(())>"Refresh saved product"</button>
            <button class="button" disabled=move || workspace_busy.get()
                on:click=move |_| {cancel.run(());on_close.run(());}>"Keep working on current design"</button>
            <p role="status">{move || status.get()}</p>
            <fieldset disabled=move || workspace_busy.get() || pending.get()
                style="border:0;padding:0;min-width:0">
                <p>{move || source.get().map(|source|format!("{} · {} bp · {:?}",source.name,source.length,source.topology)).unwrap_or_default()}</p>
                <SourceOriginPicker source epoch get_workspace=snapshot selected on_select=select_pin/>
                <label>"Save current draft as"
                    <input maxlength="160" prop:value=move || settings.with(|s|s.recovery_name.clone())
                        on:input=move |event|settings.update(|s|s.recovery_name=event_target_value(&event))/>
                </label>
                <label>"Next assembly name"
                    <input maxlength="256" prop:value=move || settings.with(|s|s.next_name.clone())
                        on:input=move |event|settings.update(|s|s.next_name=event_target_value(&event))/>
                </label>
                <details><summary>"Next assembly method"</summary>
                    <AssemblyStrategyPicker group="continuation-strategy" action_label="Use this method" initial=Mode::Overlap on_start=Callback::new(move |mode| {
                        settings.update(|settings|settings.method=Some(mode));
                    })/>
                </details>
                <p>{move || settings.with(|settings|settings.method.map(|method|match method {
                    Mode::Overlap=>"Next method: overlap assembly",
                    Mode::Ligation=>"Next method: ordered ligation",
                    Mode::GoldenGate=>"Next method: Type IIS / Golden Gate",
                    Mode::Tailing=>"Next method: TA / GC cloning",
                    Mode::Recombination=>"Next method: BP/LR — select completed physical execution before using saved material.",
                }).unwrap_or("Choose a method, then click Use this method in the chooser."))}</p>
                <label>"Prepare this saved product"
                    <select prop:value=move || settings.with(|s|match s.preparation {
                        None=>"",Some(Preparation::WholeSavedMaterial)=>"whole",
                        Some(Preparation::ExactPcr)=>"pcr",Some(Preparation::CatalogDigest)=>"digest",
                    }) on:change=move |event|settings.update(|s|s.preparation=match event_target_value(&event).as_str(){
                        "whole"=>Some(Preparation::WholeSavedMaterial),"pcr"=>Some(Preparation::ExactPcr),
                        "digest"=>Some(Preparation::CatalogDigest),_=>None,
                    })>
                        <option value="">"Choose preparation…"</option>
                        <option value="whole">"Whole saved material (circular parents only in BP/LR)"</option>
                        <option value="pcr">"PCR — enter primers in the next design"</option>
                        <option value="digest">"Restriction digest — choose sites and fragment in the next design"</option>
                    </select>
                </label>
                <p class="helper">"Circular material is not linearized automatically. Original-strand region intent and actual saved strands remain separate; review both in the next design. No propagation, host modification, purification or experimental success is assumed."</p>
                <button class="button primary" disabled=move || pin.get().is_none()
                    on:click=move |_|start.run(())>"Save current draft and start next assembly"</button>
            </fieldset>
        </section>
    }
}

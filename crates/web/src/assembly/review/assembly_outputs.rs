//! Source-bound native exports of the currently reviewed cloning plan.
use collagene_core::{
    formats::oligos::Delimiter,
    planning::plan::DesignPlan,
    protocol::{request::Request, schema::AnalysisJob},
};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;
#[derive(Clone, Copy)]
enum Format {
    Csv,
    Tsv,
    Html,
    Pdf,
}
#[component]
pub fn AssemblyOutputs(
    capture: Callback<(), Result<(DesignPlan, Molecule), String>>,
    identity: Memo<(String, String)>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    let busy = RwSignal::new(false);
    let status = RwSignal::new(String::new());
    let generation = RwSignal::new(0u32);
    let task = StoredValue::new(None::<Arc<AtomicBool>>);
    let artifact = StoredValue::new_local(None::<crate::platform::analysis::PreparedArtifact>);
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
        if let Some(task) = task.get_value() {
            task.store(false, Ordering::Relaxed);
        }
        if let Some(artifact) = artifact.get_value() {
            artifact.cancel();
        }
    });
    Effect::new(move |_| {
        let _ = (identity.get(), epoch.get());
        generation.update(|value| *value = value.wrapping_add(1));
        if let Some(task) = task.get_value() {
            task.store(false, Ordering::Relaxed);
        }
        if let Some(artifact) = artifact.get_value() {
            artifact.cancel();
        }
        artifact.set_value(None);
        task.set_value(None);
        busy.set(false);
        status.set(String::new());
    });
    let export = Callback::new(move |format: Format| {
        if busy.get_untracked() {
            return;
        }
        let bound = identity.get_untracked();
        let bound_epoch = epoch.get_untracked();
        let (plan, target) = match capture.run(()) {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        if DesignPlan::revision(&plan) != bound.0 || target.revision() != bound.1 {
            status.set("Reviewed design changed.".into());
            return;
        }
        let (job, revision) = match format {
            Format::Csv | Format::Tsv => {
                let options = collagene_core::planning::oligos::Options::default();
                let delimiter = if matches!(format, Format::Csv) {
                    Delimiter::Comma
                } else {
                    Delimiter::Tab
                };
                let revision = match collagene_core::planning::oligos::export_revision(
                    &plan, &target, &options, delimiter,
                ) {
                    Ok(value) => value,
                    Err(error) => {
                        status.set(error.to_string());
                        return;
                    }
                };
                (
                    AnalysisJob::ExportPlanOligos {
                        plan,
                        target,
                        options,
                        delimiter,
                    },
                    revision,
                )
            }
            Format::Html => (
                AnalysisJob::ExportProtocolHtml { plan, target },
                bound.1.clone(),
            ),
            Format::Pdf => (
                AnalysisJob::ExportProtocolPdf { plan, target },
                bound.1.clone(),
            ),
        };
        let token = generation.get_untracked().wrapping_add(1);
        generation.set(token);
        let running = Arc::new(AtomicBool::new(true));
        task.set_value(Some(running.clone()));
        busy.set(true);
        status.set("Preparing export…".into());
        let alive = alive.clone();
        spawn_local(async move {
            let target_revision = bound.1.clone();
            let saving = alive.clone();
            let guard = move || {
                if !saving.load(Ordering::Relaxed)
                    || epoch.try_get_untracked() != Some(bound_epoch)
                    || identity.try_get_untracked().as_ref() != Some(&bound)
                    || generation.try_get_untracked() != Some(token)
                {
                    return Err("Reviewed design changed before export.".into());
                }
                let (plan, target) = capture.run(())?;
                if DesignPlan::revision(&plan) != bound.0 || target.revision() != bound.1 {
                    return Err("Reviewed design changed before export.".into());
                }
                Ok(())
            };
            let outcome = async {
                let prepared = crate::platform::analysis::prepare_artifact_cancellable(
                    Request {
                        id: token,
                        revision,
                        job,
                    },
                    running,
                )
                .await?;
                guard()?;
                if prepared.metadata().source_revision.as_str() != target_revision {
                    return Err("Export belongs to another target.".into());
                }
                artifact.set_value(Some(prepared.clone()));
                let filename = prepared.save(&guard).await?;
                artifact.set_value(None);
                Ok::<String, String>(format!("Saved {filename}"))
            }
            .await;
            if !alive.load(Ordering::Relaxed)
                || generation.try_get_untracked() != Some(token)
                || epoch.try_get_untracked() != Some(bound_epoch)
            {
                return;
            }
            busy.set(false);
            task.set_value(None);
            status.set(outcome.unwrap_or_else(|error| error));
        });
    });
    view! {<section class="assembly-outputs"><h3>"Outputs"</h3><div class="assembly-output-actions">
        <button class="button secondary" disabled=move||busy.get() on:click=move |_|export.run(Format::Csv)>"Oligos CSV"</button>
        <button class="button secondary" disabled=move||busy.get() on:click=move |_|export.run(Format::Tsv)>"Oligos TSV"</button>
        <button class="button secondary" disabled=move||busy.get() on:click=move |_|export.run(Format::Html)>"Steps HTML"</button>
        <button class="button secondary" disabled=move||busy.get() on:click=move |_|export.run(Format::Pdf)>"Steps PDF"</button>
        <button class="text-tool" disabled=move||!busy.get() on:click=move |_|{generation.update(|value|*value=value.wrapping_add(1));if let Some(task)=task.get_value(){task.store(false,Ordering::Relaxed);}if let Some(artifact)=artifact.get_value(){artifact.cancel();}artifact.set_value(None);busy.set(false);status.set("Export cancelled.".into());}>"Cancel export"</button>
    </div><p role="status">{move ||status.get()}</p></section>}
}

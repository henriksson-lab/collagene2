//! Source-pinned portable map export; native sessions retain generated payloads.
use crate::io::map_export_model::Capture;
use crate::io::map_export_model::Prepared;
use crate::io::map_export_model::RenderRequest;
use crate::io::map_export_model::Rendered;
use crate::io::map_export_model::Snapshot;
use collagene_core::output::raster::{Format, PngOptions};
use leptos::prelude::*;
use std::{
    future::Future,
    pin::Pin,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;
pub type LocalResult<T> = Pin<Box<dyn Future<Output = Result<T, String>>>>;
/// One isolated, timeout-bounded native Rust worker per explicit preparation.
pub struct RenderedExport {
    pub rendered: Rendered,
    pub artifact: crate::platform::analysis::PreparedArtifact,
}
struct PreparedExport {
    prepared: Prepared,
    artifact: crate::platform::analysis::PreparedArtifact,
}
pub fn native_renderer() -> Callback<RenderRequest, LocalResult<RenderedExport>> {
    let counter = Arc::new(std::sync::atomic::AtomicU32::new(1));
    Callback::new(
        move |request: RenderRequest| -> LocalResult<RenderedExport> {
            let id = counter.fetch_add(1, Ordering::Relaxed);
            Box::pin(async move {
                use collagene_core::protocol::{
                    request::Request,
                    schema::{AnalysisJob, AnalysisResult},
                };
                let context = request.context_revision.clone();
                let source_revision = request.source_revision.clone();
                let format = request.format;
                let artifact = crate::platform::analysis::prepare_artifact(Request {
                    id,
                    revision: context.clone(),
                    job: AnalysisJob::RenderMap {
                        request: collagene_core::output::map_export::Request {
                            source: request.source,
                            source_revision: source_revision.clone(),
                            restriction_sites: request.restriction_sites,
                            format,
                        },
                    },
                })
                .await?;
                let meta = artifact.metadata();
                if meta.context_revision.as_str() != context
                    || meta.source_revision.as_str() != source_revision
                    || meta.mime.as_str() != format.mime_type()
                {
                    return Err("Map export belongs to another captured view.".into());
                }
                let rendered = Rendered {
                    source_revision,
                    context_revision: context,
                    format,
                    bytes: meta.bytes,
                    warnings: meta
                        .warnings
                        .iter()
                        .map(|w| w.as_str().to_string())
                        .collect(),
                };
                Ok(RenderedExport { rendered, artifact })
            })
        },
    )
}

/// The renderer callback must use a worker/native adapter, not synchronous SVG
/// drawing in an event handler. Snapshot reads the exact live document AND view.
#[component]
pub fn MapExportDialog(
    snapshot: Callback<(), Result<Snapshot, String>>,
    render: Callback<RenderRequest, LocalResult<RenderedExport>>,
    on_saved: Callback<String>,
) -> impl IntoView {
    let opening = StoredValue::new(snapshot.run(()));
    let format = RwSignal::new(Format::Svg);
    let png_width = RwSignal::new(1600u32);
    let prepared = RwSignal::new_local(None::<Arc<PreparedExport>>);
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u64);
    let status = RwSignal::new(String::new());
    let alive = Arc::new(AtomicBool::new(true));
    let cleanup = alive.clone();
    on_cleanup(move || {
        cleanup.store(false, Ordering::Relaxed);
    });
    let current = Callback::new(move |()| -> Result<Capture, String> {
        let selected = match format.get_untracked() {
            Format::Svg => Format::Svg,
            Format::Png(_) => Format::Png(PngOptions {
                width: png_width.get_untracked(),
            }),
        };
        let captured = Capture::new(snapshot.run(())?, selected)?;
        Capture::new(opening.get_value()?, selected)?.matches(captured.snapshot.clone())?;
        Ok(captured)
    });
    let prepare = {
        let alive = alive.clone();
        move |_| {
            if busy.get_untracked() {
                return;
            }
            prepared.set(None);
            status.set(String::new());
            let capture = match current.run(()) {
                Ok(capture) => capture,
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            busy.set(true);
            let alive = alive.clone();
            spawn_local(async move {
                let reply = render.run(capture.request()).await;
                if !alive.load(Ordering::Relaxed) || generation.try_get_untracked() != Some(token) {
                    return;
                }
                busy.set(false);
                let result = (|| {
                    capture.matches_capture(&current.run(())?)?;
                    let reply = reply?;
                    let prepared = capture.accept(reply.rendered)?;
                    Ok::<_, String>(PreparedExport {
                        prepared,
                        artifact: reply.artifact,
                    })
                })();
                match result {
                    Ok(value) => prepared.set(Some(Arc::new(value))),
                    Err(error) => status.set(error),
                }
            });
        }
    };
    let save = {
        let alive = alive.clone();
        move |_| {
            if busy.get_untracked() {
                return;
            }
            let Some(value) = prepared.get_untracked() else {
                return;
            };
            if let Err(error) = current
                .run(())
                .and_then(|now| value.prepared.capture.matches_capture(&now))
            {
                prepared.set(None);
                status.set(error);
                return;
            }
            let artifact = value.artifact.clone();
            busy.set(true);
            let token = generation.get_untracked();
            let guard_capture = value.prepared.capture.clone();
            let saving = alive.clone();
            let completion = alive.clone();
            let description = format!(
                "Saved {} map of {} · document {} · event {}.",
                value.prepared.capture.format.extension().to_uppercase(),
                value.prepared.capture.snapshot.source.name,
                value.prepared.capture.snapshot.event.document_id,
                value.prepared.capture.snapshot.event.event_id
            );
            spawn_local(async move {
                let result = artifact
                    .save(move || {
                        if !saving.load(Ordering::Relaxed)
                            || generation.try_get_untracked() != Some(token)
                        {
                            return Err("Map export dialog changed before save.".into());
                        }
                        guard_capture.matches_capture(&current.run(())?)
                    })
                    .await;
                if result.is_ok() {
                    on_saved.run(description.clone());
                }
                if !completion.load(Ordering::Relaxed) || busy.try_get_untracked().is_none() {
                    return;
                }
                busy.set(false);
                match result {
                    Ok(_) => {
                        status.set(description);
                        prepared.set(None);
                    }
                    Err(error) => status.set(error),
                }
            });
        }
    };
    view! {<section class="map-export-dialog">
        <h3>"Export map"</h3>
        <p>"Export a standalone SVG or PNG reference map of the whole document. Annotations and supplied restriction coordinates describe the source; they do not verify experimental cleavage or cloning outcomes."</p>
        <p class="helper">"The portable renderer uses its own canonical orientation and feature/label layout. Viewport rotation, zoom, selected-range shading, hidden-feature filters, search/PCR overlays and hovered-site highlights are not reproduced. Displayed restriction-site filters are preserved when supplied. The source, event and current view must remain unchanged until save admission."</p>
        <p class="helper">"Rendering is bounded to 512 features, 4096 feature spans, 32 feature labels and 64 printed restriction labels. Additional annotations may be omitted or abbreviated; review renderer warnings below. The native workspace retains full annotations."</p>
        <label>"Format "<select disabled=move||busy.get() on:change=move|event|{prepared.set(None);format.set(if event_target_value(&event)=="png"{Format::Png(PngOptions{width:png_width.get_untracked()})}else{Format::Svg});}>
            <option value="svg">"SVG vector"</option><option value="png">"PNG image"</option>
        </select></label>
        <Show when=move||matches!(format.get(),Format::Png(_))><label>"Width in pixels "<input type="number" min="16" max="4096" prop:value=move||png_width.get() disabled=move||busy.get() on:input=move|event|{prepared.set(None);png_width.set(event_target_value(&event).parse().unwrap_or(0));}/></label><p class="helper">"Height preserves the diagram's aspect ratio. Maximum 4096 pixels per side and 4 million pixels total. PNG uses the bundled font; unrepresentable label characters are visibly escaped and reported."</p></Show>
        <button class="button secondary" disabled=move||busy.get() on:click=prepare>"Prepare image"</button>
        {move||prepared.get().map(|value|view!{<div>
            <p>{format!("{} · {} bytes · source {}",value.prepared.filename(),value.prepared.rendered.bytes,value.prepared.capture.snapshot.event.revision)}</p>
            <ul>{value.prepared.rendered.warnings.iter().cloned().map(|warning|view!{<li>{warning}</li>}).collect_view()}</ul>
            <button class="button primary" disabled=move||busy.get() on:click=save.clone()>"Save image"</button>
        </div>})}
        <p role="status" aria-live="polite">{move||status.get()}</p>
    </section>}
}

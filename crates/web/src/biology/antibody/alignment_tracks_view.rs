//! Compact controls for retained per-row analysis and independent visibility.
use super::{alignment_tracks::AlignmentTracks, antibody_overlay};
use crate::viewer::alignment::alignment_view::AlignmentRevision;
use leptos::prelude::*;

#[component]
pub fn AlignmentTrackControls(
    tracks: RwSignal<AlignmentTracks>,
    alignment: Memo<Option<AlignmentRevision>>,
    focused: RwSignal<(usize, usize)>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    let status = RwSignal::new(String::new());
    let export_candidate = RwSignal::new(0usize);
    let prepare = Callback::new(move |request| {
        alignment.with_untracked(|current| {
            let current = current.as_ref().ok_or("Open an alignment first.")?;
            tracks.with_untracked(|t| {
                t.export_visible(
                    epoch.get_untracked(),
                    &current.revision,
                    current.doc(),
                    request,
                )
            })
        })
    });
    view! {
        <Show when=move || tracks.with(|t| t.rows().next().is_some())>
            <details class="alignment-rows">
                <summary>"Retained antibody / TCR row tracks"</summary>
                <p class="helper">"Each analyzed row retains its own reference scope, numbering, regions and candidate. Changing focus or analysis settings does not reinterpret other rows. Removing or changing the alignment clears these tracks."</p>
                <label class="check-row">
                    <input type="checkbox" prop:checked=move || tracks.with(|t| t.visible)
                        on:change=move |event| tracks.update(|t| t.visible = event_target_checked(&event))/>
                    "Show row tracks"
                </label>
                {move || {
                    let Some(current) = alignment.get() else { return ().into_any(); };
                    let entries = tracks.with(|t| t.rows().map(|(id, row)| (id.clone(), row.clone())).collect::<Vec<_>>());
                    entries.into_iter().filter_map(|(id, row)| {
                        let index = current.doc().rows.iter().position(|r| r.id == id)?;
                        let label = current.doc().rows[index].identifier.clone();
                        let visibility_id = id.clone();
                        let selection_id = id.clone();
                        let selection_value_id = id.clone();
                        let remove_id = id;
                        let selection = &row.report.analysis.selection;
                        let scope = super::antibody_model::reference_label(&row.report.analysis.evidence.options.references);
                        let detail = format!("{} · {} · {}", antibody_overlay::scheme_label(&selection.numbering_scheme), antibody_overlay::definition_label(&selection.region_definition), scope);
                        let choices = row.report.analysis.tracks.iter().enumerate().map(|(i, track)| view! {
                            <option value=i.to_string()>{format!("{} · {:?} · {} unassigned", i + 1, track.locus, track.unassigned_residues)}</option>
                        }).collect_view();
                        Some(view! {
                            <div class="alignment-row">
                                <label class="check-row">
                                    <input type="checkbox" checked=row.visible
                                        on:change=move |event| tracks.update(|t| t.set_visible(&visibility_id, event_target_checked(&event)))/>
                                    {label}
                                </label>
                                <span class="helper">{detail}</span>
                                <label>"Candidate"
                                    <select disabled=row.report.analysis.tracks.is_empty()
                                        prop:value=move || tracks.with(|t| t.row(&selection_value_id).map(|r| r.candidate.to_string()).unwrap_or_default())
                                        on:change=move |event| {
                                            let result = event_target_value(&event).parse::<usize>().map_err(|_| "Choose a candidate.".to_string()).and_then(|index| {
                                                let mut result = Ok(());
                                                tracks.update(|t| result = t.select(&selection_id, index));
                                                result
                                            });
                                            if let Err(error) = result { status.set(error); }
                                        }>{choices}</select>
                                </label>
                                <button class="text-tool" on:click=move |_| focused.update(|f| f.0 = index)>"Focus row"</button>
                                <button class="text-tool" on:click=move |_| tracks.update(|t| t.remove(&remove_id))>"Remove track"</button>
                            </div>
                        })
                    }).collect_view().into_any()
                }}
                <super::track_exports::TrackExports candidate=export_candidate status=status
                    disabled=Signal::derive(move || !tracks.with(|t| t.has_visible())) prepare=prepare multiple=true/>
                <p class="helper" role="status">{move || status.get()}</p>
            </details>
        </Show>
    }
}

//! Compact source roster and explicitly reviewed multiple-source assignment.
use super::model::{BulkReview, CaptureRequest};
use crate::{
    assembly::draft::model::{CapturedSource, Draft, selector_label},
    sources::identity::SourceInfo,
};
use collagene_core::planning::combinatorial::MAX_BINS;
use collagene_model::Alphabet;
use leptos::prelude::*;
use std::sync::Arc;

#[component]
pub(crate) fn SourceOrderControls(
    draft: crate::workspace::drafts::State<Draft>,
    sources: Memo<Vec<SourceInfo>>,
    epoch: RwSignal<u64>,
    locked: Memo<bool>,
    capture_sources: Callback<CaptureRequest, Result<Vec<Arc<CapturedSource>>, String>>,
    status: RwSignal<String>,
) -> impl IntoView {
    let editing_locked =
        Memo::new(move |_| locked.get() || draft.with(|draft| draft.alternatives.is_some()));
    let roles =
        Memo::new(move |_| draft.with(|draft| draft.methods.role_ids(draft.slots.len()).ok()));
    let move_to = RwSignal::new(String::new());
    let add_count = RwSignal::new("1".to_string());
    let query = RwSignal::new(String::new());
    let source_page = RwSignal::new(0usize);
    let queue = RwSignal::new(Vec::<SourceInfo>::new());
    let review = RwSignal::new(None::<Arc<BulkReview>>);
    Effect::new(move |_| {
        epoch.get();
        queue.set(Vec::new());
        review.set(None);
    });
    let apply = Callback::new(move |(): ()| {
        if editing_locked.get_untracked() {
            return;
        }
        let Some(held) = review.get_untracked() else {
            return;
        };
        let prepared = draft.with_untracked(|draft| {
            if !held.current(draft, epoch.get_untracked(), &sources.get_untracked()) {
                return Err(
                    "Assignment is stale; review its exact rows and source events again.".into(),
                );
            }
            draft.source_capture_request(held.sources.clone(), None)
        });
        let result = prepared
            .and_then(|request| capture_sources.run(request))
            .and_then(|captures| {
                draft.with_untracked(|draft| {
                    held.apply(
                        draft,
                        epoch.get_untracked(),
                        &sources.get_untracked(),
                        captures,
                    )
                })
            });
        match result {
            Ok(next) => {
                if let Err(error) = draft.replace(next) {
                    status.set(error);
                    return;
                }
                review.set(None);
                queue.set(Vec::new());
                status.set("Sources assigned. Review each region, orientation and PCR preparation before building the intended construct.".into());
            }
            Err(error) => status.set(error),
        }
    });
    view! {
        <section class = "assembly-source-order" aria - label = "Ordered assembly sources">
            <div class = "assembly-source-order-scroll">
                <table><thead><tr><th>"Order / role"</th><th>"Source and region"</th><th>"Preparation"</th></tr></thead>
                    <tbody>
                        <For each = move || draft.with(|draft|(0..draft.slots.len()).collect::<Vec<_>>()) key = |index| *index children = move |index| view! {
                            <tr class:active = move || draft.with(|draft| draft.active_slot == index)>
                                <td><button class = "text-tool" aria - pressed = move || draft.with(|draft| draft.active_slot == index)
                                    on:click = move |_| { let _ = draft.edit(|draft| if index<draft.slots.len() {
                                        draft.active_slot = index;
                                    }); }>
                                    {move || draft.with(|draft| format!("{}. {}", index + 1, draft.slots.get(index).map(|slot| slot.label.as_str()).unwrap_or("Removed row")))}
                                </button><small> {move || roles.with(|roles| roles.as_ref().and_then(|roles| roles.get(index)).map(|role| role.role.clone()).unwrap_or_default())}</small></td>
                                <td> {move || draft.with(|draft| {
                                    draft.slots.get(index).and_then(|slot| slot.captured.as_ref().map(|capture|(slot, capture))).map(|(slot, capture)| format!("{} · {}", capture.source.name, selector_label(&slot.selector)))
                                        .unwrap_or_else( || "Choose source…".into())
                                })}<small> {move || draft.with(|draft| draft.slots.get(index).and_then(|slot| slot.captured.as_ref()).map(|capture| {
                                    if sources.with(|sources| sources.iter().any(|source| source.binding == capture.source.binding)) {"Pinned current event"} else {"Pinned historical event"}
                                }).unwrap_or("Unassigned"))}</small></td>
                                <td> {move || draft.with(|draft| draft.methods.rows.get(index).map(|row| row.summary()).unwrap_or_default())}</td>
                            </tr>
                        }/>
                    </tbody>
                </table>
            </div>
            <details class = "assembly-fragment-options"><summary>"Arrange and add sources"</summary>
                <p class = "helper">"Moving or adding sources resets junction declarations. Source preparations and stable roles travel with their rows."</p>
                <Show when = move || draft.with(|draft| draft.alternatives.is_some())><p class = "helper">"Use the library's source-choice controls while a library is active."</p></Show>
                <label>"Move active source to row"
                    <input maxlength = "2" inputmode = "numeric" prop:value = move || move_to.get() on:input = move |event| move_to.set(event_target_value(&event))/>
                </label>
                <button class = "text-tool" disabled = move || editing_locked.get() || draft.with(|draft| draft.alternatives.is_some())
                    on:click = move |_| {
                        let result = draft.with_untracked(|draft| {
                            let target = move_to.get_untracked().parse::<usize>().ok()
                        .and_then(|value| value.checked_sub(1))
                        .ok_or("Enter an existing row number.")?;
                            draft.moved_source(draft.active_slot, target)
                        });
                        if let Err(error) = result.and_then(|next| draft.replace(next)) { status.set(error); }
                    }>"Move source"</button>
                <label>"Add unassigned rows"
                    <input maxlength = "2" inputmode = "numeric" prop:value = move || add_count.get() on:input = move |event| add_count.set(event_target_value(&event))/>
                </label>
                <button class = "text-tool" disabled = move || editing_locked.get() || draft.with(|draft| draft.alternatives.is_some())
                    on:click = move |_| {
                        let result = draft.with_untracked(|draft| {
                            let count = add_count.get_untracked().parse::<usize>().map_err(|_| "Enter a bounded number of new rows.")?;
                            draft.appended_source_slots(count)
                        });
                        if let Err(error) = result.and_then(|next| draft.replace(next)) { status.set(error); }
                    }>"Add rows"</button>
                <details><summary>"Assign several retained sequences"</summary>
                    <p class = "helper">"Choose sources in order, then review their destination rows. Only untouched empty rows are filled; the rest are appended. Existing preparations and paired strands are preserved. Whole sequences declare reference contributions; PCR, digest or saved material preparation still requires review."</p>
                    <label>"Find source"
                        <input maxlength = "256" prop:value = move || query.get() on:input = move |event| {
                            query.set(event_target_value(&event));
                            source_page.set(0);
                        }/>
                    </label>
                    {
                        move || {
                            let filter = query.get().to_lowercase();
                            sources.with(|sources| sources.iter().filter(|source| source.alphabet == Alphabet::Dna && source.length>0 && source.name.to_lowercase().contains(&filter))
                            .skip(source_page.get()*20).take(20).cloned().collect::<Vec<_>>()).into_iter().map(|source| {
                                let source = StoredValue::new(source);
                                view! {
                                    <label class = "checkbox-label"><input type = "checkbox"
                                        disabled = move || editing_locked.get() || queue.with(|queue| queue.len() >= MAX_BINS && !queue.contains(&source.get_value()))
                                        prop:checked = move || queue.with(|queue| queue.contains(&source.get_value()))
                                        on:change = move |event| {
                                            let selected = source.get_value();
                                            queue.update(|queue| {
                                                if event_target_checked(&event) {
                                                    if queue.len() < MAX_BINS && !queue.contains(&selected) {
                                                        queue.push(selected);
                                                    }
                                                }
                                                else {
                                                    queue.retain(|existing| existing != &selected);
                                                }
                                            });
                                            review.set(None);
                                        }/>
                                        {source.with_value(|source| format!("{} · {} bases · event {}", source.name, source.length, source.binding.event_id.chars().take(12).collect::<String>()))}
                                    </label>
                                }
                            }).collect_view()
                        }
                    }
                    <button class = "text-tool" disabled = move || source_page.get() == 0 on:click = move |_| source_page.update(|page| *page = page.saturating_sub(1))>"Previous sources"</button>
                    <button class = "text-tool" disabled = move || {
                        let filter = query.get().to_lowercase();
                        sources.with(|sources| sources.iter().filter(|source| source.alphabet == Alphabet::Dna && source.length>0 && source.name.to_lowercase().contains(&filter)).count()) <= (source_page.get() + 1)*20
                    } on:click = move |_| source_page.update(|page| *page += 1)>"Next sources"</button>
                    <h4>"Chosen order"</h4>
                    {
                        move || queue.get().into_iter().enumerate().map(|(index, source)| view! {
                            <p> {format!("{}. {}", index + 1, source.name)}
                            <button class = "text-tool" disabled = index == 0 on:click = move |_| {
                                queue.update(|queue| if index>0 && index<queue.len() {
                                    queue.swap(index, index - 1);
                                });
                                review.set(None);
                            }>"Earlier"</button>
                            <button class = "text-tool" disabled = move || queue.with(|queue| index + 1 >= queue.len()) on:click = move |_| {
                                queue.update(|queue| if index + 1<queue.len() {
                                    queue.swap(index, index + 1);
                                });
                                review.set(None);
                            }>"Later"</button>
                        </p>
                        }).collect_view()
                    }
                    <button class = "button secondary" disabled = move || editing_locked.get() || queue.with(Vec::is_empty)
                        on:click = move |_| {
                            let result = draft.with_untracked(|draft| BulkReview::prepare(draft, epoch.get_untracked(), queue.get_untracked()));
                            match result {Ok(value) => review.set(Some(Arc::new(value))), Err(error) => status.set(error)}
                        }>"Review assignment"</button>
                    {
                        move || review.get().map(|held| {
                            let current = draft.with(|draft| sources.with(|sources| held.current(draft, epoch.get(), sources)));
                            view! {
                            <details open><summary>"Confirm exact source assignments"</summary>
                                {held.sources.iter().zip(&held.targets).map(|(source, index)| view! {
                                    <p title = format!("Document {} · event {} · revision {}", source.binding.document_id, source.binding.event_id, source.binding.revision)>
                                        {format!("Row {} ← {} · event {}", index + 1, source.name, source.binding.event_id.chars().take(12).collect::<String>())}
                                    </p>
                                }).collect_view()}
                                <p class = "helper">"Whole reference, forward orientation, default PCR preparation. No saved origin is selected or physical fragment inferred."</p>
                                <p class = "helper"> {format!("{} existing junction declarations will be reset; review the intended path after assigning sources.", held.before.junction_edits.len())}</p>
                                <button class = "button primary" disabled = move || editing_locked.get() || !current on:click = move |_| apply.run(())>"Assign these sources"</button>
                                <button class = "text-tool" on:click = move |_| review.set(None)>"Cancel assignment"</button>
                                <Show when = move || !current><p role = "alert">"Source events or settings changed; review again."</p></Show>
                            </details>
                        }
                        })
                    }
                </details>
            </details>
        </section>
    }
}

use super::{assembly_standard_model::StandardDraft, model::Draft};
use collagene_core::cloning::assembly::standards::{
    self,
    declaration::{PartAxis, ProfileRef},
};
use leptos::prelude::*;

fn captured_source_name(
    draft: &Draft,
    event: &collagene_core::material::lineage::EventBinding,
) -> String {
    draft
        .slots
        .iter()
        .flat_map(|slot| slot.captured.iter().chain(slot.anneal_bottom.iter()))
        .find(|captured| captured.source.binding == *event)
        .map(|captured| captured.source.name.clone())
        .unwrap_or_else(|| "Retained source version".into())
}

#[component]
pub(crate) fn AssemblyStandardControls(
    draft: crate::workspace::drafts::State<Draft>,
    locked: Memo<bool>,
) -> impl IntoView {
    let catalogue = StoredValue::new(standards::catalogue().map_err(|error| error.to_string()));
    let choice = RwSignal::new(String::new());
    let phase = RwSignal::new(String::new());
    let review_index = RwSignal::new(0usize);
    let row_page = RwSignal::new(0usize);
    Effect::new(move |_| {
        review_index.get();
        row_page.set(0);
    });
    Effect::new(move |_| {
        let count = draft.with(|d| {
            d.methods
                .standard
                .as_ref()
                .map(|s| s.reviews.len())
                .unwrap_or(0)
        });
        if review_index.get_untracked() >= count {
            review_index.set(0);
        }
    });
    let status = RwSignal::new(String::new());
    let bind = Callback::new(move |()| {
        if locked.get_untracked() {
            return;
        }
        let result = draft.with_untracked(|current| {
            let profiles = catalogue.get_value()?;
            let selected = profiles
                .iter()
                .find(|p| p.profile_id == choice.get_untracked())
                .ok_or("Choose an installed scoped part profile.")?;
            if !selected
                .definition
                .phases
                .iter()
                .any(|p| p.id == phase.get_untracked())
            {
                return Err("Choose an explicit profile phase.".into());
            }
            if current
                .methods
                .standard
                .as_ref()
                .is_some_and(|s| s.reviews.len() >= 96)
            {
                return Err("At most 96 phase reviews.".into());
            }
            let roles = current.methods.role_ids(current.slots.len())?;
            let standard = StandardDraft::capture(
                current,
                ProfileRef {
                    profile_id: selected.profile_id.clone(),
                    profile_identity: selected.profile_identity.clone(),
                },
                phase.get_untracked(),
            )?;
            Ok::<_, String>((standard, roles))
        });
        match result {
            Ok((standard, roles)) => {
                let mut next = draft.get_untracked();
                let selected = if let Some(existing) = &mut next.methods.standard {
                    existing.install_review(standard, None)
                } else {
                    next.methods.standard = Some(standard);
                    Ok(0)
                };
                match selected.and_then(|index| {
                    next.methods.source_roles = Some(roles);
                    draft.replace(next).map(|()| index)
                }) {
                    Ok(index) => {
                        review_index.set(index);
                        row_page.set(0);
                        status.set("Phase review captured.".into());
                    }
                    Err(error) => status.set(error),
                }
            }

            Err(error) => status.set(error),
        }
    });
    view! {
           <details class = "assembly-source-details">
               <summary>"Assembly format phases (advisory)"</summary>
               <p class = "helper">
                   "Check the ordered parts against a selected sequence-format profile.
                   This is advisory; it does not verify physical compatibility or biological function."
               </p>
               <label>"Installed source-part profile"
                   <select disabled = move || locked.get() prop:value = move || choice.get()
                       on:change = move |event| {
                           choice.set(event_target_value(&event));
                           phase.set(String::new());
                       }>
                       <option value = "">"Choose a scoped profile…"</option>
                       {catalogue.with_value(|value| value.as_ref().ok()
                           .map(|profiles| profiles.iter()
                           .map(|p| view! {
                           <option value = p.profile_id.clone()> {p.name.clone()}</option>
                       }).collect_view()))}
                   </select>
               </label>
               {catalogue.with_value(|value| value.as_ref().err().map(|error| view! { <p role = "alert"> {error.clone()}</p> }))}
               {move || catalogue.with_value(|value| value.as_ref().ok().and_then(|profiles| {
                   profiles.iter().find(|p| p.profile_id == choice.get()).map(|profile| view! {
                       <p class = "helper"> {profile.scope.clone()}</p>
                       <details><summary>"Profile source and data identity"</summary>
                           <p> {format!("{} · profile {} · catalogue {} / {}", profile.profile_id, profile.profile_identity, profile.catalog_pin.edition,
                               profile.catalog_pin.content_hash)}</p>
                           {profile.definition.limitations.iter().map(|text| view! { <p class = "helper"> {text.clone()}</p> }).collect_view()}
                       </details>
                   })
               }))}
               <label>"Profile phase"
                   <select disabled = move || locked.get() prop:value = move || phase.get()
                       on:change = move |event| phase.set(event_target_value(&event))>
                       <option value = "">"Choose phase…"</option>
                       {move || catalogue.with_value(|value| value.as_ref().ok()
                           .and_then(|profiles| profiles.iter()
                           .find(|p| p.profile_id == choice.get()).map(|p| p.definition.phases.iter()
                               .map(|p| view! {
                               <option value = p.id.clone()> {p.name.clone()}</option>
                           }).collect_view())))}
                   </select>
               </label>
               <label>"Editing phase review"
                   <select prop:value = move || review_index.get().to_string()
                       on:change = move |event| {
                           if let Ok(index) = event_target_value(&event).parse::<usize>() {
                               review_index.set(index);
                           }
                       }>
                       {move || draft.with(|d| d.methods.standard.as_ref()
                           .map(|s| s.reviews.iter().enumerate()
                           .map(|(index, r)| view! {
                           <option value = index.to_string()> {format!("{} · {} · {}", r.id, r.profile.profile_id, r.phase_id)}</option>
                       }).collect_view()))}
                   </select>
               </label>
               <button disabled = move || locked.get() on:click = move |_| bind.run(())>
                   "Add phase review bound to current parts"
               </button>
               <button disabled = move || locked.get() on:click = move |_| {
                   let result = draft.with_untracked(|current| {
                       let review = current.methods.standard.as_ref()
                           .and_then(|s| s.reviews.get(review_index.get_untracked()))
                           .ok_or("Choose a phase review first.")?;
                       StandardDraft::capture(current, review.profile.clone(), review.phase_id.clone())
                   });
                   match result {
                       Ok(fresh) => {
                           let mut next = draft.get_untracked();
                           let result = next.methods.standard.as_mut().ok_or("The standard is unavailable.".to_owned())
                               .and_then(|standard| standard.install_review(fresh, Some(review_index.get_untracked())))
                               .and_then(|_| draft.replace(next));
                           if let Err(error) = result { status.set(error); }
                       },
                       Err(error) => status.set(error),
                   }
               }>"Rebind selected phase (clears its boundaries)"</button>
               <button disabled = move || locked.get() on:click = move |_| {
                   let mut next = draft.get_untracked();
                   let result = (|| -> Result<(), String> {
                       if let Some(standard) = &mut next.methods.standard {
                           let index = review_index.get_untracked();
                           if index < standard.reviews.len() { standard.remove_review(index)?; }
                           if standard.reviews.is_empty() { next.methods.standard = None; }
                       }
                       draft.replace(next)
                   })();
                   match result { Ok(()) => review_index.set(0), Err(error) => status.set(error) }
               }>"Remove selected phase"</button>
               <button disabled = move || locked.get() || draft.with(|d| d.methods.standard.is_none())
                   on:click = move |_| {let _=draft.edit(|d| d.methods.standard = None);}>"Clear declared standard"</button>
               <p role = "status"> {move || status.get()}</p>
               {
                   move || draft.with(|d| d.methods.standard.as_ref().map(|standard| {
                       let state = standard.validate_storage()
                       .map(|_| "Source and preparation bindings are checked during method review. Rebind after changing a source or preparation.".to_string()).unwrap_or_else(|error| error);
                       view! { <p class = "helper"> {state}</p> }
                   }))
               }
               <For each = move || draft.with(|d| d.methods.standard.as_ref()
                   .and_then(|s| s.reviews.get(review_index.get()))
                   .map(|r| r.rows.iter().skip(row_page.get()*8).take(8)
                       .map(|r| r.id.clone()).collect::<Vec<_>>()).unwrap_or_default()) key = |role| role.clone() children = move |role| {
                           let role = StoredValue::new(role);
                           view! {
                               <details class = "assembly-source-details">
                           <summary> {role.get_value()}</summary>
                           <label><input type = "checkbox" disabled = move || locked.get()
                               prop:checked = move || draft.with(|d| d.methods.standard.as_ref()
                                   .and_then(|s| s.reviews.get(review_index.get()))
                                   .and_then(|r| r.rows.iter().find(|r| r.id == role.get_value()))
                                       .is_some_and(|r| r.included))
                               on:change = move |e| draft.input(&e, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                   .and_then(|s| s.reviews.get(review_index.get()))
                                   .and_then(|r| r.rows.iter().find(|r| r.id == role.get_value()))
                                       .is_some_and(|r| r.included))), |d| if let Some(r) = d.methods.standard.as_mut()
                                   .and_then(|s| s.reviews.get_mut(review_index.get_untracked()))
                                   .and_then(|r| r.rows.iter_mut().find(|r| r.id == role.get_value())) {
                                       r.included = event_target_checked(&e);
                                   })/>
                               "Include this item in the phase"</label>
                           <details><summary>"Source binding"</summary>
                               <p> {
                                   move || draft.with(|draft| {
                                       draft.methods.standard.as_ref().and_then(|standard| {
                                           let row = standard.reviews.get(review_index.get())?.rows.iter()
                                           .find(|row| row.id == role.get_value())?;
                                           let source = standard.source(&row.source_id).ok()?;
                                           Some(format!("{} · source anchor: {} · captured selector: {}",
                                               if row.assembled_product {"Final assembled product"} else {"Source part"},
                                               captured_source_name(draft,&source.event),
                                               super::model::selector_label(&source.selector)))
                                       }).unwrap_or_else( || "Rebind this item to its source.".into())
                                   })
                               }</p>
                               {
                                   move || draft.with(|draft| draft.methods.standard.as_ref().and_then(|standard| {
                                       let row = standard.reviews.get(review_index.get())?.rows.iter()
                                       .find(|row| row.id == role.get_value())?;
                                       let source = standard.source(&row.source_id).ok()?;
                                       Some(source.extra_sources.iter().map(|extra| view! {
                                       <p>{format!("Additional source: {}",captured_source_name(draft,&extra.event))}</p>
                                   }).collect_view())
                                   }))
                               }
                           </details>
                           <label>"Body coordinate axis"
                               <select disabled = move || locked.get()
                                   prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                           .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                       .map(|r| match r.axis { PartAxis::OriginalReference => "reference", PartAxis::PreparedTop => "top", PartAxis::PreparedBottom => "bottom" })
                                       .unwrap_or("reference"))
                                   on:change = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                           .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                       .map(|r| match r.axis { PartAxis::OriginalReference => "reference", PartAxis::PreparedTop => "top", PartAxis::PreparedBottom => "bottom" })
                                       .unwrap_or("reference"))), |draft| {
                                       if let Some(standard) = &mut draft.methods.standard {
                                           let selector = standard.reviews.get(review_index.get_untracked())
                                               .and_then(|review| review.rows.iter().find(|row| row.id == role.get_value()))
                                               .and_then(|row| standard.source(&row.source_id).ok())
                                               .map(|source| source.selector.clone());
                                           if let (Some(selector), Some(row)) = (selector, standard.reviews.get_mut(review_index.get_untracked())
                                               .and_then(|review| review.rows.iter_mut().find(|row| row.id == role.get_value()))) {
                                                   row.axis = match event_target_value(&event).as_str() {
                                                   "top" => PartAxis::PreparedTop, "bottom" => PartAxis::PreparedBottom, _ => PartAxis::OriginalReference,
                                               };
                                                   row.part_reverse = match (&row.axis, &selector) {
                                                   (PartAxis::OriginalReference, collagene_core::cloning::assembly::intent::Selector::ReferenceRange {
                                                       reverse,
                                                       ..
                                                   }) => *reverse,
                                                   _ => false,
                                               };
                                                   row.whole_axis = true;
                                                   row.interval_start.clear();
                                                   row.interval_length.clear();
                                                   row.body_start.clear();
                                                   row.body_end.clear();
                                               }
                                       }
                                   })>
                                   <option value = "reference" disabled = move || draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get()))
                                           .and_then(|r| r.rows.iter().find(|r| r.id == role.get_value()))
                                       .is_some_and(|r| r.assembled_product))>"Original reference interval"</option>
                                   <option value = "top">"Prepared top strand (5′→3′)"</option>
                                   <option value = "bottom">"Prepared bottom strand (5′→3′)"</option>
                               </select>
                           </label>
                           <p class = "helper">"Body offsets refer to the selected interval on this axis, after its explicit orientation. Prepared strands include actual primer additions and end processing."</p>
                           <Show when = move || draft.with(|d| d.methods.standard.as_ref()
                               .and_then(|s| s.reviews.get(review_index.get())
                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                               .is_some())>
                               <label><input type = "checkbox" disabled = move || locked.get()
                                   prop:checked = move || draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                       .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                           .is_some_and(|r| r.whole_axis))
                                   on:change = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                       .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                           .is_some_and(|r| r.whole_axis))), |d| {
                                       if let Some(row) = d.methods.standard.as_mut()
                                           .and_then(|s| s.reviews.get_mut(review_index.get_untracked())
                                           .and_then(|s| s.rows.iter_mut().find(|r| r.id == role.get_value()))) {
                                               row.whole_axis = event_target_checked(&event);
                                               row.interval_start.clear();
                                               row.interval_length.clear();
                                               row.body_start.clear();
                                               row.body_end.clear();
                                           }
                                   })/>"Use the captured source interval / whole prepared strand"</label>
                               <Show when = move || draft.with(|d| d.methods.standard.as_ref()
                                   .and_then(|s| s.reviews.get(review_index.get())
                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                       .is_some_and(|r| !r.whole_axis))>
                                   {
                                       [("Interval start (zero-based)", true), ("Interval length", false)].into_iter()
                                           .map(move |(label, start)| view! {
                                               <label> {label}<input inputmode = "numeric" maxlength = "20" disabled = move || locked.get()
                                           prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                               .and_then(|s| s.reviews.get(review_index.get())
                                               .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                               .map(|r| if start { r.interval_start.clone() } else { r.interval_length.clone() }).unwrap_or_default())
                                           on:input = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                               .and_then(|s| s.reviews.get(review_index.get())
                                               .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                               .map(|r| if start { r.interval_start.clone() } else { r.interval_length.clone() }).unwrap_or_default())), |d| {
                                                   if let Some(row) = d.methods.standard.as_mut()
                                                   .and_then(|s| s.reviews.get_mut(review_index.get_untracked())
                                                   .and_then(|s| s.rows.iter_mut().find(|r| r.id == role.get_value()))) {
                                                       if start {
                                                           row.interval_start = event_target_value(&event);
                                                       } else {
                                                           row.interval_length = event_target_value(&event);
                                                       }
                                                   row.body_start.clear();
                                                       row.body_end.clear();
                                                   }
                                               })/>
                                       </label>
                                           }).collect_view()
                                   }
                               </Show>
                           </Show>
                           <label><input type = "checkbox" disabled = move || locked.get()
                               prop:checked = move || draft.with(|d| d.methods.standard.as_ref()
                                   .and_then(|s| s.reviews.get(review_index.get())
                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                       .is_some_and(|r| r.part_reverse))
                               on:change = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                   .and_then(|s| s.reviews.get(review_index.get())
                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                       .is_some_and(|r| r.part_reverse))), |d| {
                                   if let Some(row) = d.methods.standard.as_mut()
                                       .and_then(|s| s.reviews.get_mut(review_index.get_untracked())
                                       .and_then(|s| s.rows.iter_mut().find(|r| r.id == role.get_value()))) {
                                           row.part_reverse = event_target_checked(&event);
                                           row.body_start.clear();
                                           row.body_end.clear();
                                       }
                               })/>"Reverse complement this interval for format review"</label>
                           <label>"Declared grammar slot"
                               <select disabled = move || locked.get()
                                   prop:value = move || draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                       .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                           .map(|r| r.slot.clone()).unwrap_or_default())
                                   on:change = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| d.methods.standard.as_ref()
                                       .and_then(|s| s.reviews.get(review_index.get())
                                       .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                           .map(|r| r.slot.clone()).unwrap_or_default())), |d| {
                                       if let Some(row) = d.methods.standard.as_mut()
                                           .and_then(|s| s.reviews.get_mut(review_index.get_untracked())
                                           .and_then(|s| s.rows.iter_mut().find(|r| r.id == role.get_value()))) {
                                               row.slot = event_target_value(&event);
                                           }
                                   })>
                                   <option value = "">"Declare this part's role…"</option>
                                   {
                                       move || draft.with(|d| {
                                           let selected = d.methods.standard.as_ref()
                                               .and_then(|s| s.reviews.get(review_index.get()));
                                           catalogue.with_value(|value| value.as_ref().ok()
                                               .and_then(|profiles| {
                                           profiles.iter().find(|p| selected
                                               .is_some_and(|r| r.profile.profile_id == p.profile_id))
                                               .and_then(|p| p.definition.phases.iter().find(|phase| selected
                                                   .is_some_and(|r| r.phase_id == phase.id)))
                                                   .map(|phase| phase.grammar.slots.iter().map(|slot| view! {
                                               <option value = slot.id.clone()>
                                                   {slot.interface.as_ref()
                                                       .map(|fusion| format!("{} · {} → {}", slot.name, fusion.left_overhang,
                                                       fusion.right_overhang)).unwrap_or_else( || slot.name.clone())}
                                               </option>
                                           }).collect_view())
                                       }))
                                       })
                                   }
                               </select>
                           </label>
                           {
                                   [("Body start (zero-based oriented-interval offset)", true), ("Body end (exclusive oriented-interval offset)", false)].into_iter()
                               .map(move |(label, start)| view! {
                                       <label> {label}
                                   <input inputmode = "numeric" maxlength = "20" disabled = move || locked.get()
                                       prop:value = move || draft.with(|d| {
                                           d.methods.standard.as_ref()
                                               .and_then(|s| s.reviews.get(review_index.get())
                                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                               .map(|r| if start { r.body_start.clone() } else { r.body_end.clone() })
                                               .unwrap_or_default()
                                       })
                                       on:input = move |event| draft.input(&event, leptos::prelude::untrack(|| draft.with(|d| {
                                           d.methods.standard.as_ref()
                                               .and_then(|s| s.reviews.get(review_index.get())
                                                   .and_then(|s| s.rows.iter().find(|r| r.id == role.get_value())))
                                               .map(|r| if start { r.body_start.clone() } else { r.body_end.clone() })
                                               .unwrap_or_default()
                                       })), |d| {
                                           if let Some(row) = d.methods.standard.as_mut()
                                               .and_then(|s| s.reviews.get_mut(review_index.get_untracked())
                                               .and_then(|s| s.rows.iter_mut().find(|r| r.id == role.get_value()))) {
                                                   if start {
                                                       row.body_start = event_target_value(&event);
                                                   } else {
                                                       row.body_end = event_target_value(&event);
                                                   }
                                               }
                                       })/>
                               </label>
                                   }).collect_view()
                               }
                           <button class = "text-tool" disabled = move || locked.get()
                               on:click = move |_| {let mut added=false; if draft.edit(|d| {
                                   if let Some(review) = d.methods.standard.as_mut()
                                       .and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                                           if review.rows.len() >= 128 {
                                               return;
                                           }
                                       if let Some(row) = review.rows.iter().find(|r| r.id == role.get_value()).cloned() {
                                               let mut row = row;
                                               let mut n = review.rows.len() + 1;
                                               while review.rows.iter().any(|r| r.id == format!("item-{n}")) {
                                                   n += 1;
                                               }
                                           row.id = format!("item-{n}");
                                               row.slot.clear();
                                               row.body_start.clear();
                                               row.body_end.clear();
                                               review.rows.push(row); added=true;

                                           }
                                       }
                               }).is_ok() && added {
        row_page.set(draft.with_untracked(|d| d.methods.standard.as_ref().and_then(|standard| standard.reviews.get(review_index.get_untracked())).map_or(0, |review|review.rows.len().saturating_sub(1)/8)));
    }}>"Add another item on this source"</button>
                       </details>
                           }
                       }/>
               <button class = "text-tool" disabled = move || row_page.get() == 0
                   on:click = move |_| row_page.update(|p| *p = p.saturating_sub(1))>"Previous items"</button>
               <button class = "text-tool" disabled = move || draft.with(|d| d.methods.standard.as_ref()
                   .and_then(|s| s.reviews.get(review_index.get())).is_none_or(|r|(row_page.get() + 1)*8 >= r.rows.len()))
                   on:click = move |_| row_page.update(|p| *p += 1)>"Next items"</button>
               <button class = "text-tool" disabled = move || locked.get()
                   on:click = move |_| {let mut added=false; if draft.edit(|d| if let Some(review) = d.methods.standard.as_mut()
                       .and_then(|s| s.reviews.get_mut(review_index.get_untracked())) {
                           if review.rows.len() >= 128 {
                               return;
                           }
                       if let Some(row) = review.rows.iter().find(|r| !r.assembled_product).cloned() {
                               let mut row = row;
                               let mut n = review.rows.len() + 1;
                               while review.rows.iter().any(|r| r.id == format!("product-item-{n}")) {
                                   n += 1;
                               }
                           row.id = format!("product-item-{n}");
                               row.assembled_product = true;
                               row.included = true;
                               row.axis = PartAxis::PreparedTop;
                               row.part_reverse = false;
                               row.whole_axis = true;
                               row.interval_start.clear();
                               row.interval_length.clear();
                               row.slot.clear();
                               row.body_start.clear();
                               row.body_end.clear();
                               review.rows.push(row); added=true;

                           }
                       }).is_ok() && added {
        row_page.set(draft.with_untracked(|d| d.methods.standard.as_ref().and_then(|standard| standard.reviews.get(review_index.get_untracked())).map_or(0, |review|review.rows.len().saturating_sub(1)/8)));
    }}>"Add item on final assembled product"</button>
               <p class = "helper">"Final-product views use the actual compiler-bound product and complete source roster. No native step number or product length is guessed."</p>
               <super::assembly_standard_context_view::Contexts draft = draft locked = locked review_index = review_index catalogue = catalogue/>
               <p class = "helper">
                   "No body boundaries are guessed or clamps stripped. Changing the axis, interval or
                orientation clears body offsets. Changed sources or preparation settings require rebinding.
                Fresh format advice appears in the method preview and saved protocol."
               </p>
           </details>
       }
}

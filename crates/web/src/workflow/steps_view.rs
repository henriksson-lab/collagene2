use super::view::Handle;
use collagene_core::{
    chemistry::Strand,
    planning::plan::{Operation, OrientedSource, Source},
    sequence::analysis::Primer,
};
use leptos::prelude::*;

fn source_value(source: &Source) -> String {
    match source {
        Source::Input(id) => format!("input:{id}"),
        Source::Step(index) => format!("step:{index}"),
    }
}
fn parse_source(value: &str) -> Result<Source, String> {
    if let Some(id) = value.strip_prefix("input:") {
        return Ok(Source::Input(id.into()));
    }
    value
        .strip_prefix("step:")
        .and_then(|s| s.parse().ok())
        .map(Source::Step)
        .ok_or_else(|| "Choose a source.".into())
}
fn change_step(
    handle: Handle,
    index: usize,
    change: impl FnOnce(&mut Operation) -> Result<(), String>,
) {
    handle.manual_apply(|w| change(w.plan.steps.get_mut(index).ok_or("Step unavailable")?));
}
fn step(handle: Handle, index: usize) -> Option<Operation> {
    handle.data().plan.steps.get(index).cloned()
}

#[component]
fn SourceSelect(
    handle: Handle,
    before: usize,
    value: Signal<String>,
    on_change: Callback<Source>,
) -> impl IntoView {
    let changed = move |event| match parse_source(&event_target_value(&event)) {
        Ok(source) => on_change.run(source),
        Err(error) => handle.error(error),
    };
    view! {
        <select aria-label="Step input" prop:value=move || value.get() on:change=changed>
            {move || {
                let workflow = handle.data();
                workflow.plan.inputs.into_iter().map(|input| {
                    let label = workflow.components.iter().find(|c| c.id == input.id)
                        .map(|c| c.label.clone()).unwrap_or(input.molecule.name);
                    view! { <option value=format!("input:{}", input.id)>{label}</option> }
                }).collect_view()
            }}
            {(0..before).map(|index| view! {
                <option value=format!("step:{index}")>{format!("Step {} product", index+1)}</option>
            }).collect_view()}
        </select>
    }
}
#[component]
pub fn StepsView(handle: Handle) -> impl IntoView {
    let component = RwSignal::new(String::new());
    let add_pcr = move |_| {
        handle.manual_apply(|w| {
            if w.plan.steps.len() >= 64 {
                return Err("At most 64 steps.".into());
            }
            let id = component.get_untracked();
            let c = w.component(&id)?;
            let op = w.default_pcr(&id, c.reverse, "", "")?;
            w.plan.steps.push(op);
            Ok(())
        })
    };
    let add_overlap = move |_| {
        handle.manual_apply(|w| {
            if w.plan.steps.len() >= 64 {
                return Err("At most 64 steps.".into());
            }
            let fragments = w
                .plan
                .steps
                .iter()
                .enumerate()
                .filter(|(_, op)| matches!(op, Operation::Pcr { .. }))
                .map(|(i, _)| OrientedSource {
                    source: Source::Step(i),
                    reverse: false,
                })
                .collect::<Vec<_>>();
            if fragments.is_empty() {
                return Err("Add a PCR step first.".into());
            }
            let overlaps = vec![20; fragments.len() - 1];
            w.plan.steps.push(Operation::ProfiledOverlap {
                options: Default::default(),
                fragments,
                overlaps,
                circular: false,
            });
            Ok(())
        })
    };
    let remove_last = move |_| {
        handle.manual_apply(|w| {
            w.plan.steps.pop();
            Ok(())
        })
    };
    view! {
        <section class="wf-steps">
            <h2>"Experimental steps"</h2>
            <div class="wf-controls">
                <label>"PCR component"
                    <select prop:value=move || component.get() on:change=move |e| component.set(event_target_value(&e))>
                        <option value="">"Choose component"</option>
                        {move || handle.data().components.into_iter().map(|c| view! {
                            <option value=c.id>{c.label}</option>
                        }).collect_view()}
                    </select>
                </label>
                <button class="button secondary" disabled=move || component.get().is_empty() on:click=add_pcr>"Add PCR"</button>
                <button class="button secondary" on:click=add_overlap>"Add overlap assembly"</button>
                <button class="text-tool" disabled=move || handle.data().plan.steps.is_empty() on:click=remove_last>"Remove last step"</button>
            </div>
            <For each=move || 0..handle.data().plan.steps.len() key=|i| *i
                children=move |index| view! { <StepEditor handle index/> }
            />
        </section>
    }
}
#[component]
fn StepEditor(handle: Handle, index: usize) -> impl IntoView {
    view! {
        <article class="wf-step">
            <h3>{move || format!("{}. {}", index+1, step(handle,index).map(|op| op.label()).unwrap_or("Step"))}</h3>
            <Show when=move || matches!(step(handle,index), Some(Operation::Pcr { .. }))>
                <PcrEditor handle index/>
            </Show>
            <Show when=move || matches!(step(handle,index), Some(Operation::ProfiledOverlap { .. }))>
                <OverlapEditor handle index/>
            </Show>
        </article>
    }
}
#[component]
fn PcrEditor(handle: Handle, index: usize) -> impl IntoView {
    let template = Signal::derive(move || match step(handle, index) {
        Some(Operation::Pcr { template, .. }) => source_value(&template),
        _ => String::new(),
    });
    let change_template = Callback::new(move |source| {
        change_step(handle, index, |op| {
            if let Operation::Pcr { template, .. } = op {
                *template = source;
            }
            Ok(())
        })
    });
    let change_strand = move |event| {
        let bottom = event_target_value(&event) == "bottom";
        change_step(handle, index, |op| {
            if let Operation::Pcr {
                template_strand, ..
            } = op
            {
                *template_strand = if bottom { Strand::Bottom } else { Strand::Top };
            }
            Ok(())
        });
    };
    view! {
        <label>"Template"<SourceSelect handle before=index value=template on_change=change_template/></label>
        <label>"Template strand"
            <select prop:value=move || if matches!(step(handle,index), Some(Operation::Pcr { template_strand: Strand::Bottom, .. })) { "bottom" } else { "top" }
                on:change=change_strand
            >
                <option value="top">"Forward"</option>
                <option value="bottom">"Reverse complement"</option>
            </select>
        </label>
        <PrimerEditor handle index is_forward=true/>
        <PrimerEditor handle index is_forward=false/>
    }
}
#[component]
fn OverlapEditor(handle: Handle, index: usize) -> impl IntoView {
    let topology = move |event| {
        let value = event_target_checked(&event);
        change_step(handle, index, |op| {
            if let Operation::ProfiledOverlap {
                fragments,
                overlaps,
                circular,
                ..
            } = op
            {
                *circular = value;
                overlaps.resize(fragments.len().saturating_sub(1) + usize::from(value), 20);
            }
            Ok(())
        });
    };
    let add_fragment = move |_| {
        change_step(handle, index, |op| {
            if let Operation::ProfiledOverlap {
                fragments,
                overlaps,
                circular,
                ..
            } = op
            {
                if fragments.len() >= 32 {
                    return Err("At most 32 fragments.".into());
                }
                if index == 0 {
                    return Err("Add PCR before assembly.".into());
                }
                fragments.push(OrientedSource {
                    source: Source::Step(index - 1),
                    reverse: false,
                });
                overlaps.resize(fragments.len() - 1 + usize::from(*circular), 20);
            }
            Ok(())
        })
    };
    view! {
        <label>
            <input type="checkbox" prop:checked=move || matches!(step(handle,index), Some(Operation::ProfiledOverlap { circular:true, .. }))
                on:change=topology
            />
            "Circular product"
        </label>
        <For each=move || match step(handle,index) {
                Some(Operation::ProfiledOverlap { fragments, .. }) => 0..fragments.len(),
                _ => 0..0,
            }
            key=|i| *i children=move |slot| view! { <FragmentEditor handle index fragment_index=slot/> }
        />
        <button class="text-tool" on:click=add_fragment>"Add fragment"</button>
        <For each=move || match step(handle,index) {
                Some(Operation::ProfiledOverlap { overlaps, .. }) => 0..overlaps.len(),
                _ => 0..0,
            }
            key=|i| *i children=move |junction| view! { <JunctionEditor handle index junction/> }
        />
    }
}
#[component]
fn FragmentEditor(handle: Handle, index: usize, fragment_index: usize) -> impl IntoView {
    let slot = fragment_index;
    let value = Signal::derive(move || match step(handle, index) {
        Some(Operation::ProfiledOverlap { fragments, .. }) => fragments
            .get(slot)
            .map(|f| source_value(&f.source))
            .unwrap_or_default(),
        _ => String::new(),
    });
    let changed = Callback::new(move |source| {
        change_step(handle, index, |op| {
            if let Operation::ProfiledOverlap { fragments, .. } = op {
                fragments
                    .get_mut(slot)
                    .ok_or("Fragment unavailable")?
                    .source = source;
            }
            Ok(())
        })
    });
    let remove = move |_| {
        change_step(handle, index, |op| {
            if let Operation::ProfiledOverlap {
                fragments,
                overlaps,
                circular,
                ..
            } = op
            {
                if fragments.len() <= 1 {
                    return Err("Keep at least one fragment.".into());
                }
                if slot < fragments.len() {
                    fragments.remove(slot);
                }
                overlaps.resize(fragments.len() - 1 + usize::from(*circular), 20);
            }
            Ok(())
        })
    };
    view! {
        <div class="wf-fragment">
            <span>{format!("Fragment {}",slot+1)}</span>
            <SourceSelect handle before=index value on_change=changed/>
            <label>
                <input type="checkbox" prop:checked=move || match step(handle,index) {
                    Some(Operation::ProfiledOverlap { fragments, .. }) => fragments.get(slot).is_some_and(|f| f.reverse),
                    _ => false,
                } on:change=move |event| {
                    let reverse = event_target_checked(&event);
                    change_step(handle,index,|op| {
                        if let Operation::ProfiledOverlap { fragments, .. } = op {
                            fragments.get_mut(slot).ok_or("Fragment unavailable")?.reverse = reverse;
                        }
                        Ok(())
                    });
                }/>
                "Reverse"
            </label>
            <button class="icon-button wf-remove" title="Remove fragment" aria-label="Remove fragment" on:click=remove><super::design_view::TrashIcon/></button>
        </div>
    }
}
#[component]
fn JunctionEditor(handle: Handle, index: usize, junction: usize) -> impl IntoView {
    let changed = move |event| {
        let value = event_target_value(&event).parse::<usize>();
        change_step(handle, index, |op| {
            let value = value.map_err(|_| "Enter an overlap length.")?;
            if !(1..=100).contains(&value) {
                return Err("Overlap must be 1–100 bases.".into());
            }
            if let Operation::ProfiledOverlap { overlaps, .. } = op {
                *overlaps.get_mut(junction).ok_or("Junction unavailable")? = value;
            }
            Ok(())
        });
    };
    view! {
        <label>{format!("Junction {} overlap (bp)",junction+1)}
            <input type="number" min="1" max="100"
                prop:value=move || match step(handle,index) {
                    Some(Operation::ProfiledOverlap { overlaps, .. }) => overlaps.get(junction).copied().unwrap_or(20),
                    _ => 20,
                }
                on:change=changed
            />
        </label>
    }
}
#[component]
fn PrimerEditor(handle: Handle, index: usize, is_forward: bool) -> impl IntoView {
    let primer = move || match step(handle, index) {
        Some(Operation::Pcr {
            forward, reverse, ..
        }) => Some(if is_forward { forward } else { reverse }),
        _ => None,
    };
    let annealing = move |event| {
        let value = event_target_value(&event);
        change_step(handle, index, |op| {
            if let Operation::Pcr {
                forward, reverse, ..
            } = op
            {
                let p = if is_forward { forward } else { reverse };
                *p = Primer::new(&p.name, &value, &p.tail).map_err(|e| e.to_string())?;
            }
            Ok(())
        });
    };
    let tail = move |event| {
        let value = event_target_value(&event);
        change_step(handle, index, |op| {
            if let Operation::Pcr {
                forward, reverse, ..
            } = op
            {
                let p = if is_forward { forward } else { reverse };
                *p = Primer::new(&p.name, p.annealing.as_str(), &value)
                    .map_err(|e| e.to_string())?;
            }
            Ok(())
        });
    };
    view! {
        <fieldset class="wf-primer">
            <legend>{if is_forward { "Forward primer" } else { "Reverse primer" }}</legend>
            <label>"Annealing sequence"
                <input maxlength="100" prop:value=move || primer().map(|p| p.annealing.as_str().to_owned()).unwrap_or_default() on:change=annealing/>
            </label>
            <label>"5′ tail"
                <input maxlength="100" prop:value=move || primer().map(|p| p.tail).unwrap_or_default() on:change=tail/>
            </label>
        </fieldset>
    }
}

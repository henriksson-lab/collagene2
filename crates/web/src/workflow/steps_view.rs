use super::view::Handle;
use collagene_core::{
    chemistry::Strand,
    planning::plan::{Operation, OrientedSource, Source},
    sequence::analysis::Primer,
};
use leptos::prelude::*;

fn source_label(handle: Handle, source: &Source) -> String {
    handle.with(|workflow| match source {
        Source::Input(id) => workflow
            .plan
            .inputs
            .iter()
            .find(|input| &input.id == id)
            .map(|input| input.molecule.name.clone())
            .unwrap_or_else(|| "Source".into()),
        Source::Step(index) => source_step_label(workflow.plan.steps.get(*index), *index),
    })
}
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
    handle.manual_apply(|w| {
        let mut operation = w.plan.steps.get(index).cloned().ok_or("Step unavailable")?;
        change(&mut operation)?;
        w.plan = w
            .plan
            .clone()
            .replaced(index, operation)
            .map_err(|error| error.to_string())?;
        Ok(())
    });
}
fn step(handle: Handle, index: usize) -> Option<Operation> {
    handle.with(|workflow| workflow.plan.steps.get(index).cloned())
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
                handle.with(|workflow|workflow.plan.inputs.iter().map(|input| {
                    let label = workflow.components.iter().find(|component| component.id == input.id)
                        .map(|component| component.label.clone()).unwrap_or_else(||input.molecule.name.clone());
                    view! { <option value=format!("input:{}", input.id)>{label}</option> }
                }).collect_view())
            }}
            {move || {
                handle.with(|workflow|(0..before).map(|index| view! {
                    <option value=format!("step:{index}")>{source_step_label(workflow.plan.steps.get(index),index)}</option>
                }).collect_view())
            }}
        </select>
    }
}
#[component]
pub fn StepsView(handle: Handle) -> impl IntoView {
    let component = RwSignal::new(String::new());
    let add_pcr = move |_| {
        handle.manual_apply(|w| {
            if w.plan.steps.len() >= 256 {
                return Err("At most 256 steps.".into());
            }
            let id = component.get_untracked();
            let c = w.component(&id)?;
            let op = w.default_pcr(&id, c.reverse, "", "")?;
            w.plan = w
                .plan
                .clone()
                .inserted(w.plan.steps.len(), op)
                .map_err(|e| e.to_string())?;
            Ok(())
        })
    };
    let kind = RwSignal::new("digest".to_string());
    let digest_index = RwSignal::new(None::<usize>);
    let add_operation = move |_| {
        if kind.get_untracked() == "digest" {
            digest_index.set(Some(handle.with(|workflow| workflow.plan.steps.len())));
            return;
        }
        handle.manual_apply(|workflow| {
            let operation = new_operation(&workflow.plan, &kind.get_untracked())?;
            workflow.plan = workflow
                .plan
                .clone()
                .inserted(workflow.plan.steps.len(), operation)
                .map_err(|e| e.to_string())?;
            Ok(())
        });
    };
    view! {
        <section class="wf-steps">
            <h2>"Experimental steps"</h2>
            <div class="wf-controls">
                <label>"PCR component"
                    <select prop:value=move || component.get() on:change=move |e| component.set(event_target_value(&e))>
                        <option value="">"Choose component"</option>
                        {move || handle.component_labels().into_iter().map(|(id,label)| view! {
                            <option value=id>{label}</option>
                        }).collect_view()}
                    </select>
                </label>
                <button class="button secondary" disabled=move || component.get().is_empty() || checked_topo(handle) on:click=add_pcr>"Add PCR"</button>
                <select aria-label="Operation" prop:value=move || kind.get() on:change=move |e| kind.set(event_target_value(&e))>
                    <option value="digest">"Restriction digest"</option><option value="ligation">"Ligation"</option>
                    <option value="homology">"Gibson / HiFi assembly"</option><option value="overlap">"Overlap assembly"</option>
                    <option value="infusion">"In-Fusion annealing"</option><option value="extension">"Overlap extension"</option>
                    <option value="golden-gate">"Golden Gate"</option><option value="anneal">"Oligo annealing"</option>
                    <option value="tail">"3′ tailing"</option><option value="treatment">"End treatment"</option>
                    <option value="repair">"End repair"</option><option value="resection">"3′ resection"</option>
                    <option value="generation">"Source methylation"</option><option value="termini">"Source end chemistry"</option>
                </select>
                <button class="button secondary" disabled=move || checked_topo(handle) on:click=add_operation>"Add step"</button>
            </div>
            {move || digest_index.get().map(|index|view!{
                <section class="wf-step">
                    <h3>"Restriction digest"</h3>
                    <CatalogDigestEditor handle index on_applied=Callback::new(move |()|digest_index.set(None))/>
                    <button class="text-tool" on:click=move |_|digest_index.set(None)>"Cancel"</button>
                </section>
            })}
            <super::stage_editor::StageEditor handle/>
            <super::primers::view::PrimerControls handle/>
            <StageInspection handle/>
            <For each=move || 0..handle.with(|workflow|workflow.plan.steps.len()) key=|i| *i
                children=move |index| view! { <StepEditor handle index/> }
            />
        </section>
    }
}
#[component]
fn StepEditor(handle: Handle, index: usize) -> impl IntoView {
    view! {
            <article class="wf-step">
                <div class="wf-controls"><h3>{move || format!("{}. {}", index+1, step(handle,index).map(|op| op.label()).unwrap_or("Step"))}</h3>
                    <button class="text-tool" title="Move earlier" disabled=move || index == 0 || matches!(step(handle,index),Some(Operation::CheckedTopo{..})) on:click=move |_| move_step(handle,index,index.saturating_sub(1))>"↑"</button>
                    <button class="text-tool" title="Move later" disabled={move || index + 1 >= handle.with(|workflow|workflow.plan.steps.len()) || matches!(step(handle,index+1),Some(Operation::CheckedTopo{..}))} on:click=move |_| move_step(handle,index,index+1)>"↓"</button>
                    <button class="text-tool" disabled=move || checked_topo(handle) on:click=move |_| handle.manual_apply(|w| {
                        let op = w.plan.steps.get(index).cloned().ok_or("Step unavailable")?;
                        w.plan = w.plan.clone().inserted(index+1,op).map_err(|e| e.to_string())?;
                        Ok(())
                    })>"Duplicate branch"</button>
                    <button class="icon-button wf-remove" title="Remove step" aria-label="Remove step" on:click=move |_| handle.manual_apply(|w| {
                        w.plan = w.plan.clone().removed(index).map_err(|e| e.to_string())?;
                        Ok(())
                    })><super::design_view::TrashIcon/></button>
                </div>
                <Show when=move || matches!(step(handle,index),Some(Operation::CheckedTopo{..}))>
                    <button class="button secondary" on:click=move |_| handle.manual_apply(|workflow|workflow.convert_topo_projection(index))>"Convert to TOPO projection"</button>
                </Show>
                <Show when=move || leaf(handle,index) && index+1<handle.with(|workflow|workflow.plan.steps.len())>
                    <button class="text-tool" disabled=move || checked_topo(handle) on:click=move |_| {
                        let last=handle.with(|workflow|workflow.plan.steps.len()).saturating_sub(1);
                        move_step(handle,index,last);
                    }>"Use as final product"</button>
                </Show>
                <Show when=move || !matches!(step(handle,index),Some(Operation::Digest{..}|Operation::CatalogDigest{..}))>
                    <DependencyEditor handle index/>
                </Show>
                <OperationOptions handle index/>
                <small>{move || {
                    handle.with(|workflow| {
                    let consumers = workflow.plan.steps.iter().enumerate().filter_map(|(i,operation)| operation.sources().iter().any(|source| **source == Source::Step(index)).then(|| format!("{}",i+1))).collect::<Vec<_>>();
                    if index + 1 == workflow.plan.steps.len() {"Final product".to_string()}
                    else if consumers.is_empty() {"Independent branch".to_string()}
                    else {format!("Used by step {}",consumers.join(", "))}
                })
    }}</small>
                <Show when=move || matches!(step(handle,index), Some(Operation::Pcr { .. }))>
                    <PcrEditor handle index/>
                </Show>
                <Show when=move || matches!(step(handle,index), Some(Operation::PcrWithMismatches { .. }))>
                    <PrimerEditor handle index is_forward=true/>
                    <PrimerEditor handle index is_forward=false/>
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
        Some(
            Operation::Pcr {
                forward, reverse, ..
            }
            | Operation::PcrWithMismatches {
                forward, reverse, ..
            },
        ) => Some(if is_forward { forward } else { reverse }),
        _ => None,
    };
    let annealing = move |event| {
        let value = event_target_value(&event);
        change_step(handle, index, |op| {
            if let Operation::Pcr {
                forward, reverse, ..
            }
            | Operation::PcrWithMismatches {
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
            }
            | Operation::PcrWithMismatches {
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

fn checked_topo(handle: Handle) -> bool {
    handle.with(|workflow| {
        workflow
            .plan
            .steps
            .iter()
            .any(|operation| matches!(operation, Operation::CheckedTopo { .. }))
    })
}
fn leaf(handle: Handle, index: usize) -> bool {
    handle.with(|workflow| {
        index < workflow.plan.steps.len()
            && !workflow.plan.steps.iter().any(|operation| {
                operation
                    .sources()
                    .iter()
                    .any(|source| **source == Source::Step(index))
            })
    })
}
fn source_step_label(operation: Option<&Operation>, index: usize) -> String {
    match operation {
        Some(operation) => format!(
            "Step {} · {}{}",
            index + 1,
            operation.label(),
            if matches!(
                operation,
                Operation::Topo { .. }
                    | Operation::CheckedTopo { .. }
                    | Operation::Overlap { .. }
                    | Operation::ProfiledOverlap { .. }
                    | Operation::RecombineReference { .. }
                    | Operation::MultiSiteRecombineReference { .. }
                    | Operation::HomologyAnnealing { .. }
            ) {
                " · reference"
            } else {
                ""
            }
        ),
        None => format!("Step {}", index + 1),
    }
}
fn move_step(handle: Handle, from: usize, to: usize) {
    handle.manual_apply(|workflow| {
        workflow.plan = workflow
            .plan
            .clone()
            .moved(from, to)
            .map_err(|e| e.to_string())?;
        Ok(())
    });
}
fn new_operation(
    plan: &collagene_core::planning::plan::DesignPlan,
    kind: &str,
) -> Result<Operation, String> {
    use collagene_core::{
        chemistry::{EndRepairMethod, EndTreatment},
        cloning::ligation::tailing::TailingBase,
    };
    let mut available = plan
        .inputs
        .iter()
        .map(|input| Source::Input(input.id.clone()))
        .collect::<Vec<_>>();
    available.extend((0..plan.steps.len()).map(Source::Step));
    let source = available
        .last()
        .cloned()
        .ok_or("Collect a component first.")?;
    let fragments = available
        .iter()
        .rev()
        .take(2)
        .cloned()
        .collect::<Vec<_>>()
        .into_iter()
        .rev()
        .map(|source| OrientedSource {
            source,
            reverse: false,
        })
        .collect::<Vec<_>>();
    let pair = || -> Result<(Source, Source), String> {
        if fragments.len() < 2 {
            return Err("Collect two sources or add a preparation step first.".into());
        }
        Ok((fragments[0].source.clone(), fragments[1].source.clone()))
    };
    Ok(match kind {
        "generation" => Operation::DeclareSourceModifications {
            template: Source::Input(
                plan.inputs
                    .last()
                    .ok_or("Collect an original source first.")?
                    .id
                    .clone(),
            ),
            assumptions: Default::default(),
        },
        "termini" => Operation::DeclareSourceTermini {
            template: Source::Input(
                plan.inputs
                    .last()
                    .ok_or("Collect an original source first.")?
                    .id
                    .clone(),
            ),
            generation: None,
            left: collagene_core::chemistry::Terminus::UNKNOWN,
            right: collagene_core::chemistry::Terminus::UNKNOWN,
        },
        "treatment" => Operation::TreatEnds {
            template: source,
            treatment: EndTreatment::Phosphorylate,
        },
        "repair" => Operation::RepairEnds {
            template: source,
            method: EndRepairMethod::Blunt,
        },
        "tail" => Operation::Tail3Prime {
            template: source,
            base: TailingBase::A,
        },
        "ligation" => Operation::Ligate {
            fragments,
            circular: true,
            allow_nicked: false,
            options: Default::default(),
        },
        "overlap" => Operation::ProfiledOverlap {
            backbone_fragment: None,
            overlaps: vec![20; fragments.len()],
            fragments,
            circular: true,
            options: Default::default(),
        },
        "homology" => {
            let mut policy = collagene_core::cloning::overlap::assembly::Options::default();
            policy.overlaps = vec![20; fragments.len()];
            Operation::HomologyAssembly {
                backbone_fragment: None,
                fragments,
                options: Default::default(),
                policy,
            }
        }
        "infusion" => {
            use collagene_core::cloning::overlap::{annealing, profiles, resection};
            Operation::HomologyAnnealing {
                backbone_fragment: None,
                options: profiles::ProfileOptions {
                    method: profiles::OverlapMethod::InFusion,
                    ..Default::default()
                },
                policy: annealing::Options {
                    overlaps: vec![20; fragments.len()],
                    topology: collagene_model::Topology::Circular,
                    cuts: vec![
                        resection::Cuts {
                            left: 20,
                            right: 20
                        };
                        fragments.len()
                    ],
                    min_paired_bases: 12,
                    max_comparisons: 20_000_000,
                    max_candidates: 100,
                    planned_rescue: Some(annealing::PlannedRescue::EcoliTransformation),
                },
                fragments,
            }
        }
        "extension" => {
            let (left, right) = pair()?;
            Operation::OverlapExtension {
                left: OrientedSource {
                    source: left,
                    reverse: false,
                },
                right: OrientedSource {
                    source: right,
                    reverse: false,
                },
                options: Default::default(),
            }
        }
        "golden-gate" => Operation::GoldenGate {
            templates: fragments.into_iter().map(|f| f.source).collect(),
            options: Default::default(),
            candidate_index: 0,
        },
        "anneal" => {
            let (top, bottom) = pair()?;
            Operation::AnnealOligos {
                top,
                bottom,
                options: Default::default(),
                candidate_index: 0,
            }
        }
        "resection" => Operation::ResectThreePrime {
            source,
            cuts: collagene_core::cloning::overlap::resection::Cuts { left: 0, right: 0 },
        },
        _ => return Err("Choose an operation.".into()),
    })
}

/// Every operation exposes its actual typed edges, including branches produced
/// by a builder or native method dialog. No parallel graph representation exists.
#[component]
fn DependencyEditor(handle: Handle, index: usize) -> impl IntoView {
    view! {
        <For each=move || 0..step(handle,index).map(|op|op.sources().len()).unwrap_or(0) key=|i| *i
            children=move |slot| {
                let value = Signal::derive(move || step(handle,index).and_then(|op|op.sources().get(slot).map(|source|source_value(source))).unwrap_or_default());
                let on_change = Callback::new(move |source| change_step(handle,index,|op| {
                    let mut sources = op.sources_mut();
                    **sources.get_mut(slot).ok_or("Source unavailable")? = source;
                    Ok(())
                }));
                view! {<div class="wf-controls"><label>{format!("Input {}",slot+1)}<SourceSelect handle before=index value on_change/></label>
                    <Show when=move || step(handle,index).is_some_and(|op| expandable(&op))>
                        <button class="icon-button wf-remove" title="Remove input" aria-label="Remove input"
                            on:click=move |_| change_step(handle,index,|op| remove_source(op,slot))><super::design_view::TrashIcon/></button>
                    </Show>
                </div>}
            }
        />
        <Show when=move || step(handle,index).is_some_and(|op| expandable(&op))>
            <button class="text-tool" on:click=move |_| {
                let workflow=handle.data();
                let source=if index>0 {Source::Step(index-1)} else if let Some(input)=workflow.plan.inputs.first(){Source::Input(input.id.clone())}else{handle.error("Collect a source first.".into());return;};
                change_step(handle,index,|op|append_source(op,source));
            }>"Add input"</button>
        </Show>
    }
}

fn expandable(operation: &Operation) -> bool {
    matches!(
        operation,
        Operation::Ligate { .. }
            | Operation::HomologyAssembly { .. }
            | Operation::HomologyAnnealing { .. }
            | Operation::Overlap { .. }
            | Operation::ProfiledOverlap { .. }
            | Operation::GoldenGate { .. }
    )
}
fn sync_junctions(operation: &mut Operation) {
    match operation {
        Operation::Overlap {
            fragments,
            overlaps,
            circular,
        } => overlaps.resize(
            fragments.len().saturating_sub(1) + usize::from(*circular),
            20,
        ),
        Operation::ProfiledOverlap {
            fragments,
            overlaps,
            circular,
            ..
        } => overlaps.resize(
            fragments.len().saturating_sub(1) + usize::from(*circular),
            20,
        ),
        Operation::HomologyAssembly {
            fragments, policy, ..
        } => policy.overlaps.resize(
            fragments.len().saturating_sub(1)
                + usize::from(policy.topology == collagene_model::Topology::Circular),
            20,
        ),
        Operation::HomologyAnnealing {
            fragments, policy, ..
        } => {
            policy.overlaps.resize(
                fragments.len().saturating_sub(1)
                    + usize::from(policy.topology == collagene_model::Topology::Circular),
                20,
            );
            policy.cuts.resize(
                fragments.len(),
                collagene_core::cloning::overlap::resection::Cuts { left: 0, right: 0 },
            );
        }
        _ => (),
    }
}
fn append_source(operation: &mut Operation, source: Source) -> Result<(), String> {
    if operation.sources().len() >= 32 {
        return Err("At most 32 inputs per step.".into());
    }
    match operation {
        Operation::Ligate { fragments, .. }
        | Operation::HomologyAssembly { fragments, .. }
        | Operation::HomologyAnnealing { fragments, .. }
        | Operation::ProfiledOverlap { fragments, .. } => fragments.push(OrientedSource {
            source,
            reverse: false,
        }),
        Operation::Overlap { fragments, .. }
        | Operation::GoldenGate {
            templates: fragments,
            ..
        } => fragments.push(source),
        _ => return Err("This operation has fixed inputs.".into()),
    }
    sync_junctions(operation);
    Ok(())
}
fn remove_source(operation: &mut Operation, slot: usize) -> Result<(), String> {
    if operation.sources().len() <= 1 {
        return Err("Keep at least one input.".into());
    }
    if let Operation::HomologyAssembly {
        fragments,
        backbone_fragment,
        ..
    }
    | Operation::HomologyAnnealing {
        fragments,
        backbone_fragment,
        ..
    }
    | Operation::ProfiledOverlap {
        fragments,
        backbone_fragment,
        ..
    } = operation
    {
        if slot < fragments.len() {
            *backbone_fragment = match *backbone_fragment {
                Some(index) if index == slot => None,
                Some(index) if index > slot => Some(index - 1),
                value => value,
            };
        }
    }
    match operation {
        Operation::Ligate { fragments, .. }
        | Operation::HomologyAssembly { fragments, .. }
        | Operation::HomologyAnnealing { fragments, .. }
        | Operation::ProfiledOverlap { fragments, .. } => {
            if slot < fragments.len() {
                fragments.remove(slot);
            }
        }
        Operation::Overlap { fragments, .. }
        | Operation::GoldenGate {
            templates: fragments,
            ..
        } => {
            if slot < fragments.len() {
                fragments.remove(slot);
            }
        }
        _ => return Err("This operation has fixed inputs.".into()),
    }
    sync_junctions(operation);
    Ok(())
}

fn oriented_fragments(op: &Operation) -> Option<&[OrientedSource]> {
    match op {
        Operation::Ligate { fragments, .. }
        | Operation::HomologyAssembly { fragments, .. }
        | Operation::HomologyAnnealing { fragments, .. }
        | Operation::ProfiledOverlap { fragments, .. } => Some(fragments),
        _ => None,
    }
}
fn oriented_fragments_mut(op: &mut Operation) -> Option<&mut Vec<OrientedSource>> {
    match op {
        Operation::Ligate { fragments, .. }
        | Operation::HomologyAssembly { fragments, .. }
        | Operation::HomologyAnnealing { fragments, .. }
        | Operation::ProfiledOverlap { fragments, .. } => Some(fragments),
        _ => None,
    }
}
fn circular(op: &Operation) -> Option<bool> {
    match op {
        Operation::Ligate { circular, .. }
        | Operation::Overlap { circular, .. }
        | Operation::ProfiledOverlap { circular, .. } => Some(*circular),
        Operation::HomologyAssembly { policy, .. } => {
            Some(policy.topology == collagene_model::Topology::Circular)
        }
        Operation::HomologyAnnealing { policy, .. } => {
            Some(policy.topology == collagene_model::Topology::Circular)
        }
        Operation::GoldenGate { options, .. } | Operation::SelectedGoldenGate { options, .. } => {
            Some(options.circular)
        }
        _ => None,
    }
}
fn set_circular(op: &mut Operation, value: bool) {
    use collagene_model::Topology;
    match op {
        Operation::Ligate { circular, .. } => *circular = value,
        Operation::Overlap {
            circular,
            fragments,
            overlaps,
        } => {
            *circular = value;
            overlaps.resize(fragments.len().saturating_sub(1) + usize::from(value), 20);
        }
        Operation::ProfiledOverlap {
            circular,
            fragments,
            overlaps,
            ..
        } => {
            *circular = value;
            overlaps.resize(fragments.len().saturating_sub(1) + usize::from(value), 20);
        }
        Operation::HomologyAssembly {
            policy, fragments, ..
        } => {
            policy.topology = if value {
                Topology::Circular
            } else {
                Topology::Linear
            };
            policy
                .overlaps
                .resize(fragments.len().saturating_sub(1) + usize::from(value), 20);
        }
        Operation::HomologyAnnealing {
            policy, fragments, ..
        } => {
            policy.topology = if value {
                Topology::Circular
            } else {
                Topology::Linear
            };
            policy
                .overlaps
                .resize(fragments.len().saturating_sub(1) + usize::from(value), 20);
        }
        Operation::GoldenGate { options, .. } | Operation::SelectedGoldenGate { options, .. } => {
            options.circular = value
        }
        _ => (),
    }
}
#[component]
fn OperationOptions(handle: Handle, index: usize) -> impl IntoView {
    view! {
        <Show when=move || step(handle,index).is_some_and(|op|homology_method(&op).is_some())>
            <label>"Backbone"<select
                prop:value=move ||step(handle,index).and_then(|op|match op {
                    Operation::HomologyAssembly{backbone_fragment,..}|Operation::HomologyAnnealing{backbone_fragment,..}|Operation::ProfiledOverlap{backbone_fragment,..}=>backbone_fragment,_=>None
                }).map(|slot|slot.to_string()).unwrap_or_default()
                on:change=move |event|{let value=event_target_value(&event);change_step(handle,index,|op|{
                    let selected=if value.is_empty(){None}else{Some(value.parse::<usize>().map_err(|_|"Choose a backbone fragment.")?)};
                    match op {Operation::HomologyAssembly{backbone_fragment,..}|Operation::HomologyAnnealing{backbone_fragment,..}|Operation::ProfiledOverlap{backbone_fragment,..}=>*backbone_fragment=selected,_=>return Err("Choose an assembly step.".into())};
                    op.validate_backbone().map_err(|error|error.to_string())
                });}>
                <option value="">"Automatic (longest fragment)"</option>
                {move ||step(handle,index).map(|op|op.sources().iter().enumerate().map(|(slot,source)|view!{<option value=slot.to_string()>{format!("Fragment {}: {}",slot+1,source_label(handle,source))}</option>}).collect_view())}
            </select></label>
        </Show>

        <Show when=move || step(handle,index).is_some_and(|op| circular(&op).is_some()) && !matches!(step(handle,index),Some(Operation::ProfiledOverlap{..}))>
            <label><input type="checkbox" prop:checked=move || step(handle,index).and_then(|op|circular(&op)).unwrap_or(false)
                on:change=move |e| {let value=event_target_checked(&e);change_step(handle,index,|op|{set_circular(op,value);Ok(())});}/>"Circular product"</label>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::Digest{..}|Operation::CatalogDigest{..}))>
            <CatalogDigestEditor handle index/>
        </Show>
        <Show when=move || step(handle,index).is_some_and(|op| candidate_index(&op).is_some() && !matches!(op,Operation::Digest{..}|Operation::CatalogDigest{..}))>
            <label>"Product number"<input type="number" min="1" max="1000" prop:value=move || step(handle,index).and_then(|op|candidate_index(&op)).unwrap_or(0)+1
                on:change=move |e|{let value=event_target_value(&e).parse::<usize>();change_step(handle,index,|op|{
                    let value=value.map_err(|_|"Choose a product number.")?;if !(1..=1000).contains(&value){return Err("Choose a product number from 1 to 1,000.".into());}
                    set_candidate_index(op,value-1);Ok(())
                });}/></label>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::Tail3Prime{..}))>
            <label>"Added base"<select prop:value=move || if matches!(step(handle,index),Some(Operation::Tail3Prime{base:collagene_core::cloning::ligation::tailing::TailingBase::T,..})){"T"}else{"A"}
                on:change=move |e|{let t=event_target_value(&e)=="T";change_step(handle,index,|op|{if let Operation::Tail3Prime{base,..}=op{*base=if t{collagene_core::cloning::ligation::tailing::TailingBase::T}else{collagene_core::cloning::ligation::tailing::TailingBase::A};}Ok(())});}>
                <option value="A">"A"</option><option value="T">"T"</option>
            </select></label>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::TreatEnds{..}))>
            <label>"Treatment"<select prop:value=move || if matches!(step(handle,index),Some(Operation::TreatEnds{treatment:collagene_core::chemistry::EndTreatment::Dephosphorylate,..})){"remove"}else{"add"}
                on:change=move |e|{let remove=event_target_value(&e)=="remove";change_step(handle,index,|op|{if let Operation::TreatEnds{treatment,..}=op{*treatment=if remove{collagene_core::chemistry::EndTreatment::Dephosphorylate}else{collagene_core::chemistry::EndTreatment::Phosphorylate};}Ok(())});}>
                <option value="add">"Phosphorylate"</option><option value="remove">"Dephosphorylate"</option>
            </select></label>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::RepairEnds{..}))>
            <label>"End repair"<select prop:value=move || match step(handle,index){Some(Operation::RepairEnds{method:collagene_core::chemistry::EndRepairMethod::FillFivePrimeOverhangs,..})=>"fill",Some(Operation::RepairEnds{method:collagene_core::chemistry::EndRepairMethod::RemoveThreePrimeOverhangs,..})=>"trim",_=>"blunt"}
                on:change=move |e|{let value=event_target_value(&e);change_step(handle,index,|op|{if let Operation::RepairEnds{method,..}=op{*method=match value.as_str(){"fill"=>collagene_core::chemistry::EndRepairMethod::FillFivePrimeOverhangs,"trim"=>collagene_core::chemistry::EndRepairMethod::RemoveThreePrimeOverhangs,_=>collagene_core::chemistry::EndRepairMethod::Blunt};}Ok(())});}>
                <option value="blunt">"Blunt"</option><option value="fill">"Fill 5′ overhangs"</option><option value="trim">"Remove 3′ overhangs"</option>
            </select></label>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::Ligate{..}))>
            <label><input type="checkbox" prop:checked=move || matches!(step(handle,index),Some(Operation::Ligate{allow_nicked:true,..}))
                on:change=move |e|{let value=event_target_checked(&e);change_step(handle,index,|op|{if let Operation::Ligate{allow_nicked,..}=op{*allow_nicked=value;}Ok(())});}/>"Allow nicked product"</label>
        </Show>
        <For each=move || 0..step(handle,index).and_then(|op|oriented_fragments(&op).map(|fragments|fragments.len())).unwrap_or(0) key=|i|*i children=move |slot|view!{
            <label><input type="checkbox" prop:checked=move || step(handle,index).and_then(|op|oriented_fragments(&op).and_then(|fragments|fragments.get(slot)).map(|fragment|fragment.reverse)).unwrap_or(false)
                on:change=move |e|{let value=event_target_checked(&e);change_step(handle,index,|op|{if let Some(fragments)=oriented_fragments_mut(op){fragments.get_mut(slot).ok_or("Fragment unavailable")?.reverse=value;}Ok(())});}/>{format!("Reverse input {}",slot+1)}</label>
        }/>
        <Show when=move || matches!(step(handle,index),Some(Operation::HomologyAssembly{..}|Operation::HomologyAnnealing{..}))>
            <PhysicalOverlapOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::ResectThreePrime{..}))>
            <ResectionOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::HomologyAssembly{..}|Operation::HomologyAnnealing{..}|Operation::ProfiledOverlap{..}))>
            <HomologyMethodOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::OverlapExtension{..}))>
            <ExtensionOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::GoldenGate{..}|Operation::SelectedGoldenGate{..}))>
            <GoldenGateOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::AnnealOligos{..}|Operation::DeclareSourceTermini{..}))>
            <TerminalOptions handle index/>
        </Show>
        <Show when=move || matches!(step(handle,index),Some(Operation::DeclareSourceModifications{..}|Operation::DeclareSourceTermini{..}))>
            <GenerationOptions handle index/>
        </Show>
    }
}
fn candidate_index(op: &Operation) -> Option<usize> {
    match op {
        Operation::Digest { fragment_index, .. }
        | Operation::CatalogDigest { fragment_index, .. }
        | Operation::CheckedDigest { fragment_index, .. } => Some(*fragment_index),
        Operation::GoldenGate {
            candidate_index, ..
        }
        | Operation::SelectedGoldenGate {
            candidate_index, ..
        }
        | Operation::AnnealOligos {
            candidate_index, ..
        } => Some(*candidate_index),
        _ => None,
    }
}
fn set_candidate_index(op: &mut Operation, index: usize) {
    if let Operation::SelectedGoldenGate {
        templates, options, ..
    } = op
    {
        *op = Operation::GoldenGate {
            templates: templates.clone(),
            options: options.clone(),
            candidate_index: index,
        };
        return;
    }
    match op {
        Operation::Digest { fragment_index, .. }
        | Operation::CatalogDigest { fragment_index, .. }
        | Operation::CheckedDigest { fragment_index, .. } => *fragment_index = index,
        Operation::GoldenGate {
            candidate_index, ..
        }
        | Operation::AnnealOligos {
            candidate_index, ..
        } => *candidate_index = index,
        _ => (),
    }
}
#[component]
fn PhysicalOverlapOptions(handle: Handle, index: usize) -> impl IntoView {
    let lengths = move || match step(handle, index) {
        Some(Operation::HomologyAssembly { policy, .. }) => policy.overlaps,
        Some(Operation::HomologyAnnealing { policy, .. }) => policy.overlaps,
        _ => vec![],
    };
    view! {<For each=move||0..lengths().len() key=|i|*i children=move|junction|view!{
        <label>{format!("Junction {} overlap (bp)",junction+1)}<input type="number" min="1" max="1000" prop:value=move||lengths().get(junction).copied().unwrap_or(20)
            on:change=move|e|{let value=event_target_value(&e).parse::<usize>();change_step(handle,index,|op|{
                let value=value.map_err(|_|"Enter an overlap length.")?;if !(1..=1000).contains(&value){return Err("Overlap must be 1–1,000 bases.".into());}
                let overlaps=match op{Operation::HomologyAssembly{policy,..}=>&mut policy.overlaps,Operation::HomologyAnnealing{policy,..}=>&mut policy.overlaps,_=>return Err("Step changed.".into())};
                *overlaps.get_mut(junction).ok_or("Junction unavailable")?=value;Ok(())
            });}/></label>
    }/>}
}
#[component]
fn ResectionOptions(handle: Handle, index: usize) -> impl IntoView {
    view! {<For each=||[false,true] key=|right|*right children=move|right|view!{
        <label>{if right{"Right 3′ removal (bp)"}else{"Left 3′ removal (bp)"}}<input type="number" min="0" max="100000" prop:value=move||match step(handle,index){Some(Operation::ResectThreePrime{cuts,..})=>if right{cuts.right}else{cuts.left},_=>0}
            on:change=move|e|{let value=event_target_value(&e).parse::<usize>();change_step(handle,index,|op|{let value=value.map_err(|_|"Enter a base count.")?;if value>100000{return Err("Removal exceeds its limit.".into());}if let Operation::ResectThreePrime{cuts,..}=op{if right{cuts.right=value;}else{cuts.left=value;}}Ok(())});}/></label>
    }/>}
}

#[component]
fn StageInspection(handle: Handle) -> impl IntoView {
    use collagene_core::{
        planning::workflow::authoring,
        protocol::{
            request::Request,
            schema::{AnalysisJob, AnalysisResult},
        },
    };
    use std::sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    };
    let report = RwSignal::new(None::<authoring::Report>);
    let busy = RwSignal::new(false);
    let alive = StoredValue::new(Arc::new(AtomicBool::new(true)));
    on_cleanup(move || alive.with_value(|alive| alive.store(false, Ordering::Relaxed)));
    let inspect = move |_| {
        let connection = untrack(crate::library::library_client::analysis_connection);
        if !connection.1 {
            return;
        }
        let request = authoring::Request {
            workflow: handle.data(),
            edit: authoring::Edit::Inspect,
        };
        let revision = match request.revision() {
            Ok(revision) => revision,
            Err(error) => {
                handle.error(error);
                return;
            }
        };
        let fingerprint = request.workflow.fingerprint().ok();
        let active = Arc::new(AtomicBool::new(true));
        alive.update_value(|previous| {
            previous.store(false, Ordering::Relaxed);
            *previous = active.clone();
        });
        busy.set(true);
        report.set(None);
        wasm_bindgen_futures::spawn_local(async move {
            let response = crate::platform::analysis::analyze_cancellable(
                Request {
                    id: 0,
                    revision: revision.clone(),
                    job: AnalysisJob::WorkflowAuthoring {
                        request: request.clone(),
                    },
                },
                active.clone(),
            )
            .await;
            if !active.load(Ordering::Relaxed)
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            busy.set(false);
            let current = handle
                .controller
                .entries
                .try_get_untracked()
                .and_then(|entries| entries.into_iter().find(|entry| entry.id == handle.id));
            if current.and_then(|entry| entry.data.fingerprint().ok()) != fingerprint {
                return;
            }
            let result = (|| {
                let response = response?;
                if response.revision != revision {
                    return Err("Workflow steps changed during inspection.".into());
                }
                match response.result {
                    AnalysisResult::WorkflowAuthoring(value) => {
                        value.validate_for(&request)?;
                        Ok(value)
                    }
                    AnalysisResult::Error(error) => Err(error),
                    _ => Err("Unexpected workflow inspection response.".into()),
                }
            })();
            match result {
                Ok(value) => report.set(Some(value)),
                Err(error) => handle.error(error),
            }
        });
    };
    view! {
        <button class="text-tool" disabled=move||busy.get()||handle.with(|workflow|workflow.plan.steps.is_empty()) on:click=inspect>{move||if busy.get(){"Inspecting stages…"}else{"Inspect stages"}}</button>
        {move||report.get().filter(|report|report.workflow.fingerprint().ok()==handle.with(|workflow|workflow.fingerprint().ok())).map(|report|view!{
            <table class="wf-stage-summary"><thead><tr><th>"Step"</th><th>"Product"</th><th>"State"</th></tr></thead><tbody>
                {report.steps.into_iter().map(|step|view!{<tr><td>{format!("{}. {}",step.index+1,step.label)}</td><td>{step.bases.map(|bases|format!("{bases} bp")).unwrap_or_else(||"—".into())}</td><td>{format!("{}{}",step.state,if step.physical_material{" · physical product"}else{""})}</td></tr>}).collect_view()}
            </tbody></table>
        })}
    }
}

fn homology_method(
    operation: &Operation,
) -> Option<collagene_core::cloning::overlap::profiles::OverlapMethod> {
    match operation {
        Operation::HomologyAssembly { options, .. }
        | Operation::HomologyAnnealing { options, .. }
        | Operation::ProfiledOverlap { options, .. } => Some(options.method),
        _ => None,
    }
}
fn change_homology_method(
    operation: &mut Operation,
    method: collagene_core::cloning::overlap::profiles::OverlapMethod,
) -> Result<(), String> {
    use collagene_core::cloning::overlap::{
        annealing, assembly, profiles::OverlapMethod, resection,
    };
    match operation {
        Operation::ProfiledOverlap { options, .. } => options.method = method,
        Operation::HomologyAssembly { options, .. } if method != OverlapMethod::InFusion => {
            options.method = method
        }
        Operation::HomologyAnnealing { options, .. } if method == OverlapMethod::InFusion => {
            options.method = method
        }
        Operation::HomologyAssembly {
            fragments,
            options,
            policy,
            backbone_fragment,
        } => {
            let circular = policy.topology == collagene_model::Topology::Circular;
            let cuts = (0..fragments.len())
                .map(|slot| resection::Cuts {
                    left: if slot > 0 {
                        policy.overlaps.get(slot - 1).copied().unwrap_or(20)
                    } else if circular {
                        policy.overlaps.last().copied().unwrap_or(20)
                    } else {
                        0
                    },
                    right: policy.overlaps.get(slot).copied().unwrap_or(0),
                })
                .collect();
            let mut profile = options.clone();
            profile.method = method;
            *operation = Operation::HomologyAnnealing {
                backbone_fragment: *backbone_fragment,
                fragments: fragments.clone(),
                options: profile,
                policy: annealing::Options {
                    overlaps: policy.overlaps.clone(),
                    topology: policy.topology,
                    cuts,
                    min_paired_bases: policy.min_paired_bases,
                    max_comparisons: policy.max_comparisons,
                    max_candidates: policy.max_candidates,
                    planned_rescue: Some(annealing::PlannedRescue::EcoliTransformation),
                },
            };
        }
        Operation::HomologyAnnealing {
            fragments,
            options,
            policy,
            backbone_fragment,
        } => {
            let mut profile = options.clone();
            profile.method = method;
            *operation = Operation::HomologyAssembly {
                backbone_fragment: *backbone_fragment,
                fragments: fragments.clone(),
                options: profile,
                policy: assembly::Options {
                    overlaps: policy.overlaps.clone(),
                    topology: policy.topology,
                    resection: assembly::Resection::ExactHomology,
                    outer_end_policy: assembly::OuterEndPolicy::JoiningEndsOnly,
                    min_paired_bases: policy.min_paired_bases,
                    max_comparisons: policy.max_comparisons,
                    max_candidates: policy.max_candidates,
                },
            };
        }
        _ => return Err("Choose a homology assembly step.".into()),
    }
    Ok(())
}
#[component]
fn HomologyMethodOptions(handle: Handle, index: usize) -> impl IntoView {
    use collagene_core::cloning::overlap::profiles::OverlapMethod;
    view! {
        <label>"Method"
            <select prop:value=move || {
                match step(handle,index).and_then(|operation|homology_method(&operation)) {
                    Some(OverlapMethod::Gibson)=>"gibson",Some(OverlapMethod::InFusion)=>"infusion",_=>"hifi",
                }
            } on:change=move |event| {
                let method=match event_target_value(&event).as_str(){"gibson"=>OverlapMethod::Gibson,"infusion"=>OverlapMethod::InFusion,_=>OverlapMethod::HiFi};
                change_step(handle,index,|operation|change_homology_method(operation,method));
            }>
                <option value="hifi">"HiFi"</option><option value="gibson">"Gibson"</option><option value="infusion">"In-Fusion"</option>
            </select>
        </label>
    }
}
#[component]
fn ExtensionOptions(handle: Handle, index: usize) -> impl IntoView {
    view! {
        <label>"Overlap (bp)"
            <input type="number" min="1" max="1000" prop:value=move || {
                match step(handle,index){Some(Operation::OverlapExtension{options,..})=>options.overlap,_=>20}
            } on:change=move |event| {
                let value=event_target_value(&event).parse::<usize>();
                change_step(handle,index,|operation|{
                    let value=value.map_err(|_|"Enter an overlap length.")?;
                    if !(1..=1000).contains(&value){return Err("Overlap must be 1–1,000 bases.".into());}
                    if let Operation::OverlapExtension{options,..}=operation {
                        options.overlap=value;options.min_paired_bases=options.min_paired_bases.min(value);
                    }
                    Ok(())
                });
            }/>
        </label>
        <For each=||[false,true] key=|right|*right children=move |right|view! {
            <label>
                <input type="checkbox" prop:checked=move || {
                    match step(handle,index){Some(Operation::OverlapExtension{left,right:other,..})=>if right{other.reverse}else{left.reverse},_=>false}
                } on:change=move |event| {
                    let reverse=event_target_checked(&event);
                    change_step(handle,index,|operation|{
                        if let Operation::OverlapExtension{left,right:other,..}=operation {
                            if right{other.reverse=reverse;}else{left.reverse=reverse;}
                        }
                        Ok(())
                    });
                }/>
                {if right{"Reverse right input"}else{"Reverse left input"}}
            </label>
        }/>
    }
}
fn golden_gate_options(
    operation: &Operation,
) -> Option<&collagene_core::cloning::golden_gate::GoldenGateOptions> {
    match operation {
        Operation::GoldenGate { options, .. } | Operation::SelectedGoldenGate { options, .. } => {
            Some(options)
        }
        _ => None,
    }
}
#[component]
fn GoldenGateOptions(handle: Handle, index: usize) -> impl IntoView {
    use collagene_core::cloning::golden_gate::GoldenGateEnzyme;
    let changed = move |event| {
        let enzyme = match event_target_value(&event).as_str() {
            "bsmbi" => GoldenGateEnzyme::BsmBI,
            "bbsi" => GoldenGateEnzyme::BbsI,
            "sapi" => GoldenGateEnzyme::SapI,
            _ => GoldenGateEnzyme::BsaI,
        };
        change_step(handle, index, |operation| {
            let (templates, mut options) = match operation {
                Operation::GoldenGate {
                    templates, options, ..
                }
                | Operation::SelectedGoldenGate {
                    templates, options, ..
                } => (templates.clone(), options.clone()),
                _ => return Err("Choose a Golden Gate step.".into()),
            };
            options.enzyme = enzyme;
            *operation = Operation::GoldenGate {
                templates,
                options,
                candidate_index: 0,
            };
            Ok(())
        });
    };
    view! {
        <label>"Enzyme"
            <select prop:value=move || {
                match step(handle,index).and_then(|operation|golden_gate_options(&operation).map(|options|options.enzyme)){
                    Some(GoldenGateEnzyme::BsmBI)=>"bsmbi",Some(GoldenGateEnzyme::BbsI)=>"bbsi",Some(GoldenGateEnzyme::SapI)=>"sapi",_=>"bsai",
                }
            } on:change=changed>
                <option value="bsai">"BsaI"</option><option value="bsmbi">"BsmBI"</option><option value="bbsi">"BbsI"</option><option value="sapi">"SapI"</option>
            </select>
        </label>
        <label>
            <input type="checkbox" prop:checked=move || step(handle,index).is_some_and(|operation|golden_gate_options(&operation).is_some_and(|options|options.both_orientations))
                on:change=move |event|{
                    let both=event_target_checked(&event);
                    change_step(handle,index,|operation|{
                        let (templates,mut options)=match operation {
                            Operation::GoldenGate{templates,options,..}|Operation::SelectedGoldenGate{templates,options,..}=>(templates.clone(),options.clone()),
                            _=>return Err("Choose a Golden Gate step.".into()),
                        };
                        options.both_orientations=both;
                        *operation=Operation::GoldenGate{templates,options,candidate_index:0};
                        Ok(())
                    });
                }/>
            "Search both orientations"
        </label>
    }
}

fn terminus(operation: &Operation, slot: usize) -> Option<collagene_core::chemistry::Terminus> {
    match operation {
        Operation::DeclareSourceTermini { left, right, .. } => {
            Some(if slot == 0 { *left } else { *right })
        }
        Operation::AnnealOligos { options, .. } => Some(if slot == 0 {
            options.top_chemistry
        } else {
            options.bottom_chemistry
        }),
        _ => None,
    }
}
fn terminus_mut(
    operation: &mut Operation,
    slot: usize,
) -> Option<&mut collagene_core::chemistry::Terminus> {
    match operation {
        Operation::DeclareSourceTermini { left, right, .. } => {
            Some(if slot == 0 { left } else { right })
        }
        Operation::AnnealOligos { options, .. } => Some(if slot == 0 {
            &mut options.top_chemistry
        } else {
            &mut options.bottom_chemistry
        }),
        _ => None,
    }
}
#[component]
fn TerminalOptions(handle: Handle, index: usize) -> impl IntoView {
    use collagene_core::chemistry::{FivePrime, ThreePrime};
    view! {
        <details>
            <summary>"End chemistry"</summary>
            <For each=||0..2 key=|slot|*slot children=move |slot|view!{
                <fieldset>
                    <legend>{move || {
                        if matches!(step(handle,index),Some(Operation::AnnealOligos{..})){
                            if slot==0{"Top oligo"}else{"Bottom oligo"}
                        }else if slot==0{"Left end"}else{"Right end"}
                    }}</legend>
                    <label>"5′"
                        <select prop:value=move || {
                            match step(handle,index).and_then(|operation|terminus(&operation,slot)).map(|end|end.five_prime){
                                Some(FivePrime::Hydroxyl)=>"hydroxyl",Some(FivePrime::Phosphate)=>"phosphate",_=>"unknown",
                            }
                        } on:change=move |event|{
                            let chemistry=match event_target_value(&event).as_str(){"hydroxyl"=>FivePrime::Hydroxyl,"phosphate"=>FivePrime::Phosphate,_=>FivePrime::Unknown};
                            change_step(handle,index,|operation|{terminus_mut(operation,slot).ok_or("Step changed.")?.five_prime=chemistry;Ok(())});
                        }>
                            <option value="hydroxyl">"Hydroxyl"</option><option value="phosphate">"Phosphate"</option><option value="unknown">"Unknown"</option>
                        </select>
                    </label>
                    <label>"3′"
                        <select prop:value=move || {
                            match step(handle,index).and_then(|operation|terminus(&operation,slot)).map(|end|end.three_prime){
                                Some(ThreePrime::Hydroxyl)=>"hydroxyl",Some(ThreePrime::Blocked)=>"blocked",_=>"unknown",
                            }
                        } on:change=move |event|{
                            let chemistry=match event_target_value(&event).as_str(){"hydroxyl"=>ThreePrime::Hydroxyl,"blocked"=>ThreePrime::Blocked,_=>ThreePrime::Unknown};
                            change_step(handle,index,|operation|{terminus_mut(operation,slot).ok_or("Step changed.")?.three_prime=chemistry;Ok(())});
                        }>
                            <option value="hydroxyl">"Hydroxyl"</option><option value="blocked">"Blocked"</option><option value="unknown">"Unknown"</option>
                        </select>
                    </label>
                </fieldset>
            }/>
            <Show when=move || matches!(step(handle,index),Some(Operation::AnnealOligos{..}))>
                <label>"Minimum paired bases"
                    <input type="number" min="1" max="1000" prop:value=move || {
                        match step(handle,index){Some(Operation::AnnealOligos{options,..})=>options.min_paired_bases,_=>12}
                    } on:change=move |event|{
                        let value=event_target_value(&event).parse::<usize>();
                        change_step(handle,index,|operation|{
                            let value=value.map_err(|_|"Enter a paired length.")?;
                            if !(1..=1000).contains(&value){return Err("Choose 1–1,000 paired bases.".into());}
                            if let Operation::AnnealOligos{options,..}=operation{options.min_paired_bases=value;}
                            Ok(())
                        });
                    }/>
                </label>
            </Show>
        </details>
    }
}

fn generation(
    operation: &Operation,
) -> Option<&collagene_core::chemistry::tracked_duplex::GenerationAssumptions> {
    match operation {
        Operation::DeclareSourceModifications { assumptions, .. } => Some(assumptions),
        Operation::DeclareSourceTermini { generation, .. } => generation.as_ref(),
        _ => None,
    }
}
fn set_generation(
    operation: &mut Operation,
    value: Option<collagene_core::chemistry::tracked_duplex::GenerationAssumptions>,
) -> Result<(), String> {
    match operation {
        Operation::DeclareSourceModifications { assumptions, .. } => {
            *assumptions = value.ok_or("Choose the source methylation states.")?
        }
        Operation::DeclareSourceTermini { generation, .. } => *generation = value,
        _ => return Err("Choose a source declaration.".into()),
    }
    Ok(())
}
fn generation_preset(operation: &Operation) -> &'static str {
    use collagene_core::chemistry::methylation::MethylationState::{
        FullyModified, Unknown, Unmodified,
    };
    match generation(operation) {
        None => "none",
        Some(value) if value.dam == Unknown && value.dcm == Unknown && value.cpg == Unknown => {
            "unknown"
        }
        Some(value)
            if value.dam == Unmodified && value.dcm == Unmodified && value.cpg == Unmodified =>
        {
            "unmodified"
        }
        Some(value)
            if value.dam == FullyModified
                && value.dcm == FullyModified
                && value.cpg == Unmodified =>
        {
            "dam-dcm"
        }
        _ => "custom",
    }
}
#[component]
fn GenerationOptions(handle: Handle, index: usize) -> impl IntoView {
    use collagene_core::chemistry::{
        methylation::MethylationState, tracked_duplex::GenerationAssumptions,
    };
    view! {
        <label>"Methylation"
            <select prop:value=move || {step(handle,index).map(|operation|generation_preset(&operation)).unwrap_or("none")}
                on:change=move |event|{
                    let preset=event_target_value(&event);
                    change_step(handle,index,|operation|{
                        if preset=="custom"{return Ok(());}
                        if preset=="none"{return set_generation(operation,None);}
                        let host=generation(operation).and_then(|current|current.host.clone());
                        let value=match preset.as_str(){
                            "unmodified"=>GenerationAssumptions{host,dam:MethylationState::Unmodified,dcm:MethylationState::Unmodified,cpg:MethylationState::Unmodified},
                            "dam-dcm"=>GenerationAssumptions{host,dam:MethylationState::FullyModified,dcm:MethylationState::FullyModified,cpg:MethylationState::Unmodified},
                            _=>GenerationAssumptions{host,..Default::default()},
                        };
                        set_generation(operation,Some(value))
                    });
                }>
                <Show when=move || matches!(step(handle,index),Some(Operation::DeclareSourceTermini{..}))>
                    <option value="none">"Unspecified"</option>
                </Show>
                <option value="unknown">"Dam / Dcm / CpG unknown"</option>
                <option value="unmodified">"Unmodified"</option><option value="dam-dcm">"Dam + Dcm"</option>
                <option value="custom" disabled=true>"Custom"</option>
            </select>
        </label>
        <details>
            <summary>"Individual methylation states"</summary>
            <For each=||0..3 key=|category|*category children=move |category|view!{
                <label>{match category{0=>"Dam",1=>"Dcm",_=>"CpG"}}
                    <select prop:value=move || {
                        let state=step(handle,index).and_then(|operation|generation(&operation).map(|value|match category{0=>value.dam,1=>value.dcm,_=>value.cpg}));
                        match state{Some(MethylationState::Unmodified)=>"unmodified",Some(MethylationState::FullyModified)=>"modified",Some(MethylationState::HemiOrMixed)=>"mixed",_=>"unknown"}
                    } on:change=move |event|{
                        let state=match event_target_value(&event).as_str(){"unmodified"=>MethylationState::Unmodified,"modified"=>MethylationState::FullyModified,"mixed"=>MethylationState::HemiOrMixed,_=>MethylationState::Unknown};
                        change_step(handle,index,|operation|{
                            let mut value=generation(operation).cloned().unwrap_or_default();
                            match category{0=>value.dam=state,1=>value.dcm=state,_=>value.cpg=state}
                            set_generation(operation,Some(value))
                        });
                    }>
                        <option value="unknown">"Unknown"</option><option value="unmodified">"Unmodified"</option>
                        <option value="modified">"Fully modified"</option><option value="mixed">"Hemi / mixed"</option>
                    </select>
                </label>
            }/>
        </details>
    }
}

#[derive(Clone)]
struct CatalogDraft {
    source: Source,
    enzymes: Vec<String>,
    fragment: usize,
    conditions: Option<collagene_core::cloning::restriction::conditions::ReactionConditions>,
}
impl CatalogDraft {
    fn current(handle: Handle, index: usize) -> Self {
        handle.with(|workflow| match workflow.plan.steps.get(index) {
            Some(Operation::CatalogDigest {
                template,
                selection,
                fragment_index,
                conditions,
            }) => Self {
                source: template.clone(),
                enzymes: selection
                    .enzymes
                    .iter()
                    .map(|enzyme| enzyme.id.clone())
                    .collect(),
                fragment: *fragment_index,
                conditions: conditions.clone(),
            },
            Some(Operation::Digest {
                template,
                enzymes,
                fragment_index,
            }) => {
                let names = collagene_core::cloning::restriction::catalog::browsing_catalog().ok();
                let ids = names
                    .as_ref()
                    .map(|catalog| {
                        enzymes
                            .iter()
                            .filter_map(|name| {
                                catalog
                                    .edition()
                                    .enzymes
                                    .iter()
                                    .find(|enzyme| enzyme.name.eq_ignore_ascii_case(name))
                                    .map(|enzyme| enzyme.id.clone())
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                Self {
                    source: template.clone(),
                    enzymes: ids,
                    fragment: *fragment_index,
                    conditions: None,
                }
            }
            _ => Self {
                source: if index > 0 {
                    Source::Step(index - 1)
                } else {
                    workflow
                        .plan
                        .inputs
                        .first()
                        .map(|input| Source::Input(input.id.clone()))
                        .unwrap_or_else(|| Source::Input(String::new()))
                },
                enzymes: vec![],
                fragment: 0,
                conditions: None,
            },
        })
    }
}
#[component]
fn CatalogDigestEditor(
    handle: Handle,
    index: usize,
    #[prop(optional)] on_applied: Option<Callback<()>>,
) -> impl IntoView {
    use collagene_core::{
        planning::workflow::authoring_catalog,
        protocol::{
            request::Request,
            schema::{AnalysisJob, AnalysisResult},
        },
    };
    use std::sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    };
    let initial = CatalogDraft::current(handle, index);
    let source = RwSignal::new(source_value(&initial.source));
    let enzymes = RwSignal::new(initial.enzymes);
    let fragment = RwSignal::new(initial.fragment);
    let conditions = RwSignal::new(initial.conditions);
    let filter = RwSignal::new(String::new());
    let report = RwSignal::new(None::<authoring_catalog::Report>);
    let busy = RwSignal::new(false);
    let alive = StoredValue::new(None::<Arc<AtomicBool>>);
    let catalog =
        StoredValue::new(collagene_core::cloning::restriction::catalog::browsing_catalog().ok());
    let operation = Memo::new(move |_| {
        step(handle, index).and_then(|operation| postcard::to_allocvec(&operation).ok())
    });
    Effect::new(move |_| {
        let _ = operation.get();
        let current = untrack(move || CatalogDraft::current(handle, index));
        source.set(source_value(&current.source));
        enzymes.set(current.enzymes);
        fragment.set(current.fragment);
        conditions.set(current.conditions);
    });
    let current = move || -> Result<authoring_catalog::Request, String> {
        Ok(authoring_catalog::Request {
            workflow: handle.data(),
            index,
            source: parse_source(&source.get())?,
            enzyme_ids: enzymes.get(),
            fragment_index: 0,
            conditions: conditions.get(),
        })
    };
    let identity = Memo::new(move |_| {
        (
            crate::library::library_client::analysis_connection(),
            current().and_then(|request| request.revision()),
        )
    });
    Effect::new(move |_| {
        let _ = identity.get();
        if let Some(task) = alive.get_value() {
            task.store(false, Ordering::Relaxed);
        }
        report.set(None);
        busy.set(false);
    });
    on_cleanup(move || {
        if let Some(task) = alive.get_value() {
            task.store(false, Ordering::Relaxed);
        }
    });
    let inspect = move |_| {
        let connection = untrack(crate::library::library_client::analysis_connection);
        if !connection.1 {
            return;
        }
        let request = match untrack(current) {
            Ok(request) => request,
            Err(error) => {
                handle.error(error);
                return;
            }
        };
        let revision = match request.revision() {
            Ok(revision) => revision,
            Err(error) => {
                handle.error(error);
                return;
            }
        };
        let task = Arc::new(AtomicBool::new(true));
        if let Some(old) = alive.get_value() {
            old.store(false, Ordering::Relaxed);
        }
        alive.set_value(Some(task.clone()));
        busy.set(true);
        report.set(None);
        wasm_bindgen_futures::spawn_local(async move {
            let response = crate::platform::analysis::analyze_cancellable(
                Request {
                    id: 0,
                    revision: revision.clone(),
                    job: AnalysisJob::WorkflowCatalogDigest {
                        request: request.clone(),
                    },
                },
                task.clone(),
            )
            .await;
            if !task.load(Ordering::Relaxed)
                || untrack(crate::library::library_client::analysis_connection) != connection
                || untrack(current)
                    .and_then(|request| request.revision())
                    .ok()
                    .as_ref()
                    != Some(&revision)
            {
                return;
            }
            busy.set(false);
            let result = (|| {
                let response = response?;
                if response.id != 0 || response.revision != revision {
                    return Err("The digest source changed.".into());
                }
                match response.result {
                    AnalysisResult::WorkflowCatalogDigest(value) => {
                        value.validate_for(&request)?;
                        Ok(value)
                    }
                    AnalysisResult::Error(error) => Err(error),
                    _ => Err("Unexpected digest response.".into()),
                }
            })();
            match result {
                Ok(value) => report.set(Some(value)),
                Err(error) => handle.error(error),
            }
        });
    };
    let apply = move |_| {
        let result = (|| {
            let request = untrack(current)?;
            let value = report.get_untracked().ok_or("Preview the digest first.")?;
            value.validate_for(&request)?;
            let selected = fragment.get_untracked();
            if !value
                .fragments
                .iter()
                .any(|fragment| fragment.index == selected)
            {
                return Err("Choose a current fragment.".into());
            }
            // Choosing another retained cut-order index edits the declaration;
            // committing and every downstream consumer freshly execute it.
            let mut operation = value.operation;
            if let Operation::CatalogDigest { fragment_index, .. } = &mut operation {
                *fragment_index = selected;
            }
            handle.edit(|workflow| {
                if workflow.fingerprint()? != request.workflow.fingerprint()? {
                    return Err("The digest source changed.".into());
                }
                workflow.plan = if index == workflow.plan.steps.len() {
                    workflow.plan.clone().inserted(index, operation)
                } else {
                    workflow.plan.clone().replaced(index, operation)
                }
                .map_err(|error| error.to_string())?;
                if let Some(builder) = &mut workflow.builder {
                    builder.enabled = false;
                }
                Ok(())
            })?;
            if let Some(applied) = on_applied {
                applied.run(());
            }
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            handle.error(error);
        }
    };
    view! {
        <label>"Source"<SourceSelect handle before=index value=Signal::derive(move ||source.get()) on_change=Callback::new(move |value|source.set(source_value(&value)))/></label>
        <label>"Enzymes"
            <input type="search" placeholder="Filter enzymes" prop:value=move ||filter.get() on:input=move |event|filter.set(event_target_value(&event))/>
            <select prop:value="" on:change=move |event|{
                let value=event_target_value(&event);
                if value.is_empty(){return;}
                enzymes.update(|selected|{if !selected.contains(&value)&&selected.len()<64{selected.push(value);}});
            }>
                <option value="">"Add enzyme"</option>
                {move ||{
                    let query=filter.get().to_ascii_lowercase();
                    let selected=enzymes.get();
                    catalog.with_value(|catalog|catalog.as_ref().map(|catalog|catalog.edition().enzymes.iter().filter(|enzyme|enzyme.name.to_ascii_lowercase().contains(&query)&&!selected.contains(&enzyme.id)).map(|enzyme|view!{
                        <option value=enzyme.id.clone()>{enzyme.name.clone()}</option>
                    }).collect_view()))
                }}
            </select>
        </label>
        <div class="wf-controls">
            {move ||enzymes.get().into_iter().map(|id|{
                let label=catalog.with_value(|catalog|catalog.as_ref().and_then(|catalog|catalog.edition().enzymes.iter().find(|enzyme|enzyme.id==id).map(|enzyme|enzyme.name.clone()))).unwrap_or_else(||id.clone());
                view!{<button class="text-tool" title="Remove enzyme" on:click=move |_|enzymes.update(|selected|selected.retain(|selected|selected!=&id))>{format!("{label} ×")}</button>}
            }).collect_view()}
        </div>
        <button class="text-tool" disabled=move ||busy.get()||enzymes.with(Vec::is_empty) on:click=inspect>{move ||if busy.get(){"Digesting…"}else{"Preview fragments"}}</button>
        {move ||report.get().map(|report|view!{
            <label>"Fragment"
                <select prop:value=move ||fragment.get().to_string() on:change=move |event|{
                    if let Ok(index)=event_target_value(&event).parse::<usize>(){fragment.set(index);}
                }>
                    {report.fragments.into_iter().map(|fragment|{
                        let ends=fragment.duplex.ends.as_ref().map(|(left,right)|format!(" · {} / {}",digest_end_label(left),digest_end_label(right))).unwrap_or_default();
                        view!{<option value=fragment.index.to_string()>{format!("{} · {} bp{}",fragment.index+1,fragment.duplex.top_length,ends)}</option>}
                    }).collect_view()}
                </select>
            </label>
            <button class="button secondary" on:click=apply>"Use fragment"</button>
        })}
    }
}
fn digest_end_label(end: &collagene_core::chemistry::End) -> String {
    use collagene_core::chemistry::Polarity;
    match end.polarity {
        Polarity::Blunt => "blunt".into(),
        Polarity::FivePrime => format!("5′ {}", end.overhang),
        Polarity::ThreePrime => format!("3′ {}", end.overhang),
    }
}

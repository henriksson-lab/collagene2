//! Shared per-part preparation and native fragment choices.
use super::view::Handle;
use collagene_core::{
    chemistry::{EndRepairMethod, EndTreatment},
    cloning::{
        ligation::tailing::TailingBase,
        restriction::{
            catalog::catalog::browsing::BrowsingCatalog,
            conditions::{ChosenFormulation, ReactionConditions},
        },
    },
    planning::workflow::{
        BuilderChoices, BuilderMethod, Placement,
        ligation::ComponentChoices,
        preparation::{Acquisition, ComponentPreparation, Preparation, PrimerTails},
    },
};
use leptos::prelude::*;

#[derive(Clone, Copy)]
struct PartForm {
    handle: Handle,
    component: StoredValue<String>,
}
impl PartForm {
    fn current(self) -> Option<Preparation> {
        self.handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == self.handle.id)
                .and_then(|entry| entry.data.builder.as_ref())
                .and_then(|builder| builder.method.as_ref())
                .and_then(|method| method.preparations())
                .and_then(|preparations| {
                    preparations
                        .iter()
                        .find(|entry| entry.component == self.component.get_value())
                })
                .map(|entry| entry.preparation.clone())
        })
    }
    fn change(self, change: impl FnOnce(&mut Preparation) -> Result<(), String>) {
        self.handle.builder_apply(|workflow| {
            let settings = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
                .and_then(|method| method.preparations_mut())
                .ok_or("Choose a cloning method.")?;
            if !settings
                .iter()
                .any(|entry| entry.component == self.component.get_value())
            {
                settings.push(ComponentPreparation {
                    component: self.component.get_value(),
                    preparation: Preparation::Pcr {
                        tail: None,
                        phosphorylate: false,
                        primers: None,
                    },
                });
            }
            let entry = settings
                .iter_mut()
                .find(|entry| entry.component == self.component.get_value())
                .ok_or("Choose a component preparation.")?;
            change(&mut entry.preparation)?;
            entry.preparation.validate()
        });
    }
    fn choices(self) -> Option<ComponentChoices> {
        self.handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == self.handle.id)
                .and_then(|entry| entry.choices.as_ref())
                .and_then(|choices| match choices {
                    BuilderChoices::Preparations(rows) => rows
                        .iter()
                        .find(|row| row.component == self.component.get_value())
                        .cloned(),
                    _ => None,
                })
        })
    }
    fn selected_fragment(self) -> String {
        let Some(Preparation::Digest {
            fragment_index,
            pcr,
            product_flanks,
            ..
        }) = self.current()
        else {
            return String::new();
        };
        let workflow = self.handle.data();
        let Ok(component) = workflow.component(&self.component.get_value()) else {
            return String::new();
        };
        self.choices()
            .and_then(|row| {
                row.choices.into_iter().find(|choice| {
                    choice.fragment_index == fragment_index
                        && (matches!(
                            workflow
                                .builder
                                .as_ref()
                                .and_then(|builder| builder.method.as_ref()),
                            Some(BuilderMethod::Overlap(_))
                        ) || choice.start == component.start && choice.end == component.end)
                        && (pcr.is_none()
                            || product_flanks.as_ref().is_some_and(|flanks| {
                                flanks.prefix == choice.prefix && flanks.suffix == choice.suffix
                            }))
                })
            })
            .map(|choice| choice.fragment_index.to_string())
            .unwrap_or_default()
    }
    fn conditions(self) -> Option<ReactionConditions> {
        match self.current() {
            Some(Preparation::Digest { conditions, .. }) => conditions,
            _ => None,
        }
    }
}

#[component]
pub(super) fn PreparationControls(handle: Handle) -> impl IntoView {
    view! {
        <section class="wf-method-settings">
            <For each=move ||handle.data().builder.map(|builder|builder.arrangement.into_iter().filter_map(|placement|match placement {
                Placement::Component {component,..}=>Some(component),_=>None,
            }).collect::<Vec<_>>()).unwrap_or_default()
                key=|id|id.clone()
                children=move |id|view! {<PartPreparation handle id/>}/>
        </section>
    }
}

#[component]
fn PartPreparation(handle: Handle, id: String) -> impl IntoView {
    let form = PartForm {
        handle,
        component: StoredValue::new(id),
    };
    let kind = move || match form.current() {
        Some(Preparation::Digest { .. }) => "digest",
        Some(Preparation::Pcr {
            tail: Some(TailingBase::A),
            ..
        }) => "atail",
        Some(Preparation::Pcr {
            tail: Some(TailingBase::T),
            ..
        }) => "ttail",
        Some(Preparation::Pcr { .. }) => "pcr",
        Some(Preparation::Anneal { .. }) => "anneal",
        Some(Preparation::Supplied {
            acquisition: Acquisition::DesignedSynthesis { .. },
            ..
        }) => "synthesis",
        Some(Preparation::Supplied { .. }) => "supplied",
        None => "",
    };
    let change_kind = move |event| {
        let kind = event_target_value(&event);
        if kind == "synthesis" {
            form.handle.builder_apply(|workflow| {
                workflow.declare_synthesis(
                    &form.component.get_value(),
                    None,
                    collagene_core::chemistry::Terminus::UNKNOWN,
                    collagene_core::chemistry::Terminus::UNKNOWN,
                )
            });
            return;
        }
        form.change(|preparation| {
            *preparation = match kind.as_str() {
                "digest" => Preparation::Digest {
                    enzymes: vec!["ecori".into()],
                    generation: None,
                    fragment_index: 0,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                },
                "pcr" => Preparation::Pcr {
                    tail: None,
                    phosphorylate: false,
                    primers: None,
                },
                "atail" => Preparation::Pcr {
                    tail: Some(TailingBase::A),
                    phosphorylate: false,
                    primers: None,
                },
                "ttail" => Preparation::Pcr {
                    tail: Some(TailingBase::T),
                    phosphorylate: false,
                    primers: None,
                },
                "supplied" => Preparation::Supplied {
                    input: form.component.get_value(),
                    acquisition: Acquisition::Supplied,
                    generation: None,
                    left: collagene_core::chemistry::Terminus::UNKNOWN,
                    right: collagene_core::chemistry::Terminus::UNKNOWN,
                },
                "anneal" => Preparation::Anneal {
                    bottom: String::new(),
                    candidate_index: None,
                    options: Default::default(),
                    phosphorylate: true,
                },
                _ => return Err("Choose a preparation.".into()),
            };
            Ok(())
        });
    };
    let phosphorylate = move |event| {
        let checked = event_target_checked(&event);
        form.change(|preparation| {
            match preparation {
                Preparation::Pcr { phosphorylate, .. }
                | Preparation::Anneal { phosphorylate, .. } => *phosphorylate = checked,
                Preparation::Digest { end_treatment, .. } => {
                    *end_treatment = checked.then_some(EndTreatment::Phosphorylate)
                }
                Preparation::Supplied { .. } => (),
            }
            Ok(())
        });
    };
    view! {
        <article class="wf-preparation">
            <strong>{move ||handle.data().component(&form.component.get_value()).map(|component|component.label.clone()).unwrap_or_default()}</strong>
            <div class="wf-controls">
                <label>"Prepare "
                    <select aria-label="Component preparation" prop:value=kind on:change=change_kind>
                        <option value="">"Choose preparation…"</option>
                        <option value="digest">"Restriction digest"</option>
                        <option value="pcr">"PCR"</option>
                        <option value="supplied">"Use supplied fragment"</option>
                        <Show when=move ||matches!(handle.data().builder.and_then(|builder|builder.method),Some(BuilderMethod::Overlap(_)|BuilderMethod::GoldenGate(_)))><option value="synthesis">"Design for synthesis"</option></Show>
                        <option value="atail">"PCR + A-tail"</option>
                        <option value="ttail">"PCR + T-tail"</option>
                        <option value="anneal">"Anneal oligos"</option>
                    </select>
                </label>
                <label><input type="checkbox" on:change=phosphorylate
                    prop:checked=move ||match form.current(){
                        Some(Preparation::Pcr {phosphorylate,..})|Some(Preparation::Anneal {phosphorylate,..})=>phosphorylate,
                        Some(Preparation::Digest {end_treatment,..})=>end_treatment==Some(EndTreatment::Phosphorylate),
                        _=>false,
                    }/>"Phosphorylate"</label>
            </div>
            <Show when=move ||kind()=="digest"><DigestControls form/></Show>
            <Show when=move ||kind()=="anneal"><OligoInsertControls form/></Show>
            <Show when=move ||matches!(form.current(),Some(Preparation::Supplied{..}))><SuppliedControls form/></Show>
            <Show when=move ||matches!(form.current(),Some(Preparation::Digest{..}|Preparation::Supplied{..}))><PreparationMethylation form/></Show>
        </article>
    }
}

#[component]
fn DigestControls(form: PartForm) -> impl IntoView {
    let enzymes = move |event| {
        let raw = event_target_value(&event);
        let parsed = (|| {
            let catalog = BrowsingCatalog::builtin().map_err(|error| error.to_string())?;
            raw.split(|character: char| character == ',' || character.is_whitespace())
                .filter(|name| !name.is_empty())
                .map(|name| {
                    catalog
                        .edition()
                        .enzymes
                        .iter()
                        .find(|enzyme| enzyme.id == name || enzyme.name.eq_ignore_ascii_case(name))
                        .map(|enzyme| enzyme.id.clone())
                        .ok_or_else(|| format!("Unknown enzyme: {name}"))
                })
                .collect::<Result<Vec<_>, String>>()
        })();
        form.change(|preparation| {
            if let Preparation::Digest {
                enzymes,
                conditions,
                product_flanks,
                ..
            } = preparation
            {
                *enzymes = parsed?;
                *conditions = None;
                *product_flanks = None;
            }
            Ok(())
        });
    };
    let add_sites = move |_| {
        let proposal = form.choices().and_then(|row| row.suggested_pcr);
        form.change(|preparation| {
            if let Preparation::Digest {
                pcr,
                product_flanks,
                ..
            } = preparation
            {
                *pcr =
                    Some(proposal.ok_or("Choose supported enzymes or enter the primer flanks.")?);
                *product_flanks = None;
            }
            Ok(())
        });
    };
    let fragment = move |event| {
        let index = event_target_value(&event).parse::<usize>().ok();
        let choice = form.choices().and_then(|row| {
            row.choices
                .into_iter()
                .find(|choice| Some(choice.fragment_index) == index)
        });
        form.handle.builder_apply(|workflow| {
            let choice = choice.ok_or("Choose a calculated digest fragment.")?;
            let preserve_core = matches!(
                workflow
                    .builder
                    .as_ref()
                    .and_then(|builder| builder.method.as_ref()),
                Some(BuilderMethod::Overlap(_))
            );
            let settings = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
                .and_then(|method| method.preparations_mut())
                .ok_or("Choose a cloning method.")?;
            if let Some(entry) = settings
                .iter_mut()
                .find(|entry| entry.component == form.component.get_value())
            {
                if let Preparation::Digest {
                    fragment_index,
                    pcr,
                    product_flanks,
                    ..
                } = &mut entry.preparation
                {
                    *fragment_index = choice.fragment_index;
                    *product_flanks = pcr.as_ref().map(|_| PrimerTails {
                        prefix: choice.prefix.clone(),
                        suffix: choice.suffix.clone(),
                    });
                }
            }
            let component = workflow
                .components
                .iter_mut()
                .find(|component| component.id == form.component.get_value())
                .ok_or("Component is unavailable.")?;
            if !preserve_core {
                component.start = choice.start;
                component.end = choice.end;
                component.digest_capture = None;
            }

            Ok(())
        });
    };
    let repair = move |event| {
        let selected = event_target_value(&event);
        form.change(|preparation| {
            if let Preparation::Digest {
                repair,
                product_flanks,
                ..
            } = preparation
            {
                *product_flanks = None;
                *repair = match selected.as_str() {
                    "" => None,
                    "fill" => Some(EndRepairMethod::FillFivePrimeOverhangs),
                    "trim" => Some(EndRepairMethod::RemoveThreePrimeOverhangs),
                    "blunt" => Some(EndRepairMethod::Blunt),
                    _ => return Err("Choose end repair.".into()),
                };
            }
            Ok(())
        });
    };
    let pcr = move |event| {
        let checked = event_target_checked(&event);
        form.change(|preparation| {
            if let Preparation::Digest {
                pcr,
                product_flanks,
                ..
            } = preparation
            {
                *product_flanks = None;
                *pcr = checked.then(|| PrimerTails {
                    prefix: String::new(),
                    suffix: String::new(),
                });
            }
            Ok(())
        });
    };
    view! {
        <div class="wf-controls">
            <label>"Enzymes "<input type="text" placeholder="EcoRI, BamHI" aria-label="Digest enzymes" on:change=enzymes
                prop:value=move ||match form.current(){Some(Preparation::Digest {enzymes,..})=>{
                    let catalog=BrowsingCatalog::builtin().ok();
                    enzymes.iter().map(|id|catalog.as_ref().and_then(|catalog|catalog.edition().enzymes.iter().find(|enzyme|&enzyme.id==id)).map(|enzyme|enzyme.name.clone()).unwrap_or_else(||id.clone())).collect::<Vec<_>>().join(", ")
                },_=>String::new()}/></label>
            <label>"Repair "<select aria-label="Digest end repair" on:change=repair
                prop:value=move ||match form.current(){Some(Preparation::Digest {repair,..})=>match repair {
                    None=>"",Some(EndRepairMethod::FillFivePrimeOverhangs)=>"fill",Some(EndRepairMethod::RemoveThreePrimeOverhangs)=>"trim",Some(EndRepairMethod::Blunt)=>"blunt",
                },_=>""}>
                <option value="">"Keep ends"</option><option value="fill">"Fill 5′ overhangs"</option>
                <option value="trim">"Trim 3′ overhangs"</option><option value="blunt">"Blunt ends"</option>
            </select></label>
            <label><input type="checkbox" on:change=pcr
                prop:checked=move ||matches!(form.current(),Some(Preparation::Digest {pcr:Some(_),..}))/>"PCR first"</label>
        </div>
        <Show when=move ||matches!(form.current(),Some(Preparation::Digest {..}))>
            <label>"Fragment "<select aria-label="Digest fragment" on:change=fragment
                prop:value=move ||form.selected_fragment()>
                <option value="">"Choose fragment…"</option>
                {move ||form.choices().map(|row|row.choices.into_iter().map(|choice|view! {
                    <option value=choice.fragment_index.to_string()>{choice.label}</option>
                }).collect_view())}
            </select></label>
        </Show>
        <Show when=move ||matches!(form.current(),Some(Preparation::Digest {pcr:Some(_),..}))>
            <PcrTails form/>
            <Show when=move ||form.choices().is_some_and(|row|row.suggested_pcr.is_some())>
                <button class="button secondary" on:click=add_sites>"Add enzyme sites"</button>
            </Show>
        </Show>
        {move ||form.choices().and_then(|row|row.error).map(|error|view! {<p class="error">{error}</p>})}
        <ReactionControls form/>
    }
}

#[component]
fn PcrTails(form: PartForm) -> impl IntoView {
    let change = move |prefix: bool, raw: String| {
        let normalized = if raw.trim().is_empty() {
            Ok(String::new())
        } else if raw.len() > 4096 {
            Err("Primer tail limit: 100 bases.".into())
        } else {
            collagene_model::Sequence::dna(&raw)
                .map(|bases| bases.as_str().to_string())
                .map_err(|error| error.to_string())
        };
        form.change(|preparation| {
            if let Preparation::Digest {
                pcr: Some(tails),
                product_flanks,
                ..
            } = preparation
            {
                *product_flanks = None;
                if prefix {
                    tails.prefix = normalized?;
                } else {
                    tails.suffix = normalized?;
                }
                tails.validate()?;
            }
            Ok(())
        });
    };
    view! {
        <div class="wf-controls">
            <label>"5′ flank "<input type="text" aria-label="Forward cloning-site flank"
                prop:value=move ||match form.current(){Some(Preparation::Digest {pcr:Some(tails),..})=>tails.prefix,_=>String::new()}
                on:change=move |event|change(true,event_target_value(&event))/></label>
            <label>"3′ flank "<input type="text" aria-label="Reverse cloning-site flank"
                prop:value=move ||match form.current(){Some(Preparation::Digest {pcr:Some(tails),..})=>tails.suffix,_=>String::new()}
                on:change=move |event|change(false,event_target_value(&event))/></label>

        </div>
    }
}

#[component]
fn OligoInsertControls(form: PartForm) -> impl IntoView {
    let bottom = move |event| {
        let id = event_target_value(&event);
        form.change(|preparation| {
            if let Preparation::Anneal {
                bottom,
                candidate_index,
                ..
            } = preparation
            {
                *bottom = id;
                *candidate_index = None;
            }
            Ok(())
        });
    };
    let paired = move |event| {
        let index = event_target_value(&event).parse::<usize>().ok();
        form.change(|preparation| {
            if let Preparation::Anneal {
                candidate_index, ..
            } = preparation
            {
                *candidate_index = index;
            }
            Ok(())
        });
    };
    view! {
        <div class="wf-controls">
            <label>"Bottom oligo "<select aria-label="Insert bottom oligo" on:change=bottom
                prop:value=move ||match form.current(){Some(Preparation::Anneal {bottom,..})=>bottom,_=>String::new()}>
                <option value="">"Choose oligo…"</option>
                {move ||form.handle.data().components.into_iter().filter(|component|component.id!=form.component.get_value()).map(|component|view! {
                    <option value=component.id>{component.label}</option>
                }).collect_view()}
            </select></label>
            <label>"Pairing "<select aria-label="Insert oligo pairing" on:change=paired
                prop:value=move ||match form.current(){Some(Preparation::Anneal {candidate_index,..})=>candidate_index.map(|index|index.to_string()).unwrap_or_default(),_=>String::new()}>
                <option value="">"Choose pairing…"</option>
                {move ||form.choices().and_then(|row|row.pairings).map(|pairings|pairings.choices.into_iter().map(|choice|view! {
                    <option value=choice.candidate_index.to_string()>{choice.label}</option>
                }).collect_view())}
            </select></label>
        </div>
        {move ||form.choices().and_then(|row|row.error.or_else(||row.pairings.and_then(|pairings|pairings.error))).map(|error|view! {<p class="error">{error}</p>})}
    }
}

#[component]
fn ReactionControls(form: PartForm) -> impl IntoView {
    let enabled = move |event| {
        let checked = event_target_checked(&event);
        form.change(|preparation| {
            if let Preparation::Digest {
                enzymes,
                conditions,
                ..
            } = preparation
            {
                *conditions = if checked {
                    let catalog = BrowsingCatalog::builtin().map_err(|error| error.to_string())?;
                    Some(ReactionConditions {
                        schema_version: 2,
                        formulations: enzymes
                            .iter()
                            .map(|enzyme| ChosenFormulation {
                                enzyme_id: enzyme.clone(),
                                formulation_id: catalog
                                    .edition()
                                    .formulations
                                    .iter()
                                    .find(|formulation| &formulation.enzyme == enzyme)
                                    .map(|formulation| formulation.id.clone()),
                            })
                            .collect(),
                        buffer: "rCutSmart".into(),
                        temperature_milli_c: 37_000,
                        incubation_minutes: 60,
                        minimum_activity_percent: 100,
                        activity_context: None,
                        temperature_context: None,
                        setup: None,
                    })
                } else {
                    None
                };
            }
            Ok(())
        });
    };
    let changed = move |field: &str, value: String| {
        form.change(|preparation| {
            if let Preparation::Digest {
                conditions: Some(conditions),
                ..
            } = preparation
            {
                match field {
                    "buffer" => conditions.buffer = value,
                    "temperature" => {
                        let temperature =
                            value.parse::<i32>().map_err(|_| "Enter a temperature.")?;
                        conditions.temperature_milli_c = temperature
                            .checked_mul(1000)
                            .ok_or("Temperature is too large.")?;
                    }
                    "time" => {
                        conditions.incubation_minutes =
                            value.parse().map_err(|_| "Enter a reaction time.")?
                    }
                    _ => return Err("Unknown reaction field.".into()),
                }
            }
            Ok(())
        });
    };
    view! {
        <details>
            <summary>"Reaction settings"</summary>
            <label><input type="checkbox" prop:checked=move ||form.conditions().is_some() on:change=enabled/>"Include reaction settings"</label>
            <Show when=move ||form.conditions().is_some()>
                <div class="wf-controls">
                    <label>"Buffer "<input type="text" aria-label="Digest buffer"
                        prop:value=move ||form.conditions().map(|conditions|conditions.buffer).unwrap_or_default()
                        on:change=move |event|changed("buffer",event_target_value(&event))/></label>
                    <label>"Temperature "<input type="number" min="0" max="100" aria-label="Digest temperature"
                        prop:value=move ||form.conditions().map(|conditions|conditions.temperature_milli_c/1000).unwrap_or(37)
                        on:change=move |event|changed("temperature",event_target_value(&event))/>" °C"</label>
                    <label>"Time "<input type="number" min="1" max="1440" aria-label="Digest incubation time"
                        prop:value=move ||form.conditions().map(|conditions|conditions.incubation_minutes).unwrap_or(60)
                        on:change=move |event|changed("time",event_target_value(&event))/>" min"</label>
                </div>
                <For each=move ||form.conditions().map(|conditions|conditions.formulations.into_iter().map(|formulation|formulation.enzyme_id).collect::<Vec<_>>()).unwrap_or_default()
                    key=|id|id.clone()
                    children=move |id|view! {<FormulationControl form id/>}/>
            </Show>
        </details>
    }
}

#[component]
fn FormulationControl(form: PartForm, id: String) -> impl IntoView {
    let id = StoredValue::new(id);
    let changed = move |event| {
        let selected = event_target_value(&event);
        form.change(|preparation| {
            if let Preparation::Digest {
                conditions: Some(conditions),
                ..
            } = preparation
            {
                if let Some(choice) = conditions
                    .formulations
                    .iter_mut()
                    .find(|choice| choice.enzyme_id == id.get_value())
                {
                    choice.formulation_id = (!selected.is_empty()).then_some(selected);
                }
            }
            Ok(())
        });
    };
    view! {<label>{move ||BrowsingCatalog::builtin().ok().and_then(|catalog|catalog.edition().enzymes.iter().find(|enzyme|enzyme.id==id.get_value()).map(|enzyme|enzyme.name.clone())).unwrap_or_default()}
        <select aria-label="Enzyme formulation" on:change=changed
            prop:value=move ||form.conditions().and_then(|conditions|conditions.formulations.into_iter().find(|choice|choice.enzyme_id==id.get_value())).and_then(|choice|choice.formulation_id).unwrap_or_default()>
            <option value="">"Choose formulation…"</option>
            {move ||BrowsingCatalog::builtin().ok().map(|catalog|catalog.edition().formulations.iter().filter(|choice|choice.enzyme==id.get_value()).map(|choice|view! {
                <option value=choice.id.clone()>{choice.name.clone()}</option>
            }).collect_view())}
        </select>
    </label>}
}

#[component]
fn SuppliedControls(form: PartForm) -> impl IntoView {
    let source = move |event| {
        let input = event_target_value(&event);
        form.change(|recipe| {
            if let Preparation::Supplied { input: current, .. } = recipe {
                *current = input;
            }
            Ok(())
        });
    };
    let termini = move |event| {
        let value = event_target_value(&event);
        form.change(|recipe| {
            if let Preparation::Supplied { left, right, .. } = recipe {
                use collagene_core::chemistry::Terminus;
                let selected = match value.as_str() {
                    "oh" => Terminus::PCR,
                    "p" => Terminus::CLEAVED,
                    "unknown" => Terminus::UNKNOWN,
                    _ => return Err("Choose terminal groups.".into()),
                };
                *left = selected;
                *right = selected;
            }
            Ok(())
        });
    };
    view! {<div class="wf-controls">
        <label>"Fragment "<select aria-label="Complete supplied fragment" on:change=source prop:value=move ||match form.current(){Some(Preparation::Supplied{input,..})=>input,_=>String::new()}>
            {move ||form.handle.data().plan.inputs.into_iter().filter(|input|input.molecule.topology==collagene_model::Topology::Linear).map(|input|view!{<option value=input.id>{input.molecule.name}</option>}).collect_view()}
        </select></label>
        <label>"Ends "<select aria-label="Fragment terminal groups" on:change=termini prop:value=move ||match form.current(){Some(Preparation::Supplied{left,right,..})if left==right=>match(left.five_prime,left.three_prime){(collagene_core::chemistry::FivePrime::Hydroxyl,collagene_core::chemistry::ThreePrime::Hydroxyl)=>"oh",(collagene_core::chemistry::FivePrime::Phosphate,collagene_core::chemistry::ThreePrime::Hydroxyl)=>"p",_=>"unknown"},_=>"unknown"}>
            <option value="unknown">"Unknown"</option><option value="oh">"5′ OH / 3′ OH"</option><option value="p">"5′ phosphate / 3′ OH"</option>
        </select></label>
        <Show when=move ||matches!(form.current(),Some(Preparation::Supplied{acquisition:Acquisition::DesignedSynthesis{..},..}))>
            <button class="button secondary" on:click=move |_|form.handle.builder_apply(|workflow|{
                let (left,right)=match form.current(){Some(Preparation::Supplied{left,right,..})=>(left,right),_=>return Err("Choose a synthesis fragment.".into())};
                workflow.declare_synthesis(&form.component.get_value(),None,left,right)
            })>"Update synthesis design"</button>
            <details><summary>"Synthesis sequence"</summary><pre>{move ||match form.current(){Some(Preparation::Supplied{input,..})=>form.handle.data().plan.inputs.into_iter().find(|source|source.id==input).map(|source|source.molecule.sequence.as_str().to_string()).unwrap_or_default(),_=>String::new()}}</pre></details>
        </Show>
    </div>}
}

#[component]
fn PreparationMethylation(form: PartForm) -> impl IntoView {
    use collagene_core::chemistry::{
        methylation::MethylationState, tracked_duplex::GenerationAssumptions,
    };
    let profile = move || {
        let generation = match form.current() {
            Some(
                Preparation::Supplied { generation, .. } | Preparation::Digest { generation, .. },
            ) => generation,
            _ => None,
        };
        match generation {
            Some(g)
                if g.host.is_none()
                    && g.dam == MethylationState::Unmodified
                    && g.dcm == MethylationState::Unmodified
                    && g.cpg == MethylationState::Unmodified =>
            {
                "unmodified"
            }
            Some(g)
                if g.host.is_none()
                    && g.dam == MethylationState::FullyModified
                    && g.dcm == MethylationState::FullyModified
                    && g.cpg == MethylationState::Unmodified =>
            {
                "damdcm"
            }
            Some(_) => "custom",
            None => "unknown",
        }
    };
    let change = move |event| {
        let value = event_target_value(&event);
        form.change(|recipe| {
            if let Preparation::Supplied { generation, .. }
            | Preparation::Digest { generation, .. } = recipe
            {
                *generation = match value.as_str() {
                    "unknown" => None,
                    "unmodified" => Some(GenerationAssumptions {
                        host: None,
                        dam: MethylationState::Unmodified,
                        dcm: MethylationState::Unmodified,
                        cpg: MethylationState::Unmodified,
                    }),
                    "damdcm" => Some(GenerationAssumptions {
                        host: None,
                        dam: MethylationState::FullyModified,
                        dcm: MethylationState::FullyModified,
                        cpg: MethylationState::Unmodified,
                    }),
                    "custom" => Some(GenerationAssumptions::default()),
                    _ => return Err("Choose DNA methylation.".into()),
                };
            }
            Ok(())
        });
    };
    view! {<details><summary>"DNA methylation"</summary>
        <select aria-label="Component DNA methylation" prop:value=profile on:change=change>
            <option value="unknown">"Unknown"</option><option value="unmodified">"Unmethylated"</option>
            <option value="damdcm">"Dam+ / Dcm+"</option><option value="custom">"Custom"</option>
        </select>
        <Show when=move ||profile()=="custom">
            {["Dam","Dcm","CpG"].into_iter().map(move |kind| view! {<label>{kind}<select
                prop:value=move ||match form.current(){Some(Preparation::Supplied {generation:Some(g),..}|Preparation::Digest{generation:Some(g),..})=>match match kind{"Dam"=>g.dam,"Dcm"=>g.dcm,_=>g.cpg}{MethylationState::Unmodified=>"unmodified",MethylationState::FullyModified=>"modified",_=>"unknown"},_=>"unknown"}
                on:change=move |event|{let value=match event_target_value(&event).as_str(){"unmodified"=>MethylationState::Unmodified,"modified"=>MethylationState::FullyModified,_=>MethylationState::Unknown};form.change(|recipe|{if let Preparation::Supplied {generation:Some(g),..}|Preparation::Digest{generation:Some(g),..}=recipe{match kind{"Dam"=>g.dam=value,"Dcm"=>g.dcm=value,_=>g.cpg=value}}Ok(())});}>
                <option value="unknown">"Unknown"</option><option value="unmodified">"Unmodified"</option><option value="modified">"Modified"</option>
            </select></label>}).collect_view()}
        </Show>
    </details>}
}

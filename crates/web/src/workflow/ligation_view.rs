//! Per-part preparation and native fragment choices for ligation workflows.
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
        BuilderChoices, Placement,
        ligation::{ComponentChoices, Preparation, PrimerTails},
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
                .and_then(|method| method.ligation_settings())
                .and_then(|settings| {
                    settings
                        .preparations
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
                .and_then(|method| method.ligation_settings_mut())
                .ok_or("Choose a ligation method.")?;
            let entry = settings
                .preparations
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
                    BuilderChoices::Ligation(rows) => rows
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
                        && choice.start == component.start
                        && choice.end == component.end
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
pub(super) fn LigationControls(handle: Handle) -> impl IntoView {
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
        None => "",
    };
    let change_kind = move |event| {
        let kind = event_target_value(&event);
        form.change(|preparation| {
            *preparation = match kind.as_str() {
                "digest" => Preparation::Digest {
                    enzymes: vec!["ecori".into()],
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
                    phosphorylate: true,
                },
                "atail" => Preparation::Pcr {
                    tail: Some(TailingBase::A),
                    phosphorylate: true,
                },
                "ttail" => Preparation::Pcr {
                    tail: Some(TailingBase::T),
                    phosphorylate: true,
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
                        <option value="pcr">"Blunt PCR"</option>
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
            let settings = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
                .and_then(|method| method.ligation_settings_mut())
                .ok_or("Choose a ligation method.")?;
            if let Some(entry) = settings
                .preparations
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
            component.start = choice.start;
            component.end = choice.end;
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

//! Workflow-wide reagent choices, shown beside method and product actions.
use super::view::Handle;
use collagene_core::{
    chemistry::EndTreatment,
    planning::{
        plan::Operation,
        workflow::{
            BuilderMethod, Workflow,
            lab_settings::{
                Kinase, LabSettings, Ligase, PcrCleanup, PcrPolymerase, Phosphatase,
                RestrictionSupplier,
            },
            preparation::Preparation,
        },
    },
};
use leptos::prelude::*;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Field {
    Polymerase,
    PcrCleanup,
    Restriction,
    Ligase,
    Kinase,
    Phosphatase,
}
impl Field {
    fn label(self) -> &'static str {
        match self {
            Self::Polymerase => "Polymerase",
            Self::PcrCleanup => "PCR cleanup",
            Self::Restriction => "Digest reagents",
            Self::Ligase => "Ligase",
            Self::Kinase => "Kinase",
            Self::Phosphatase => "Phosphatase",
        }
    }
    fn choices(self) -> Vec<(&'static str, &'static str)> {
        match self {
            Self::Polymerase => PcrPolymerase::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
            Self::PcrCleanup => PcrCleanup::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
            Self::Restriction => RestrictionSupplier::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
            Self::Ligase => Ligase::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
            Self::Kinase => Kinase::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
            Self::Phosphatase => Phosphatase::ALL
                .iter()
                .map(|value| (value.key(), value.label()))
                .collect(),
        }
    }
    fn key(self, settings: &LabSettings) -> &'static str {
        match self {
            Self::Polymerase => settings.pcr_polymerase.key(),
            Self::PcrCleanup => settings.pcr_cleanup.key(),
            Self::Restriction => settings.restriction_supplier.key(),
            Self::Ligase => settings.ligase.key(),
            Self::Kinase => settings.kinase.key(),
            Self::Phosphatase => settings.phosphatase.key(),
        }
    }
    fn set(self, settings: &mut LabSettings, key: &str) -> Result<(), String> {
        let error = || format!("Choose {}.", self.label().to_lowercase());
        match self {
            Self::Polymerase => {
                settings.pcr_polymerase = PcrPolymerase::from_key(key).ok_or_else(error)?
            }
            Self::PcrCleanup => {
                settings.pcr_cleanup = PcrCleanup::from_key(key).ok_or_else(error)?
            }
            Self::Restriction => {
                settings.restriction_supplier =
                    RestrictionSupplier::from_key(key).ok_or_else(error)?
            }
            Self::Ligase => settings.ligase = Ligase::from_key(key).ok_or_else(error)?,
            Self::Kinase => settings.kinase = Kinase::from_key(key).ok_or_else(error)?,
            Self::Phosphatase => {
                settings.phosphatase = Phosphatase::from_key(key).ok_or_else(error)?
            }
        }
        Ok(())
    }
}
#[derive(Default, Clone, Copy, PartialEq, Eq)]
struct Used {
    pcr: bool,
    restriction: bool,
    ligase: bool,
    kinase: bool,
    phosphatase: bool,
}
impl Used {
    fn treatment(&mut self, treatment: EndTreatment) {
        match treatment {
            EndTreatment::Phosphorylate => self.kinase = true,
            EndTreatment::Dephosphorylate => self.phosphatase = true,
        }
    }
    fn from_workflow(workflow: &Workflow) -> Self {
        let mut used = Self::default();
        for operation in &workflow.plan.steps {
            match operation {
                Operation::Pcr { .. } => used.pcr = true,
                Operation::PcrWithMismatches { .. } => used.pcr = true,
                Operation::Digest { .. }
                | Operation::CatalogDigest { .. }
                | Operation::CheckedDigest { .. }
                | Operation::StagedDigest { .. } => used.restriction = true,
                Operation::Ligate { .. } => used.ligase = true,
                Operation::TreatEnds { treatment, .. } => used.treatment(*treatment),
                _ => (),
            }
        }
        if let Some(method) = workflow
            .builder
            .as_ref()
            .and_then(|builder| builder.method.as_ref())
        {
            if workflow.plan.steps.is_empty() {
                if let Some(preparations) = method.preparations() {
                    for entry in preparations {
                        match &entry.preparation {
                            Preparation::Pcr { phosphorylate, .. } => {
                                used.pcr = true;
                                used.kinase |= *phosphorylate;
                            }
                            Preparation::Digest {
                                pcr, end_treatment, ..
                            } => {
                                used.restriction = true;
                                used.pcr |= pcr.is_some();
                                if let Some(treatment) = end_treatment {
                                    used.treatment(*treatment);
                                }
                            }
                            Preparation::Anneal { phosphorylate, .. } => {
                                used.kinase |= *phosphorylate
                            }
                            _ => (),
                        }
                    }
                }
                match method {
                    BuilderMethod::Mutagenesis(_) => {
                        used.pcr = true;
                        used.ligase = true;
                        used.kinase = true;
                    }
                    BuilderMethod::RestrictionLigation(_)
                    | BuilderMethod::TaCloning(_)
                    | BuilderMethod::BluntLigation(_) => used.ligase = true,
                    _ => (),
                }
            }
            if matches!(method, BuilderMethod::Topo(_)) {
                used.pcr = true;
            }
        }
        used
    }
    fn fields(self) -> Vec<Field> {
        [
            (self.pcr, Field::Polymerase),
            (self.pcr, Field::PcrCleanup),
            (self.restriction, Field::Restriction),
            (self.ligase, Field::Ligase),
            (self.kinase, Field::Kinase),
            (self.phosphatase, Field::Phosphatase),
        ]
        .into_iter()
        .filter_map(|(used, field)| used.then_some(field))
        .collect()
    }
}
#[component]
pub(super) fn WorkflowReagents(handle: Handle) -> impl IntoView {
    let used = Memo::new(move |_| {
        handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| Used::from_workflow(&entry.data))
                .unwrap_or_default()
        })
    });
    view! {<div class="wf-reagents" role="group" aria-label="Workflow reagents">
        <For each={move ||used.get().fields()} key={|field|*field} children={move |field|view!{<ReagentChoice handle field/>}}/>
        <Show when=move ||used.get().pcr><WorkflowPrimerConditions handle/></Show>
        <Show when=move ||handle.with(|workflow|workflow.builder.as_ref().is_some_and(|builder| {
            match &builder.method {
                Some(BuilderMethod::Overlap(settings)) => builder.arrangement.len()>=2
                    && (builder.arrangement.len()<=3 || settings.method==collagene_core::cloning::overlap::profiles::OverlapMethod::InFusion),
                _ => false,
            }
        }))>
            <BackboneChoice handle/>
        </Show>
    </div>}
}
#[component]
fn ReagentChoice(handle: Handle, field: Field) -> impl IntoView {
    let changed = move |event| {
        let key = event_target_value(&event);
        if field == Field::PcrCleanup {
            handle.apply(|workflow| field.set(&mut workflow.lab_settings, &key));
        } else {
            handle.apply(|workflow| field.set(&mut workflow.lab_settings, &key));
        }
    };
    view! {<label class="wf-reagent-choice"><span>{field.label()}</span>
        <select aria-label=field.label() on:change=changed prop:value=move ||handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id).map(|entry|field.key(&entry.data.lab_settings)).unwrap_or(""))>
            {field.choices().into_iter().map(|(key,label)|view!{<option value=key>{label}</option>}).collect_view()}
        </select>
    </label>}
}

#[component]
fn WorkflowPrimerConditions(handle: Handle) -> impl IntoView {
    use crate::primers::conditions::{Draft, view::ConditionsEditor};
    let conditions =
        Memo::new(move |_| handle.with(|workflow| workflow.lab_settings.primer_conditions.clone()));
    let initial = conditions.get_untracked();
    let seen = StoredValue::new(initial.clone());
    let cached = handle.controller.entries.with_untracked(|entries| {
        entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .and_then(|entry| entry.primer_conditions_draft.clone())
    });
    let draft = RwSignal::new(cached.unwrap_or_else(|| Draft::from_conditions(&initial)));
    Effect::new(move |_| {
        let current = conditions.get();
        if current != seen.get_value() {
            seen.set_value(current.clone());
            draft.set(Draft::from_conditions(&current));
        }
    });
    let changed = Callback::new(move |next: Draft| {
        handle.controller.entries.update(|entries| {
            if let Some(entry) = entries.iter_mut().find(|entry| entry.id == handle.id) {
                entry.primer_conditions_draft = Some(next.clone());
            }
        });
        draft.set(next.clone());
        match next.prepare() {
            Ok(value) => handle.apply(|workflow| {
                workflow.lab_settings.primer_conditions = value;
                Ok(())
            }),
            Err(error) => handle.error(error),
        }
    });
    view! {<details class="wf-primer-conditions"><summary>"Primer conditions"</summary>
        <ConditionsEditor value=Memo::new(move |_|draft.get()) on_change=changed compact=true/>
    </details>}
}

#[component]
fn BackboneChoice(handle: Handle) -> impl IntoView {
    let choices = Memo::new(move |_| {
        handle.with(|workflow| {
            workflow
                .builder
                .as_ref()
                .map(|builder| {
                    builder
                        .arrangement
                        .iter()
                        .filter_map(|placement| {
                            let collagene_core::planning::workflow::Placement::Component {
                                component,
                                ..
                            } = placement
                            else {
                                return None;
                            };
                            workflow
                                .component(component)
                                .ok()
                                .map(|value| (value.id.clone(), value.label.clone()))
                        })
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default()
        })
    });
    view! {<label class="wf-reagent-choice"><span>"Backbone"</span>
        <select aria-label="Assembly backbone"
            prop:value=move ||handle.with(|workflow|workflow.builder.as_ref().and_then(|builder|builder.method.as_ref()).and_then(|method|match method {BuilderMethod::Overlap(settings)=>settings.backbone.clone(),_=>None}).unwrap_or_default())
            on:change=move |event| {
                let selected=event_target_value(&event);
                handle.apply(|workflow|{let Some(BuilderMethod::Overlap(settings))=workflow.builder.as_mut().and_then(|builder|builder.method.as_mut()) else {return Err("Choose an overlap assembly.".into());};settings.backbone=(!selected.is_empty()).then_some(selected);Ok(())});
            }>
            <option value="">"Automatic (longest fragment)"</option>
            <For each=move ||choices.get() key=|item|item.0.clone() children=move |(id,label)|view!{<option value=id>{label}</option>}/>
        </select>
    </label>}
}

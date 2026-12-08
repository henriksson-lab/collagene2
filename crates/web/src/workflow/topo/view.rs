//! Source declaration and native path selection for TOPO workflow building.
use super::{inferred_preparation, primer_selection};
use crate::cloning::methods::topo_preparation::{self, Draft};
use crate::workflow::view::Handle;
use collagene_core::{
    cloning::topo::preparation::{PreparationMode, PreparationSource},
    planning::{
        plan::{Source, TopoSource},
        workflow::{
            BuilderChoices, BuilderMethod,
            topo::{Choices, Settings},
        },
    },
};
use leptos::prelude::*;

#[derive(Clone, PartialEq, Eq)]
struct PreparationIdentity {
    draft: Draft,
    names: [String; 2],
    source_revisions: Vec<(String, String)>,
    connection: (u64, bool),
}

fn primer_names(handle: Handle) -> [String; 2] {
    settings(handle)
        .and_then(|settings| settings.preparation)
        .and_then(|preparation| match preparation.source {
            PreparationSource::Original { insert, .. }
            | PreparationSource::SavedVector { insert, .. } => {
                Some([insert.forward.name, insert.reverse.name])
            }
            PreparationSource::ResumeGraph { .. } => None,
        })
        .unwrap_or_else(|| ["Insert_fwd".into(), "Insert_rev".into()])
}

fn preparation_draft(handle: Handle, draft: &Draft) -> Result<Draft, String> {
    if !draft.activation_confirmed {
        return Err("Choose the prepared TOPO vector type.".into());
    }
    handle.with(|workflow| {
        let length = |id: &str| {
            workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id)
                .map(|input| input.molecule.sequence.len())
                .ok_or("Choose the vector strands and insert template.")
        };
        let mut draft = draft.clone();
        draft.vector_top_length = length(&draft.vector_top)?;
        draft.vector_bottom_length = length(&draft.vector_bottom)?;
        length(&draft.insert_template)?;
        topo_preparation::original_vector(&draft)?;
        Ok(draft)
    })
}

fn settings(handle: Handle) -> Option<Settings> {
    match handle
        .with(|workflow| workflow.builder.clone())
        .and_then(|builder| builder.method)
    {
        Some(BuilderMethod::Topo(settings)) => Some(settings),
        _ => None,
    }
}
fn draft(handle: Handle) -> Draft {
    let mut draft = Draft::default();
    let Some(settings) = settings(handle) else {
        return draft;
    };
    for binding in settings.sources {
        if let Source::Input(id) = binding.source {
            match binding.role.as_str() {
                "vector_top" => draft.vector_top = id,
                "vector_bottom" => draft.vector_bottom = id,
                "insert_template" => draft.insert_template = id,
                _ => (),
            }
        }
    }
    if let Some(preparation) = settings.preparation {
        draft.mode = preparation.mode;
        if let PreparationSource::Original { vector, insert } = preparation.source {
            draft.preparation_assumption = vector.assumption;
            draft.activation_confirmed = true;
            draft.forward_sequence = insert.forward.ordered_sequence();
            draft.forward_annealing = insert.forward.annealing.len();
            draft.reverse_sequence = insert.reverse.ordered_sequence();
            draft.reverse_annealing = insert.reverse.annealing.len();
            draft.add_a_tail = insert.tail.is_some();
        }
    }
    draft
}
fn choices(handle: Handle) -> Option<Choices> {
    handle.controller.entries.with(|entries| {
        entries
            .iter()
            .find(|entry| entry.id == handle.id)
            .and_then(|entry| match &entry.choices {
                Some(BuilderChoices::Topo { choices, .. }) => choices.clone(),
                _ => None,
            })
    })
}
#[component]
pub(in crate::workflow) fn TopoControls(handle: Handle) -> impl IntoView {
    let draft = RwSignal::new(draft(handle));
    let names = RwSignal::new(primer_names(handle));
    let names_edited = RwSignal::new(
        [settings(handle)
            .and_then(|settings| settings.preparation)
            .is_some(); 2],
    );
    Effect::new(move |_| {
        let template = draft.with(|draft| draft.insert_template.clone());
        let Ok(generated) = handle.with(|workflow| workflow.generated_primer_names(&template))
        else {
            return;
        };
        let edited = names_edited.get();
        let mut current = names.get_untracked();
        for index in 0..2 {
            if !edited[index] {
                current[index] = generated[index].clone();
            }
        }
        if current != names.get_untracked() {
            names.set(current);
        }
    });
    let issue = RwSignal::new(String::new());
    let identity = Memo::new(move |_| {
        let form = draft.get();
        let selected = [&form.vector_top, &form.vector_bottom, &form.insert_template];
        let source_revisions = handle.controller.entries.with(|entries| {
            entries
                .iter()
                .find(|entry| entry.id == handle.id)
                .map(|entry| {
                    selected
                        .iter()
                        .filter_map(|id| {
                            entry
                                .data
                                .plan
                                .inputs
                                .iter()
                                .find(|input| &input.id == *id)
                                .map(|input| (input.id.clone(), input.revision.clone()))
                        })
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default()
        });
        PreparationIdentity {
            draft: form,
            names: names.get(),
            source_revisions,
            connection: crate::library::library_client::analysis_connection(),
        }
    });
    let initial = identity.get_untracked();
    let observed = RwSignal::new(initial.clone());
    let applied = StoredValue::new(
        settings(handle)
            .and_then(|settings| settings.preparation)
            .map(|_| initial),
    );
    let selection = Signal::derive(move || {
        primer_selection(&draft.get(), &names.get())
            .ok()
            .map(|(source, pair)| (source, None, pair))
    });
    let analysis = crate::workflow::primers::view::analyze_pair(handle, selection);
    // Any draft/source/session edit immediately invalidates the old preparation
    // and product path. Only the matching native analysis can install new ones.
    Effect::new(move |_| {
        let current = identity.get();
        if observed.get_untracked() == current {
            return;
        }
        applied.set_value(None);
        issue.set(String::new());
        let roles = topo_preparation::external_sources(&current.draft);
        if let Err(error) = handle.edit(|workflow| {
            let Some(BuilderMethod::Topo(settings)) = workflow
                .builder
                .as_mut()
                .and_then(|builder| builder.method.as_mut())
            else {
                return Err("Choose TOPO first.".into());
            };
            settings.preparation = None;
            settings.sources = roles
                .into_iter()
                .filter(|(_, id)| !id.is_empty())
                .map(|(role, id)| TopoSource {
                    role,
                    source: Source::Input(id),
                })
                .collect();
            settings.orientation = None;
            settings.component = None;
            settings.seed = None;
            Ok(())
        }) {
            issue.set(error);
        }
        observed.set(current);
    });
    Effect::new(move |_| {
        let current = identity.get();
        let report = analysis.report.get();
        let error = analysis.error.get();
        let busy = analysis.busy.get();
        if observed.get() != current {
            return;
        }
        if applied.get_value().as_ref() == Some(&current) {
            return;
        }
        if !current.connection.1 {
            issue.set("Connecting…".into());
            return;
        }
        let result = (|| {
            let form = preparation_draft(handle, &current.draft)?;
            primer_selection(&form, &current.names)?;
            if !error.is_empty() {
                return Err(error);
            }
            let Some(report) = report else {
                return Err(if busy {
                    "Updating preparation…"
                } else {
                    "Checking primer binding…"
                }
                .into());
            };
            let source_revision = current
                .source_revisions
                .iter()
                .find(|(id, _)| id == &form.insert_template)
                .map(|(_, revision)| revision.as_str())
                .ok_or("The insert template is unavailable.")?;
            let (roles, preparation) =
                inferred_preparation(&form, &current.names, source_revision, &report)?;
            let next = Settings {
                preparation: Some(preparation),
                sources: roles
                    .into_iter()
                    .map(|(role, id)| TopoSource {
                        role,
                        source: Source::Input(id),
                    })
                    .collect(),
                policy: settings(handle)
                    .map(|settings| settings.policy)
                    .unwrap_or_default(),
                ..Default::default()
            };
            next.validate()?;
            // Mark before mutating workflow state: its automatic reanalysis must
            // not apply the same draft twice or discard the selected product.
            applied.set_value(Some(current.clone()));
            let installed = handle.edit(|workflow| {
                workflow
                    .builder
                    .as_mut()
                    .ok_or("Add a workflow builder first.")?
                    .method = Some(BuilderMethod::Topo(next));
                Ok(())
            });
            if installed.is_err() {
                applied.set_value(None);
            }
            installed
        })();
        issue.set(result.err().unwrap_or_default());
    });
    let choose = move |event| {
        let value = event_target_value(&event);
        let result = (|| {
            let slot = value.parse::<usize>().map_err(|_| "Choose a TOPO path.")?;
            let menu = choices(handle).ok_or("TOPO paths are updating.")?;
            let current = settings(handle).ok_or("Choose TOPO first.")?;
            menu.validate_receipt(&handle.data(), &current)?;
            let flattened = menu
                .choices
                .iter()
                .flat_map(|choice| {
                    choice
                        .seeds
                        .iter()
                        .map(move |seed| (choice.orientation, choice.component, *seed))
                })
                .collect::<Vec<_>>();
            let (orientation, component, seed) = flattened
                .get(slot)
                .copied()
                .ok_or("Choose an available TOPO product.")?;
            handle.edit(|workflow| {
                let Some(BuilderMethod::Topo(settings)) = workflow
                    .builder
                    .as_mut()
                    .and_then(|builder| builder.method.as_mut())
                else {
                    return Err("Choose TOPO first.".into());
                };
                settings.orientation = Some(orientation);
                settings.component = Some(component);
                settings.seed = Some(seed);
                Ok(())
            })?;
            handle.check();
            Ok::<_, String>(())
        })();
        if let Err(error) = result {
            handle.error(error);
        }
    };
    view! {
        <section class="wf-method-controls">
            <details open=move||settings(handle).is_none_or(|settings|settings.preparation.is_none())>
                <summary>"TOPO substrates"</summary>
                <label>"Vector type"<select prop:value=move||draft.with(|form|if !form.activation_confirmed {""}else if form.mode==PreparationMode::Ta {"ta"}else{"directional"})
                    on:change=move|event|{let value=event_target_value(&event);draft.update(|form|{
                        form.activation_confirmed=!value.is_empty();
                        form.mode=if value=="directional"{PreparationMode::DirectionalCacc}else{PreparationMode::Ta};
                        form.add_a_tail=form.mode==PreparationMode::Ta;
                        form.preparation_assumption=match form.mode {
                            PreparationMode::Ta=>"User selected a prepared TOPO TA vector with T overhangs, 5′ phosphates and topoisomerase-activated 3′ termini.",
                            PreparationMode::DirectionalCacc=>"User selected a prepared directional TOPO vector for a CACC insert, with 5′ phosphates and topoisomerase-activated 3′ termini.",
                        }.into();
                    });}>
                    <option value="">"Choose prepared vector"</option>
                    <option value="ta">"Activated TOPO TA vector (T overhangs)"</option>
                    <option value="directional">"Activated directional TOPO vector (CACC insert)"</option>
                </select></label>
                <For each=||0..3 key=|i|*i children=move|slot|view!{
                    <label>{match slot{0=>"Vector top strand",1=>"Vector bottom strand",_=>"Insert template"}}
                        <select prop:value=move||draft.with(|form|match slot{0=>form.vector_top.clone(),1=>form.vector_bottom.clone(),_=>form.insert_template.clone()})
                            on:change=move|event|{let value=event_target_value(&event);draft.update(|form|match slot{0=>form.vector_top=value,1=>form.vector_bottom=value,_=>form.insert_template=value});}>
                            <option value="">"Choose source"</option>
                            {move||handle.component_labels().into_iter().map(|(id,label)|view!{<option value=id>{label}</option>}).collect_view()}
                        </select>
                    </label>
                }/>
                <div class="wf-primer-pair">
                    <For each=||0..2 key=|index|*index children=move|index|view! {
                        <div class="wf-primer-card">
                            <input class="wf-primer-name" aria-label="Primer name" maxlength="256" prop:value=move||names.with(|names|names[index].clone())
                                on:input=move|event|{let value=event_target_value(&event);names_edited.update(|edited|edited[index]=true);names.update(|names|names[index]=value);}/>
                            <crate::workflow::primers::view::PrimerSequenceInput analysis index
                                sequence=Signal::derive(move||draft.with(|form|if index==0 {form.forward_sequence.clone()}else{form.reverse_sequence.clone()}))
                                on_edit=Callback::new(move |value:String|{
                                    let value=collagene_core::planning::workflow::preparation::OrderedPrimer::new(names.with(|names|names[index].clone()),&value)
                                        .map(|primer|primer.sequence).unwrap_or(value);
                                    draft.update(|form|if index==0 {form.forward_sequence=value.clone()}else{form.reverse_sequence=value.clone()});value
                                })/>
                            <crate::workflow::primers::view::PrimerMetrics analysis index/>
                        </div>
                    }/>
                </div>
                <crate::workflow::primers::view::AnnealingControls handle analysis/>
                <Show when=move||!issue.get().is_empty()><span class="wf-method-error" role="status">{issue}</span></Show>
            </details>
            <label>"Product path"<select on:change=choose prop:value=move||{
                let current=settings(handle);
                let mut selected=String::new();
                if let (Some(menu),Some(current))=(choices(handle),current){
                    for (slot,(choice,seed)) in menu.choices.iter().flat_map(|choice|choice.seeds.iter().map(move|seed|(choice,seed))).enumerate(){
                        if current.orientation==Some(choice.orientation)&&current.component==Some(choice.component)&&current.seed==Some(*seed){selected=slot.to_string();break;}
                    }
                } selected
            }>
                <option value="">"Choose product"</option>
                {move||choices(handle).map(|menu|menu.choices.into_iter().flat_map(|choice|choice.seeds.clone().into_iter().map(move|seed|(choice.clone(),seed))).enumerate().map(|(slot,(choice,seed))|view!{
                    <option value=slot.to_string()>{format!("Path {} · component {} · {} bp · strand {}{}",choice.orientation+1,choice.component+1,choice.paired_bases,seed.strand+1,if choice.applied{""}else{" · transfers incomplete"})}</option>
                }).collect_view())}
            </select></label>
            <details><summary>"Advanced product options"</summary>
                <For each=||0..6 key=|slot|*slot children=move|slot|view!{
                    <label><input type="checkbox" prop:checked=move||settings(handle).is_some_and(|settings|match slot{0=>settings.policy.allow_nicks,1=>settings.policy.allow_unknown_terminal_chemistry,2=>settings.policy.allow_unapplied_steps,3=>settings.policy.allow_other_components,4=>settings.policy.allow_circular_rotation,_=>settings.policy.allow_reverse_complement})
                        on:change=move|e|{let value=event_target_checked(&e);handle.apply(|workflow|{let Some(BuilderMethod::Topo(settings))=workflow.builder.as_mut().and_then(|b|b.method.as_mut())else{return Err("Choose TOPO first.".into());};match slot{0=>settings.policy.allow_nicks=value,1=>settings.policy.allow_unknown_terminal_chemistry=value,2=>settings.policy.allow_unapplied_steps=value,3=>settings.policy.allow_other_components=value,4=>settings.policy.allow_circular_rotation=value,_=>settings.policy.allow_reverse_complement=value}Ok(())});}/>
                        {match slot{0=>"Allow nicks",1=>"Allow unknown terminal chemistry",2=>"Allow unapplied transfers",3=>"Allow other components",4=>"Allow circular rotation",_=>"Allow reverse complement"}}
                    </label>
                }/>
            </details>
            {move||handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id).and_then(|entry|match &entry.choices{Some(BuilderChoices::Topo{error,..})=>error.clone(),_=>None})).map(|error|view!{<span class="wf-method-error" role="status">{error}</span>})}
        </section>
    }
}

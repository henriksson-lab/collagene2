//! Method selection and shared homology/Type IIS settings.
use super::view::Handle;
use collagene_core::{
    cloning::{golden_gate::GoldenGateEnzyme, overlap::profiles::OverlapMethod},
    planning::workflow::{BuilderMethod, overlap::Settings},
};
use leptos::prelude::*;

#[component]
pub(super) fn MethodControls(handle: Handle) -> impl IntoView {
    let changed = move |event| {
        let value = event_target_value(&event);
        handle.builder_apply(|workflow| {
            let preparations = workflow
                .builder
                .as_ref()
                .and_then(|builder| builder.method.as_ref())
                .and_then(BuilderMethod::preparations)
                .map(|recipes| recipes.to_vec());
            let mut method = match value.as_str() {
                "" => None,
                "hifi" => Some(BuilderMethod::Overlap(Settings::new(
                    OverlapMethod::HiFi,
                    20,
                ))),
                "gibson" => Some(BuilderMethod::Overlap(Settings::new(
                    OverlapMethod::Gibson,
                    20,
                ))),
                "infusion" => Some(BuilderMethod::Overlap(Settings::new(
                    OverlapMethod::InFusion,
                    15,
                ))),
                "goldengate" => Some(BuilderMethod::GoldenGate(Default::default())),
                "ligation" => Some(BuilderMethod::RestrictionLigation(Default::default())),
                "blunt" => Some(BuilderMethod::BluntLigation(Default::default())),
                "ta" => Some(BuilderMethod::TaCloning(Default::default())),
                "topo" => Some(BuilderMethod::Topo(Default::default())),
                "gateway" => Some(BuilderMethod::Recombination(
                    collagene_core::planning::workflow::recombination::Settings::suggested(
                        workflow,
                        collagene_core::cloning::recombination::reference::Reaction::BP,
                    ),
                )),
                "annealing" => Some(BuilderMethod::Annealing(
                    collagene_core::planning::workflow::annealing::Settings::suggested(workflow)?,
                )),
                _ => return Err("Choose a cloning method.".into()),
            };
            if let Some(current) = method.as_mut().and_then(BuilderMethod::preparations_mut) {
                if let Some(previous) = preparations {
                    *current = previous;
                }
            }
            let builder = workflow.builder.as_mut().unwrap();
            if let Some(BuilderMethod::Annealing(settings)) = &method {
                builder.circular = false;
                if !settings.top.is_empty() {
                    builder.arrangement =
                        vec![collagene_core::planning::workflow::Placement::Component {
                            component: settings.top.clone(),
                            reverse: false,
                        }];
                }
            }
            builder.method = method;
            workflow.ensure_preparations();
            Ok(())
        });
    };
    let change_overlap = move |event| {
        let overlap = event_target_value(&event).parse::<usize>().ok();
        handle.builder_apply(|workflow| {
            let method = workflow
                .builder
                .as_mut()
                .and_then(|b| b.method.as_mut())
                .ok_or("Choose a cloning method.")?;
            match method {
                BuilderMethod::Overlap(settings) => {
                    settings.overlap = overlap.ok_or("Enter an overlap length.")?
                }
                _ => return Err("Choose an overlap assembly method.".into()),
            }
            method.validate()
        });
    };
    view! {
        <div class="wf-controls">
            <Show when=move ||matches!(handle.data().builder.and_then(|builder|builder.method),Some(BuilderMethod::Mutagenesis(_)))>
                <strong>"PCR mutagenesis"</strong>
            </Show>
            <Show when=move ||!matches!(handle.data().builder.and_then(|builder|builder.method),Some(BuilderMethod::Mutagenesis(_)))>
            <label>"Method "<select aria-label="Cloning method" on:change=changed
                prop:value=move ||match handle.data().builder.and_then(|b|b.method) {
                    None => "",
                    Some(BuilderMethod::Overlap(Settings {method:OverlapMethod::HiFi,..}))=>"hifi",
                    Some(BuilderMethod::Overlap(Settings {method:OverlapMethod::Gibson,..}))=>"gibson",
                    Some(BuilderMethod::Overlap(Settings {method:OverlapMethod::InFusion,..}))=>"infusion",
                    Some(BuilderMethod::GoldenGate(_))=>"goldengate",
                    Some(BuilderMethod::RestrictionLigation(_))=>"ligation",
                    Some(BuilderMethod::BluntLigation(_))=>"blunt",
                    Some(BuilderMethod::TaCloning(_))=>"ta",
                    Some(BuilderMethod::Topo(_))=>"topo",
                    Some(BuilderMethod::Recombination(_))=>"gateway",
                    Some(BuilderMethod::Mutagenesis(_))=>"mutagenesis",
                    Some(BuilderMethod::Annealing(_))=>"annealing",
                }>
                <option value="">"Choose method…"</option>
                <option value="hifi">"HiFi"</option>
                <option value="gibson">"Gibson"</option>
                <option value="infusion">"In-Fusion"</option>
                <option value="goldengate">"Golden Gate"</option>
                <option value="ligation">"Restriction + ligation"</option>
                <option value="blunt">"Blunt cloning"</option>
                <option value="ta">"TA cloning"</option>
                <option value="topo">"TOPO"</option>
                <option value="gateway">"Gateway"</option>
                <option value="annealing">"Oligo annealing"</option>
            </select></label>
            </Show>
            <Show when=move ||handle.data().builder.as_ref().is_some_and(|b|matches!(b.method,Some(BuilderMethod::Overlap(_))))>
                <label>"Overlap "<input type="number" min="12" max="80" aria-label="Overlap length" on:change=change_overlap
                    prop:value=move ||handle.data().builder.and_then(|b|b.method).and_then(|method|match method {BuilderMethod::Overlap(settings)=>Some(settings.overlap), _=>None}).unwrap_or(20)/>" bp"</label>
            </Show>
            <Show when=move ||handle.data().builder.as_ref().is_some_and(|b|matches!(b.method,Some(BuilderMethod::GoldenGate(_))))>
                <GoldenGateControls handle/>
            </Show>
        </div>
    }
}

#[component]
pub(super) fn MethodDetails(handle: Handle) -> impl IntoView {
    let mutation_editor = use_context::<crate::cloning::mutation_edit::view::Controller>();
    view! {
        <Show when=move ||matches!(handle.data().builder.and_then(|b|b.method),Some(BuilderMethod::Topo(_)))>
            <super::topo::view::TopoControls handle/>
        </Show>
        <Show when=move ||matches!(handle.data().builder.and_then(|b|b.method),Some(BuilderMethod::Mutagenesis(_)))>
            <button class="text-tool" disabled=move ||handle.controller.entries.with(|entries|entries.iter().find(|entry|entry.id==handle.id).is_none_or(|entry|entry.running||entry.assessment.as_ref().is_none_or(|assessment|assessment.protocol_target.is_none())))
                on:click=move |_|{
                    if let Some(editor)=mutation_editor {
                        if let Err(message)=editor.edit(handle){handle.error(message);}
                    } else {handle.error("The mutation editor is unavailable.".into());}
                }>"Edit mutation…"</button>
        </Show>
        <Show when=move ||matches!(handle.data().builder.and_then(|b|b.method),Some(BuilderMethod::Recombination(_)))>
            <super::recombination_view::RecombinationControls handle/>
        </Show>
        <Show when=move ||matches!(handle.data().builder.and_then(|b|b.method),Some(BuilderMethod::Annealing(_)))>
            <super::annealing_view::AnnealingControls handle/>
        </Show>
        <super::primers::view::PrimerControls handle/>
    }
}

#[component]
fn GoldenGateControls(handle: Handle) -> impl IntoView {
    let changed = move |event| {
        let enzyme = match event_target_value(&event).as_str() {
            "BsaI" => GoldenGateEnzyme::BsaI,
            "BsmBI" => GoldenGateEnzyme::BsmBI,
            "BbsI" => GoldenGateEnzyme::BbsI,
            "SapI" => GoldenGateEnzyme::SapI,
            _ => return,
        };
        handle.builder_apply(|workflow| {
            if let Some(BuilderMethod::GoldenGate(settings)) =
                workflow.builder.as_mut().and_then(|b| b.method.as_mut())
            {
                let preparations = std::mem::take(&mut settings.preparations);
                *settings =
                    collagene_core::planning::workflow::golden_gate::Settings::for_enzyme(enzyme);
                settings.preparations = preparations;
            }
            Ok(())
        });
    };
    view! {<label>"Enzyme "<select aria-label="Golden Gate enzyme" on:change=changed
        prop:value=move ||handle.data().builder.and_then(|b|b.method).map(|method|match method {BuilderMethod::GoldenGate(s)=>format!("{:?}",s.enzyme), _=>String::new()}).unwrap_or_default()>
        <option value="BsaI">"BsaI"</option><option value="BsmBI">"BsmBI"</option>
        <option value="BbsI">"BbsI"</option><option value="SapI">"SapI"</option>
    </select></label>}
}

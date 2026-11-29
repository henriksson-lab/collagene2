use super::model::{Field, Form};
use collagene_core::{
    cloning::assembly::recipe::{Preparation, RunPreparation},
    sequence::analysis::Primer,
};
use leptos::prelude::*;
#[component]
pub(crate) fn PrimerOptionsForm(value: RwSignal<Form>) -> impl IntoView {
    view! {
        <div class="primer-grid">
            {[
                (Field::Minimum,"Minimum annealing length","8","80","1"),
                (Field::Maximum,"Maximum annealing length","8","80","1"),
                (Field::Tm,"Target annealing Tm (°C)","-50","100","0.1"),
                (Field::Flank,"Unchanged OE flank on each side (bp)","1","200","1"),
                (Field::MaxOligo,"Maximum total oligo length","8","200","1"),
            ].into_iter().map(move |(field,label,min,max,step)|view! {
                <label>{label}<input type="number" min=min max=max step=step maxlength="32"
                    prop:value=move ||value.with(|value|value.value(field).to_string())
                    on:input=move |event|value.update(|value|value.set(field,event_target_value(&event)))/></label>
            }).collect_view()}
        </div>
        <details><summary>"Search limits and existing tails"</summary>
            <p class="helper">"Active outer-PCR tails must match the assembly-derived tails. Conflicting declarations require an explicit contribution edit."</p>
            <div class="primer-grid">
                {[
                    (Field::Pairs,"Ranked pairs per primer call","20"),
                    (Field::MinPaired,"Minimum OE terminal pairing (bp)","200"),
                    (Field::Comparisons,"Terminal comparison budget","50000000"),
                    (Field::Candidates,"Retained terminal pairings","1000"),
                ].into_iter().map(move |(field,label,max)|view! {
                    <label>{label}<input type="number" min="1" max=max maxlength="20"
                        prop:value=move ||value.with(|value|value.value(field).to_string())
                        on:input=move |event|value.update(|value|value.set(field,event_target_value(&event)))/></label>
                }).collect_view()}
            </div>
        </details>
    }
}
fn oe_oligos(
    request: &collagene_core::cloning::overlap::extension::pcr::Request,
) -> Vec<(&'static str, &Primer)> {
    vec![
        ("Left PCR forward", &request.left.forward),
        ("Left PCR reverse", &request.left.reverse),
        ("Right PCR forward", &request.right.forward),
        ("Right PCR reverse", &request.right.reverse),
        ("Outer PCR forward", &request.outer.forward),
        ("Outer PCR reverse", &request.outer.reverse),
    ]
}
pub(crate) fn oligos(preparation: &Preparation) -> Vec<(&'static str, &Primer)> {
    match preparation {
        Preparation::ExactPcr {
            forward, reverse, ..
        } => vec![("Forward", forward), ("Reverse", reverse)],
        Preparation::OverlapExtensionPcr { request } => oe_oligos(request),
        Preparation::FromRun { preparation, .. } | Preparation::FromDerived { preparation, .. } => {
            match preparation {
                RunPreparation::ExactPcr {
                    forward, reverse, ..
                } => vec![("Forward", forward), ("Reverse", reverse)],
                RunPreparation::OverlapExtensionPcr { request } => oe_oligos(request),
                _ => vec![],
            }
        }
        _ => vec![],
    }
}

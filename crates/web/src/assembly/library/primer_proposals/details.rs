use crate::assembly::primer_design::overlap_options::view::oligos;
use collagene_core::planning::combinatorial::primer_proposals::Inspection;
use leptos::prelude::*;
use std::sync::Arc;

#[component]
pub(super) fn ProposalDetails(inspection: Arc<Inspection>) -> impl IntoView {
    let Some(proposal) = inspection.proposal.as_ref() else {
        return view! { <p class="helper">"No primer proposal is available for this construct."</p> }.into_any();
    };
    let fragments = proposal.recipe.fragments.iter().map(|fragment| {
        let primers = oligos(&fragment.preparation).into_iter().map(|(label, primer)| {
            view! {
                <div class="primer-result">
                    <strong>{label}</strong>
                    <p><span>"5′ addition: "</span><code>{primer.tail.clone()}</code></p>
                    <p><span>"Annealing: "</span><code>{primer.annealing.as_str().to_string()}</code></p>
                </div>
            }
        }).collect_view();
        view! { <details open><summary>{fragment.role.clone()}</summary>{primers}</details> }
    }).collect_view();
    let tails = proposal.tails.iter().map(|tail| view! {
        <p><strong>{tail.role.clone()}</strong>
            {format!(" → {} · inserted {} · homology {}", tail.downstream_role.as_deref().unwrap_or("end"), tail.outgoing_insert, tail.homology)}
        </p>
    }).collect_view();
    let searches = proposal.rows.iter().map(|row| view! {
        <section>
            <strong>{row.role.clone()}</strong>
            <p>{format!("Actual {:?} PCR template", row.template_strand)}</p>
            {row.search.iter().map(|search| view! {
                <p class="helper">{format!(
                    "{} · examined {} · candidates {} · rejected {} · capped {} · unique geometry {}",
                    search.call, search.examined, search.candidates, search.rejected,
                    search.capped, search.unique_geometry,
                )}</p>
            }).collect_view()}
        </section>
    }).collect_view();
    let frames = proposal.source_frames.iter().map(|frame|view! {
        <section><strong>{format!("{} · {:?} · {} calls",frame.input_id,frame.template_strand,frame.sequence.len())}</strong>
            <pre>{frame.sequence.as_str().chars().take(200).collect::<String>()}</pre>
            <p class="helper">{format!("{} of {} template calls shown",frame.sequence.len().min(200),frame.sequence.len())}</p>
            <code>{frame.state_revision.clone()}</code>
        </section>
    }).collect_view();
    let pins = inspection.row.source_bindings.iter().map(|pin| view! {
        <dl><dt>{pin.input_id.clone()}</dt><dd>{format!("Document {} · event {}",pin.event.document_id,pin.event.event_id)}</dd>
            <dd><code>{pin.event.revision.clone()}</code></dd></dl>
    }).collect_view();
    let status = match inspection.row.status {
        Some(collagene_core::verification::evidence::Status::ConsistentUnderAssumptions) => {
            "consistent under stated assumptions"
        }
        Some(collagene_core::verification::evidence::Status::Incomplete) => "incomplete checks",
        Some(collagene_core::verification::evidence::Status::Invalid) => "inconsistent",
        None => "not assessed",
    };
    let verification = crate::protocol::verification_view::report(&proposal.preview.verification);
    view! {
        <div class="library-primer-detail">
            <p>{format!("{} · {status}",inspection.row.name)}</p>
            <p class="helper">"Review each addition and annealing segment. Multiple modeled products and incomplete checks do not establish experimental amplification or assembly success."</p>
            {fragments}
            <details><summary>"Junction additions and overlaps"</summary>{tails}</details>
            <details><summary>"Checks and source details"</summary>
                {verification}{searches}{frames}
                <p>{format!("Target: {}",inspection.row.target_revision.as_deref().unwrap_or("not supplied"))}</p>
                {pins}
            </details>
        </div>
    }.into_any()
}

use super::model::{limit_label, recorded_label, relation_label};
use collagene_core::material::{lineage::EventBinding, route, run::MaterialSelection};
use leptos::prelude::*;
use std::sync::Arc;

fn event_text(event: &EventBinding) -> String {
    format!(
        "Document {} · event {} · revision {}",
        event.document_id, event.event_id, event.revision
    )
}
fn selection_text(selection: &MaterialSelection) -> String {
    match selection {
        MaterialSelection::Run(selection) => format!(
            "Selected run {} · original step {} · {}",
            selection.run_id,
            selection.step_index + 1,
            event_text(&selection.event)
        ),
        MaterialSelection::Derived(event) => {
            format!("Selected derived material · {}", event_text(event))
        }
    }
}
fn identity_text(identity: &route::Identity) -> String {
    match identity {
        route::Identity::SelectedMaterial { selection } => selection_text(selection),
        route::Identity::RunStep {
            run_id,
            plan_revision,
            step_index,
            event,
        } => format!(
            "Run {run_id} · plan {plan_revision} · original step {} · {}",
            step_index + 1,
            event_text(event)
        ),
        route::Identity::Derived {
            event,
            context_revision,
        } => format!("Derived context {context_revision} · {}", event_text(event)),
        route::Identity::SavedGraph { selection } => format!(
            "Saved graph record {} · selected state {}",
            selection.record_hash, selection.state_revision
        ),
        route::Identity::OriginalOperand { event } => {
            format!("Original-reference operand · {}", event_text(event))
        }
    }
}
fn title(node: &route::Node) -> String {
    let name = if node.title.value.is_empty() {
        "Retained dependency"
    } else {
        &node.title.value
    };
    format!(
        "{}{}",
        name,
        if node.title.complete {
            ""
        } else {
            " (title preview)"
        }
    )
}
#[component]
fn NodeDetails(node: route::Node) -> impl IntoView {
    let name = title(&node);
    let identity = identity_text(&node.identity);
    let recorded = recorded_label(node.recorded.as_ref());
    view! {
        <details class="assembly-route-node">
            <summary>{format!("{} · {name}",node.id+1)}</summary>
            {node.operation.map(|operation|view! {
                <p>{operation.value}{if operation.complete{""}else{" (operation preview)"}}</p>
            })}
            <p>{recorded}</p>
            <p class="helper">"Fresh reconstruction and material availability: not assessed here."</p>
            <p class="helper" style="overflow-wrap:anywhere">{identity}</p>
        </details>
    }
}
#[component]
pub(super) fn RouteDetails(report: Arc<route::Report>) -> impl IntoView {
    let node_count = report.nodes.len();
    let edge_count = report.edges.len();
    let frontier_count = report.boundaries.len();
    let data = StoredValue::new(report.clone());
    let node_page = RwSignal::new(0usize);
    let edge_page = RwSignal::new(0usize);
    let frontier_page = RwSignal::new(0usize);
    let node_pages = node_count.max(1).div_ceil(20);
    let edge_pages = edge_count.max(1).div_ceil(25);
    let frontier_pages = frontier_count.max(1).div_ceil(25);
    let limits = report
        .limits_hit
        .iter()
        .copied()
        .map(limit_label)
        .collect::<Vec<_>>()
        .join(", ");
    view! {
        <section class="assembly-route-evidence">
            <p><strong>{if report.complete{"Saved assembly route"}else{"Partial assembly route"}}</strong></p>
            <p>{format!("{node_count} stages/operands · {edge_count} dependency occurrences · {frontier_count} frontier entries")}</p>
            <p class="helper">"Recorded results apply to the saved run or recipe. Current material availability has not been checked."</p>
            <p class="helper">"Repeated source uses appear separately. Recipe dependencies do not establish which individual bases entered the final product."</p>
            {(!report.complete).then(||view! {
                <p role="status">{format!("Display limits reached: {limits}. Dependencies beyond the listed frontier remain unknown.")}</p>
            })}
            <details open><summary>"Stages and retained operands"</summary>
                {move ||data.with_value(|data|data.nodes.iter().skip(node_page.get()*20).take(20).cloned()
                    .map(|node|view!{<NodeDetails node/>}).collect_view())}
                <div class="method-row-actions">
                    <button class="text-tool" disabled=move ||node_page.get()==0
                        on:click=move |_|node_page.update(|page|*page=page.saturating_sub(1))>"Previous stages"</button>
                    <span>{move ||format!("Page {} of {node_pages}",node_page.get()+1)}</span>
                    <button class="text-tool" disabled=move ||node_page.get()+1>=node_pages
                        on:click=move |_|node_page.update(|page|*page=page.saturating_add(1).min(node_pages-1))>"Next stages"</button>
                </div>
            </details>
            <details><summary>"Actual operand occurrences"</summary>
                {move ||data.with_value(|data|data.edges.iter().skip(edge_page.get()*25).take(25).map(|edge| {
                    let labels=(data.nodes.get(edge.child).map(title),data.nodes.get(edge.parent).map(title));
                    view! {
                        <article class="assembly-route-occurrence">
                            <p><strong>{format!("Occurrence {} · {}",edge.occurrence+1,relation_label(&edge.relation))}</strong></p>
                            <p>{format!("{} uses {}",labels.0.unwrap_or_else(||"Unavailable stage".into()),labels.1.unwrap_or_else(||"Unavailable operand".into()))}</p>
                            <small>{format!("Stage {} → operand {}",edge.child+1,edge.parent+1)}</small>
                        </article>
                    }
                }).collect_view())}
                <div class="method-row-actions">
                    <button class="text-tool" disabled=move ||edge_page.get()==0
                        on:click=move |_|edge_page.update(|page|*page=page.saturating_sub(1))>"Previous occurrences"</button>
                    <span>{move ||format!("Page {} of {edge_pages}",edge_page.get()+1)}</span>
                    <button class="text-tool" disabled=move ||edge_page.get()+1>=edge_pages
                        on:click=move |_|edge_page.update(|page|*page=page.saturating_add(1).min(edge_pages-1))>"Next occurrences"</button>
                </div>
            </details>
            <Show when=move || { frontier_count > 0 }>
                <details open><summary>"Unshown direct dependencies"</summary>
                    <p class="helper">"Counts below are omitted direct operand occurrences for the listed stage. They are not a total count of missing ancestors."</p>
                    {move ||data.with_value(|data|data.boundaries.iter().skip(frontier_page.get()*25).take(25).map(|boundary|view! {
                        <p>{format!("Stage {} · {} unshown direct occurrences · limit: {}",boundary.child+1,boundary.omitted_direct_occurrences,limit_label(boundary.reason))}</p>
                    }).collect_view())}
                    <button class="text-tool" disabled=move ||frontier_page.get()==0
                        on:click=move |_|frontier_page.update(|page|*page=page.saturating_sub(1))>"Previous frontier"</button>
                    <button class="text-tool" disabled=move ||frontier_page.get()+1>=frontier_pages
                        on:click=move |_|frontier_page.update(|page|*page=page.saturating_add(1).min(frontier_pages-1))>"Next frontier"</button>
                </details>
            </Show>
            <details><summary>"Projection scope and exact pins"</summary>
                <p>{report.statement.clone()}</p>
                <p style="overflow-wrap:anywhere">{selection_text(&report.request.root)}</p>
                <p style="overflow-wrap:anywhere">{format!("Workspace {} · request {} · report {}",report.workspace_fingerprint,report.context_revision,report.report_revision)}</p>
                <p>{format!("Limits: {} nodes, {} occurrences, depth {}, {} text bytes, {} report bytes",report.request.limits.max_nodes,report.request.limits.max_edges,report.request.limits.max_depth,report.request.limits.max_display_bytes,report.request.limits.max_report_bytes)}</p>
            </details>
        </section>
    }
}

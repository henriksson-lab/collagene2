//! Readable projection of the same bounded native reference-energy rows.
use collagene_core::cloning::pcr::pool as native;
use leptos::prelude::*;
use std::sync::Arc;

fn label(r: &native::Report, index: usize) -> String {
    match native::structure_edge_kind(r.singles.len(), index) {
        Some(native::StructureEdgeKind::Hairpin { oligo }) => {
            format!("{} · hairpin", r.request.collection.oligos[oligo].name)
        }
        Some(native::StructureEdgeKind::Dimer { a, b }) if a == b => {
            format!("{} · self-association", r.request.collection.oligos[a].name)
        }
        Some(native::StructureEdgeKind::Dimer { a, b }) => format!(
            "{} + {}",
            r.request.collection.oligos[a].name, r.request.collection.oligos[b].name
        ),
        None => "Unavailable interaction".into(),
    }
}
#[component]
pub(super) fn ReferenceEnergyResults(report: StoredValue<Arc<native::Report>>) -> impl IntoView {
    let page = RwSignal::new(0usize);
    let requested = report.with_value(|r| r.structures.is_some());
    if !requested {
        return view! {<p class="helper">"Reference folding energies were not requested."</p>}
            .into_any();
    }
    view!{
    <section><h4>"Reference folding energies"</h4>
    <p class="helper">"Unmodified DNA at 37 °C / 1 M NaCl / pH 7. Best evaluated folded-state energies are not overall physical minima, probabilities or PCR success scores. Contiguous-run screens below are a different measure."</p>
    <p>{report.with_value(|r|r.structures.as_ref().map(|s|format!("{} requested interactions · {} charged work units{}{}",s.edge_count,s.usage.work_charge,if s.limited_by_parent_work{" · constrained by remaining pool work"}else{""},if s.limited_by_parent_output{" · constrained by remaining pool report space"}else{""})).unwrap_or_default())}</p>
    {move || report.with_value(|r| {
        let Some(review)=r.structures.as_ref() else {return ().into_any()};
        let start=page.get()*10;
        (start..review.edge_count.min(start+10)).map(|index|view!{
            <EnergyEdge report index/>
        }).collect_view().into_any()
    })}
    <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|v|*v=v.saturating_sub(1))>"Previous energy interactions"</button>
    <button class="text-tool" disabled=move ||report.with_value(|r|r.structures.as_ref().is_none_or(|s|(page.get()+1)*10>=s.edge_count)) on:click=move |_|page.update(|v|*v+=1)>"Next energy interactions"</button>
    </section>}.into_any()
}
#[component]
fn EnergyEdge(report: StoredValue<Arc<native::Report>>, index: usize) -> impl IntoView {
    let title = report.with_value(|r| label(r, index));
    view! {<article><h5>{title}</h5>{move ||report.with_value(|r| {
        let Some(review)=r.structures.as_ref() else{return ().into_any()};
        match review.edge(&r.request,index) {
            Err(_)=>view!{<p>"Energy evidence unavailable."</p>}.into_any(),
            Ok(native::StructureEdgeState::Unsupported(reason))=>view!{<p>{reason.label()}</p>}.into_any(),
            Ok(native::StructureEdgeState::Unavailable(reason))=>view!{<p>{reason.label()}</p>}.into_any(),
            Ok(native::StructureEdgeState::Native(row))=> {
                let Some(value)=&row.report else{return view!{<p>"Not assessed within the shared reference-energy allowance."</p>}.into_any()};
                crate::primers::structures::report_view(value)

            }
        }
    })}</article>}
}

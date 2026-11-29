use collagene_core::formats::snapgene::inspection::{Inspection, ReferenceTopology};
use leptos::prelude::*;
use std::sync::Arc;
fn range(start: usize, end: usize) -> String {
    format!(
        "{}–{}{}",
        start + 1,
        end + 1,
        if start > end { " across origin" } else { "" }
    )
}
#[component]
pub(super) fn SourceRecords(
    report: Arc<Inspection>,
    primers: Callback<bool>,
    fasta: Callback<usize>,
    copy: Callback<(usize, ReferenceTopology)>,
) -> impl IntoView {
    let topology_choices = RwSignal::new(std::collections::BTreeMap::<usize, String>::new());
    let primer_page = RwSignal::new(0usize);
    let history_page = RwSignal::new(0usize);
    let snapshot_page = RwSignal::new(0usize);
    let primer_total = report.evidence.primers.len();
    let history_total = report.evidence.history.len();
    let snapshot_total = report.evidence.snapshots.len();
    let p = report.clone();
    let h = report.clone();
    let s = report.clone();
    view! {
        <h4>{format!("Imported oligos ({primer_total})")}</h4>
        <p>"Full ordered sequences are retained. Binding records and unmatched components are not inferred annealing domains or proven tails. Displayed source positions are 1-based inclusive."</p>
        <button disabled=primer_total==0 on:click=move|_|primers.run(false)>"Oligos CSV"</button>
        <button disabled=primer_total==0 on:click=move|_|primers.run(true)>"Oligos TSV"</button>
        {move||p.evidence.primers.iter().skip(primer_page.get()*5).take(5).map(|primer|{
            let bindings=primer.bindings.iter().map(|binding| {
                let label=format!("{} binding record · {}{}",if binding.bound_strand==0 {"Forward"}else{"Reverse"},range(binding.start,binding.end_inclusive),if binding.simplified {" · simplified"}else{""});
                let components=binding.components.iter().enumerate().map(|(i,c)|view!{
                    <li><span>{format!("Component {} · {}",i+1,c.hybridized_range.map(|(a,b)|range(a,b)).unwrap_or_else(||"no mapped interval".into()))}</span><code>{c.bases.clone()}</code></li>
                }).collect_view();
                view! {
                    <details>
                        <summary>{label}</summary>
                        <p>{if binding.whole_oligo_matches_reference {
                            "The complete oligo matches this original reference interval."
                        } else {
                            "The complete oligo is not an exact match to this original interval."
                        }}</p>
                        <ol>{components}</ol>
                    </details>
                }
            }).collect_view();
            view! {
                <article>
                    <strong>{primer.name.clone()}</strong>
                    <pre style="white-space:pre-wrap;overflow-wrap:anywhere">{primer.sequence.clone()}</pre>
                    {bindings}
                </article>
            }
        }).collect_view()}
        <button disabled=move||primer_page.get()==0 on:click=move|_|primer_page.update(|n|*n=n.saturating_sub(1))>"Previous oligos"</button>
        <button disabled=move|| { (primer_page.get()+1)*5>=primer_total } on:click=move|_|primer_page.update(|n|*n+=1)>"Next oligos"</button>
        <h4>{format!("Imported history ({history_total})")}</h4>
        <p>"Relationships and operation labels are recorded by the original file; they are not native verified ancestry."</p>
        {move||h.evidence.history.iter().enumerate().skip(history_page.get()*10).take(10).map(|(index,node)|{
            let parent=node.parent.and_then(|i|h.evidence.history.get(i)).and_then(|n|n.name.clone());
            view!{<article><strong>{node.name.clone().unwrap_or_else(||format!("Recorded stage {}",index+1))}</strong>
                <p>{format!("{} · {}{}",node.operation.as_deref().unwrap_or("unspecified operation"),node.sequence_length.map(|n|format!("{n} source symbols")).unwrap_or_else(||"length unspecified".into()),node.circular.map(|c|if c {" · circular"}else{" · linear"}).unwrap_or(""))}</p>
                <p>{parent.map(|p|format!("Recorded within: {p}")).unwrap_or_else(||"Root of imported history".into())}</p>
            </article>}
        }).collect_view()}
        <button disabled=move||history_page.get()==0 on:click=move|_|history_page.update(|n|*n=n.saturating_sub(1))>"Previous stages"</button>
        <button disabled=move|| { (history_page.get()+1)*10>=history_total } on:click=move|_|history_page.update(|n|*n+=1)>"Next stages"</button>
        <h4>{format!("Source snapshots ({snapshot_total})")}</h4>
        {move||s.evidence.snapshots.iter().enumerate().skip(snapshot_page.get()*10).take(10).map(|(index,snapshot)|{
            let label=s.evidence.history.iter().find(|n|n.id==snapshot.node_id.to_string()).and_then(|n|n.name.clone()).unwrap_or_else(||format!("Source snapshot {}",index+1));
            let decoded=snapshot.dna.is_some();
            let known=s.snapshot_topology(index).ok().flatten();
            let copy_choice=move||known.map(|_|ReferenceTopology::SourceDeclared).or_else(||topology_choices.with(|choices|match choices.get(&index).map(String::as_str) {Some("linear")=>Some(ReferenceTopology::UserDeclared(collagene_model::Topology::Linear)),Some("circular")=>Some(ReferenceTopology::UserDeclared(collagene_model::Topology::Circular)),_=>None}));
            view!{<article><strong>{label}</strong>
                <p>{snapshot.dna.as_ref().map(|dna|format!("{} DNA bases · reference only",dna.len())).unwrap_or_else(||"Sequence encoding is outside the supported profile.".into())}</p>
                <button disabled=!decoded on:click=move|_|fasta.run(index)>"Download FASTA"</button><p>{known.map(|topology|format!("Source-declared topology: {topology:?}")).unwrap_or_else(||"Source topology is unproved; choose the reference topology explicitly.".into())}</p>
                <Show when=move||decoded && known.is_none()><select aria-label="Reference topology" on:change=move|event|{let value=event_target_value(&event);topology_choices.update(|choices|{choices.insert(index,value);});}><option value="">"Choose topology…"</option><option value="linear">"Linear reference"</option><option value="circular">"Circular reference"</option></select></Show>
                <button disabled=move||!decoded||copy_choice().is_none() on:click=move|_|{if let Some(choice)=copy_choice(){copy.run((index,choice));}}>"Open as DNA reference"</button>
                {snapshot.losses.iter().take(4).map(|loss|view!{<p class="helper">{loss.clone()}</p>}).collect_view()}</article>}
        }).collect_view()}
        <button disabled=move||snapshot_page.get()==0 on:click=move|_|snapshot_page.update(|n|*n=n.saturating_sub(1))>"Previous snapshots"</button>
        <button disabled=move|| { (snapshot_page.get()+1)*10>=snapshot_total } on:click=move|_|snapshot_page.update(|n|*n+=1)>"Next snapshots"</button>
        {report.evidence.losses.iter().map(|loss|view!{<p class="helper">{loss.clone()}</p>}).collect_view()}
    }
}

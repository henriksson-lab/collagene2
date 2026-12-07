//! Revision-bound unified search. Results are navigation evidence, never edits.
use super::search_lifecycle::SearchOwner;
use crate::platform::analysis;
use collagene_core::{
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::search::{SearchHit, SearchKind, SearchMode, SearchOptions, SearchReport},
};
use collagene_model::Molecule;
use leptos::{html, prelude::*};
use wasm_bindgen_futures::spawn_local;

#[component]
pub fn SearchTools(
    molecule: Memo<Molecule>,
    identity: Memo<String>,
    epoch: RwSignal<u64>,
    selection: RwSignal<Option<(usize, usize)>>,
    selected_feature: RwSignal<Option<usize>>,
    regions: RwSignal<Option<(String, Vec<(usize, usize)>)>>,
    message: RwSignal<String>,
) -> impl IntoView {
    let query = RwSignal::new(String::new());
    let mode = RwSignal::new(SearchMode::All);
    let both = RwSignal::new(true);
    let case = RwSignal::new(false);
    let words = RwSignal::new(false);
    let menu = NodeRef::<html::Details>::new();
    let input = NodeRef::<html::Input>::new();
    let busy = RwSignal::new(false);
    let report = RwSignal::new(None::<SearchReport>);
    let page = RwSignal::new(0usize);
    let generation = RwSignal::new(0u32);
    let requests = SearchOwner::new();
    let revision = Memo::new(move |_| molecule.with(|m| m.revision()));
    let options = Memo::new(move |_| SearchOptions {
        query: query.get(),
        mode: mode.get(),
        both_strands: both.get(),
        case_sensitive: case.get(),
        whole_word: words.get(),
        ..Default::default()
    });
    Effect::new(move |_| {
        let _ = (revision.get(), identity.get(), epoch.get());
        query.set(String::new());
        if let Some(menu) = menu.get() {
            menu.set_open(false);
        }
    });
    Effect::new(move |_| {
        let _ = (
            revision.get(),
            identity.get(),
            epoch.get(),
            options.get(),
            crate::library::library_client::analysis_connection(),
        );
        requests.cancel();
        generation.update(|n| *n = n.wrapping_add(1));
        report.set(None);
        busy.set(false);
        page.set(0);
    });
    let select = Callback::new(move |hit: SearchHit| {
        let parts = hit
            .parts
            .iter()
            .map(|p| (p.start, p.end))
            .collect::<Vec<_>>();
        batch(|| {
            selected_feature.set(hit.feature_index);
            // Compound search hits retain every highlight without making an editable
            // span that silently includes unrelated bases or crosses the origin.
            selection.set(if parts.len() == 1 || hit.feature_index.is_some() {
                parts.first().copied()
            } else {
                None
            });
            regions.set(Some((revision.get_untracked(), parts)));
        });
    });
    let run = move || {
        let opts = options.get_untracked();
        if opts.query.trim().is_empty() {
            report.set(None);
            return;
        }
        let model = molecule.get_untracked();
        let source = model.revision();
        let connection = untrack(crate::library::library_client::analysis_connection);
        let Some(task) = requests.start() else {
            return;
        };
        let doc_id = identity.get_untracked();
        let workspace_epoch = epoch.get_untracked();
        let id = generation.get_untracked().wrapping_add(1);
        generation.set(id);
        busy.set(true);
        if let Some(menu) = menu.get() {
            menu.set_open(true);
        }
        report.set(None);
        page.set(0);
        message.set(String::new());
        spawn_local(async move {
            if !task.current() {
                return;
            }
            let result = analysis::analyze_cancellable(
                Request {
                    id,
                    revision: source.clone(),
                    job: AnalysisJob::SearchDocument {
                        molecule: model,
                        options: opts.clone(),
                    },
                },
                task.cancellation(),
            )
            .await;
            if !task.current()
                || generation.try_get_untracked() != Some(id)
                || revision.try_get_untracked().as_ref() != Some(&source)
                || identity.try_get_untracked().as_ref() != Some(&doc_id)
                || epoch.try_get_untracked() != Some(workspace_epoch)
                || options.try_get_untracked().as_ref() != Some(&opts)
                || untrack(crate::library::library_client::analysis_connection) != connection
            {
                return;
            }
            busy.set(false);
            match result {
                Ok(response) => match response.result {
                    AnalysisResult::DocumentSearch(value)
                        if value.source_revision == source && value.options == opts =>
                    {
                        if let Some(first) = value.hits.first() {
                            select.run(first.clone());
                        }
                        message.set(String::new());
                        report.set(Some(value));
                    }
                    AnalysisResult::Error(error) => message.set(error),
                    _ => message.set("Unexpected search response".into()),
                },
                Err(error) => message.set(error),
            }
        });
    };
    view! {
        <details class="search-tools toolbar-action-menu" data-menu-persistent="" node_ref=menu
            on:keydown=move |event|if event.key()=="Escape"{if let Some(menu)=menu.get(){menu.set_open(false);}}
            on:toggle=move |_|if menu.get().is_some_and(|m|m.open()){if let Some(input)=input.get(){let _=input.focus();}}>
            <summary>"Find ▾"</summary>
            <section class="search-results" aria-label="Find">
                <div class="search-query-row">
                    <input node_ref=input aria-label="Find sequence or annotation" placeholder="Sequence or annotation…"
                        prop:value=move ||query.get() on:input=move |e|query.set(event_target_value(&e))
                        on:keydown=move |event|if event.key()=="Enter"{run();}/>
                    <button class="button secondary" disabled=move ||busy.get() on:click=move |_|run()>"Find"</button>
                    <button class="icon-button" aria-label="Close Find" on:click=move |_|if let Some(menu)=menu.get(){menu.set_open(false);}>"×"</button>
                </div>
                <label>"Search"<select aria-label="Search source" prop:value=move ||format!("{:?}",mode.get()) on:change=move |e|mode.set(match event_target_value(&e).as_str(){"Sequence"=>SearchMode::Sequence,"Annotations"=>SearchMode::Annotations,"Primers"=>SearchMode::Primers,"Enzymes"=>SearchMode::Enzymes,_=>SearchMode::All})>
                    <option value="All">"All"</option><option value="Sequence">"Sequence"</option><option value="Annotations">"Annotations"</option><option value="Primers">"Primers"</option><option value="Enzymes">"Restriction sites"</option>
                </select></label>
                <div class="search-options">
                    <label><input type="checkbox" prop:checked=move ||both.get() on:change=move |e|both.set(event_target_checked(&e))/>"Both strands"</label>
                    <label><input type="checkbox" prop:checked=move ||case.get() on:change=move |e|case.set(event_target_checked(&e))/>"Case sensitive"</label>
                    <label><input type="checkbox" prop:checked=move ||words.get() on:change=move |e|words.set(event_target_checked(&e))/>"Whole words"</label>
                </div>
                <Show when=move ||busy.get()><p role="status">"Searching…"</p></Show>
                {move ||report.get().map(|r| {
                    let count=r.hits.len();
                    let limited=!r.complete;
                    let warnings=r.warnings;
                    view! {
                        <p class="search-summary" role="status">{format!("{count} matches{}",if limited{" · limit reached"}else{""})}</p>
                        <div class="search-hit-list">
                            {r.hits.into_iter().skip(page.get()*50).take(50).map(|hit| {
                                let coordinates=hit.parts.iter().map(|p|format!("{}–{}{}",p.start+1,p.end,if p.reverse{" ←"}else{""})).collect::<Vec<_>>().join(", ");
                                let cut=hit.enzyme.as_ref().map(|_|format!(" · {}",crate::restriction::cut_display::placements(&hit.cuts))).unwrap_or_default();
                                let kind=match hit.kind {SearchKind::Sequence=>"Sequence",SearchKind::Annotation=>"Annotation",SearchKind::Primer=>"Primer",SearchKind::Enzyme=>"Restriction site"};
                                let label=hit.label.clone();
                                let id=hit.id.clone();
                                let detail=format!("{kind} · {coordinates}{}{cut}",if hit.certain{""}else{" · possible"});
                                view! {<button class="result-entry search-hit" data-hit-id=id on:click=move |_|select.run(hit.clone())><strong>{label}</strong><small>{detail}</small></button>}
                            }).collect_view()}
                        </div>
                        <Show when={move ||count>50}>
                            <div class="search-pages">
                                <button disabled=move ||page.get()==0 on:click=move |_|page.update(|p|*p=p.saturating_sub(1))>"Previous"</button>
                                <span>{move ||format!("{} / {}",page.get()+1,count.div_ceil(50))}</span>
                                <button disabled={move ||(page.get()+1)*50>=count} on:click=move |_|page.update(|p|*p+=1)>"Next"</button>
                            </div>
                        </Show>
                        {(!warnings.is_empty()).then(||view!{<details><summary>"Warnings"</summary>{warnings.into_iter().map(|s|view!{<p>{s}</p>}).collect_view()}</details>})}
                    }
                })}
            </section>
        </details>
    }
}

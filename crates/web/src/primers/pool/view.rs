use crate::{
    platform::analysis::NativeAnalysisSession, primers::collection_binding_model::Draft,
    sources::identity::SourceInfo,
};
use collagene_core::{
    cloning::pcr::pool as native,
    documents::workspace::Workspace,
    material::lineage::EventBinding,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::Alphabet;
use leptos::prelude::*;
use std::{
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use wasm_bindgen_futures::spawn_local;
#[derive(Clone, PartialEq)]
struct Choice {
    reference: native::Reference,
    name: String,
    selected: bool,
}
fn state(s: &native::State) -> String {
    match s {
        native::State::Unsearched => "Not assessed".into(),
        native::State::Complete => "Assessed".into(),
        native::State::LimitedWork => "Work limit".into(),
        native::State::LimitedOutput => "Retention limit".into(),
        native::State::Unsupported(reason) => format!("Unavailable: {reason}"),
    }
}
#[component]
pub fn PrimerPoolPanel(
    draft: RwSignal<Draft>,
    source: Memo<SourceInfo>,
    epoch: RwSignal<u64>,
    get_workspace: Callback<(), Result<Workspace, String>>,
) -> impl IntoView {
    let references = RwSignal::new(Vec::<Choice>::new());
    let intended = RwSignal::new(Vec::<native::IntendedAmplicon>::new());
    let pair_name = RwSignal::new("pair-1".to_string());
    let forward = RwSignal::new(String::new());
    let reverse = RwSignal::new(String::new());
    let target = RwSignal::new(String::new());
    let start = RwSignal::new("1".to_string());
    let length = RwSignal::new(String::new());
    let products = RwSignal::new("256".to_string());
    let report_mib = RwSignal::new("4".to_string());
    let energy_enabled = RwSignal::new(false);
    let energy_three_prime = RwSignal::new(false);
    let energy_work = RwSignal::new("8".to_string());
    let energy_trace = RwSignal::new("2".to_string());
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let report = RwSignal::new(None::<Arc<native::Report>>);
    let worker = StoredValue::new_local(None::<Rc<NativeAnalysisSession>>);
    let alive = Arc::new(AtomicBool::new(true));
    let stop = Callback::new(move |()| {
        generation.update(|g| *g = g.wrapping_add(1));
        if let Some(w) = worker.get_value() {
            w.close()
        }
        worker.set_value(None);
        busy.set(false);
    });
    {
        let alive = alive.clone();
        on_cleanup(move || {
            alive.store(false, Ordering::Relaxed);
            if let Some(w) = worker.get_value() {
                w.close()
            }
        });
    }
    let refresh = Callback::new(move |()| match get_workspace.run(()) {
        Err(error) => status.set(error),
        Ok(frame) => {
            let active = source.get_untracked();
            let mut choices = vec![];
            for doc in &frame.documents {
                let Some(event) = &doc.head_event else {
                    continue;
                };
                let Some(molecule) = frame.revisions.get(&doc.head) else {
                    continue;
                };
                if molecule.sequence.alphabet() != Alphabet::Dna {
                    continue;
                }
                let binding = EventBinding {
                    document_id: doc.id.clone(),
                    event_id: event.clone(),
                    revision: doc.head.clone(),
                };
                choices.push(Choice {
                    reference: native::Reference {
                        id: format!("reference-{}", choices.len() + 1),
                        event: binding.clone(),
                    },
                    name: molecule.name.chars().take(100).collect(),
                    selected: binding == active.binding,
                });
            }
            references.set(choices);
            status.set(
                "Choose the references and explicitly declare any intended pairs below.".into(),
            );
        }
    });
    Effect::new(move |_| {
        let _ = (source.get(), epoch.get());
        refresh.run(());
    });
    Effect::new(move |_| {
        let _ = (
            draft.get(),
            references.get(),
            intended.get(),
            products.get(),
            report_mib.get(),
            energy_enabled.get(),
            energy_three_prime.get(),
            energy_work.get(),
            energy_trace.get(),
            epoch.get(),
        );
        stop.run(());
        report.set(None);
    });
    let oligos = Memo::new(move |_| {
        draft
            .get()
            .prepare()
            .map(|(c, _, _, _)| c.oligos)
            .unwrap_or_default()
    });
    let add = move |_| {
        let parsed = (|| -> Result<native::IntendedAmplicon, String> {
            let first = start
                .get_untracked()
                .trim()
                .parse::<usize>()
                .map_err(|_| "Enter a one-based target start")?;
            let extent = length
                .get_untracked()
                .trim()
                .parse::<usize>()
                .map_err(|_| "Enter the template span length")?;
            if first == 0 || extent == 0 {
                return Err("Start and span must be positive.".into());
            }
            Ok(native::IntendedAmplicon {
                pair_id: pair_name.get_untracked(),
                forward_id: forward.get_untracked(),
                reverse_id: reverse.get_untracked(),
                reference_id: target.get_untracked(),
                template_start: first - 1,
                template_length: extent,
            })
        })();
        match parsed {
            Ok(value) => {
                if intended.with_untracked(|v| v.len() >= 128) {
                    status.set("At most 128 intended intervals.".into());
                    return;
                }
                intended.update(|v| v.push(value));
                pair_name.set(format!("pair-{}", intended.with_untracked(Vec::len) + 1));
            }
            Err(error) => status.set(error),
        }
    };
    let run = {
        let alive = alive.clone();
        move |_| {
            let prepared = (|| -> Result<_, String> {
                let workspace = get_workspace.run(())?;
                let (collection, binding_options, budget, conditions) =
                    draft.get_untracked().prepare()?;
                let request = native::Request {
                    collection,
                    references: references.with_untracked(|v| {
                        v.iter()
                            .filter(|r| r.selected)
                            .map(|r| r.reference.clone())
                            .collect()
                    }),
                    intended: intended.get_untracked(),
                    structures: if energy_enabled.get_untracked() {
                        let mut settings = native::StructureSettings::default();
                        settings.hairpin_three_prime = energy_three_prime.get_untracked();
                        settings.dimer_ends = if energy_three_prime.get_untracked() {
                            collagene_core::cloning::pcr::primers::thermodynamics::structure::EndConstraint::EitherThreePrime
                        } else {
                            collagene_core::cloning::pcr::primers::thermodynamics::structure::EndConstraint::None
                        };
                        settings.limits.max_work = energy_work
                            .get_untracked()
                            .parse::<u64>()
                            .map_err(|_| "Enter the reference-energy work allowance")?
                            .checked_mul(1_000_000)
                            .ok_or("Energy work allowance overflow")?;
                        settings.limits.max_trace_bytes = energy_trace
                            .get_untracked()
                            .parse::<usize>()
                            .map_err(|_| "Enter the retained energy MiB allowance")?
                            .checked_mul(1024 * 1024)
                            .ok_or("Energy retention allowance overflow")?;
                        settings.validate().map_err(|e| e.to_string())?;
                        Some(settings)
                    } else {
                        None
                    },
                    conditions,
                    binding_options,
                    limits: native::Limits {
                        max_work: usize::try_from(budget.work)
                            .map_err(|_| "Work limit overflow")?,
                        max_hits: budget.hits,
                        max_products: products
                            .get_untracked()
                            .parse()
                            .map_err(|_| "Enter the retained product limit")?,
                        max_report_bytes: report_mib
                            .get_untracked()
                            .parse::<usize>()
                            .map_err(|_| "Enter the report MiB limit")?
                            .checked_mul(1024 * 1024)
                            .ok_or("Report limit overflow")?,
                    },
                };
                let context = native::revision(&workspace, &request).map_err(|e| e.to_string())?;
                stop.run(());
                report.set(None);
                let token = generation.get_untracked();
                let w = Rc::new(NativeAnalysisSession::new()?);
                worker.set_value(Some(w.clone()));
                busy.set(true);
                Ok((workspace, request, context, token, w, epoch.get_untracked()))
            })();
            let (workspace, request, context, token, w, captured_epoch) = match prepared {
                Ok(v) => v,
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            status.set(
                "Reviewing pool interactions and selected references in the background…".into(),
            );
            let alive = alive.clone();
            spawn_local(async move {
                let response = w
                    .ask(Request {
                        id: token,
                        revision: context.clone(),
                        job: AnalysisJob::AnalyzePrimerPool {
                            workspace,
                            request: request.clone(),
                        },
                    })
                    .await;
                if !alive.load(Ordering::Relaxed)
                    || generation.try_get_untracked() != Some(token)
                    || epoch.get_untracked() != captured_epoch
                {
                    return;
                }
                busy.set(false);
                worker.set_value(None);
                w.close();
                let result = (|| -> Result<native::Report, String> {
                    let response = response?;
                    if response.id != token || response.revision != context {
                        return Err("Pool response context differs.".into());
                    }
                    let AnalysisResult::PrimerPoolAnalysis(value) = response.result else {
                        return Err("Pool worker returned no assessment.".into());
                    };
                    let current = get_workspace.run(())?;
                    value
                        .validate_request(&current, &request)
                        .map_err(|e| e.to_string())?;
                    Ok(value)
                })();
                match result {
                    Ok(value) => {
                        status.set(if value.complete{"All requested pool searches completed within their declared domains.".into()}else{"Partial pool review — some interactions or sources remain unassessed. Inspect the limits below.".into()});
                        report.set(Some(Arc::new(value)));
                    }
                    Err(error) => status.set(error),
                }
            });
        }
    };
    view! {
    <details class="primer-pool"><summary>"Review this primer pool"</summary>
    <p class="helper">"Uses the oligo collection and conditions above. Full ordered oligos, including tails, are screened for contiguous complementarity. Reference binding uses the declared annealing domains. Amplicons require exact native binding; mismatches are not silently amplified."</p>
    <button class="button secondary" disabled=move ||busy.get() on:click=move |_|refresh.run(())>"Refresh reference choices"</button>
    <fieldset disabled=move ||busy.get()><legend>"Selected references"</legend>
    {move || references.get().into_iter().enumerate().map(|(index,row)|view!{
    <label><input type="checkbox" prop:checked=row.selected on:change=move |event| {
                    let checked = event_target::<web_sys::HtmlInputElement>(&event).checked();
                    references.update(|values| values[index].selected = checked);
                }/>{row.name}</label>
    }).collect_view()}
    </fieldset>
    <details><summary>"Intended primer pairs and target intervals"</summary>
    <p class="helper">"Each declared target uses a selected reference, a one-based start and template span before tails. Circular spans may cross the origin once. An unlisted prediction is not automatically a biological off-target."</p>
    <div class="primer-grid">
    <label>"Pair name"<input maxlength="64" prop:value=move ||pair_name.get() on:input=move |e|pair_name.set(event_target_value(&e))/></label>
    <label>"Forward role"<select prop:value=move ||forward.get() on:change=move |e|forward.set(event_target_value(&e))><option value="">"Choose oligo"</option>{move ||oligos.get().into_iter().map(|o|view!{<option value=o.id>{o.name}</option>}).collect_view()}</select></label>
    <label>"Reverse role"<select prop:value=move ||reverse.get() on:change=move |e|reverse.set(event_target_value(&e))><option value="">"Choose oligo"</option>{move ||oligos.get().into_iter().map(|o|view!{<option value=o.id>{o.name}</option>}).collect_view()}</select></label>
    <label>"Intended reference"<select prop:value=move ||target.get() on:change=move |e|target.set(event_target_value(&e))><option value="">"Choose reference"</option>{move ||references.get().into_iter().filter(|r|r.selected).map(|r|view!{<option value=r.reference.id>{r.name}</option>}).collect_view()}</select></label>
    <label>"Template start"<input type="number" min="1" prop:value=move ||start.get() on:input=move |e|start.set(event_target_value(&e))/></label>
    <label>"Template span (bases)"<input type="number" min="1" prop:value=move ||length.get() on:input=move |e|length.set(event_target_value(&e))/></label>
    </div>
    <button class="button secondary" on:click=add>"Add intended interval"</button>
    <ul>{move ||intended.get().into_iter().enumerate().map(|(index,row)| {
        let names=oligos.with(|values| {
            let name=|id:&str|values.iter().find(|o|o.id==id).map(|o|o.name.clone()).unwrap_or_else(||"Oligo no longer selected".into());
            (name(&row.forward_id),name(&row.reverse_id))
        });
        let reference=references.with(|values|values.iter().find(|r|r.reference.id==row.reference_id).map(|r|r.name.clone()).unwrap_or_else(||"Reference no longer selected".into()));
        view!{<li>{format!("{}: {} + {} · {} · start {} · {} bases",row.pair_id,names.0,names.1,reference,row.template_start+1,row.template_length)}<button class="text-tool" on:click=move |_|intended.update(|v|{v.remove(index);})>"Remove"</button></li>}
    }).collect_view()}</ul>
    </details>
    <div class="primer-grid"><label>"Retained product limit"<input type="number" prop:value=move ||products.get() on:input=move |e|products.set(event_target_value(&e))/></label><label>"Report limit (MiB)"<input type="number" prop:value=move ||report_mib.get() on:input=move |e|report_mib.set(event_target_value(&e))/></label></div>
    <p class="helper">"The collection work allowance above is shared across the pool. Conservative screen/thermodynamic reservations and native matching/PCR charges are reported separately; limits never establish absence."</p>
    <fieldset disabled=move ||busy.get()><legend>"Reference folding energies (optional)"</legend>
    <label><input type="checkbox" prop:checked=move ||energy_enabled.get() on:change=move |e|energy_enabled.set(event_target_checked(&e))/>"Also assess hairpins, self-association and cross-oligo structures"</label>
    <p class="helper">"A separate unmodified-DNA sequence model at 37 °C, 1 M NaCl and pH 7. These reference energies do not describe your PCR buffer, structure abundance or amplification success. Missing parameters and limited searches stay explicit."</p>
    <Show when=move ||energy_enabled.get()>
    <label><input type="checkbox" prop:checked=move ||energy_three_prime.get() on:change=move |e|energy_three_prime.set(event_target_checked(&e))/>"Restrict to structures pairing an actual 3′ terminus"</label>
    <details><summary>"Reference-energy allowances"</summary><div class="primer-grid">
    <label>"Shared energy work allowance (million units)"<input type="number" min="0" max="64" prop:value=move ||energy_work.get() on:input=move |e|energy_work.set(event_target_value(&e))/></label>
    <label>"Retained energy evidence (MiB)"<input type="number" min="0" max="8" prop:value=move ||energy_trace.get() on:input=move |e|energy_trace.set(event_target_value(&e))/></label>
    </div><p class="helper">"One shared allowance covers every interaction. Pool work and report limits also apply. At most one structure trace per interaction is retained; this does not limit the energy search to one structure."</p></details>
    </Show></fieldset>
    <button class="button primary" disabled=move ||busy.get() on:click=run>"Analyze selected pool"</button>
    <Show when=move ||busy.get()><button class="text-tool" on:click=move |_| {
        stop.run(());
        status.set("Pool review cancelled.".into());
    }>"Cancel pool review"</button></Show>
    <p role="status">{move ||status.get()}</p>
    {move ||report.get().map(|report|view!{<PoolResult report get_workspace epoch/>})}
    </details>
    }
}
#[component]
fn PoolResult(
    report: Arc<native::Report>,
    get_workspace: Callback<(), Result<Workspace, String>>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    let stored = StoredValue::new(report);
    let page = RwSignal::new(0usize);
    let status = RwSignal::new(String::new());
    let captured_epoch = epoch.get_untracked();
    let download = Callback::new(move |index: usize| {
        let result = (|| -> Result<String, String> {
            if epoch.get_untracked() != captured_epoch {
                return Err("References changed; review the pool again.".into());
            }
            let workspace = get_workspace.run(())?;
            stored.with_value(|r| {
                r.validate_request(&workspace, &r.request)
                    .map_err(|e| e.to_string())?;
                r.amplicon_fasta(index).map_err(|e| e.to_string())
            })
        })();
        match result {
            Ok(text) => crate::io::download::download_with_completion(
                "pool-predicted-amplicon.fasta",
                "text/plain",
                text.as_bytes(),
                move |result| {
                    if let Err(error) = result {
                        status.set(error)
                    }
                },
            ),
            Err(error) => status.set(error),
        }
    });
    view! {
    <section><h3>"Pool results"</h3><p>{stored.with_value(|r|r.scope.clone())}</p>
    <p>{stored.with_value(|r|format!("{} oligos · {} homo/cross interactions · {} selected references · {} predicted amplicons · complete: {}",r.singles.len(),r.interactions.len(),r.references.len(),r.amplicons.len(),r.complete))}</p>
    <p>{stored.with_value(|r|format!("Reserved screen/Tm work: {} · matcher work: {} · exact PCR charge: {} · reference-energy work: {}",r.usage.advisory_reserved_work,r.usage.matching_actual,r.usage.exact_pcr_work_charge,r.usage.reference_energy_work_charge))}</p>
    <details><summary>"Single oligo and source assessments"</summary>
    <ul>{stored.with_value(|r|r.singles.iter().map(|row| {
        let label = &r.request.collection.oligos[row.oligo_index].name;
        view!{<li>{format!("{label}: {}",state(&row.state))}{row.analysis.as_ref().map(|a|view!{<p>{format!("Annealing domain: {} · tail: {} · hairpin contiguous run: {} · homodimer contiguous run: {}",a.annealing,a.tail,a.hairpin.max_run,a.homodimer.max_run)}</p><p>{a.tm.as_ref().map(|t|format!("Tm {:.1} °C · {} · {}",t.tm_c,t.model,t.applicability.label())).unwrap_or_else(||format!("Tm unavailable: {}",a.tm_unavailable.as_deref().unwrap_or("unsupported")))}</p>})}</li>}}).collect_view())}</ul>
    <ul>{stored.with_value(|r|r.references.iter().map(|row|view!{<li>{format!("{}: {} · {} binding footprints",row.name,state(&row.state),row.binding.as_ref().map_or(0,|b|b.search.hits.len()))}</li>}).collect_view())}</ul>
    </details>
    <super::energy::ReferenceEnergyResults report=stored/>
    <ReferenceBindings report=stored/>
    <h4>"Contiguous cross-oligo screens"</h4>
    {move ||stored.with_value(|r|r.interactions.iter().skip(page.get()*25).take(25).map(|row|view!{<p>{format!("{} + {}: {}{}",r.request.collection.oligos[row.a].name,r.request.collection.oligos[row.b].name,state(&row.state),row.screen.as_ref().map(|s|format!(" · longest run {} · physical 3′ run {}",s.max_run,s.max_three_prime_run)).unwrap_or_default())}</p>}).collect_view())}
    <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|v|*v=v.saturating_sub(1))>"Previous interactions"</button>
    <button class="text-tool" disabled=move ||stored.with_value(|r|(page.get()+1)*25>=r.interactions.len()) on:click=move |_|page.update(|v|*v+=1)>"Next interactions"</button>
    <details><summary>"Exact amplicon scan completeness"</summary>{stored.with_value(|r|r.scans.iter().filter(|s|s.state!=native::State::Complete).take(100).map(|s|view!{<p>{format!("{} · {} + {}: {}",r.references[s.reference_index].name,r.request.collection.oligos[s.a].name,r.request.collection.oligos[s.b].name,state(&s.state))}</p>}).collect_view())}<p class="helper">"At most 100 incomplete scan summaries are shown. All statuses remain in the native assessment."</p></details>
    <Amplicons report=stored download/>
    <p role="status">{move ||status.get()}</p>
    </section>}
}
#[component]
fn Amplicons(report: StoredValue<Arc<native::Report>>, download: Callback<usize>) -> impl IntoView {
    let page = RwSignal::new(0usize);
    view! {<h4>"Predicted reference sequences"</h4>
    {move ||report.with_value(|r|r.amplicons.iter().enumerate().skip(page.get()*25).take(25).map(|(index, a)| {
        let reference_index = a.reference_index;
        view!{<article><p>{format!("{} · start {} · template {} bases · product {} bases{} · {}",r.references[reference_index].name,a.forward_start+1,a.template_length,a.sequence.len(),if a.crosses_origin{" · crosses origin"}else{""},if a.intended_indices.is_empty(){"not in declared intended roster"}else{"matches intended interval"})}</p><AmpliconRoles report index/><button class="button secondary" on:click=move |_|download.run(index)>"Download predicted amplicon FASTA"</button></article>}}).collect_view())}
    <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|v|*v=v.saturating_sub(1))>"Previous amplicons"</button><button class="text-tool" disabled=move ||report.with_value(|r|(page.get()+1)*25>=r.amplicons.len()) on:click=move |_|page.update(|v|*v+=1)>"Next amplicons"</button>
    }
}

#[component]
fn ReferenceBindings(report: StoredValue<Arc<native::Report>>) -> impl IntoView {
    let selected = RwSignal::new(0usize);
    let page = RwSignal::new(0usize);
    view! {
    <details><summary>"Selected-reference binding footprints"</summary>
    <label>"Reference"<select on:change=move |event| {
    if let Ok(index)=event_target_value(&event).parse::<usize>() {
    selected.set(index);
    page.set(0);
    }
    }>{report.with_value(|r|r.references.iter().enumerate().map(|(index,row)|view!{<option value=index.to_string()>{row.name.clone()}</option>}).collect_view())}</select></label>
    {move ||report.with_value(|r| {
    let Some(row)=r.references.get(selected.get()) else{return ().into_any()};
    let Some(binding)=&row.binding else{return view!{<p>{state(&row.state)}</p>}.into_any()};
    view!{
    <p>{format!("{} · {} retained footprints. Coordinates are one-based selected-reference starts; suffix uncertainty and mismatch ranges are retained.",state(&row.state),binding.search.hits.len())}</p>
    <ul>{binding.search.hits.iter().enumerate().skip(page.get()*25).take(25).map(|(index,hit)| {
    let name=&r.request.collection.oligos[hit.oligo_index].name;
    let tm=match &binding.thermodynamics[index].annealing {
    collagene_core::cloning::pcr::collection_binding::TmValue::Available(value)=>format!("perfect-duplex Tm {:.1} °C · {}",value.tm_c,value.applicability.label()),
    collagene_core::cloning::pcr::collection_binding::TmValue::MismatchAvailable(value)=>format!("supported mismatch Tm {:.1} °C",value.estimate.tm_c),
    collagene_core::cloning::pcr::collection_binding::TmValue::Unavailable(reason)=>format!("Tm unavailable: {reason}"),
    };
    view!{<li>{format!("{name} · {:?} · start {} · {} bases{} · {}–{} mismatches · certain: {} · {tm}",hit.orientation,hit.source_start+1,hit.length,if hit.crosses_origin{" · crosses origin"}else{""},hit.minimum_mismatches,hit.maximum_mismatches,hit.certainly_admissible)}</li>}
    }).collect_view()}</ul>
    }.into_any()
    })}
    <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|p|*p=p.saturating_sub(1))>"Previous footprints"</button>
    <button class="text-tool" disabled=move ||report.with_value(|r|r.references.get(selected.get()).and_then(|r|r.binding.as_ref()).is_none_or(|b|(page.get()+1)*25>=b.search.hits.len())) on:click=move |_|page.update(|p|*p+=1)>"Next footprints"</button>
    </details>
    }
}

#[component]
fn AmpliconRoles(report: StoredValue<Arc<native::Report>>, index: usize) -> impl IntoView {
    let page = RwSignal::new(0usize);
    view! {
        <p>{report.with_value(|r|format!("{} primer occurrence-role witnesses",r.amplicons[index].roles.len()))}</p>
        <ul>{move ||report.with_value(|r|r.amplicons[index].roles.iter().skip(page.get()*25).take(25).map(|role|view! {
            <li>{format!("{} → {} · {}",r.request.collection.oligos[role.forward_index].name,r.request.collection.oligos[role.reverse_index].name,if role.intended_indices.is_empty(){"not in declared intended roster"}else{"matches intended interval"})}</li>
        }).collect_view())}</ul>
        <button class="text-tool" disabled=move ||page.get()==0 on:click=move |_|page.update(|p|*p=p.saturating_sub(1))>"Previous roles"</button>
        <button class="text-tool" disabled=move ||report.with_value(|r|(page.get()+1)*25>=r.amplicons[index].roles.len()) on:click=move |_|page.update(|p|*p+=1)>"Next roles"</button>
    }
}

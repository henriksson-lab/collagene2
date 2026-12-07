//! Worker-backed primer analysis and constrained pair design.
use crate::platform::analysis;
use collagene_core::{
    cloning::pcr::primers::{
        BindingOptions, PrimerAnalysis, ThermoConditions, design::DesignReport,
    },
    protocol::{
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, PrimerEvidence},
    },
    sequence::analysis::Primer,
};
use collagene_model::{Alphabet, Feature, Molecule};
use leptos::{html, prelude::*};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;

fn parse<T: std::str::FromStr>(value: String, label: &str) -> Result<T, String> {
    value
        .trim()
        .parse()
        .map_err(|_| format!("{label} is not a valid number"))
}
pub(crate) fn annotation(
    primer: &Primer,
    location: collagene_model::Location,
    metrics: &PrimerAnalysis,
    review: bool,
    source_revision: &str,
) -> Feature {
    let mut qualifiers=vec![("label".into(),Some(primer.name.clone())),("oligo_sequence".into(),Some(primer.ordered_sequence())),("annealing_sequence".into(),Some(primer.annealing.as_str().into())),("5prime_tail".into(),Some(primer.tail.clone())),("note".into(),Some("Primer annotation from reference-sequence evidence; amplification and specificity are not established.".into()))];
    qualifiers.push(("source_revision".into(), Some(source_revision.into())));
    if let Some(tm) = &metrics.tm {
        qualifiers.push((
            "note".into(),
            Some(format!(
                "{}; Tm {:.3} C; {}; total strands {} M. Perfect annealing-domain duplex model.",
                tm.model,
                tm.tm_c,
                tm.conditions.model.description(),
                tm.conditions.total_strand_molar
            )),
        ));
    }
    Feature {
        kind: "primer_bind".into(),
        location,
        qualifiers,
        needs_review: review,
    }
}
#[derive(Clone, PartialEq, Eq)]
struct OrderContext {
    source: collagene_core::material::lineage::EventBinding,
    epoch: u64,
    generation: u32,
    form: Vec<String>,
}
#[component]
pub fn PrimerPanel(
    molecule: Memo<Molecule>,
    selection: RwSignal<Option<(usize, usize)>>,
    on_use: Callback<(Primer, Primer)>,
    on_collection: Callback<collagene_core::formats::oligos::OligoTable, Result<(), String>>,
    on_annotate: Callback<
        (collagene_core::material::lineage::EventBinding, Feature),
        Result<(), String>,
    >,
    source_binding: Memo<collagene_core::material::lineage::EventBinding>,
    on_select_binding: Callback<
        (
            collagene_core::material::lineage::EventBinding,
            Vec<(usize, usize)>,
        ),
        Result<(), String>,
    >,
    pair_draft: crate::workspace::drafts::State<crate::primers::primer_pair_model::PairDraft>,
    pair_selection: Callback<(), Result<crate::primers::primer_pair_model::SelectionSeed, String>>,
    anchor_available: Callback<collagene_core::material::lineage::EventBinding, bool>,
    resolve_source: Callback<
        collagene_core::material::lineage::EventBinding,
        Result<Molecule, String>,
    >,
    primer_sources: Memo<Vec<crate::sources::identity::SourceInfo>>,
    list_primers: Callback<
        collagene_core::material::lineage::EventBinding,
        Result<collagene_core::cloning::pcr::reuse::List, String>,
    >,
    resolve_primer: Callback<
        crate::primers::primer_picker::ResolveRequest,
        Result<collagene_core::cloning::pcr::reuse::Resolved, String>,
    >,
    epoch: RwSignal<u64>,
    seed: RwSignal<Option<Primer>>,
) -> impl IntoView {
    let initial_seed = seed.get_untracked();
    let name = RwSignal::new(
        initial_seed
            .as_ref()
            .map(|p| p.name.clone())
            .unwrap_or_else(|| "primer".into()),
    );
    let annealing = RwSignal::new(
        initial_seed
            .as_ref()
            .map(|p| p.annealing.as_str().to_string())
            .unwrap_or_default(),
    );
    let tail = RwSignal::new(initial_seed.map(|p| p.tail).unwrap_or_default());
    Effect::new(move |_| {
        if let Some(value) = seed.get() {
            name.set(value.name);
            annealing.set(value.annealing.as_str().into());
            tail.set(value.tail);
        }
    });
    let annealing_input = NodeRef::<html::Input>::new();
    let mismatches_input = NodeRef::<html::Input>::new();
    let structure_anchor = NodeRef::<html::Div>::new();
    let structure_seed = RwSignal::new(None::<(Primer, Primer)>);
    let structure_primary = Memo::new(move |_| {
        Primer::new(name.get(), &annealing.get(), &tail.get()).map_err(|error| error.to_string())
    });
    let thermo = RwSignal::new(super::conditions::Draft::default());
    let mismatches = RwSignal::new("0".to_string());
    let three_prime = RwSignal::new("0".to_string());
    let placement = RwSignal::new(super::design_form::Draft::new(
        molecule.get_untracked().sequence.len(),
    ));
    let target_tm = RwSignal::new("60".to_string());
    let max_delta = RwSignal::new("5".to_string());
    let min_gc = RwSignal::new("20".to_string());
    let max_gc = RwSignal::new("80".to_string());
    let max_homopolymer = RwSignal::new("5".to_string());
    let max_complementarity = RwSignal::new("3".to_string());
    let reuse_index = RwSignal::new(String::new());
    let reuse_notice = RwSignal::new(String::new());
    let saved_primers =
        RwSignal::new(None::<Result<Arc<collagene_core::cloning::pcr::reuse::List>, String>>);
    Effect::new(move |_| {
        let result = molecule
            .with(|source| collagene_core::cloning::pcr::reuse::list(source, 1000))
            .map(Arc::new)
            .map_err(|error| error.to_string());
        saved_primers.set(Some(result));
        reuse_index.set(String::new());
        reuse_notice.set(String::new());
    });
    let evidence = RwSignal::new(
        None::<(
            collagene_core::material::lineage::EventBinding,
            Arc<PrimerEvidence>,
        )>,
    );
    let design = RwSignal::new(
        None::<(
            collagene_core::material::lineage::EventBinding,
            DesignReport,
        )>,
    );
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let order_context = RwSignal::new(None::<OrderContext>);
    let order_form = Callback::new(move |()| {
        let mut fields = vec![
            name.get_untracked(),
            annealing.get_untracked(),
            tail.get_untracked(),
            mismatches.get_untracked(),
            three_prime.get_untracked(),
            target_tm.get_untracked(),
            max_delta.get_untracked(),
            min_gc.get_untracked(),
            max_gc.get_untracked(),
            max_homopolymer.get_untracked(),
            max_complementarity.get_untracked(),
        ];
        fields.push(placement.with_untracked(super::design_form::Draft::identity));
        fields.extend(thermo.get_untracked().identity_fields());
        fields
    });
    let order_guard = Callback::new(move |bound: OrderContext| -> Result<(), String> {
        if epoch.get_untracked() != bound.epoch
            || source_binding.get_untracked() != bound.source
            || generation.get_untracked() != bound.generation
            || order_form.run(()) != bound.form
            || !order_context.with_untracked(|current| current.as_ref() == Some(&bound))
        {
            return Err("The source, primer inputs or calculation changed; analyze/select again before using these results.".into());
        }
        Ok(())
    });
    let alive = Arc::new(AtomicBool::new(true));
    {
        let alive = alive.clone();
        on_cleanup(move || alive.store(false, Ordering::Relaxed));
    }
    Effect::new(move |_| {
        let _ = (
            molecule.get().revision(),
            source_binding.get(),
            epoch.get(),
            name.get(),
            annealing.get(),
            tail.get(),
            thermo.get(),
            placement.get(),
            mismatches.get(),
            three_prime.get(),
            target_tm.get(),
            max_delta.get(),
            min_gc.get(),
            max_gc.get(),
            max_homopolymer.get(),
            max_complementarity.get(),
        );
        generation.update(|g| *g = g.wrapping_add(1));
        evidence.set(None);
        design.set(None);
        order_context.set(None);
        structure_seed.set(None);
        status.set(String::new());
        busy.set(false);
    });
    let conditions =
        move || -> Result<ThermoConditions, String> { thermo.get_untracked().prepare() };
    let run = {
        let alive = alive.clone();
        move |job: AnalysisJob, revision: String| {
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            busy.set(true);
            evidence.set(None);
            design.set(None);
            order_context.set(None);
            status.set("Calculating in background…".into());
            let alive = alive.clone();
            let expected_event = source_binding.get_untracked();
            let captured_epoch = epoch.get_untracked();
            let captured_form = order_form.run(());
            let design_options = match &job {
                AnalysisJob::DesignPrimers { options, .. } => Some(options.clone()),
                _ => None,
            };
            spawn_local(async move {
                let response = analysis::analyze_cancellable(
                    Request {
                        id: token,
                        revision: revision.clone(),
                        job,
                    },
                    alive.clone(),
                )
                .await;
                if !alive.load(Ordering::Relaxed)
                    || generation.get_untracked() != token
                    || molecule.get_untracked().revision() != revision
                    || source_binding.get_untracked() != expected_event
                    || epoch.get_untracked() != captured_epoch
                    || order_form.run(()) != captured_form
                {
                    return;
                }
                busy.set(false);
                match response {
                    Ok(Response {
                        id,
                        revision: returned,
                        result,
                    }) if id == token && returned == revision => {
                        match result {
                            AnalysisResult::PrimerEvidence(report) => {
                                status.set(format!("{} reference binding hit(s){}; inspect alternatives before PCR.",report.bindings.hits.len(),if report.bindings.truncated{" · incomplete enumeration"}else{""}));
                                order_context.set(Some(OrderContext {
                                    source: expected_event.clone(),
                                    epoch: captured_epoch,
                                    generation: token,
                                    form: captured_form,
                                }));
                                evidence.set(Some((expected_event.clone(), Arc::new(report))));
                            }
                            AnalysisResult::PrimerDesign(report) => {
                                let Some(options) = design_options.as_ref() else {
                                    status.set("Unexpected primer design response".into());
                                    return;
                                };
                                if report
                                    .validate_request(&molecule.get_untracked(), options)
                                    .is_err()
                                {
                                    status
                                        .set("Primer design changed. Run the search again.".into());
                                    return;
                                }

                                status.set(format!(
                                    "{} primer pairs{}",
                                    report.pairs.len(),
                                    if report.search_complete {
                                        ""
                                    } else {
                                        " · search limited"
                                    }
                                ));
                                order_context.set(Some(OrderContext {
                                    source: expected_event.clone(),
                                    epoch: captured_epoch,
                                    generation: token,
                                    form: captured_form,
                                }));
                                design.set(Some((expected_event.clone(), report)));
                            }
                            AnalysisResult::Error(error) => status.set(error),
                            _ => status.set("Unexpected primer worker response".into()),
                        }
                    }
                    Ok(_) => {
                        status.set("Analysis result did not match this source revision".into())
                    }
                    Err(error) => status.set(error),
                }
            });
        }
    };
    let analyze = Callback::new({
        let run = run.clone();
        move |()| {
            let request = (|| -> Result<AnalysisJob, String> {
                let primer = Primer::new(
                    name.get_untracked(),
                    &annealing.get_untracked(),
                    &tail.get_untracked(),
                )
                .map_err(|e| e.to_string())?;
                Ok(AnalysisJob::AnalyzePrimer {
                    molecule: molecule.get_untracked(),
                    primer,
                    conditions: conditions()?,
                    binding_options: BindingOptions {
                        max_mismatches: parse(mismatches.get_untracked(), "Allowed mismatches")?,
                        min_three_prime_exact: parse(
                            three_prime.get_untracked(),
                            "Required 3′ matches",
                        )?,
                        ..BindingOptions::default()
                    },
                })
            })();
            match request {
                Ok(job) => run(job, molecule.get_untracked().revision()),
                Err(error) => status.set(error),
            }
        }
    });
    let reuse = move |_| {
        let result = (|| -> Result<collagene_core::cloning::pcr::reuse::Resolved, String> {
            let index = reuse_index
                .get_untracked()
                .parse::<usize>()
                .map_err(|_| "Select a reusable saved primer annotation".to_string())?;
            let list = saved_primers
                .get_untracked()
                .ok_or("Saved primer list is not ready")??;
            molecule
                .with_untracked(|source| {
                    collagene_core::cloning::pcr::reuse::resolve_at_revision(
                        source,
                        index,
                        &list.source_revision,
                    )
                })
                .map_err(|error| error.to_string())
        })();
        match result {
            Ok(resolved) => {
                let primer = resolved.primer;
                name.set(primer.name);
                annealing.set(primer.annealing.as_str().into());
                tail.set(primer.tail);
                reuse_notice.set(format!(
                    "Saved primer loaded. {}",
                    resolved
                        .warnings
                        .iter()
                        .take(20)
                        .cloned()
                        .collect::<Vec<_>>()
                        .join(" ")
                ));
            }
            Err(error) => status.set(error),
        }
    };
    let select_design = move |_| {
        let request = (|| -> Result<AnalysisJob, String> {
            let mut options = placement.with_untracked(|draft| draft.options(conditions()?))?;
            options.criteria.target_tm_c = parse(target_tm.get_untracked(), "Target Tm")?;
            options.criteria.max_tm_difference_c =
                parse(max_delta.get_untracked(), "Pair Tm difference")?;
            options.criteria.min_gc_fraction =
                parse::<f64>(min_gc.get_untracked(), "Minimum GC")? / 100.;
            options.criteria.max_gc_fraction =
                parse::<f64>(max_gc.get_untracked(), "Maximum GC")? / 100.;
            options.criteria.max_homopolymer =
                parse(max_homopolymer.get_untracked(), "Homopolymer limit")?;
            options.criteria.max_three_prime_complementarity = parse(
                max_complementarity.get_untracked(),
                "3′ complementarity limit",
            )?;
            Ok(AnalysisJob::DesignPrimers {
                molecule: molecule.get_untracked(),
                options,
            })
        })();
        match request {
            Ok(job) => run(job, molecule.get_untracked().revision()),
            Err(error) => status.set(error),
        }
    };
    view! {
        <style>".primer-panel .primer-grid{display:grid;grid-template-columns:1fr 1fr;gap:8px}.primer-panel .primer-grid label{margin:0}.primer-panel pre{font:11px/1.6 monospace;white-space:pre-wrap;overflow-wrap:anywhere;background:#f2f6f2;padding:8px;max-height:220px;overflow:auto}.primer-panel .primer-hit,.primer-panel .primer-pair{padding:10px 0;border-bottom:1px solid #e1e7e0;font-size:12px;line-height:1.6}.primer-panel .primer-actions{display:flex;gap:6px;flex-wrap:wrap}.primer-panel .primer-actions button{font-size:11px;padding:6px 8px}.primer-panel ul{padding-left:18px}.primer-status{font-size:12px;line-height:1.6;overflow-wrap:anywhere}"</style>
        <div class="inspector-content primer-panel"><h2>"Primers & oligos"</h2>
        <details open><summary>"Calculation conditions"</summary>
            <super::conditions::view::ConditionsEditor value=Memo::new(move |_|thermo.get()) on_change=Callback::new(move |value|thermo.set(value))/>
        </details>
        <h3>"Analyze one primer"</h3><label>"Saved primer annotations"<select aria-label="Saved primer annotations" prop:value=move||reuse_index.get() on:change=move|e|reuse_index.set(event_target_value(&e))><option value="">"Choose a saved primer…"</option>{move||saved_primers.get().and_then(Result::ok).map(|list|list.primers.iter().map(|entry|{let title=entry.diagnostic.clone().unwrap_or_default();view!{<option value=entry.feature_index.to_string() disabled=!entry.reusable title=title>{format!("{}{}",entry.name,if entry.reusable{""}else{" · cannot reuse"})}</option>}}).collect_view())}</select></label><button class="button secondary full" on:click=reuse>"Load saved primer"</button><p class="helper">{move||match saved_primers.get(){Some(Ok(list)) if list.omitted>0=>format!("Showing {} of {} saved primers; {} omitted by the bounded list.",list.primers.len(),list.total,list.omitted),Some(Err(error))=>error,_=>String::new()}}</p><p class="helper primer-reuse-notice" role="status">{move||reuse_notice.get()}</p><label>"Name"<input aria-label="Primer name" prop:value=move||name.get() on:input=move|e|name.set(event_target_value(&e))/></label><label>"Annealing domain"<input node_ref=annealing_input aria-label="Primer annealing domain" prop:value=move||annealing.get() on:input=move|e|annealing.set(event_target_value(&e))/></label><label>"5′ tail"<input aria-label="Primer tail" prop:value=move||tail.get() on:input=move|e|tail.set(event_target_value(&e))/></label>
        <div class="primer-actions">{[false,true].into_iter().map(|reverse|view!{<button class="button secondary" on:click=move|_|match pair_selection.run(()).and_then(|seed|seed.oligo(&name.get_untracked(),reverse,&tail.get_untracked())){Ok(value)=>{annealing.set(value.annealing);},Err(error)=>status.set(error)}>{if reverse{"Use selection reverse"}else{"Use selection forward"}}</button>}).collect_view()}</div>
        <div class="primer-grid"><label>"Allowed mismatches"<input node_ref=mismatches_input aria-label="Primer allowed mismatches" type="number" min="0" prop:value=move||mismatches.get() on:input=move|e|mismatches.set(event_target_value(&e))/></label><label>"Required exact 3′ bases"<input aria-label="Primer exact 3prime bases" type="number" min="0" prop:value=move||three_prime.get() on:input=move|e|three_prime.set(event_target_value(&e))/></label></div>
        <button class="button primary full" disabled=move||busy.get()||molecule.get().sequence.alphabet()!=Alphabet::Dna on:click=move|_|analyze.run(())>"Analyze primer & binding"</button>
        <p class="primer-status" role="status">{move||status.get()}</p>
        {move||evidence.get().zip(order_context.get()).map(|((source,report),bound)|{
            let guard=Callback::new(move|()|order_guard.run(bound.clone()));
            let focus_domain=Callback::new(move|()|{let result=guard.run(()).and_then(|()|annealing_input.get().ok_or_else(||"Primer domain editor is unavailable.".to_string())).and_then(|input|{input.scroll_into_view();input.focus().map_err(|_|"Primer domain editor could not receive focus.".to_string())});if let Err(error)=result{status.set(error);}});
            let focus_options=Callback::new(move|()|{let result=guard.run(()).and_then(|()|mismatches_input.get().ok_or_else(||"Binding policy editor is unavailable.".to_string())).and_then(|input|{input.scroll_into_view();input.focus().map_err(|_|"Binding policy editor could not receive focus.".to_string())});if let Err(error)=result{status.set(error);}});
            view!{<crate::primers::primer_binding_view::PrimerEvidenceView source report guard resolve_source pair_draft on_select_binding on_annotate on_collection on_message=Callback::new(move|message|status.set(message)) on_edit_domain=focus_domain on_edit_options=focus_options on_rerun=Callback::new(move|()|{if let Err(error)=guard.run(()){status.set(error);}else{analyze.run(());}})/>}
        })}
        <crate::primers::primer_pair_editor::PrimerPairEditor draft=pair_draft selection=pair_selection anchor_available resolve_source primer_sources list_primers resolve_primer epoch on_apply=Callback::new(move|pair|{on_use.run(pair);Ok(())}) apply_label="Use pair for PCR".to_string()/>
        <super::structures::editor::StructureEditor primary=structure_primary seed=structure_seed
            source=source_binding epoch anchor=structure_anchor/>
        <h3>"Design a primer pair"</h3>
        <button class="button secondary full" disabled=move || selection.get().is_none() on:click=move |_| {
            if let Some((start, end)) = selection.get_untracked() {
                let source = molecule.get_untracked();
                let mut draft = placement.get_untracked();
                match draft.require_selection(start, end, source.sequence.len(), source.topology == collagene_model::Topology::Circular) {
                    Ok(()) => placement.set(draft), Err(error) => status.set(error),
                }
            }
        }>"Use selection as product"</button>
        <super::design_form::view::DesignPlacementEditor draft=placement/>
        <details><summary>"Ranking and filters"</summary>
            <div class="primer-grid">{[("Target Tm (°C)","Primer target Tm",target_tm),("Pair ΔTm (°C)","Primer pair Tm difference",max_delta),("Min GC (%)","Primer minimum GC",min_gc),("Max GC (%)","Primer maximum GC",max_gc),("Homopolymer limit","Primer homopolymer limit",max_homopolymer),("3′ run limit","Primer complementarity limit",max_complementarity)].into_iter().map(|(label,aria,value)|view!{<label>{label}<input aria-label=aria type="number" prop:value=move||value.get() on:input=move|e|value.set(event_target_value(&e))/></label>}).collect_view()}</div>
        </details>
        <button class="button primary full" disabled=move||busy.get()||molecule.get().sequence.alphabet()!=Alphabet::Dna on:click=select_design>"Find primer pairs"</button>
        {move || design.get().zip(order_context.get()).map(|((source, report), bound)| {
            let summary = format!("{} placements examined · {} pairs tested", report.placements_examined, report.evaluated_pairs);
            let completion = if report.search_complete { "Search complete".to_string() } else {
                report.limit.map(|limit| format!("Search limited: {}", limit.label())).unwrap_or_else(|| "Search limited".into())
            };
            view! {
                <section class="primer-design">
                    <h3>{format!("{} ranked primer pairs", report.pairs.len())}</h3>
                    <p>{completion}</p>
                    <details>
                        <summary>"Search details"</summary>
                        <p>{summary}</p>
                        <ul>{report.rejection_counts.into_iter().map(|rejection| view! {
                            <li>{format!("{}: {}", rejection.reason.label(), rejection.count)}</li>
                        }).collect_view()}</ul>
                        <ul>{report.warnings.into_iter().map(|warning| view! { <li>{warning}</li> }).collect_view()}</ul>
                    </details>
                    {report.pairs.into_iter().enumerate().map(|(index, pair)| {
                        let forward = pair.forward.primer.clone();
                        let reverse = pair.reverse.primer.clone();
                        let save_forward = annotation(&forward, pair.forward.location.clone(), &pair.forward.analysis, false, &source.revision);
                        let save_reverse = annotation(&reverse, pair.reverse.location.clone(), &pair.reverse.analysis, false, &source.revision);
                        let source_forward = source.clone();
                        let source_reverse = source.clone();
                        let use_bound = bound.clone();
                        let structure_bound = bound.clone();
                        let structure_forward = forward.clone();
                        let structure_reverse = reverse.clone();
                        let forward_bound = bound.clone();
                        let reverse_bound = bound.clone();
                        let order_bound = bound.clone();
                        let thermal = match (&pair.forward.analysis.tm, &pair.reverse.analysis.tm) {
                            (Some(forward), Some(reverse)) => format!("Tm {:.2} / {:.2} °C · Δ {:.2} °C · score {:.3}", forward.tm_c, reverse.tm_c, pair.tm_difference_c, pair.score),
                            _ => "Tm unavailable".into(),
                        };
                        view! {
                            <article class="primer-pair">
                                <strong>{format!("Pair {} · {} bp template · {} bp with tails", index + 1, pair.template_span_length, pair.ordered_product_length)}</strong>
                                <pre>{format!("F  {}\nR  {}", forward.ordered_sequence(), reverse.ordered_sequence())}</pre>
                                <p>{format!("Forward bases {}–{} · reverse bases {}–{}", pair.forward.site.start + 1, pair.forward.site.start + pair.forward.site.length, pair.reverse.site.start + 1, pair.reverse.site.start + pair.reverse.site.length)}</p>
                                <p>{thermal}</p>
                                <details>
                                    <summary>"Order or save this pair"</summary>
                                    <crate::primers::primer_orders::PrimerOrdersPanel
                                        primers=vec![forward.clone(), reverse.clone()]
                                        guard=Callback::new(move |()| order_guard.run(order_bound.clone()))
                                        on_collection/>
                                </details>
                                <div class="primer-actions">
                                    <button class="button secondary" on:click=move |_| {
                                        match order_guard.run(structure_bound.clone()) {
                                            Ok(()) => {
                                                structure_seed.set(Some((structure_forward.clone(), structure_reverse.clone())));
                                                if let Some(element) = structure_anchor.get() { element.scroll_into_view(); }
                                            }
                                            Err(error) => status.set(error),
                                        }
                                    }>"Review structures"</button>
                                    <button class="button primary" on:click=move |_| {
                                        match order_guard.run(use_bound.clone()) {
                                            Ok(()) => on_use.run((forward.clone(), reverse.clone())),
                                            Err(error) => status.set(error),
                                        }
                                    }>"Use pair for PCR"</button>
                                    <button class="button secondary" on:click=move |_| {
                                        match order_guard.run(forward_bound.clone()).and_then(|()| on_annotate.run((source_forward.clone(), save_forward.clone()))) {
                                            Ok(()) => status.set("Forward primer saved.".into()),
                                            Err(error) => status.set(error),
                                        }
                                    }>"Save forward primer"</button>
                                    <button class="button secondary" on:click=move |_| {
                                        match order_guard.run(reverse_bound.clone()).and_then(|()| on_annotate.run((source_reverse.clone(), save_reverse.clone()))) {
                                            Ok(()) => status.set("Reverse primer saved.".into()),
                                            Err(error) => status.set(error),
                                        }
                                    }>"Save reverse primer"</button>
                                </div>
                            </article>
                        }
                    }).collect_view()}
                </section>
            }
        })}
        </div>
    }
}

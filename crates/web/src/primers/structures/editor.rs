//! Source-bound, cancellable reference-energy analysis for an oligo or selected pair.
use super::{energy, report_view};
use crate::platform::analysis;
use collagene_core::{
    material::lineage::EventBinding,
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::analysis::Primer,
};
use collagene_model::Sequence;
use leptos::{html, prelude::*};
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicBool, Ordering},
};
use wasm_bindgen_futures::spawn_local;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Target {
    All,
    Hairpins,
    SelfDimers,
    Pair,
}
#[derive(Clone, PartialEq, Eq)]
struct Draft {
    target: Target,
    partner: bool,
    partner_annealing: String,
    partner_tail: String,
    three_prime: bool,
    loop_limit: String,
}
impl Default for Draft {
    fn default() -> Self {
        Self {
            target: Target::All,
            partner: false,
            partner_annealing: String::new(),
            partner_tail: String::new(),
            three_prime: false,
            loop_limit: "30".into(),
        }
    }
}
struct Prepared {
    request: energy::BatchRequest,
    labels: Vec<String>,
}
struct ResultView {
    report: energy::BatchReport,
    labels: Vec<String>,
}
impl Draft {
    fn prepare(
        &self,
        primary: Result<Primer, String>,
        seed: Option<(Primer, Primer)>,
    ) -> Result<Prepared, String> {
        let (first, second) = match seed {
            Some((first, second)) => (first, Some(second)),
            None => (
                primary?,
                if self.partner {
                    Some(
                        Primer::new("partner", &self.partner_annealing, &self.partner_tail)
                            .map_err(|error| error.to_string())?,
                    )
                } else {
                    None
                },
            ),
        };
        let options = energy::Options {
            max_loop_unpaired: self
                .loop_limit
                .trim()
                .parse()
                .map_err(|_| "Loop size must be a whole number")?,
            max_retained_structures: 3,
        };
        let strand = |primer: &Primer, id: &str| -> Result<energy::Strand, String> {
            Ok(energy::Strand {
                id: id.into(),
                ordered: Sequence::dna(&primer.ordered_sequence())
                    .map_err(|error| error.to_string())?,
                declared_tail_length: primer.tail.len(),
            })
        };
        let limits = energy::Limits::default();
        let mut request = energy::BatchRequest {
            requests: Vec::new(),
        };
        let mut labels = Vec::new();
        let mut add = |mode, strands, label| {
            request.requests.push(energy::Request {
                profile: energy::Profile::PrimaryDnaUnbranched37V1,
                conditions: energy::Conditions::reference(),
                mode,
                strands,
                options: options.clone(),
                limits,
            });
            labels.push(label);
        };
        let ends = if self.three_prime {
            energy::EndConstraint::EitherThreePrime
        } else {
            energy::EndConstraint::None
        };
        for (primer, id, copy) in [
            (Some(&first), "first", "first-copy"),
            (second.as_ref(), "partner", "partner-copy"),
        ] {
            let Some(primer) = primer else {
                continue;
            };
            if matches!(self.target, Target::All | Target::Hairpins) {
                add(
                    energy::Mode::Hairpin {
                        three_prime: self.three_prime,
                    },
                    vec![strand(primer, id)?],
                    format!("{} · hairpin", primer.name),
                );
            }
            if matches!(self.target, Target::All | Target::SelfDimers) {
                add(
                    energy::Mode::Dimer { ends: ends.clone() },
                    vec![strand(primer, id)?, strand(primer, copy)?],
                    format!("{} · self-dimer", primer.name),
                );
            }
        }
        if matches!(self.target, Target::All | Target::Pair) {
            if let Some(partner) = second {
                add(
                    energy::Mode::Dimer { ends },
                    vec![strand(&first, "first")?, strand(&partner, "partner")?],
                    format!("{} / {} · dimer", first.name, partner.name),
                );
            } else if self.target == Target::Pair {
                return Err("Add a partner primer or choose another analysis".into());
            }
        }
        request.validate().map_err(|error| error.to_string())?;
        Ok(Prepared { request, labels })
    }
}

#[component]
pub(crate) fn StructureEditor(
    primary: Memo<Result<Primer, String>>,
    seed: RwSignal<Option<(Primer, Primer)>>,
    source: Memo<EventBinding>,
    epoch: RwSignal<u64>,
    anchor: NodeRef<html::Div>,
) -> impl IntoView {
    let draft = RwSignal::new(Draft::default());
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let generation = RwSignal::new(0u32);
    let result = RwSignal::new(None::<Arc<ResultView>>);
    let alive = Arc::new(AtomicBool::new(true));
    let active = Arc::new(Mutex::new(None::<Arc<AtomicBool>>));
    {
        let alive = alive.clone();
        let active = active.clone();
        on_cleanup(move || {
            alive.store(false, Ordering::Relaxed);
            if let Some(job) = active.lock().unwrap().take() {
                job.store(false, Ordering::Relaxed);
            }
        });
    }
    {
        let active = active.clone();
        Effect::new(move |_| {
            let _ = (
                primary.get(),
                seed.get(),
                draft.get(),
                source.get(),
                epoch.get(),
            );
            if let Some(job) = active.lock().unwrap().take() {
                job.store(false, Ordering::Relaxed);
            }
            generation.update(|value| *value = value.wrapping_add(1));
            busy.set(false);
            result.set(None);
            status.set(String::new());
        });
    }
    let run = {
        let alive = alive.clone();
        let active = active.clone();
        move |_| {
            if busy.get_untracked() {
                return;
            }
            let prepared = match draft.with_untracked(|value| {
                value.prepare(primary.get_untracked(), seed.get_untracked())
            }) {
                Ok(value) => value,
                Err(error) => {
                    status.set(error);
                    return;
                }
            };
            let context = match prepared.request.revision() {
                Ok(value) => value,
                Err(error) => {
                    status.set(error.to_string());
                    return;
                }
            };
            let token = generation.get_untracked().wrapping_add(1);
            generation.set(token);
            busy.set(true);
            result.set(None);
            status.set("Analyzing structures…".into());
            let captured_source = source.get_untracked();
            let captured_epoch = epoch.get_untracked();
            let job_alive = Arc::new(AtomicBool::new(true));
            if let Some(old) = active.lock().unwrap().replace(job_alive.clone()) {
                old.store(false, Ordering::Relaxed);
            }
            let alive = alive.clone();
            spawn_local(async move {
                let response = analysis::analyze_cancellable(
                    Request {
                        id: token,
                        revision: context.clone(),
                        job: AnalysisJob::AnalyzeOligoStructures {
                            request: prepared.request.clone(),
                        },
                    },
                    job_alive.clone(),
                )
                .await;
                if !alive.load(Ordering::Relaxed)
                    || !job_alive.load(Ordering::Relaxed)
                    || generation.get_untracked() != token
                    || source.get_untracked() != captured_source
                    || epoch.get_untracked() != captured_epoch
                {
                    return;
                }
                busy.set(false);
                let outcome = response.and_then(|response| {
                    if response.id != token || response.revision != context {
                        return Err("Structure inputs changed. Analyze again.".into());
                    }
                    let AnalysisResult::OligoStructureAnalysis(report) = response.result else {
                        return Err("Structure analysis could not be completed.".into());
                    };
                    report
                        .validate_request(&prepared.request)
                        .map_err(|_| "Structure results changed. Analyze again.".to_string())?;
                    Ok(report)
                });
                match outcome {
                    Ok(report) => {
                        status.set(
                            if report.search_complete {
                                "Analysis complete"
                            } else {
                                "Search limited; some interactions need further review"
                            }
                            .into(),
                        );
                        result.set(Some(Arc::new(ResultView {
                            report,
                            labels: prepared.labels,
                        })));
                    }
                    Err(error) => status.set(error),
                }
            });
        }
    };
    let cancel = {
        let active = active.clone();
        Callback::new(move |()| {
            if let Some(job) = active.lock().unwrap().take() {
                job.store(false, Ordering::Relaxed);
            }
            generation.update(|value| *value = value.wrapping_add(1));
            busy.set(false);
            status.set("Analysis cancelled".into());
        })
    };
    view! {
        <div node_ref=anchor class="primer-structure-editor">
            <details open=move || { seed.with(Option::is_some) }>
                <summary>"DNA hairpins and dimers"</summary>
                <p class="helper">"Reference energies at 37 °C, 1 M NaCl, no magnesium, pH 7."</p>
                {move || seed.get().map(|(first, second)| view! {
                    <p>{format!("Selected pair: {} / {}", first.name, second.name)}
                        <button class="text-tool" on:click=move |_| seed.set(None)>"Use single-primer editor"</button>
                    </p>
                })}
                <Show when=move || { seed.get().is_none() }>
                    <label class="primer-check"><input type="checkbox" prop:checked=move || { draft.with(|value| value.partner) }
                        on:change=move |event| draft.update(|value| value.partner = event_target_checked(&event))/>"Include a partner primer"</label>
                    <Show when=move || { draft.with(|value| value.partner) }>
                        <label>"Partner annealing sequence (5′–3′)"<input maxlength="200"
                            prop:value=move || { draft.with(|value| value.partner_annealing.clone()) }
                            on:input=move |event| draft.update(|value| value.partner_annealing = event_target_value(&event))/></label>
                        <label>"Partner added 5′ tail"<input maxlength="200"
                            prop:value=move || { draft.with(|value| value.partner_tail.clone()) }
                            on:input=move |event| draft.update(|value| value.partner_tail = event_target_value(&event))/></label>
                    </Show>
                </Show>
                <label>"Analyze"<select prop:value=move || { draft.with(|value| match value.target { Target::All => "all", Target::Hairpins => "hairpins", Target::SelfDimers => "self", Target::Pair => "pair" }) }
                    on:change=move |event| {
                        let target = match event_target_value(&event).as_str() { "all" => Target::All, "hairpins" => Target::Hairpins, "self" => Target::SelfDimers, "pair" => Target::Pair, _ => return };
                        draft.update(|value| value.target = target);
                    }>
                    <option value="all">"All requested interactions"</option><option value="hairpins">"Hairpins"</option>
                    <option value="self">"Self-dimers"</option><option value="pair">"Primer pair only"</option>
                </select></label>
                <label class="primer-check"><input type="checkbox" prop:checked=move || { draft.with(|value| value.three_prime) }
                    on:change=move |event| draft.update(|value| value.three_prime = event_target_checked(&event))/>"Require a paired 3′ end"</label>
                <details><summary>"Search settings"</summary>
                    <label>"Maximum unpaired loop bases"<input type="number" min="0" max="200"
                        prop:value=move || { draft.with(|value| value.loop_limit.clone()) }
                        on:input=move |event| draft.update(|value| value.loop_limit = event_target_value(&event))/></label>
                </details>
                <button class="button secondary full" disabled=move || { busy.get() } on:click=run>"Analyze reference structures"</button>
                <Show when=move || busy.get()>
                    <button class="text-tool" on:click=move |_| cancel.run(())>"Cancel"</button>
                </Show>
                <p role="status">{move || status.get()}</p>
                {move || result.get().map(|result| {
                    result.report.rows.iter().map(|row| {
                        let label = result.labels.get(row.request_index).cloned().unwrap_or_else(|| "Oligo interaction".into());
                        let body = row.report.as_ref().map(report_view).unwrap_or_else(|| view! { <p>"Not assessed: shared search allowance reached."</p> }.into_any());
                        view! { <section><h4>{label}</h4>{body}</section> }
                    }).collect_view()
                })}
            </details>
        </div>
    }
}

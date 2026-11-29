//! Collection batch controls; authority remains the parent's private parsed session.
use collagene_core::{review::variants::guides as native, sequence::crispr};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::sync::Arc;

pub(super) type Launch = (
    Vec<crispr::ReferenceInput>,
    native::Request,
    Callback<Result<native::Report, String>>,
);
pub(super) type Export = (
    Arc<native::Report>,
    Callback<Result<native::Exported, String>>,
);
fn records(
    text: &str,
    phased: bool,
    mapping: &str,
    sample: &str,
    implicit: bool,
) -> Result<Vec<native::ContextRequest>, String> {
    if text.len() > 4096 {
        return Err("Record roster exceeds 4 KiB".into());
    }
    let entries = text
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|s| !s.is_empty())
        .collect::<Vec<_>>();
    if entries.is_empty() || entries.len() > 64 {
        return Err("Choose 1..64 explicit record entries".into());
    }
    if phased {
        let indices = entries
            .into_iter()
            .map(|s| {
                s.parse::<usize>()
                    .map_err(|_| "Use zero-based record indices for a phased block".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(vec![native::ContextRequest::Phased {
            mapping_id: mapping.into(),
            sample: sample.into(),
            record_indices: indices,
            policy: if implicit {
                native::PhasePolicy::AllowImplicitContigPhaseSet
            } else {
                native::PhasePolicy::ExplicitPhaseSet
            },
        }])
    } else {
        entries
            .into_iter()
            .map(|entry| {
                let (record, allele) = entry
                    .split_once(':')
                    .ok_or_else(|| "Use record:ALT entries, for example 0:1, 3:2".to_owned())?;
                Ok(native::ContextRequest::Allele {
                    mapping_id: mapping.into(),
                    record_index: record
                        .parse()
                        .map_err(|_| "Invalid zero-based record index".to_owned())?,
                    alternative_index: allele
                        .parse()
                        .map_err(|_| "Invalid one-based ALT index".to_owned())?,
                })
            })
            .collect()
    }
}
#[component]
pub(super) fn VariantGuideBatch(
    source_hash: Memo<Option<String>>,
    samples: Memo<Vec<String>>,
    source_guard: Memo<Option<(usize, String, String)>>,
    selected: Memo<Option<(usize, Option<usize>)>>,
    get_document: Callback<usize, Option<Molecule>>,
    busy: ReadSignal<bool>,
    on_assess: Callback<Launch>,
    on_export: Callback<Export>,
) -> impl IntoView {
    let phased = RwSignal::new(false);
    let implicit = RwSignal::new(false);
    let sample = RwSignal::new(String::new());
    let roster = RwSignal::new(String::new());
    let origin = RwSignal::new("0".to_owned());
    let nuclease = RwSignal::new("cas9".to_owned());
    let mismatches = RwSignal::new("3".to_owned());
    let report = RwSignal::new(None::<Arc<native::Report>>);
    let page = RwSignal::new(0usize);
    let status = RwSignal::new(String::new());
    let epoch = RwSignal::new(0u32);
    Effect::new(move |_| {
        let _ = source_hash.get();
        let _ = source_guard.get();
        let _ = phased.get();
        let _ = implicit.get();
        let _ = sample.get();
        let _ = roster.get();
        let _ = origin.get();
        let _ = nuclease.get();
        let _ = mismatches.get();
        epoch.update(|e| *e = e.wrapping_add(1));
        report.set(None);
        page.set(0);
    });
    let add_selected = move |_| {
        if let Some((record, allele)) = selected.get_untracked() {
            let entry = if phased.get_untracked() {
                record.to_string()
            } else {
                let Some(allele) = allele else {
                    return;
                };
                format!("{record}:{allele}")
            };
            roster.update(|value| {
                if !value.split(',').map(str::trim).any(|s| s == entry) {
                    if !value.is_empty() {
                        value.push_str(", ");
                    }
                    value.push_str(&entry);
                }
            });
        }
    };
    let assess = move |_| {
        let Some(hash) = source_hash.get_untracked() else {
            return;
        };
        let Some((document, _, chromosome)) = source_guard.get_untracked() else {
            status.set("Choose an actual mapped reference document and chromosome".into());
            return;
        };
        let Some(molecule) = get_document.run(document) else {
            status.set("Mapped source is unavailable".into());
            return;
        };
        if let Err(error) = collagene_model::bounds::model_preflight(&[&molecule]) {
            status.set(error.to_string());
            return;
        }
        let source_start = match origin.get_untracked().parse::<u64>() {
            Ok(value) => value,
            Err(_) => {
                status.set("Reference origin must be a global zero-based coordinate".into());
                return;
            }
        };
        let contexts = match records(
            &roster.get_untracked(),
            phased.get_untracked(),
            "reference",
            &sample.get_untracked(),
            implicit.get_untracked(),
        ) {
            Ok(value) => value,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let profile = if nuclease.get_untracked() == "cas12a" {
            crispr::cas12a()
        } else {
            crispr::spcas9()
        };
        let max_mismatches = match mismatches.get_untracked().parse::<usize>() {
            Ok(value) => value,
            Err(_) => {
                status.set("Enter a mismatch cap from 0 to 6".into());
                return;
            }
        };
        let request = native::Request {
            source_blake3: hash,
            mappings: vec![native::Mapping {
                id: "reference".into(),
                reference_name: chromosome,
                expected_reference_revision: molecule.revision(),
                source_start,
            }],
            contexts,
            flank_bases: 128,
            guide: crispr::GuideOptions {
                profile: profile.clone(),
                ..Default::default()
            },
            screening: crispr::OffTargetOptions {
                profile,
                max_mismatches,
                ..Default::default()
            },
            limits: native::Limits::default(),
        };
        let references = vec![crispr::ReferenceInput {
            id: "reference".into(),
            molecule,
            build: None,
            accession: None,
        }];
        let expected = match native::revision(&references, &request) {
            Ok(value) => value,
            Err(error) => {
                status.set(error.to_string());
                return;
            }
        };
        let ticket = epoch.get_untracked();
        let guard = source_guard.get_untracked();
        status.set("Assessing explicit collection contexts and selected-record matches…".into());
        let completion = Callback::new(move |value: Result<native::Report, String>| {
            if epoch.try_get_untracked() != Some(ticket) || source_guard.get_untracked() != guard {
                return;
            }
            match value {
                Ok(value) => match value.validate_binding(&expected) {
                    Ok(()) => {
                        status.set(
                            if value.complete {
                                "Assessment complete for the explicit selected scope"
                            } else {
                                "Partial assessment: review unsupported cases and limits"
                            }
                            .into(),
                        );
                        report.set(Some(Arc::new(value)));
                    }
                    Err(error) => status.set(error.to_string()),
                },
                Err(error) => status.set(error),
            }
        });
        on_assess.run((references, request, completion));
    };
    let download = move |_| {
        let Some(value) = report.get_untracked() else {
            return;
        };
        let expected = match native::export_revision(&value) {
            Ok(value) => value,
            Err(error) => {
                status.set(error.to_string());
                return;
            }
        };
        let ticket = epoch.get_untracked();
        on_export.run((
            value,
            Callback::new(move |result: Result<native::Exported, String>| {
                if epoch.try_get_untracked() != Some(ticket) {
                    return;
                }
                match result {
                    Ok(value) => {
                        if let Err(error) = value.validate_binding(&expected) {
                            status.set(error.to_string());
                            return;
                        }
                        crate::io::download::download_with_completion(
                            "variant-guide-batch.json",
                            "application/json",
                            &value.bytes,
                            move |result| {
                                if let Err(error) = result {
                                    if status.try_get_untracked().is_some() {
                                        status.set(error);
                                    }
                                }
                            },
                        );
                    }
                    Err(error) => status.set(error),
                }
            }),
        ));
    };
    view! {
        <details class="variant-guide-batch">
            <summary>"Collection guide/PAM assessment"</summary>
            <p class="helper">"Use explicitly selected records and the mapped actual DNA above. Matches in another allele context are not automatically undesirable genomic off-targets. This does not verify a genome build, sample chromosome or whole-genome specificity."</p>
            <label>"Context policy"
                <select prop:value=move || if phased.get() { "phased" } else { "alleles" } on:change=move |event| {
                    phased.set(event_target_value(&event) == "phased");
                    roster.set(String::new());
                }>
                    <option value="alleles">"Independent explicit ALTs"</option>
                    <option value="phased">"One sample phase block"</option>
                </select>
            </label>
            <Show when=move || phased.get()>
                <label>"Sample column"
                    <select prop:value=move || sample.get() on:change=move |event| sample.set(event_target_value(&event))>
                        <option value="">"Choose sample…"</option>
                        {move || samples.get().into_iter().map(|name| view! { <option value=name.clone()>{name.clone()}</option> }).collect_view()}
                    </select>
                </label>
                <label>
                    <input type="checkbox" prop:checked=move || implicit.get() on:change=move |event| implicit.set(event_target_checked(&event))/>
                    "Allow the official implicit phase set for fully phased GT without PS, within this contig"
                </label>
                <p class="helper">"Default requires the same explicit PS. Missing/partial GT, mixed PS, unphased records and unequal ploidy cannot establish a combined haplotype."</p>
            </Show>
            <label>"Explicit record roster"
                <textarea maxlength="4096" prop:value=move || roster.get() placeholder="Independent ALTs: 0:1, 3:2. Phased block: 0, 3." on:input=move |event| roster.set(event_target_value(&event))/>
            </label>
            <button class="text-tool" disabled=move || busy.get() || selected.get().is_none_or(|(_, allele)| !phased.get() && allele.is_none()) on:click=add_selected>"Add selected record"</button>
            <label>"Global zero-based origin of the supplied forward DNA window"
                <input type="number" min="0" prop:value=move || origin.get() on:input=move |event| origin.set(event_target_value(&event))/>
            </label>
            <label>"Guide profile"
                <select prop:value=move || nuclease.get() on:change=move |event| nuclease.set(event_target_value(&event))>
                    <option value="cas9">"SpCas9 NGG"</option>
                    <option value="cas12a">"Cas12a TTTV"</option>
                </select>
            </label>
            <label>"Screening mismatches"
                <input type="number" min="0" max="6" prop:value=move || mismatches.get() on:input=move |event| mismatches.set(event_target_value(&event))/>
            </label>
            <button class="button secondary" disabled=move || busy.get() || source_hash.get().is_none() || source_guard.get().is_none() on:click=assess>"Assess selected collection contexts"</button>
            <p role="status">{move || status.get()}</p>
            {move || report.get().map(|value| {
                let start = page.get().min(value.contexts.len());
                let rows = value.contexts.iter().skip(start).take(8).cloned().collect::<Vec<_>>();
                view! {
                    <p>{format!("{} requested groups; {} admitted/diagnostic occurrences; {} retained; {} unsupported; {} limited; {} omitted. Complete: {}.", value.requested_contexts, value.expected_context_occurrences, value.emitted_contexts, value.unsupported_contexts, value.limited_contexts, value.omitted_context_occurrences, value.complete)}</p>
                    <p>{format!("{} actual comparisons; {} comparison allowance reserved after errors; {} screening source bases admitted.", value.work.actual_comparisons, value.work.error_reserved_comparisons, value.work.screening_reference_bases)}</p>
                    <details><summary>"Assessment scope and limitations"</summary>
                        {value.notices.iter().map(|notice| view! { <p class="helper">{notice.clone()}</p> }).collect_view()}
                    </details>
                    {value.limits.iter().map(|limit| view! { <p class="helper">{limit.clone()}</p> }).collect_view()}
                    {rows.into_iter().map(|row| {
                        let guides = row.guides.as_ref().map(|g| g.candidates.iter().take(8).cloned().collect::<Vec<_>>()).unwrap_or_default();
                        view! {
                            <article>
                                <h4>{row.id.clone()}</h4>
                                <p>{format!("{:?}; declared phase {:?}; original interval {:?}..{:?}", row.state, row.phase, row.reference_start, row.reference_end)}</p>
                                <p>{format!("{} context bases; {} guides retained. Guide table previews at most 8; full coordinates and screening evidence are retained in the download.", row.sequence.len(), row.guides.as_ref().map_or(0, |g| g.candidates.len()))}</p>
                                <table><thead><tr>
                                    <th>"Guide"</th><th>"PAM"</th><th>"Orientation"</th><th>"Context coordinates"</th><th>"Evidence"</th>
                                </tr></thead><tbody>{guides.into_iter().map(|guide| {
                                    view! { <tr>
                                        <td><code>{guide.guide_sequence}</code></td>
                                        <td>{guide.pam_sequence}</td>
                                        <td>{if guide.reverse { "Reverse" } else { "Forward" }}</td>
                                        <td>{format!("Guide {:?}; PAM {:?}", guide.guide_positions, guide.pam_positions)}</td>
                                        <td>{format!("PAM certain {}; concrete {}; filters {}", guide.pam_certain, guide.concrete, guide.passes_filters)}</td>
                                    </tr> }
                                }).collect_view()}</tbody></table>
                                <details><summary>"Original and replacement coordinate map"</summary><pre>{format!("{:#?}\nReplaced reference spans: {:#?}", row.segments, row.replaced_reference)}</pre></details>
                            </article>
                        }
                    }).collect_view()}
                    <p>{format!("{} native screening reports. Separate domains label selected allele contexts and supplied reference records; full hit/PAM/bulge evidence is retained in the export.", value.screenings.len())}</p>
                    <p class="helper">"Screening preview: at most 16 reports and 4 hits each. Coordinates belong to the named supplied record or constructed context, not inferred genomic loci."</p>
                    {value.screenings.iter().take(16).map(|screening| {
                        let hits = screening.report.hits.iter().take(4).map(|hit| {
                            let role = screening.report.references.get(hit.reference_index).map_or("Unavailable role", |r| r.id.as_str());
                            view! { <li>{format!("{}: guide {:?}; PAM {:?}; mismatches {}..{}; PAM certain {}; alignment evidence complete {}", role, hit.guide_positions, hit.pam_positions, hit.min_mismatches, hit.max_mismatches, hit.pam_certain, hit.alignment.complete)}</li> }
                        }).collect_view();
                        view! { <details><summary>{format!("{:?}: {} / {} · {} hits · complete {}", screening.domain, screening.context_id, screening.guide_id, screening.report.hits.len(), screening.report.complete)}</summary><ul>{hits}</ul></details> }
                    }).collect_view()}
                    <button class="text-tool" disabled=start==0 on:click=move |_| page.set(start.saturating_sub(8))>"Previous contexts"</button>
                    <button class="text-tool" disabled=start+8>=value.contexts.len() on:click=move |_| page.set(start+8)>"Next contexts"</button>
                    <button class="text-tool" disabled=move || busy.get() on:click=download>"Download full assessment JSON"</button>
                }
            })}
        </details>
    }
}

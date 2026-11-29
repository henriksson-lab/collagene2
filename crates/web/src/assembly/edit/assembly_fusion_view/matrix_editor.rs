//! Author supplied directed counts without editing the native JSON encoding.
use collagene_core::cloning::ligation::fidelity;
use leptos::prelude::*;
use std::sync::Arc;

#[derive(Clone, Default)]
struct Draft {
    length: String,
    ligase: String,
    buffer: String,
    temperature: String,
    incubation: String,
    enzymes: String,
    substrate: String,
    source: String,
    citation: String,
    license: String,
    attribution: String,
    normalization: String,
    counts: String,
}
impl Draft {
    fn from_dataset(data: &fidelity::Dataset) -> Self {
        Self {
            length: data.overhang_length.to_string(),
            ligase: data.conditions.ligase.clone(),
            buffer: data.conditions.buffer.clone(),
            temperature: data.conditions.temperature_protocol.clone(),
            incubation: data.conditions.incubation.clone(),
            enzymes: data.conditions.restriction_enzymes.join("\n"),
            substrate: data.conditions.substrate_context.clone(),
            source: data.provenance.source_url.clone(),
            citation: data.provenance.citation.clone(),
            license: data.provenance.license.clone(),
            attribution: data.provenance.attribution.clone(),
            normalization: data.provenance.normalization.clone(),
            counts: data
                .cells
                .iter()
                .map(|cell| format!("{}\t{}\t{}", cell.end_5to3, cell.partner_5to3, cell.count))
                .collect::<Vec<_>>()
                .join("\n"),
        }
    }
    fn build(&self) -> Result<Arc<fidelity::Dataset>, String> {
        if self.counts.len() > fidelity::MAX_BYTES {
            return Err("Count text exceeds 16 MiB.".into());
        }
        let mut cells = Vec::new();
        for (index, line) in self.counts.lines().enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            if cells.len() == fidelity::MAX_CELLS {
                return Err("Too many directed count rows.".into());
            }
            let mut fields = line.split('\t');
            let end = fields.next().unwrap_or_default().trim();
            let partner = fields.next().unwrap_or_default().trim();
            let count = fields.next().unwrap_or_default().trim();
            if fields.next().is_some()
                || end.is_empty()
                || end.len() > 4
                || partner.is_empty()
                || partner.len() > 4
                || count.is_empty()
                || !count.bytes().all(|byte| byte.is_ascii_digit())
            {
                return Err(format!(
                    "Row {} needs an end, partner and nonnegative integer count separated by tabs.",
                    index + 1
                ));
            }
            let count = count.parse::<u64>().map_err(|_| {
                format!(
                    "Count in row {} exceeds the supported integer range.",
                    index + 1
                )
            })?;
            cells.push(fidelity::Cell {
                end_5to3: end.into(),
                partner_5to3: partner.into(),
                count,
            });
        }
        let mut dataset = fidelity::Dataset {
            schema_version: 1,
            overhang_length: self
                .length
                .parse()
                .map_err(|_| "Choose the overhang length.")?,
            content_revision: String::new(),
            conditions: fidelity::Conditions {
                ligase: self.ligase.clone(),
                buffer: self.buffer.clone(),
                temperature_protocol: self.temperature.clone(),
                incubation: self.incubation.clone(),
                restriction_enzymes: self
                    .enzymes
                    .lines()
                    .filter(|line| !line.trim().is_empty())
                    .map(|line| line.trim().to_owned())
                    .collect(),
                substrate_context: self.substrate.clone(),
            },
            provenance: fidelity::Provenance {
                source_url: self.source.clone(),
                citation: self.citation.clone(),
                license: self.license.clone(),
                attribution: self.attribution.clone(),
                source_blake3: blake3::hash(self.counts.as_bytes()).to_hex().to_string(),
                normalization: self.normalization.clone(),
            },
            cells,
        };
        dataset.content_revision =
            fidelity::content_revision(&dataset).map_err(|error| error.to_string())?;
        dataset.validate().map_err(|error| error.to_string())?;
        Ok(Arc::new(dataset))
    }
}

#[component]
pub(super) fn MatrixEditor(
    seed: RwSignal<Option<Arc<fidelity::Dataset>>>,
    on_review: Callback<Arc<fidelity::Dataset>>,
    guard: Callback<(), Result<(), String>>,
) -> impl IntoView {
    let draft = RwSignal::new(Draft::default());
    let status = RwSignal::new(String::new());
    let loaded = RwSignal::new(None::<String>);
    Effect::new(move |_| {
        if let Some(data) = seed.get() {
            if loaded.with_untracked(|revision| revision.as_ref() != Some(&data.content_revision)) {
                draft.set(Draft::from_dataset(&data));
                loaded.set(Some(data.content_revision.clone()));
                status.set("Loaded accepted counts for editing. Review changes before replacing the matrix.".into());
            }
        }
    });
    let fields: [(&str, usize, fn(&Draft) -> &String, fn(&mut Draft, String)); 11] = [
        (
            "Ligase",
            256,
            |draft| &draft.ligase,
            |draft, value| draft.ligase = value,
        ),
        (
            "Buffer",
            1024,
            |draft| &draft.buffer,
            |draft, value| draft.buffer = value,
        ),
        (
            "Temperature protocol",
            2048,
            |draft| &draft.temperature,
            |draft, value| draft.temperature = value,
        ),
        (
            "Incubation",
            1024,
            |draft| &draft.incubation,
            |draft, value| draft.incubation = value,
        ),
        (
            "Substrate context",
            2048,
            |draft| &draft.substrate,
            |draft, value| draft.substrate = value,
        ),
        (
            "Source URL",
            2048,
            |draft| &draft.source,
            |draft, value| draft.source = value,
        ),
        (
            "Citation",
            2048,
            |draft| &draft.citation,
            |draft, value| draft.citation = value,
        ),
        (
            "License",
            512,
            |draft| &draft.license,
            |draft, value| draft.license = value,
        ),
        (
            "Attribution",
            2048,
            |draft| &draft.attribution,
            |draft, value| draft.attribution = value,
        ),
        (
            "Count normalization",
            2048,
            |draft| &draft.normalization,
            |draft, value| draft.normalization = value,
        ),
        (
            "Restriction enzymes (one per line; blank means none)",
            2063,
            |draft| &draft.enzymes,
            |draft, value| draft.enzymes = value,
        ),
    ];
    view! {
        <details>
            <summary>"Enter or edit count data"</summary>
            <p class="helper">"Declare the assay conditions and attribution. Leave no required field unknown. Editing creates a new table; its source pin identifies the exact count text entered here."</p>
            <button class="text-tool" on:click=move |_| {
                draft.set(Draft::default());
                status.set("New matrix. Enter counts and their provenance.".into());
            }>"Start a new matrix"</button>
            <label>"Overhang length"
                <select prop:value=move || draft.with(|draft| draft.length.clone()) on:change=move |event| draft.update(|draft| draft.length = event_target_value(&event))>
                    <option value="">"Choose…"</option><option value="3">"3 bases"</option><option value="4">"4 bases"</option>
                </select>
            </label>
            {fields.into_iter().map(|(label, maximum, read, write)| view! {
                <label>{label}
                    <textarea maxlength=maximum.to_string() prop:value=move || draft.with(|draft| read(draft).clone()) on:input=move |event| {
                        let input = event_target::<web_sys::HtmlTextAreaElement>(&event);
                        let value = input.value();
                        if value.len() > maximum {
                            input.set_value(&draft.with_untracked(|draft| read(draft).clone()));
                            status.set(format!("{label} exceeds its size limit."));
                        } else {
                            draft.update(|draft| write(draft, value));
                        }
                    }/>
                </label>
            }).collect_view()}
            <label>"Directed counts (tab-separated)"
                <textarea maxlength=fidelity::MAX_BYTES.to_string() rows="8" placeholder="End<TAB>Partner<TAB>Count" prop:value=move || draft.with(|draft| draft.counts.clone()) on:input=move |event| {
                    let input = event_target::<web_sys::HtmlTextAreaElement>(&event);
                    let value = input.value();
                    if value.len() > fidelity::MAX_BYTES {
                        input.set_value(&draft.with_untracked(|draft| draft.counts.clone()));
                        status.set("Count text exceeds 16 MiB.".into());
                    } else {
                        draft.update(|draft| draft.counts = value);
                    }
                }/>
            </label>
            <p class="helper">"Paste three columns without a header: end (5′→3′), partner (5′→3′), integer count. Use uppercase A/C/G/T. Omitted pairs are unknown; enter 0 only for a measured zero. Duplicate directed pairs are rejected."</p>
            <button class="button secondary" on:click=move |_| {
                let result = guard.run(()).and_then(|()| draft.with_untracked(Draft::build));
                match result {
                    Ok(dataset) => on_review.run(dataset),
                    Err(error) => status.set(error),
                }
            }>"Review entered matrix"</button>
            <p role="status">{move || status.get()}</p>
        </details>
    }
}

//! Typed declarations of expected FASTA components.
use collagene_core::tracks::genome::{BuildInfo, ExpectedComponent};
use collagene_model::Topology;
use leptos::prelude::*;

const MAX_ROWS: usize = 10_000;
const PAGE_SIZE: usize = 10;

#[derive(Clone)]
struct Row {
    key: u64,
    name: String,
    source: String,
    accession: String,
    length: String,
    topology: Topology,
    checksum: String,
}
impl Row {
    fn new(key: u64) -> Self {
        Self {
            key,
            name: String::new(),
            source: String::new(),
            accession: String::new(),
            length: String::new(),
            topology: Topology::Linear,
            checksum: String::new(),
        }
    }

    fn component(&self) -> Result<ExpectedComponent, String> {
        let source = self.source.trim().to_owned();
        if source.is_empty() {
            return Err("Enter the FASTA identifier for each expected component.".into());
        }
        let length = self
            .length
            .trim()
            .parse::<u64>()
            .ok()
            .filter(|length| *length > 0)
            .ok_or_else(|| format!("Enter a positive whole-number length for {source}."))?;
        let optional = |value: String| {
            let value = value.trim().to_owned();
            (!value.is_empty()).then_some(value)
        };
        Ok(ExpectedComponent {
            id: optional(self.name.clone()).unwrap_or_else(|| source.clone()),
            source_id: source,
            accession: optional(self.accession.clone()),
            length,
            topology: self.topology,
            sequence_hash: optional(self.checksum.clone()),
        })
    }
}

#[derive(Clone, Copy)]
pub(crate) struct ComponentsForm {
    rows: RwSignal<Vec<Row>>,
    next_key: RwSignal<u64>,
    page: RwSignal<usize>,
}
impl ComponentsForm {
    pub(crate) fn new() -> Self {
        Self {
            rows: RwSignal::new(Vec::new()),
            next_key: RwSignal::new(0),
            page: RwSignal::new(0),
        }
    }

    pub(crate) fn components(self) -> Result<Vec<ExpectedComponent>, String> {
        let expected_components = self.rows.with_untracked(|rows| {
            rows.iter()
                .map(|row| row.component())
                .collect::<Result<Vec<_>, _>>()
        })?;
        let build = BuildInfo {
            expected_components,
            ..BuildInfo::default()
        };
        build.validate().map_err(|_| "Check component identifiers, lengths and optional checksums. Identifiers must be unique and contain no spaces.".to_owned())?;
        Ok(build.expected_components)
    }

    fn text(self, key: u64, field: Field) -> String {
        self.rows.with(|rows| {
            rows.iter()
                .find(|row| row.key == key)
                .map(|row| {
                    match field {
                        Field::Name => &row.name,
                        Field::Source => &row.source,
                        Field::Accession => &row.accession,
                        Field::Length => &row.length,
                        Field::Checksum => &row.checksum,
                    }
                    .clone()
                })
                .unwrap_or_default()
        })
    }

    fn set_text(self, key: u64, field: Field, value: String) {
        self.rows.update(|rows| {
            if let Some(row) = rows.iter_mut().find(|row| row.key == key) {
                *match field {
                    Field::Name => &mut row.name,
                    Field::Source => &mut row.source,
                    Field::Accession => &mut row.accession,
                    Field::Length => &mut row.length,
                    Field::Checksum => &mut row.checksum,
                } = value;
            }
        });
    }

    fn topology(self, key: u64) -> Topology {
        self.rows.with(|rows| {
            rows.iter()
                .find(|row| row.key == key)
                .map(|row| row.topology)
                .unwrap_or(Topology::Linear)
        })
    }

    fn set_topology(self, key: u64, topology: Topology) {
        self.rows.update(|rows| {
            if let Some(row) = rows.iter_mut().find(|row| row.key == key) {
                row.topology = topology;
            }
        });
    }

    fn add(self) {
        if self.rows.with_untracked(Vec::len) >= MAX_ROWS {
            return;
        }
        let Some(next) = self.next_key.get_untracked().checked_add(1) else {
            return;
        };
        self.next_key.set(next);
        self.rows.update(|rows| rows.push(Row::new(next)));
        self.page.set(
            self.rows
                .with_untracked(|rows| rows.len().saturating_sub(1) / PAGE_SIZE),
        );
    }

    fn remove(self, key: u64) {
        self.rows.update(|rows| rows.retain(|row| row.key != key));
        let last = self
            .rows
            .with_untracked(|rows| rows.len().saturating_sub(1) / PAGE_SIZE);
        self.page.update(|page| *page = (*page).min(last));
    }
}

#[component]
pub(crate) fn ExpectedComponentsEditor(form: ComponentsForm) -> impl IntoView {
    view! {
        <section class="genome-expected-components" aria-label="Expected reference components">
            <p class="helper">"Optional: list the chromosomes or contigs expected in this FASTA import. Otherwise, search coverage is limited to the imported collection."</p>
            <For
                each=move || form.rows.with(|rows| rows.iter().skip(form.page.get() * PAGE_SIZE).take(PAGE_SIZE).cloned().collect::<Vec<_>>())
                key=|row| row.key
                children=move |row| view! { <ComponentRow form row_key=row.key/> }
            />
            <button class="button secondary" disabled=move || { form.rows.with(Vec::len) >= MAX_ROWS } on:click=move |_| form.add()>"Add expected component"</button>
            <Show when=move || { form.rows.with(Vec::len) > PAGE_SIZE }>
                <div class="genome-actions">
                    <button class="text-tool" disabled=move || form.page.get() == 0 on:click=move |_| form.page.update(|page| *page = page.saturating_sub(1))>"Previous components"</button>
                    <span>{move || format!("{}–{} of {}", form.page.get() * PAGE_SIZE + 1, ((form.page.get() + 1) * PAGE_SIZE).min(form.rows.with(Vec::len)), form.rows.with(Vec::len))}</span>
                    <button class="text-tool" disabled=move || { (form.page.get() + 1) * PAGE_SIZE >= form.rows.with(Vec::len) } on:click=move |_| form.page.update(|page| *page += 1)>"Next components"</button>
                </div>
            </Show>
        </section>
    }
}

#[derive(Clone, Copy)]
enum Field {
    Name,
    Source,
    Accession,
    Length,
    Checksum,
}

#[component]
fn ComponentRow(form: ComponentsForm, row_key: u64) -> impl IntoView {
    view! {

        <fieldset class="genome-expected-component">
            <legend>"Expected component"</legend>
            <label>"FASTA identifier"
                <input maxlength="256" prop:value=move || form.text(row_key, Field::Source) on:input=move |event| form.set_text(row_key, Field::Source, event_target_value(&event))/>
            </label>
            <div class="genome-fields">
                <label>"Expected length (bases)"
                    <input type="number" min="1" step="1" prop:value=move || form.text(row_key, Field::Length) on:input=move |event| form.set_text(row_key, Field::Length, event_target_value(&event))/>
                </label>
                <label>"Topology"
                    <select prop:value=move || if form.topology(row_key) == Topology::Circular { "circular" } else { "linear" }
                        on:change=move |event| form.set_topology(row_key, if event_target_value(&event) == "circular" { Topology::Circular } else { Topology::Linear })>
                        <option value="linear">"Linear"</option><option value="circular">"Circular"</option>
                    </select>
                </label>
            </div>
            <details><summary>"Optional identifiers and checksum"</summary>
                <label>"Component identifier"
                    <input maxlength="256" placeholder="Same as FASTA identifier" prop:value=move || form.text(row_key, Field::Name) on:input=move |event| form.set_text(row_key, Field::Name, event_target_value(&event))/>
                </label>
                <label>"Accession"
                    <input maxlength="256" prop:value=move || form.text(row_key, Field::Accession) on:input=move |event| form.set_text(row_key, Field::Accession, event_target_value(&event))/>
                </label>
                <label>"Expected BLAKE3 sequence checksum"
                    <input maxlength="64" prop:value=move || form.text(row_key, Field::Checksum) on:input=move |event| form.set_text(row_key, Field::Checksum, event_target_value(&event))/>
                </label>
            </details>
            <button class="text-tool" on:click=move |_| form.remove(row_key)>"Remove component"</button>
        </fieldset>
    }
}

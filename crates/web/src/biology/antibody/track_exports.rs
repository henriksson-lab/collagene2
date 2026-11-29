//! Shared export controls for an exact-source protein or alignment-row report.
use collagene_core::protein::antibody_export::{Exported, Format, Request, Scope};
use leptos::prelude::*;

#[component]
pub(crate) fn TrackExports(
    candidate: RwSignal<usize>,
    status: RwSignal<String>,
    #[prop(into)] disabled: Signal<bool>,
    prepare: Callback<Request, Result<Exported, String>>,
    #[prop(default = false)] multiple: bool,
    #[prop(optional)] linked: Option<
        Callback<
            (usize, Scope),
            Result<
                (
                    collagene_core::documents::workspace::Workspace,
                    collagene_core::sequence::translation_reference::linked::Request,
                ),
                String,
            >,
        >,
    >,
    #[prop(optional)] on_linked_source: Option<
        Callback<
            (
                collagene_core::material::lineage::EventBinding,
                Option<Vec<(usize, usize)>>,
            ),
            Result<(), String>,
        >,
    >,
    #[prop(optional)] epoch: Option<RwSignal<u64>>,
) -> impl IntoView {
    let scope = RwSignal::new(Scope::SupportedInterval);
    let format = RwSignal::new(Format::ResiduesTsv);
    let download = move |_| {
        if disabled.get_untracked() {
            return;
        }
        let request = Request {
            candidate_index: candidate.get_untracked(),
            scope: scope.get_untracked(),
            format: format.get_untracked(),
        };
        match prepare.run(request) {
            Ok(exported) => crate::io::download::download_with_completion(
                exported.filename,
                exported.mime,
                &exported.bytes,
                move |result| {
                    if status.try_get_untracked().is_some() {
                        match result {
                            Ok(()) => status.set("Antibody track export prepared.".into()),
                            Err(error) => status.set(error),
                        }
                    }
                },
            ),
            Err(error) => status.set(error),
        }
    };
    view! {
        <details>
            <summary>{if multiple { "Export visible row tracks" } else { "Export selected candidate" }}</summary>
            <label>
                "Region"
                <select
                    prop:value=move || format!("{:?}", scope.get())
                    on:change=move |event| {
                        let value = match event_target_value(&event).as_str() {
                            "SupportedInterval" => Scope::SupportedInterval,
                            "Cdr1" => Scope::Cdr1,
                            "Cdr2" => Scope::Cdr2,
                            "Cdr3" => Scope::Cdr3,
                            _ => { status.set("Choose a supported region.".into()); return; }
                        };
                        scope.set(value);
                    }
                >
                    <option value="SupportedInterval">"Supported interval"</option>
                    <option value="Cdr1">"CDR1"</option>
                    <option value="Cdr2">"CDR2"</option>
                    <option value="Cdr3">"CDR3"</option>
                </select>
            </label>
            <label>
                "Format"
                <select
                    prop:value=move || format!("{:?}", format.get())
                    on:change=move |event| {
                        let value = match event_target_value(&event).as_str() {
                            "ResiduesTsv" => Format::ResiduesTsv,
                            "RegionFasta" => Format::RegionFasta,
                            "Html" => Format::Html,
                            _ => { status.set("Choose a supported export format.".into()); return; }
                        };
                        format.set(value);
                    }
                >
                    <option value="ResiduesTsv">"Numbered residues (TSV)"</option>
                    <option value="RegionFasta">"Region sequence (FASTA)"</option>
                    <option value="Html">"Colored tracks (HTML)"</option>
                </select>
            </label>
            <p class="helper">
                "Uses the selected numbering and region definition. Unresolved CDR boundaries cannot be exported as a complete region. Alignment exports retain actual column coordinates; FASTA contains ungapped protein calls."
            </p>
            <button class="button secondary full" disabled=move || disabled.get() on:click=download>
                {if multiple { "Download visible row regions or tracks" } else { "Download selected region or track" }}
            </button>
            {linked.zip(epoch).map(|(prepare, epoch)| view! {
                <super::linked_translation::LinkedTranslation candidate scope disabled prepare epoch on_source=on_linked_source />
            })}
        </details>
    }
}

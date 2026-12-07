//! Explicit source/alphabet review for formats which cannot safely be guessed.
use collagene_core::formats::sequence::{
    ImportReport,
    file_service::{ImportOutcome, ImportProfile, ImportReview},
};
use collagene_model::Alphabet;
use leptos::prelude::*;
use std::sync::Arc;
use wasm_bindgen_futures::spawn_local;
#[component]
pub fn SequenceCompatImport(
    source: Arc<Vec<u8>>,
    imports: crate::io::imports::owner::ImportOwner,
    name: String,
    profile: ImportReview,
    guard: Callback<(), Result<(), String>>,
    on_import: Callback<ImportReport, Result<(), String>>,
) -> impl IntoView {
    let alphabet = RwSignal::new(
        match profile {
            ImportReview::Fasta(None) => "headers",
            ImportReview::Fasta(Some(Alphabet::Rna)) => "rna",
            ImportReview::Fasta(Some(Alphabet::Protein)) => "protein",
            _ => "dna",
        }
        .to_string(),
    );
    let lower = RwSignal::new(false);
    let prepared = RwSignal::new(None::<Arc<ImportReport>>);
    let generation = RwSignal::new(0u64);
    let busy = RwSignal::new(false);
    let error = RwSignal::new(String::new());
    let source = StoredValue::new(source);
    let filename = StoredValue::new(name.clone());
    let pending = Arc::new(std::sync::Mutex::new(
        None::<Arc<std::sync::atomic::AtomicBool>>,
    ));
    let cleanup = pending.clone();
    let pending = StoredValue::new(pending);
    on_cleanup(move || {
        if let Some(run) = cleanup.lock().expect("import cancellation owner").take() {
            run.store(false, std::sync::atomic::Ordering::Relaxed);
        }
    });
    let prepare = move |_| {
        if busy.get_untracked() {
            return;
        }
        prepared.set(None);
        error.set(String::new());
        if let Err(e) = guard.run(()) {
            error.set(e);
            return;
        }
        generation.update(|n| *n = n.wrapping_add(1));
        let ticket = generation.get_untracked();
        let native_profile = match profile {
            ImportReview::Sbol => {
                error.set("Open the SBOL graph review.".into());
                return;
            }

            ImportReview::Gcg => ImportProfile::Gcg {
                alphabet: match alphabet.get_untracked().as_str() {
                    "rna" => Alphabet::Rna,
                    "protein" => Alphabet::Protein,
                    _ => Alphabet::Dna,
                },
            },
            ImportReview::Fasta(_) => ImportProfile::Fasta {
                alphabet: match alphabet.get_untracked().as_str() {
                    "headers" => None,
                    "rna" => Some(Alphabet::Rna),
                    "protein" => Some(Alphabet::Protein),
                    _ => Some(Alphabet::Dna),
                },
            },
            ImportReview::CollageneXml => ImportProfile::CollageneXml {
                allow_lower_only: lower.get_untracked(),
            },
        };
        let task = match imports.start() {
            Ok(task) => task,
            Err(message) => {
                error.set(message);
                return;
            }
        };
        pending.with_value(|pending| {
            if let Some(previous) = pending
                .lock()
                .expect("import cancellation owner")
                .replace(task.cancellation())
            {
                previous.store(false, std::sync::atomic::Ordering::Relaxed);
            }
        });
        let bytes = source.get_value();
        let name = filename.get_value();
        busy.set(true);
        spawn_local(async move {
            if !task.current() {
                return;
            }
            let result = crate::io::native_files::import(
                (*bytes).clone(),
                name,
                native_profile,
                task.cancellation(),
            )
            .await;
            if !task.current() || generation.try_get_untracked() != Some(ticket) {
                return;
            }
            busy.set(false);
            if let Err(e) = guard.run(()) {
                error.set(e);
                return;
            }
            match result {
                Ok(ImportOutcome::Imported(report)) => prepared.set(Some(Arc::new(report))),
                Ok(ImportOutcome::Review(_)) => {
                    error.set("Choose the sequence import options.".into())
                }
                Err(e) => error.set(e),
            }
        });
    };
    let invalidate = move || {
        pending.with_value(|pending| {
            if let Some(run) = pending.lock().expect("import cancellation owner").take() {
                run.store(false, std::sync::atomic::Ordering::Relaxed);
            }
        });
        prepared.set(None);
        generation.update(|value| *value = value.wrapping_add(1));
        busy.set(false);
    };
    let commit = move |_| {
        if let Err(e) = guard.run(()) {
            error.set(e);
            return;
        }
        if let Some(report) = prepared.get_untracked() {
            if let Err(e) = on_import.run((*report).clone()) {
                error.set(e);
            }
        }
    };
    view! {<div class="sequence-compat-import"><p>{format!("Source: {name}")}</p>
    <Show when=move||matches!(profile,ImportReview::Gcg|ImportReview::Fasta(_))><label>"Sequence alphabet"<select prop:value=move||alphabet.get() on:change=move|e|{alphabet.set(event_target_value(&e));invalidate();}><Show when=move||matches!(profile,ImportReview::Fasta(_))><option value="headers">"Record declarations (unmarked records: DNA)"</option></Show><option value="dna">"DNA"</option><option value="rna">"RNA"</option><option value="protein">"Protein"</option></select></label><p class="helper">{if profile==ImportReview::Gcg{"GCG nucleotide records do not distinguish DNA from RNA. Choose the alphabet explicitly; the declared type, length and checksum will be checked."}else{"Choose the FASTA alphabet. Record declarations retain explicit per-record alphabets and use DNA for unmarked records. A forced alphabet must agree with every declared record; sequence letters and filename extensions cannot prove an alphabet. Review the record summary before importing."}}</p></Show>
    <Show when=move||profile==ImportReview::CollageneXml><p class="helper">"This project contains a record with only a lower strand. Importing its literal 5′→3′ sequence requires review. Original aligned rows and source bytes remain retained; this migration does not reconstruct cloning chemistry."</p><label><input type="checkbox" prop:checked=move||lower.get() on:change=move|e|{lower.set(event_target_checked(&e));invalidate();}/>"Allow lower-only sequence references; retain uncertain annotations for review"</label></Show>
    <button class="button secondary" disabled=move||busy.get() on:click=prepare>{move||if busy.get(){"Preparing…"}else{"Review import"}}</button>
    <p role="alert">{move||error.get()}</p>
    {move||prepared.get().map(|report|{let count=report.molecules.len();let warnings=report.warnings.clone();let records=report.molecules.iter().take(20).map(|m|format!("{} · {} · {} symbols",m.name,match m.sequence.alphabet(){Alphabet::Dna=>"DNA",Alphabet::Rna=>"RNA",Alphabet::Protein=>"Protein"},m.sequence.len())).collect::<Vec<_>>();view!{<div><p>{format!("{count} sequence record(s) ready. No records have been added yet.")}</p><ul>{records.into_iter().map(|record|view!{<li>{record}</li>}).collect_view()}</ul><Show when={move||count>20}><p class="helper">"Showing the first 20 records; the complete validated collection will be imported."</p></Show><ul>{warnings.into_iter().map(|w|view!{<li>{w}</li>}).collect_view()}</ul><button class="button" on:click=commit>"Import reviewed records"</button></div>}})}
    </div>}
}

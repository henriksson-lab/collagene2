//! URL import always uses the authenticated application server or native host.
mod benchling;
use collagene_core::formats::sequence::ImportReport;
use collagene_sources::{Config, Source, parse_source};
use leptos::prelude::*;
use std::{cell::Cell, rc::Rc};
use wasm_bindgen_futures::spawn_local;

fn provider_description(input: &str) -> String {
    match parse_source(input) {
        Ok(Source::Ncbi { accession }) => format!("NCBI · {accession}"),
        Ok(Source::Ena { accession }) => format!("ENA · {accession}"),
        Ok(Source::Ddbj { accession }) => format!("DDBJ · {accession}"),
        Ok(Source::Addgene { plasmid_id }) => format!("Addgene · plasmid {plasmid_id}"),
        Ok(Source::Direct { .. }) => "Direct file URLs are not supported. Use an NCBI, ENA, DDBJ or Addgene link, or import a file.".into(),
        Err(_) => "Use ena: or ddbj: to choose those providers. Bare nucleotide accessions use NCBI; bare plasmid numbers use Addgene.".into(),
    }
}

#[component]
pub fn SourceImport(on_import: Callback<ImportReport, Result<(), String>>) -> impl IntoView {
    use collagene_source_gateway::wire;
    let client = StoredValue::new_local(crate::io::source_gateway_client::Client::new());
    let input = RwSignal::new(String::new());
    let token = RwSignal::new(String::new());
    let catalog = RwSignal::new(None::<wire::Catalog>);
    let selected = RwSignal::new(String::new());
    let generation = RwSignal::new(0u64);
    let status = RwSignal::new(String::new());
    let busy = RwSignal::new(false);
    let alive = StoredValue::new_local(Rc::new(Cell::new(true)));
    let invalidate = Callback::new(move |()| {
        generation.update(|n| *n = n.wrapping_add(1));
        client.with_value(|c| {
            if let Ok(c) = c {
                c.reset();
            }
        });
        catalog.set(None);
        selected.set(String::new());
        busy.set(false);
        status.set(String::new());
    });
    on_cleanup(move || {
        alive.with_value(|a| a.set(false));
        client.with_value(|c| {
            if let Ok(c) = c {
                c.close();
            }
        });
    });
    let import = Callback::new(move |()| {
        if busy.get_untracked() {
            return;
        }
        let client = match client.get_value() {
            Ok(c) => c,
            Err(error) => {
                status.set(error);
                return;
            }
        };
        let source = match parse_source(&input.get_untracked()) {
            Ok(s) => s,
            Err(_) => {
                status.set("Enter an NCBI, ENA, DDBJ or Addgene identifier or link.".into());
                return;
            }
        };
        let operation = match source {
            Source::Addgene { plasmid_id: _ } => {
                let password = token.get_untracked();
                if password.is_empty() {
                    status.set("Enter an approved Addgene API token, or import a sequence file downloaded through your Addgene account.".into());
                    return;
                }
                if Config::default().with_addgene_api_token(&password).is_err() {
                    status.set("Enter a valid Addgene API token.".into());
                    return;
                }
                let addgene_token = Some(password);
                if let Some(found) = catalog.get_untracked() {
                    let id = match selected.get_untracked().parse::<u64>() {
                        Ok(id) if found.choices.iter().any(|v| v.sequence_id == id) => id,
                        _ => {
                            status
                                .set("Choose the exact Addgene sequence record to import.".into());
                            return;
                        }
                    };
                    wire::Operation::Select {
                        handle: found.handle,
                        response_blake3: found.response_blake3,
                        sequence_id: id,
                        addgene_token,
                    }
                } else {
                    wire::Operation::Catalog {
                        source: input.get_untracked(),
                        addgene_token,
                    }
                }
            }
            Source::Direct { .. } => {
                status.set(
                    "Direct file URLs are not supported. Use an NCBI, ENA, DDBJ or Addgene link, or import a file.".into(),
                );
                return;
            }
            _ => wire::Operation::Import {
                source: input.get_untracked(),
                addgene_token: None,
            },
        };
        busy.set(true);
        status.set("Retrieving and validating source…".into());
        let expected_generation = generation.get_untracked();
        let alive = alive.get_value();
        spawn_local(async move {
            let result = client.request(operation).await;
            if !alive.get() || generation.get_untracked() != expected_generation {
                if let Ok(wire::Output::Catalog(found)) = result {
                    client.dispose_catalog(found.handle);
                }
                return;
            }
            busy.set(false);
            match result {
                Ok(wire::Output::Catalog(found)) => {
                    status.set(if found.choices.is_empty(){"No available sequence records were returned. Try an authorized downloaded sequence file.".into()}else{format!("Found {} records. Review their scope and explicitly choose one to import.",found.choices.len())});
                    catalog.set(Some(found));
                    selected.set(String::new());
                }
                Ok(wire::Output::Imported(report)) => {
                    // App's original epoch-capturing callback remains the final
                    // workspace commit guard. The host response grants no bypass.
                    client.reset();
                    catalog.set(None);
                    selected.set(String::new());
                    if let Err(error) = on_import.run(report) {
                        status.set(error);
                    }
                }
                Ok(_) => {
                    status.set("The download returned an unexpected response. Try again.".into())
                }
                Err(error) => status.set(error),
            }
        });
    });
    view! {
        <Show when=move || !crate::io::source_gateway_client::enabled()>
            <p role="status">"Online import requires a connected application server. Open the connected preview or use the desktop application."</p>
        </Show>
        <benchling::BenchlingImport on_import/>
        <p>"Import an annotated nucleotide record from NCBI, ENA or DDBJ, or choose an Addgene sequence. Original source records are retained."</p>
        <label>"Sequence URL or provider identifier"<input class="source-url-input" type="text" maxlength="8192" aria-label="Sequence source URL or accession" prop:value=move||input.get() on:input=move|e|{invalidate.run(());input.set(event_target_value(&e));} placeholder="ena:AB000263.1 or addgene:12345"/></label>
        <p class="helper source-provider-status">{move||provider_description(&input.get())}</p>
        <details><summary>"Examples"</summary>
            <p class="helper">"NCBI: L09137.2 · ENA: ena:AB000263.1 · DDBJ: ddbj:AB000263.1 · Addgene: addgene:12345. Links to individual records from these providers are also supported."</p>
            <p class="helper">"Include accession.version to request a particular version. Search results and partial-record links are not supported."</p>
        </details>
        <p class="helper">{if crate::platform::desktop_rpc::is_desktop(){"Downloads use the desktop application."}else{"Connect to your lab in the Lab library to download sequences."}}</p>
        <Show when=move||matches!(parse_source(&input.get()),Ok(Source::Addgene{..}))>
            <label>"Addgene API token"<input aria-label="Addgene API token" type="password" autocomplete="off" maxlength="4096" prop:value=move||token.get() on:input=move|e|{invalidate.run(());token.set(event_target_value(&e));}/></label>
            <p class="helper">"Requires approved Addgene sequence access. The token is used only for this download and is not saved."</p>
        </Show>
        {move||catalog.get().map(|found|view!{
            <div class="addgene-choices"><h3>{found.name}</h3>
                <label>"Sequence record"<select aria-label="Addgene sequence record" prop:value=move||selected.get() on:change=move|e|{
                    generation.update(|n|*n=n.wrapping_add(1));
                    client.with_value(|c|if let Ok(c)=c{c.cancel_active();});
                    busy.set(false);status.set(String::new());selected.set(event_target_value(&e));
                }><option value="">"Choose a sequence…"</option>
                    {found.choices.into_iter().map(|choice|view!{<option value=choice.sequence_id.to_string()>{format!("{} · {:?} · {:?} · {} bases · {}",choice.sequence_id,choice.origin,choice.completeness,choice.length.map(|n|n.to_string()).unwrap_or_else(||"unknown length".into()),choice.description)}</option>}).collect_view()}
                </select></label>
                <p class="helper">"Partial records are not complete plasmids. Provider categories and original source evidence are retained. The catalog expires; refresh if it is no longer available."</p>
            </div>
        })}
        <p class="helper">"Downloads are limited to 32 MiB. Changing the source cancels the current download."</p>
        <p class="source-import-status" role="status" aria-live="polite">{move||status.get()}</p>
        <button class="button secondary" disabled=move||!busy.get() on:click=move|_|{invalidate.run(());status.set("Source retrieval cancelled.".into());}>"Cancel retrieval"</button>
        <button class="button secondary" disabled=move||busy.get()||catalog.with(Option::is_none) on:click=move|_|{invalidate.run(());import.run(());}>"Refresh catalog"</button>
        <button class="button primary" disabled=move||busy.get() on:click=move|_|import.run(())>{move||if catalog.with(Option::is_some){"Import selected sequence"}else{"Import source"}}</button>
    }
}

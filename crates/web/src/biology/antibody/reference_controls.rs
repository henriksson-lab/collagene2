//! Explicit installed corpus and locus selection; taxonomy is documentary only.
use super::antibody_model;
use collagene_core::antibody_numbering::{references, v_mapping::ReferenceSelection};
use leptos::prelude::*;

#[component]
pub(super) fn ReferenceControls(
    references: RwSignal<ReferenceSelection>,
    status: RwSignal<String>,
) -> impl IntoView {
    let catalogue =
        StoredValue::new(references::descriptors::installed().map_err(|error| error.to_string()));
    let available_loci = Memo::new(move |_| {
        let pin = references.with(|r| r.corpus.clone());
        catalogue.with_value(|result| {
            result
                .as_ref()
                .ok()
                .and_then(|items| items.iter().find(|item| item.pin == pin))
                .map(|item| item.loci.clone())
                .unwrap_or_default()
        })
    });
    view! {
        <label>
            "Reference corpus"
            <select
                prop:value=move || references.with(|r| r.corpus.id.clone())
                on:change=move |event| {
                    match antibody_model::reference_choice(&event_target_value(&event)) {
                        Ok(selected) => references.set(selected),
                        Err(error) => status.set(error),
                    }
                }
            >
                <For
                    each=move || catalogue.get_value().unwrap_or_default()
                    key=|item| item.pin.id.clone()
                    children=|item| {
                        let loci = item.loci.iter()
                            .map(|locus| locus.source_locus())
                            .collect::<Vec<_>>()
                            .join(", ");
                        let label = format!(
                            "{} · {} · {}",
                            item.taxonomy.scientific_name, loci, item.pin.edition
                        );
                        view! {
                            <option value=item.pin.id title=item.cohort>{label}</option>
                        }
                    }
                />
            </select>
        </label>
        <fieldset>
            <legend>"Selected reference loci"</legend>
            <For
                each=move || available_loci.get()
                key=|locus| locus.source_locus().to_string()
                children=move |locus| {
                    let checked_locus = locus.clone();
                    let label = locus.source_locus();
                    view! {
                        <label class="check-row">
                            <input
                                type="checkbox"
                                prop:checked=move || references.with(|r| r.loci.contains(&checked_locus))
                                on:change=move |event| {
                                    let checked = event_target_checked(&event);
                                    references.update(|r| {
                                        r.loci.retain(|value| value != &locus);
                                        if checked {
                                            r.loci.push(locus.clone());
                                        }
                                    });
                                }
                            />
                            {label}
                        </label>
                    }
                }
            />
        </fieldset>
        <p class="helper">{move || antibody_model::reference_label(&references.get())}</p>
        <details>
            <summary>"Reference scope"</summary>
            <p class="helper">
                {move || catalogue.with_value(|result| {
                    result.as_ref().ok()
                        .and_then(|items| {
                            references.with(|r| items.iter().find(|item| item.pin == r.corpus))
                        })
                        .map(|item| format!(
                            "{} · {} V / {} J references · {}",
                            item.scope, item.v_records, item.j_records, item.license
                        ))
                        .unwrap_or_default()
                })}
            </p>
            <p class="helper">
                "Available rules depend on the exact corpus and locus. Mouse IG also admits finite Kabat/Chothia correspondence and North regions; TCR and other nonhuman corpora remain IMGT-only. Complete codons, source omissions and unresolved positions remain explicit. Changing a corpus does not convert numbering or region choices."
            </p>
        </details>
        <p class="helper" role="alert">
            {move || catalogue.with_value(|result| result.as_ref().err().cloned().unwrap_or_default())}
            {move || references.get().validate().err().map(|error| error.to_string()).unwrap_or_default()}
        </p>
    }
}

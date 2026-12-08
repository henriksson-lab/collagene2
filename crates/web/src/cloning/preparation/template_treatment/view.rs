use super::model::Draft;
use crate::{
    cloning::methods::checked_cloning::{AssumptionSignals, SourceAssumptions},
    history::run_origin_model::PinnedOrigin,
    restriction::reaction_conditions::ReactionConditionsPanel,
    sources::identity::SourceInfo,
};
use collagene_core::cloning::restriction::{
    catalog::{CatalogSelection, ProfileRef, browsing_catalog},
    conditions::ReactionConditions,
};
use leptos::prelude::*;
use std::sync::Arc;

#[component]
pub(crate) fn ParentalTemplateControls(
    draft: RwSignal<Draft>,
    source: Memo<Option<SourceInfo>>,
    origin: Memo<Option<PinnedOrigin>>,
    epoch: RwSignal<u64>,
) -> impl IntoView {
    let catalog = StoredValue::new(
        browsing_catalog()
            .map(Arc::new)
            .map_err(|error| error.to_string()),
    );
    let error = RwSignal::new(String::new());
    let saved = Memo::new(move |_| origin.get().is_some());
    let generation = AssumptionSignals::new();
    Effect::new(move |_| {
        let declared = draft.get().generation;
        if generation.current() != declared {
            generation.host.set(declared.host);
            generation.dam.set(declared.dam);
            generation.dcm.set(declared.dcm);
            generation.cpg.set(declared.cpg);
        }
    });
    Effect::new(move |_| {
        generation.track();
        let declared = generation.current();
        if draft.with_untracked(|draft| draft.generation != declared) {
            draft.update(|draft| draft.generation = declared);
        }
    });
    let selection = Memo::new(move |_| -> Result<CatalogSelection, String> {
        draft
            .get()
            .profile
            .map(|profile| profile.selection)
            .ok_or_else(|| "Choose a treatment profile first.".into())
    });
    let conditions = RwSignal::new(None::<ReactionConditions>);
    let condition_error = RwSignal::new(None::<String>);
    let condition_draft = Signal::derive(move || draft.get().conditions);
    let change_conditions = Callback::new(move |conditions| {
        draft.update(|draft| draft.conditions = conditions);
        Ok(())
    });
    view! {
        <details class="assembly-source-details">
            <summary>"Parental template treatment (optional)"</summary>
            <label>
                <input type="checkbox"
                    prop:checked=move || draft.get().enabled
                    on:change=move |event| draft.update(|draft| {
                        draft.enabled = event_target_checked(&event);
                    })/>
                "Declare parental-template treatment"
            </label>
            <Show when=move || draft.get().enabled>
                <label>"Treatment profile"
                    <select prop:value=move || {
                        if draft.get().profile.is_some() { "dpni" } else { "" }
                    } on:change=move |event| {
                        let result = if event_target_value(&event).is_empty() {
                            Ok(None)
                        } else {
                            ProfileRef::dpni_current().map(Some)
                        };
                        match result {
                            Ok(profile) => {
                                draft.update(|draft| draft.profile = profile);
                                error.set(String::new());
                            }
                            Err(problem) => error.set(problem.to_string()),
                        }
                    }>
                        <option value="">"Choose a profile…"</option>
                        <option value="dpni">"DpnI · NEB R0176 · methylated parental DNA"</option>
                    </select>
                </label>
                <p class="helper">"This records a treatment intention and checks the declared parent and PCR product separately. It does not establish removal, purity or experimental success."</p>
                <Show when=move || !saved.get()>
                    <SourceAssumptions side="Parental template" signals=generation/>
                </Show>
                <Show when=move || saved.get()>
                    <p class="helper">"The saved parent's chemical state is reconstructed from its exact origin; no new generation assumptions are applied."</p>
                </Show>
                <Show when=move || draft.get().profile.is_some()>
                    <ReactionConditionsPanel catalog selection source epoch origin
                        draft=condition_draft on_change=change_conditions
                        conditions error=condition_error/>
                </Show>
                <details><summary>"Treatment scope and source"</summary>
                    <p>"DpnI requires an admitted methylated substrate. Unknown or mixed states and incomplete site searches remain explicit. PCR synthesis does not prove that parental template is absent."</p>
                    <a href="https://www.neb.com/en-us/products/r0176-dpni"
                        target="_blank" rel="noopener noreferrer">"NEB DpnI documentation"</a>
                    <p>{move || draft.get().profile.map(|profile| {
                        format!("Exact catalogue profile: {:?}", profile)
                    }).unwrap_or_default()}</p>
                </details>
                <p role="status">{move || error.get()}</p>
            </Show>
        </details>
    }
}

/// Render the same native treatment evidence retained in the reviewed plan.
pub(crate) fn evidence(
    report: &collagene_core::verification::evidence::VerificationReport,
) -> impl IntoView + use<> {
    let rows = report
        .step_reports
        .iter()
        .filter_map(|step| {
            step.parental_template_review().map(|review| {
                let lines = review.protocol_lines().unwrap_or_else(|error| {
                    vec![format!("Treatment evidence unavailable: {error}")]
                });
                (step.step_index, lines)
            })
        })
        .collect::<Vec<_>>();
    (!rows.is_empty()).then(|| {
        view! {
            <details class="assembly-source-details">
                <summary>"Parental-template treatment evidence"</summary>
                {rows.into_iter().map(|(step, lines)| view! {
                    <section>
                        <strong>{format!("PCR step {}", step + 1)}</strong>
                        {lines.into_iter().map(|line| view! { <p>{line}</p> }).collect_view()}
                    </section>
                }).collect_view()}
            </details>
        }
    })
}

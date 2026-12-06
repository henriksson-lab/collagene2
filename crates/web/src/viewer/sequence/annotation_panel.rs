//! Current-document annotation inspection, visibility and editing controls.
use crate::{
    viewer::sequence::selection::ViewerSelection,
    workspace::{session::WorkspaceSession, shell_state::ShellState},
};
use collagene_core::{
    cloning::pcr::primer_mapping::ALIGNMENT_QUALIFIER,
    documents::reference_edit::Operation as ReferenceEdit, sequence::annotations::batch::Request,
};
use collagene_model::{Feature, Location};
use leptos::prelude::*;
use std::collections::BTreeSet;

#[component]
pub(crate) fn AnnotationPanel(
    session: WorkspaceSession,
    viewer: ViewerSelection,
    shell: ShellState,
    context: Memo<String>,
    hidden: Memo<BTreeSet<usize>>,
    inspected_feature: Memo<Option<Feature>>,
    on_visibility: Callback<(Vec<usize>, bool), Result<(), String>>,
    on_apply: Callback<Request, Result<(), String>>,
    feature_for_editor: RwSignal<Option<usize>>,
    feature_initial_location: RwSignal<Option<Location>>,
) -> impl IntoView {
    let WorkspaceSession {
        workspace_restoring,
        ..
    } = session;
    let ViewerSelection {
        molecule,
        selection,
        selected_feature,
        search_regions,
        ..
    } = viewer;
    let ShellState {
        panel,
        modal,
        message,
        ..
    } = shell;
    view! {
        <div class="inspector-content">
            <h2>
                "Annotations"
                <span class="count">
                    {move || molecule.with(|document| document.features.len())}
                </span>
            </h2>
            <p class="helper" aria-live="polite">
                {move || {
                    inspected_feature
                        .with(|feature| {
                            feature
                                .as_ref()
                                .map(|feature| {
                                    format!(
                                        "Selected annotation: {} · {}",
                                        feature.label(),
                                        feature.kind,
                                    )
                                })
                                .unwrap_or_else(|| {
                                    "No annotation selected. Choose one in the table, sequence or map."
                                        .into()
                                })
                        })
                }}
            </p>
            <crate::viewer::sequence::annotation_table::AnnotationTable
                molecule
                context=context
                locked=Memo::new(move |_| workspace_restoring.get())
                selected_feature
                hidden=hidden
                on_visibility=on_visibility
                on_apply=on_apply
                on_inspect=Callback::new(move |index: usize| {
                    molecule
                        .with_untracked(|molecule| {
                            if let Some(feature) = molecule.features.get(index) {
                                batch(|| {
                                    selected_feature.set(Some(index));
                                    selection
                                        .set(
                                            feature
                                                .location
                                                .spans()
                                                .first()
                                                .map(|(start, end, _)| (*start, *end)),
                                        );
                                    search_regions.set(None);
                                });
                            }
                        });
                })
                on_edit=Callback::new(move |index: Option<usize>| {
                    feature_for_editor.set(index);
                    feature_initial_location.set(None);
                    modal.set("feature");
                })
            />
            {move || {
                inspected_feature
                    .get()
                    .map(|feature| {
                        let location = collagene_model::annotations::insdc::location_text(
                                &feature.location,
                            )
                            .unwrap_or_else(|_| "unresolved".into());
                        let size = feature
                            .location
                            .spans()
                            .iter()
                            .try_fold(
                                0usize,
                                |total, (start, end, _)| total.checked_add(end - start),
                            )
                            .unwrap_or(usize::MAX);
                        let sequence_result = (size <= 10_000)
                            .then(|| feature.location.extract(&molecule.get().sequence));
                        let sequence_summary = match &sequence_result {
                            Some(Ok(sequence)) => {
                                format!("Biological sequence · {} symbols", sequence.len())
                            }
                            Some(Err(_)) => "Biological sequence · unavailable".into(),
                            None if size == usize::MAX => {
                                "Biological sequence · length unavailable".into()
                            }
                            None => {
                                format!("Biological sequence · {size} symbols · limited preview")
                            }
                        };
                        let exact = match sequence_result {
                            Some(Ok(sequence)) => sequence,
                            Some(Err(error)) => error.to_string(),
                            None => {
                                "Sequence exceeds this inspector's 10,000-symbol display limit; use a region/sequence export."
                                    .into()
                            }
                        };
                        let selected_label = format!(
                            "Selected annotation · {} · {}",
                            feature.label(),
                            feature.kind,
                        );
                        let qualifier_count = feature
                            .qualifiers
                            .iter()
                            .filter(|(key, _)| key != ALIGNMENT_QUALIFIER)
                            .count();
                        view! {
                            <details class="annotation-details" open>
                                <summary style="overflow-wrap:anywhere">{selected_label}</summary>
                                <p>{location}</p>
                                <button class="text-tool" on:click=move |_| panel.set("library")>
                                    "Use selected annotation in library"
                                </button>
                                <details class="annotation-sequence-section">
                                    <summary>{sequence_summary}</summary>
                                    <pre class="annotation-sequence">{exact}</pre>
                                </details>
                                <p class="helper">
                                    "Compound selections highlight every span. Choose contiguous bases to edit the underlying sequence."
                                </p>
                                <button
                                    class="button secondary"
                                    on:click=move |_| {
                                        feature_for_editor.set(selected_feature.get_untracked());
                                        modal.set("feature");
                                    }
                                >
                                    "Edit annotation"
                                </button>
                                <button
                                    class="text-tool"
                                    on:click=move |_| {
                                        if let Some(index) = selected_feature.get_untracked() {
                                            let current = molecule.get_untracked();
                                            if let Err(error) = session
                                                .commit_document(
                                                    &current.revision(),
                                                    vec![
                                                        ReferenceEdit::DeleteFeature {
                                                            index,
                                                        },
                                                    ],
                                                )
                                            {
                                                message.set(error);
                                            }
                                        }
                                    }
                                >
                                    "Delete annotation"
                                </button>
                                <details>
                                    <summary>
                                        {format!("Annotation qualifiers · {qualifier_count}")}
                                    </summary>
                                    {(qualifier_count > 200)
                                        .then(|| {
                                            view! {
                                                <p class="helper">"Showing the first 200 qualifiers."</p>
                                            }
                                        })}
                                    <dl>
                                        {feature
                                            .qualifiers
                                            .into_iter()
                                            .filter(|(key, _)| key != ALIGNMENT_QUALIFIER)
                                            .take(200)
                                            .map(|(key, value)| {
                                                view! {
                                                    <dt>{key}</dt>
                                                    <dd>{value.unwrap_or_else(|| "flag".into())}</dd>
                                                }
                                            })
                                            .collect_view()}
                                    </dl>
                                </details>
                            </details>
                        }
                    })
            }}
        </div>

    }
}

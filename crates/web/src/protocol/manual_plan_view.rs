//! Manual plan choices and candidate review belong to protocol editing.
use crate::{
    cloning::{
        methods::checked_cloning::AssumptionSignals,
        preparation::restriction_fields::RestrictionFields,
    },
    protocol::{controller::PlanState, step_description::describe_step},
    workspace::{session::WorkspaceSession, shell_state::ShellState},
};
use collagene_core::chemistry::methylation;
use collagene_model::{Alphabet, Molecule, Topology};
use leptos::prelude::*;
use web_sys::HtmlInputElement;

#[derive(Clone, Copy)]
pub(crate) struct ManualPlanOptions {
    pub(crate) first_input: RwSignal<usize>,
    pub(crate) second_input: RwSignal<usize>,
    pub(crate) overlap: RwSignal<String>,
    pub(crate) closure_overlap: RwSignal<String>,
    pub(crate) plan_method: RwSignal<&'static str>,
    pub(crate) first_enzymes: RwSignal<String>,
    pub(crate) second_enzymes: RwSignal<String>,
    pub(crate) first_fragment: RwSignal<String>,
    pub(crate) second_fragment: RwSignal<String>,
    pub(crate) first_treatment: RwSignal<String>,
    pub(crate) second_treatment: RwSignal<String>,
    pub(crate) first_reverse: RwSignal<bool>,
    pub(crate) second_reverse: RwSignal<bool>,
    pub(crate) restriction_policy: RwSignal<&'static str>,
    pub(crate) restriction_final: RwSignal<&'static str>,
    pub(crate) second_restriction: RwSignal<bool>,
    pub(crate) first_repair: RwSignal<String>,
    pub(crate) second_repair: RwSignal<String>,
    pub(crate) first_modifications: AssumptionSignals,
    pub(crate) second_modifications: AssumptionSignals,
    pub(crate) allow_nicked: RwSignal<bool>,
}
impl ManualPlanOptions {
    pub(crate) fn new() -> Self {
        Self {
            first_input: RwSignal::new(0usize),
            second_input: RwSignal::new(0usize),
            overlap: RwSignal::new("20".to_string()),
            closure_overlap: RwSignal::new("20".to_string()),
            plan_method: RwSignal::new("overlap"),
            first_enzymes: RwSignal::new("EcoRI".to_owned()),
            second_enzymes: RwSignal::new("EcoRI".to_owned()),
            first_fragment: RwSignal::new("1".to_owned()),
            second_fragment: RwSignal::new("1".to_owned()),
            first_treatment: RwSignal::new("none".to_owned()),
            second_treatment: RwSignal::new("none".to_owned()),
            first_reverse: RwSignal::new(false),
            second_reverse: RwSignal::new(false),
            restriction_policy: RwSignal::new("assumed"),
            restriction_final: RwSignal::new("ligate"),
            second_restriction: RwSignal::new(true),
            first_repair: RwSignal::new("none".to_owned()),
            second_repair: RwSignal::new("none".to_owned()),
            first_modifications: AssumptionSignals::new(),
            second_modifications: AssumptionSignals::new(),
            allow_nicked: RwSignal::new(false),
        }
    }
}
#[component]
pub(crate) fn ManualPlanPanel(
    session: WorkspaceSession,
    shell: ShellState,
    molecule: Memo<Molecule>,
    state: PlanState,
    options: ManualPlanOptions,
    on_verify: Callback<web_sys::MouseEvent>,
    on_reconstruct: Callback<web_sys::MouseEvent>,
    on_save: Callback<web_sys::MouseEvent>,
    children: ChildrenFn,
) -> impl IntoView {
    let WorkspaceSession {
        documents,
        workspace_epoch,
        workspace_restoring,
        ..
    } = session;
    let ShellState {
        modal, modal_error, ..
    } = shell;
    let PlanState {
        candidate,
        candidate_events,
        plan_report,
        last_plan,
        last_plan_target,
        plan_generation,
        ..
    } = state;
    let ManualPlanOptions {
        first_input,
        second_input,
        overlap,
        closure_overlap,
        plan_method,
        first_enzymes,
        second_enzymes,
        first_fragment,
        second_fragment,
        first_treatment,
        second_treatment,
        first_reverse,
        second_reverse,
        restriction_policy,
        restriction_final,
        second_restriction,
        first_repair,
        second_repair,
        first_modifications,
        second_modifications,
        allow_nicked,
    } = options;
    view! {
        <div class="inspector-content">
            <h2>"Cloning plan"</h2>
            <div class="plan-exchange">
                <button
                    class="button secondary full"
                    disabled=move || {
                        workspace_restoring.get()
                            || molecule.with(|m| m.sequence.alphabet() != Alphabet::Dna)
                    }
                    on:click=move |_| {
                        modal_error.set(String::new());
                        modal.set("plan_new");
                    }
                >
                    "New manual plan"
                </button>
            </div>
            <p class="helper">
                "Choose a target, add source sequences and verify your cloning steps."
            </p>
            <Show when=move || candidate.get().is_some()>
                <div class="candidate-review">
                    <h3>"Proposed design"</h3>
                    <p class="helper">
                        {move || {
                            candidate_events
                                .get()
                                .filter(|(revision, epoch, _, _)| {
                                    candidate
                                        .with(|c| {
                                            c.as_ref().is_some_and(|c| c.plan_revision == *revision)
                                        }) && *epoch == workspace_epoch.get()
                                })
                                .map(|(_, _, target, _)| {
                                    documents
                                        .with(|docs| {
                                            docs
                                                .iter()
                                                .find(|d| d.id == target.document_id)
                                                .map(|d| format!("Target: {}", d.molecule.name))
                                                .unwrap_or_else(|| "Target: saved sequence".into())
                                        })
                                })
                                .unwrap_or_else(|| {
                                    "Select the intended target before applying this design.".into()
                                })
                        }}
                    </p>
                    <button
                        class="button secondary full"
                        disabled=move || workspace_restoring.get()
                        on:click=move |_| {
                            modal_error.set(String::new());
                            modal.set("plan_edit");
                        }
                    >
                        "Edit steps and sources"
                    </button>
                    {move || {
                        candidate
                            .get()
                            .map(|c| {
                                view! {
                                    <p>
                                        <strong>{c.plan.name.clone()}</strong>
                                    </p>
                                    <h4>"Starting sequences"</h4>
                                    <ul>
                                        {c
                                            .plan
                                            .inputs
                                            .iter()
                                            .map(|i| {
                                                view! {
                                                    <li>
                                                        {format!(
                                                            "{} · {} bases",
                                                            i.molecule.name,
                                                            i.molecule.sequence.len(),
                                                        )}
                                                    </li>
                                                }
                                            })
                                            .collect_view()}
                                    </ul>
                                    <h4>"Ordered steps"</h4>
                                    <ol>
                                        {c
                                            .plan
                                            .steps
                                            .iter()
                                            .map(|step| {
                                                let description = step.label();
                                                let details = describe_step(step, &c.plan.inputs);
                                                view! {
                                                    <li>
                                                        <details>
                                                            <summary>{description}</summary>
                                                            <pre>{details}</pre>
                                                        </details>
                                                    </li>
                                                }
                                            })
                                            .collect_view()}
                                    </ol>
                                }
                            })
                    }}
                    <button class="button primary full" on:click=move |event| on_verify.run(event)>
                        "Verify candidate"
                    </button>
                    <button
                        class="button secondary full"
                        on:click=move |_| {
                            candidate_events.set(None);
                            candidate.set(None);
                            plan_report.set(None);
                            last_plan.set(None);
                            last_plan_target.set(None);
                            plan_generation.update(|g| *g = g.wrapping_add(1));
                        }
                    >
                        "Discard candidate"
                    </button>
                </div>
            </Show>
            <Show when=move || candidate.get().is_none()>
                <h3>"Manual cloning plan"</h3>
                <p class="helper">
                    "Use the active sequence as your target. Choose your starting sequences and cloning method."
                </p>
                <label>
                    "First fragment"
                    <select
                        aria-label="First source document"
                        prop:value=move || first_input.get().to_string()
                        on:change=move |e| {
                            first_input.set(event_target_value(&e).parse().unwrap_or(0))
                        }
                    >
                        {move || {
                            documents
                                .get()
                                .iter()
                                .enumerate()
                                .map(|(i, d)| {
                                    view! {
                                        <option value=i
                                            .to_string()>{d.molecule.name.clone()}</option>
                                    }
                                })
                                .collect_view()
                        }}
                    </select>
                </label>
                <Show when=move || {
                    plan_method.get() != "restriction"
                        || (restriction_final.get() == "ligate" && second_restriction.get())
                }>
                    <label>
                        "Second fragment"
                        <select
                            aria-label="Second source document"
                            prop:value=move || second_input.get().to_string()
                            on:change=move |e| {
                                second_input.set(event_target_value(&e).parse().unwrap_or(0))
                            }
                        >
                            {move || {
                                documents
                                    .get()
                                    .iter()
                                    .enumerate()
                                    .map(|(i, d)| {
                                        view! {
                                            <option value=i
                                                .to_string()>{d.molecule.name.clone()}</option>
                                        }
                                    })
                                    .collect_view()
                            }}
                        </select>
                    </label>
                </Show>
                <label>
                    "Method"
                    <select
                        aria-label="Cloning method"
                        prop:value=move || plan_method.get()
                        on:change=move |e| {
                            plan_method
                                .set(
                                    if event_target_value(&e) == "restriction" {
                                        "restriction"
                                    } else {
                                        "overlap"
                                    },
                                )
                        }
                    >
                        <option value="overlap">"Overlap assembly"</option>
                        <option value="restriction">"Restriction and ligation"</option>
                    </select>
                </label>
                <Show when=move || plan_method.get() == "restriction">
                    <div class="checked-restriction-options">
                        <label>
                            "Restriction model"
                            <select
                                aria-label="Restriction model"
                                prop:value=move || restriction_policy.get()
                                on:change=move |e| {
                                    restriction_policy
                                        .set(
                                            if event_target_value(&e) == "checked" {
                                                "checked"
                                            } else {
                                                "assumed"
                                            },
                                        )
                                }
                            >
                                <option value="assumed">"Assume complete cleavage"</option>
                                <option value="checked">
                                    "Check inherited modification state"
                                </option>
                            </select>
                        </label>
                        <label>
                            "Final restriction product"
                            <select
                                aria-label="Restriction final product"
                                prop:value=move || restriction_final.get()
                                on:change=move |e| {
                                    restriction_final
                                        .set(
                                            if event_target_value(&e) == "fragment" {
                                                "fragment"
                                            } else {
                                                "ligate"
                                            },
                                        )
                                }
                            >
                                <option value="ligate">"Ligate selected substrates"</option>
                                <option value="fragment">
                                    "Single processed fragment (no ligation)"
                                </option>
                            </select>
                        </label>
                        <p class="helper">
                            "Keep a selected digest fragment as the final product."
                        </p>
                        <Show when=move || restriction_final.get() == "ligate">
                            <label class="checkbox-label">
                                <input
                                    type="checkbox"
                                    aria-label="Use second restriction substrate"
                                    prop:checked=move || second_restriction.get()
                                    on:change=move |e| {
                                        second_restriction.set(event_target_checked(&e))
                                    }
                                />
                                "Use a second restriction substrate"
                            </label>
                        </Show>
                        <Show when=move || restriction_policy.get() == "checked">
                            <details>
                                <summary>"Methylation model"</summary>
                                <p>
                                    "Declare Dam, Dcm and CpG methylation on the original source. The model tracks these positions through cloning; newly synthesized bases are unmodified. Other modification systems are not modeled. Unknown cleavage prevents product prediction; blocked sites remain uncut."
                                </p>
                            </details>
                            <details class="checked-profile-identities">
                                <summary>"Supported enzyme formulations"</summary>
                                {methylation::profiles()
                                    .into_iter()
                                    .map(|p| {
                                        view! {
                                            <p>{format!("{}: {}", p.enzyme, p.supplier_identity)}</p>
                                        }
                                    })
                                    .collect_view()}
                                <p class="helper">
                                    "This positional profile is distinct from the source-context methylation review. Generic and HF/v2 enzyme formulations are not substituted. Imported summaries cannot authorize checked state."
                                </p>
                            </details>
                        </Show>
                        <RestrictionFields
                            side="First"
                            enzymes=first_enzymes
                            fragment=first_fragment
                            treatment=first_treatment
                            repair=first_repair
                            reverse=first_reverse
                        />
                        <Show when=move || restriction_policy.get() == "checked">
                            <p class="checked-source-binding">
                                {move || {
                                    documents
                                        .with(|docs| {
                                            docs
                                                .get(first_input.get())
                                                .map(|d| format!("First source: {}", d.molecule.name))
                                                .unwrap_or_else(|| "Choose a first source".into())
                                        })
                                }}
                            </p>
                            <crate::cloning::methods::checked_cloning::SourceAssumptions
                                side="First"
                                signals=first_modifications
                            />
                        </Show>
                        <Show when=move || {
                            second_restriction.get() && restriction_final.get() == "ligate"
                        }>
                            <RestrictionFields
                                side="Second"
                                enzymes=second_enzymes
                                fragment=second_fragment
                                treatment=second_treatment
                                repair=second_repair
                                reverse=second_reverse
                            />
                            <Show when=move || restriction_policy.get() == "checked">
                                <p class="checked-source-binding">
                                    {move || {
                                        documents
                                            .with(|docs| {
                                                docs
                                                    .get(second_input.get())
                                                    .map(|d| format!("Second source: {}", d.molecule.name))
                                                    .unwrap_or_else(|| "Choose a second source".into())
                                            })
                                    }}
                                </p>
                                <crate::cloning::methods::checked_cloning::SourceAssumptions
                                    side="Second"
                                    signals=second_modifications
                                />
                            </Show>
                        </Show>
                        <Show when=move || restriction_final.get() == "ligate">
                            <label class="checkbox-label">
                                <input
                                    type="checkbox"
                                    aria-label="Allow restriction ligation nicks"
                                    prop:checked=move || allow_nicked.get()
                                    on:change=move |e| {
                                        allow_nicked
                                            .set(event_target::<HtmlInputElement>(&e).checked())
                                    }
                                />
                                "Allow explicitly reported nicks"
                            </label>
                        </Show>
                        <p class="helper">
                            "Fragment numbers follow ascending reference-strand cut order, not size. Intact circles cannot ligate. The active document remains the independent target; declared source state is not measured modification evidence."
                        </p>
                    </div>
                </Show>
                <Show when=move || plan_method.get() == "overlap">
                    <label>
                        "Junction overlap (bp)"
                        <input
                            type="number"
                            min="1"
                            prop:value=move || overlap.get()
                            on:input=move |e| overlap.set(event_target_value(&e))
                        />
                    </label>
                    <Show when=move || molecule.get().topology == Topology::Circular>
                        <label>
                            "Circular closure overlap (bp)"
                            <input
                                type="number"
                                min="1"
                                prop:value=move || closure_overlap.get()
                                on:input=move |e| closure_overlap.set(event_target_value(&e))
                            />
                        </label>
                    </Show>
                </Show>
                <button class="button primary full" on:click=move |event| on_reconstruct.run(event)>
                    "Reconstruct and verify"
                </button>
            </Show>
            {move || {
                plan_report
                    .with(|value| {
                        value.as_ref().map(crate::protocol::verification_view::reconstruction)
                    })
            }}
            {children()}
            <button
                class="button secondary full"
                disabled=move || candidate.get().is_none() && last_plan.get().is_none()
                on:click=move |event| on_save.run(event)
            >
                "Save candidate"
            </button>
            <button
                class="button secondary full"
                disabled=move || last_plan.get().is_none()
                on:click=move |_| {
                    modal_error.set(String::new());
                    modal.set("record_run");
                }
            >
                "Keep reconstructed products"
            </button>
        </div>
    }
}

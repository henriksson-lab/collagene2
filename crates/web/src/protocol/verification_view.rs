//! Typed verification presentation; source/step identities remain explicit.
use collagene_core::verification::checks::{CheckFinding, CheckScope};
use leptos::prelude::*;

pub(crate) fn finding(value: &CheckFinding) -> impl IntoView + use<> {
    let scope = match &value.scope {
        CheckScope::Plan => "Plan".into(),
        CheckScope::Input { input_id } => format!("Input {input_id}"),
        CheckScope::Step { step_index } => format!("Step {}", step_index + 1),
        CheckScope::Target { step_index } => {
            format!("Target comparison at step {}", step_index + 1)
        }
    };
    view! {
        <details class="verification-finding">
            <summary>{format!("{:?} · {} · {}", value.verdict, scope, value.rule.id())}</summary>
            <p>{value.message.clone()}</p>
            {(!value.subjects.is_empty())
                .then(|| {
                    view! {
                        <p class="helper">
                            {format!(
                                "Subjects: {}",
                                value
                                    .subjects
                                    .iter()
                                    .map(|source| match source {
                                        collagene_core::planning::plan::Source::Input(id) => {
                                            format!("input {id}")
                                        }
                                        collagene_core::planning::plan::Source::Step(index) => {
                                            index
                                                .checked_add(1)
                                                .map(|number| format!("step {number}"))
                                                .unwrap_or_else(|| "invalid step index (overflow)".into())
                                        }
                                    })
                                    .collect::<Vec<_>>()
                                    .join(", "),
                            )}
                        </p>
                    }
                })}
            {value
                .citations
                .iter()
                .map(|citation| {
                    view! {
                        <p class="helper">
                            {format!("{} · {}", citation.source, citation.locator)}
                        </p>
                    }
                })
                .collect_view()}
        </details>
    }
}

/// Keep the full typed evidence while rendering one bounded page of checks.
pub(crate) fn findings(values: &[CheckFinding]) -> impl IntoView + use<> {
    let values = StoredValue::new(values.to_vec());
    let page = RwSignal::new(0usize);
    let count = values.with_value(Vec::len);
    view! {
        <section class="verification-findings">
            <p class="helper">
                {format!("{} named checks · full evidence remains in the report", count)}
            </p>
            {move || {
                values
                    .with_value(|values| {
                        values.iter().skip(page.get() * 25).take(25).map(finding).collect_view()
                    })
            }}
            <button
                class="text-tool"
                disabled=move || page.get() == 0
                on:click=move |_| page.update(|index| *index = index.saturating_sub(1))
            >
                "Previous checks"
            </button>
            <button
                class="text-tool"
                disabled=move || { (page.get() + 1) * 25 >= count }
                on:click=move |_| page.update(|index| *index += 1)
            >
                "Next checks"
            </button>
        </section>
    }
}

fn coordinate_label(
    value: &collagene_core::cloning::assembly::standards::declaration::CoordinateBinding,
) -> String {
    use collagene_core::cloning::assembly::standards::declaration::CoordinateBinding;
    match value {
        CoordinateBinding::OriginalReference {
            roots,
            source_length,
            topology,
            ..
        } => format!(
            "Original reference: {} · {} symbols · {:?}",
            roots
                .iter()
                .map(|root| root.input_id.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            source_length,
            topology,
        ),
        CoordinateBinding::PreparedStrand {
            step_index,
            strand,
            source_length,
            topology,
            geometry,
            ..
        } => format!(
            "Prepared {:?} strand from step {} · {} symbols · {:?}; duplex lengths {} / {}, bottom offset {}, {} nicks",
            strand,
            step_index + 1,
            source_length,
            topology,
            geometry.top_length,
            geometry.bottom_length,
            geometry.bottom_start,
            geometry.nick_count,
        ),
    }
}

/// Format advice is deliberately separate from status-changing cloning checks.
pub(crate) fn standard_review(
    review: Option<&collagene_core::cloning::assembly::standards::declaration::DeclaredReview>,
) -> impl IntoView + use<> {
    use collagene_core::cloning::assembly::standards::declaration::DeclaredReviewState;
    let content=review.map(|review| {
        let retained=StoredValue::new(review.clone());
        let review_page=RwSignal::new(0usize);
        view! {
            <details class="verification-source-format">
                <summary>"Assembly format phases — advisory"</summary>
                <p class="helper">{review.scope.clone()}</p>
                <p class="helper">
                    {format!(
                        "{} declared phase reviews · observed comparisons {} · reserved/observed charge {}",
                        review.reviews.len(),
                        review.observed_comparisons(),
                        review.charged_comparisons(),
                    )}
                </p>
                {move || {
                    retained
                        .with_value(|review| {
                            review
                                .reviews
                                .iter()
                                .enumerate()
                                .skip(review_page.get() * 4)
                                .take(4)
                                .map(|(review_index, phase)| {
                                    let page = RwSignal::new(0usize);
                                    let body = match &phase.state {
                                        DeclaredReviewState::Unavailable { reasons } => {
                                            view! {
                                                <p>
                                                    "This phase is unavailable; no format pass is established."
                                                </p>
                                                {reasons
                                                    .iter()
                                                    .take(25)
                                                    .map(|r| {
                                                        view! { <p>{format!("{:?} · {}", r.kind, r.message)}</p> }
                                                    })
                                                    .collect_view()}
                                                <p class="helper">
                                                    {format!(
                                                        "{} retained reasons; full evidence remains in the protocol.",
                                                        reasons.len(),
                                                    )}
                                                </p>
                                            }
                                                .into_any()
                                        }
                                        DeclaredReviewState::Assessed(report) => {
                                            match review.profile_for(report) {
                                                Err(error) => {
                                                    view! { <p role="alert">{error.to_string()}</p> }.into_any()
                                                }
                                                Ok(profile) => {
                                                    let findings = StoredValue::new(
                                                        report.assessment.findings.clone(),
                                                    );
                                                    let count = findings.with_value(Vec::len);
                                                    view! {
                                                        <p>
                                                            {format!(
                                                                "{} · phase {} · {:?} · complete {}",
                                                                profile.name,
                                                                report.assessment.phase_id,
                                                                phase.outcome,
                                                                report.assessment.complete,
                                                            )}
                                                        </p>
                                                        <p>{profile.scope.clone()}</p>
                                                        <p class="helper">
                                                            {format!(
                                                                "Observed violations {} · unresolved {} · advisories {} · limits {:?}",
                                                                report.assessment.violations_observed,
                                                                report.assessment.indeterminate_observed,
                                                                report.assessment.advisories_observed,
                                                                report.assessment.budgets_hit,
                                                            )}
                                                        </p>
                                                        <details>
                                                            <summary>
                                                                "Declared items, contexts and realized axes"
                                                            </summary>
                                                            {report
                                                                .assessment
                                                                .input
                                                                .items
                                                                .iter()
                                                                .take(128)
                                                                .map(|item| {
                                                                    view! {
                                                                        <p>
                                                                            {format!(
                                                                                "{} · slot {} · interval {} + {} · reverse {} · oriented body [{}..{})",
                                                                                item.id,
                                                                                item.slot,
                                                                                item.interval.start,
                                                                                item.interval.length,
                                                                                item.reverse,
                                                                                item.body_start,
                                                                                item.body_end,
                                                                            )}
                                                                        </p>
                                                                    }
                                                                })
                                                                .collect_view()}
                                                            {report
                                                                .assessment
                                                                .input
                                                                .contexts
                                                                .iter()
                                                                .take(16)
                                                                .map(|context| {
                                                                    view! {
                                                                        <p>
                                                                            {format!(
                                                                                "Context {} · interval {} + {} · reverse {} · members {}",
                                                                                context.class_id,
                                                                                context.interval.start,
                                                                                context.interval.length,
                                                                                context.reverse,
                                                                                context.members.join(", "),
                                                                            )}
                                                                        </p>
                                                                    }
                                                                })
                                                                .collect_view()}
                                                            {phase
                                                                .coordinates
                                                                .iter()
                                                                .take(128)
                                                                .map(|coordinate| {
                                                                    view! { <p>{coordinate_label(coordinate)}</p> }
                                                                })
                                                                .collect_view()}
                                                        </details>
                                                        {move || {
                                                            findings
                                                                .with_value(|values| {
                                                                    values
                                                                        .iter()
                                                                        .enumerate()
                                                                        .skip(page.get() * 25)
                                                                        .take(25)
                                                                        .map(|(index, finding)| {
                                                                            let coordinates = retained
                                                                                .with_value(|review| {
                                                                                    review.map_finding(review_index, index).ok()
                                                                                })
                                                                                .map(|spans| {
                                                                                    spans
                                                                                        .into_iter()
                                                                                        .map(|span| {
                                                                                            format!(
                                                                                                "{:?} · [{}..{}) · reverse {}",
                                                                                                span.axis,
                                                                                                span.start,
                                                                                                span.end,
                                                                                                span.reverse,
                                                                                            )
                                                                                        })
                                                                                        .collect::<Vec<_>>()
                                                                                        .join("; ")
                                                                                })
                                                                                .unwrap_or_default();
                                                                            view! {
                                                                                <p>
                                                                                    {format!(
                                                                                        "{:?} · {:?}. {}",
                                                                                        finding.severity,
                                                                                        finding.kind,
                                                                                        coordinates,
                                                                                    )}
                                                                                </p>
                                                                            }
                                                                        })
                                                                        .collect_view()
                                                                })
                                                        }}
                                                        <button
                                                            class="text-tool"
                                                            disabled=move || page.get() == 0
                                                            on:click=move |_| page.update(|p| *p = p.saturating_sub(1))
                                                        >
                                                            "Previous findings"
                                                        </button>
                                                        <button
                                                            class="text-tool"
                                                            disabled=move || { (page.get() + 1) * 25 >= count }
                                                            on:click=move |_| page.update(|p| *p += 1)
                                                        >
                                                            "Next findings"
                                                        </button>
                                                        <p class="helper">
                                                            {format!(
                                                                "Allowed next slots {:?} · may finish {} · {}",
                                                                report.successors.allowed_slots,
                                                                report.successors.may_finish,
                                                                report.successors.scope,
                                                            )}
                                                        </p>
                                                        <details>
                                                            <summary>"Standard and sources"</summary>
                                                            <p>
                                                                {format!(
                                                                    "{} · catalogue edition {}",
                                                                    profile.name,
                                                                    profile.catalog_pin.edition,
                                                                )}
                                                            </p>
                                                            {profile
                                                                .definition
                                                                .sources
                                                                .iter()
                                                                .map(|source| {
                                                                    view! {
                                                                        <p>{format!("{} · {}", source.author, source.locator)}</p>
                                                                    }
                                                                })
                                                                .collect_view()}
                                                        </details>
                                                    }
                                                        .into_any()
                                                }
                                            }
                                        }
                                    };
                                    view! {
                                        <details>
                                            <summary>
                                                {format!("{} · {:?}", phase.id, phase.outcome)}
                                            </summary>
                                            {body}
                                            <details>
                                                <summary>"Prior-phase evidence"</summary>
                                                {phase
                                                    .priors
                                                    .iter()
                                                    .map(|p| {
                                                        view! {
                                                            <p>
                                                                {format!(
                                                                    "{} · item {} · {:?} · {}",
                                                                    p.requirement_id,
                                                                    p.consumer_item_id,
                                                                    p.verdict,
                                                                    p.message,
                                                                )}
                                                            </p>
                                                        }
                                                    })
                                                    .collect_view()}
                                            </details>
                                        </details>
                                    }
                                })
                                .collect_view()
                        })
                }}
                <button
                    class="text-tool"
                    disabled=move || review_page.get() == 0
                    on:click=move |_| review_page.update(|p| *p = p.saturating_sub(1))
                >
                    "Previous phases"
                </button>
                <button
                    class="text-tool"
                    disabled=move || {
                        retained.with_value(|r| (review_page.get() + 1) * 4 >= r.reviews.len())
                    }
                    on:click=move |_| review_page.update(|p| *p += 1)
                >
                    "Next phases"
                </button>
            </details>
        }
    });
    view! { {content} }
}

pub(crate) fn report(
    report: &collagene_core::verification::evidence::VerificationReport,
) -> impl IntoView + use<> {
    view! {
        {standard_review(report.standard_review.as_ref())}
        {crate::cloning::preparation::template_treatment::view::evidence(report)}
        {crate::cloning::methods::recombination_execution::view::evidence(report)}
        {report
            .physical_processing_reports
            .iter()
            .filter_map(|step| match &step.evidence {
                collagene_core::verification::evidence::PhysicalProcessingEvidence::StagedDigest(
                    report,
                ) => Some(crate::protocol::staged_digest_edit::evidence(step.step_index, report)),
                _ => None,
            })
            .collect_view()}
        {findings(&report.findings)}
    }
}

/// Complete reconstruction results, including physical and annotation evidence.
pub(crate) fn reconstruction(
    report: &collagene_core::verification::evidence::VerificationReport,
) -> impl IntoView + use<> {
    view! {
        <div class="verification-result">
            <strong>{format!("{:?}", report.status)}</strong>
            {self::report(report)}
            {report
                .physical_processing_reports
                .iter()
                .map(|step| {
                    match &step.evidence {
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::StagedDigest(
                            _,
                        ) => ().into_any(),
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::ThreePrimeResection(
                            evidence,
                        ) => {
                            crate::assembly::review::assembly_product_view::three_prime_processing_view(
                                step.step_index,
                                evidence,
                            )
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::HomologyAnnealing(
                            evidence,
                        ) => {
                            crate::assembly::review::assembly_product_view::annealing_processing_view(
                                step.step_index,
                                evidence,
                            )
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::HomologyAssembly(
                            evidence,
                        ) => {
                            crate::assembly::review::assembly_product_view::homology_processing_view(
                                step.step_index,
                                evidence,
                            )
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::TopoActions(
                            evidence,
                        ) => {
                            let graph = &evidence.projection.physical.product;
                            view! {
                                <details>
                                    <summary>
                                        {format!(
                                            "Step {} · accounted chemical actions",
                                            step.step_index + 1,
                                        )}
                                    </summary>
                                    <p>
                                        {format!(
                                            "All {} source calls retained · {} components · {} remaining nicks · {} unpaired calls",
                                            evidence.projection.physical.source_bases,
                                            graph.components.len(),
                                            graph.nicks.len(),
                                            graph
                                                .unpaired
                                                .iter()
                                                .map(|r| r.end - r.start)
                                                .sum::<usize>(),
                                        )}
                                    </p>
                                    <p class="helper">
                                        "Ideal hydrolysis is a declared model, not a named nuclease or host-repair guarantee. Complete original, main and excised component graphs remain in run JSON evidence."
                                    </p>
                                    {evidence
                                        .bridge_notes
                                        .iter()
                                        .map(|s| view! { <p>{s.clone()}</p> })
                                        .collect_view()}
                                </details>
                            }
                                .into_any()
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::OverlapExtension(
                            geometry,
                        ) => {
                            view! {
                                <details>
                                    <summary>
                                        {format!(
                                            "Step {} · reciprocal extension",
                                            step.step_index + 1,
                                        )}
                                    </summary>
                                    <p>
                                        {format!(
                                            "Homology {} bp · terminal pairings {:?} · complete {} · unique within terminal model {} · {} comparisons",
                                            geometry.options.overlap,
                                            geometry.terminal_pairings.overlaps,
                                            geometry.terminal_pairings.complete,
                                            geometry.terminal_pairings.unique,
                                            geometry.terminal_pairings.comparisons,
                                        )}
                                    </p>
                                </details>
                            }
                                .into_any()
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::LigationOutcomes(
                            evidence,
                        ) => {
                            crate::cloning::preparation::ligation_outcomes_view::ligation_outcomes_view(
                                step.step_index,
                                evidence,
                            )
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::DerivedOrigin(
                            evidence,
                        ) => {
                            view! {
                                <details>
                                    <summary>"Reusable material derivation replay"</summary>
                                    <p>
                                        {format!(
                                            "{} retained findings{}",
                                            evidence.material.origin_findings_total,
                                            if evidence.material.origin_incomplete {
                                                " · incomplete assessment"
                                            } else {
                                                ""
                                            },
                                        )}
                                    </p>
                                    <p class="helper">
                                        "The retained target-free PCR/digest recipe was replayed; imported reference or end summaries were not stock."
                                    </p>
                                </details>
                            }
                                .into_any()
                        }
                        collagene_core::verification::evidence::PhysicalProcessingEvidence::RunProduct(
                            evidence,
                        ) => {
                            let origin = evidence.decode_report().ok();
                            view! {
                                <details>
                                    <summary>
                                        {format!(
                                            "Step {} · saved material reconstruction",
                                            step.step_index + 1,
                                        )}
                                    </summary>
                                    <p>
                                        {format!(
                                            "Saved material · product {}",
                                            evidence.origin.selection.step_index + 1,
                                        )}
                                    </p>
                                    <p>
                                        {origin
                                            .as_ref()
                                            .map(|r| {
                                                format!(
                                                    "Origin assessment: {:?} · {}",
                                                    r.status,
                                                    r.engine_version,
                                                )
                                            })}
                                    </p>
                                    <p class="helper">
                                        "Already-prepared material is reconstructed against its original target. Nicks, termini, positional modifications and incomplete findings remain. Full details remain in the saved result."
                                    </p>
                                    {origin
                                        .as_ref()
                                        .map(|report| crate::protocol::verification_view::report(
                                            &report,
                                        ))}
                                </details>
                            }
                                .into_any()
                        }
                    }
                })
                .collect_view()}
            {report
                .step_reports
                .iter()
                .filter_map(|step| {
                    step
                        .topo()
                        .and_then(|topo| topo.annotations.as_ref())
                        .map(|evidence| (step.step_index, evidence))
                })
                .map(|(step_index, evidence)| {
                    view! {
                        <details class="annotation-evidence">
                            <summary>
                                {format!(
                                    "Step {} · source annotation correspondence",
                                    step_index + 1,
                                )}
                            </summary>
                            <p class="helper">
                                "Mapped coordinates follow the actual selected top-reference calls. Review PCR-derived and disrupted annotations. Original unmapped features remain evidence in the reconstruction JSON, not invented product coordinates."
                            </p>
                            {evidence
                                .sources
                                .iter()
                                .map(|source| {
                                    view! {
                                        <p>
                                            {format!(
                                                "{} · {} projected · {} outside contour · {} unmapped originals · projection supported {}",
                                                source.role,
                                                source.projected,
                                                source.dropped,
                                                source.unmapped.len(),
                                                source.projection_supported,
                                            )}
                                        </p>
                                    }
                                })
                                .collect_view()}
                        </details>
                    }
                })
                .collect_view()}
            {report
                .step_reports
                .iter()
                .filter_map(|step| {
                    step
                        .topo()
                        .map(|topo| {
                            let outcome = match &topo.projection.outcome {
                                collagene_core::cloning::topo::physical::projection::Outcome::Proven(
                                    contour,
                                ) => {
                                    format!(
                                        "Paired contour proven; {} nicks retained. No repair is inferred.",
                                        contour.nicks.len(),
                                    )
                                }
                                collagene_core::cloning::topo::physical::projection::Outcome::Withheld(
                                    _,
                                ) => {
                                    "No unique paired contour; physical graph retained and reference withheld."
                                        .into()
                                }
                            };
                            view! {
                                <details class="physical-evidence">
                                    <summary>
                                        {format!(
                                            "Step {} · TOPO physical graph",
                                            step.step_index + 1,
                                        )}
                                    </summary>
                                    <p>{outcome}</p>
                                    <p>
                                        {format!(
                                            "{} physical components · batch {}",
                                            topo.projection.physical.product.components.len(),
                                            topo.batch_revision,
                                        )}
                                    </p>
                                    <p class="helper">
                                        "Download the reconstruction report for the full physical graph, original source maps and projection evidence. Saved evidence needs fresh replay before use."
                                    </p>
                                </details>
                            }
                        })
                })
                .collect_view()}
            {report
                .steps
                .iter()
                .filter_map(|step| step.product.as_ref().map(|product| (step.step_index, product)))
                .filter_map(|(i, p)| {
                    p
                        .metadata
                        .get("duplex_model")
                        .and_then(|s| {
                            serde_json::from_str::<collagene_core::chemistry::DuplexSummary>(s).ok()
                        })
                        .map(|summary| {
                            view! {
                                <details class="physical-evidence">
                                    <summary>{format!("Step {} · {}", i + 1, p.name)}</summary>
                                    <pre>{summary.describe()}</pre>
                                </details>
                            }
                        })
                })
                .collect_view()}
            {report
                .steps
                .iter()
                .filter_map(|step| step.product.as_ref().map(|product| (step.step_index, product)))
                .filter_map(|(i, p)| {
                    crate::cloning::methods::checked_cloning::modification_summary(p)
                        .map(|summary| {
                            view! {
                                <details class="checked-modification-summary">
                                    <summary>
                                        {format!(
                                            "Step {} · positional modification evidence",
                                            i + 1,
                                        )}
                                    </summary>
                                    <p>{summary}</p>
                                </details>
                            }
                        })
                })
                .collect_view()}
            <details>
                <summary>"Assumptions and limits"</summary>
                <ul>
                    {report
                        .assumptions
                        .iter()
                        .cloned()
                        .map(|a| view! { <li>{a}</li> })
                        .collect_view()}
                </ul>
            </details>
            <p class="helper">
                "Alternative assemblies and experimental feasibility are not exhaustively checked."
            </p>
        </div>
    }
}

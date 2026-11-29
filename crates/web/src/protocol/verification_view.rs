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
        <details class = "verification-finding">
            <summary> {format!("{:?} · {} · {}", value.verdict, scope, value.rule.id())}</summary>
            <p> {value.message.clone()}</p>
            {(!value.subjects.is_empty()).then( || view! {
                <p class = "helper"> {format!("Subjects: {}", value.subjects.iter()
                    .map(|source| match source {
                    collagene_core::planning::plan::Source::Input(id) => format!("input {id}"),
                    collagene_core::planning::plan::Source::Step(index) => index.checked_add(1)
                        .map(|number| format!("step {number}")).unwrap_or_else( ||
                        "invalid step index (overflow)".into()),
                }).collect::<Vec<_>>().join(", "))}</p>
            })}
            {value.citations.iter().map(|citation| view! {
                <p class = "helper"> {format!("{} · {}", citation.source, citation.locator)}</p>
            }).collect_view()}
        </details>
    }
}

/// Keep the full typed evidence while rendering one bounded page of checks.
pub(crate) fn findings(values: &[CheckFinding]) -> impl IntoView + use<> {
    let values = StoredValue::new(values.to_vec());
    let page = RwSignal::new(0usize);
    let count = values.with_value(Vec::len);
    view! {
        <section class = "verification-findings">
            <p class = "helper"> {format!("{} named checks · full evidence remains in the report", count)}</p>
            {move || values.with_value(|values| values.iter().skip(page.get()*25).take(25)
                .map(finding).collect_view())}
            <button class = "text-tool" disabled = move || page.get() == 0
                on:click=move |_| page.update(|index| *index = index.saturating_sub(1))>"Previous checks"</button>
            <button class = "text-tool" disabled = move ||(page.get() + 1)*25 >= count
                on:click=move |_| page.update(|index| *index += 1)>"Next checks"</button>
        </section>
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
            <details class = "verification-source-format">
                <summary>"Assembly format phases — advisory"</summary>
                <p class = "helper"> {review.scope.clone()}</p>
                <p class = "helper"> {format!("{} declared phase reviews · observed comparisons {} · reserved/observed charge {}",
                    review.reviews.len(), review.observed_comparisons(), review.charged_comparisons())}</p>
                <details><summary>"Exact declaration and report identity"</summary>
                    <p> {format!("Declaration {} · review {} · retained allowance {} bytes",
                        review.declaration_revision, review.review_revision, review.maximum_review_bytes)}</p>
                </details>
                {
                    move || retained.with_value(|review| review.reviews.iter().enumerate()
                    .skip(review_page.get()*4).take(4).map(|(review_index, phase)| {
                        let page = RwSignal::new(0usize);
                        let body = match &phase.state {
                            DeclaredReviewState::Unavailable {
                                reasons
                            } => view! {
                                <p>"This phase is unavailable; no format pass is established."</p>
                                {reasons.iter().take(25).map(|r| view! {<p> {format!("{:?} · {}", r.kind, r.message)}</p>}).collect_view()}
                                <p class = "helper"> {format!("{} retained reasons; full evidence remains in the protocol.", reasons.len())}</p>
                            }.into_any(),
                            DeclaredReviewState::Assessed(report) => {
                                match review.profile_for(report) {
                                    Err(error) => view! {
                                        <p role="alert">{error.to_string()}</p>
                                    }.into_any(),
                                    Ok(profile) => {
                                        let findings = StoredValue::new(report.assessment.findings.clone());
                                        let count = findings.with_value(Vec::len);
                                        view! {
                                            <p> {format!("{} · phase {} · {:?} · complete {}", profile.name,
                                                report.assessment.phase_id, phase.outcome, report.assessment.complete)}</p>
                                            <p> {profile.scope.clone()}</p>
                                            <p class = "helper"> {format!("Observed violations {} · unresolved {} · advisories {} · limits {:?}",
                                                report.assessment.violations_observed, report.assessment.indeterminate_observed,
                                                report.assessment.advisories_observed, report.assessment.budgets_hit)}</p>
                                            <details><summary>"Declared items, contexts and realized axes"</summary>
                                                {report.assessment.input.items.iter().take(128).map(|item| view! {
                                                    <p> {format!("{} · slot {} · view {} · interval {} + {} · reverse {} · oriented body [{}..{})",
                                                        item.id, item.slot, item.axis_id, item.interval.start, item.interval.length, item.reverse, item.body_start, item.body_end)}</p>
                                                }).collect_view()}
                                                {report.assessment.input.contexts.iter().take(16)
                                                    .map(|context| view! {
                                                    <p> {format!("Context {} · view {} · interval {} + {} · reverse {} · members {}",
                                                        context.class_id, context.axis_id, context.interval.start, context.interval.length,
                                                        context.reverse, context.members.join(", "))}</p>
                                                }).collect_view()}
                                                {phase.coordinates.iter().take(128)
                                                    .map(|coordinate| view! {<p> {format!("{coordinate:?}")}</p>}).collect_view()}
                                            </details>
                                            {
                                                move || findings.with_value(|values| values.iter().enumerate().skip(page.get()*25).take(25)
                                                    .map(|(index, finding)| {
                                                    let coordinates = retained.with_value(|review| review.map_finding(review_index, index).ok())
                                                    .map(|spans| spans.into_iter()
                                                        .map(|span| format!("view {} · {:?} · [{}..{}) · reverse {}",
                                                        span.view_id, span.axis, span.start, span.end, span.reverse))
                                                            .collect::<Vec<_>>().join("; ")).unwrap_or_default();
                                                    view! {<p> {format!("{:?} · {:?}. {}", finding.severity, finding.kind, coordinates)}</p>}
                                                }).collect_view())
                                            }
                                            <button class = "text-tool" disabled = move || page.get() == 0
                                                on:click=move |_| page.update(|p| *p = p.saturating_sub(1))>"Previous findings"</button>
                                            <button class = "text-tool" disabled = move ||(page.get() + 1)*25 >= count
                                                on:click=move |_| page.update(|p| *p += 1)>"Next findings"</button>
                                            <p class = "helper"> {format!("Allowed next slots {:?} · may finish {} · {}", report.successors.allowed_slots,
                                                report.successors.may_finish, report.successors.scope)}</p>
                                            <details><summary>"Profile pins and sources"</summary>
                                                <p> {format!("{} · profile {} · data {} · request {} · report {}", profile.profile_id,
                                                    profile.profile_identity, profile.definition.revision, report.context_revision, report.report_revision)}</p>
                                                {profile.definition.sources.iter()
                                                    .map(|s| view! {<p> {format!("{} · {} · {} · {}", s.id, s.url, s.revision,
                                                    s.locator)}</p>}).collect_view()}
                                            </details>
                                        }.into_any()
                                    }
                                }
                            }
                        };
                        view! {
                            <details><summary> {format!("{} · {:?}", phase.id, phase.outcome)}</summary>
                                {body}
                                <details><summary>"Prior-phase evidence"</summary>
                                    {phase.priors.iter().map(|p| view! {<p> {format!("{} · item {} · {:?} · {}",
                                        p.requirement_id, p.consumer_item_id, p.verdict, p.message)}</p>}).collect_view()}
                                </details>
                            </details>
                        }
                    }).collect_view())
                }
                <button class = "text-tool" disabled = move || review_page.get() == 0
                    on:click=move |_| review_page.update(|p| *p = p.saturating_sub(1))>"Previous phases"</button>
                <button class = "text-tool" disabled = move || retained.with_value(|r|(review_page.get() + 1)*4 >= r.reviews.len())
                    on:click=move |_| review_page.update(|p| *p += 1)>"Next phases"</button>
            </details>
        }
    });
    view! {{content}}
}

pub(crate) fn report(
    report: &collagene_core::verification::evidence::VerificationReport,
) -> impl IntoView + use<> {
    view! {
        {standard_review(report.standard_review.as_ref())}
        {crate::cloning::preparation::template_treatment::view::evidence(report)}
        {crate::cloning::methods::recombination_execution::view::evidence(report)}
        {findings(&report.findings)}
    }
}

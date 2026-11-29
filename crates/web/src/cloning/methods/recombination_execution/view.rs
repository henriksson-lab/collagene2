use super::model::Execution;
use leptos::prelude::*;

#[component]
pub(crate) fn ExecutionControls(
    value: Memo<Execution>,
    on_change: Callback<Execution>,
    locked: Memo<bool>,
) -> impl IntoView {
    view! {
        <details class="recombination-execution">
            <summary>"Execution model"</summary>
            <label>"Reconstruction"
                <select disabled=move || locked.get()
                    prop:value=move || if value.get().physical() { "physical" } else { "reference" }
                    on:change=move |event| on_change.run(if event_target_value(&event) == "physical" {
                        Execution::CompletedExchange { rationale: String::new() }
                    } else { Execution::ReferenceOnly })>
                    <option value="reference">"Reference sequence exchange only"</option>
                    <option value="physical">"Completed physical exchange under declared assumptions"</option>
                </select>
            </label>
            <Show when=move || value.get().physical()>
                <label>"Why are these substrates declared active?"
                    <textarea maxlength="1024" disabled=move || locked.get()
                        prop:value=move || match value.get() {
                            Execution::CompletedExchange { rationale } => rationale,
                            Execution::ReferenceOnly => String::new(),
                        }
                        on:input=move |event| on_change.run(Execution::CompletedExchange {
                            rationale: event_target_value(&event),
                        })/>
                </label>
                <p class="helper">"This explicitly assumes completed BP/LR exchange and active declared substrates. Native strand, terminal, nick and modification checks still apply. No yield, purification, substrate depletion or experimental success is established."</p>
            </Show>
            <p class="helper">"Reference-only output stays reference-only. A physical refusal never falls back to reference sequence output."</p>
        </details>
    }
}

pub(crate) fn evidence(
    report: &collagene_core::verification::evidence::VerificationReport,
) -> impl IntoView + use<> {
    use collagene_core::verification::evidence::StepEvidence;
    let rows = report
        .step_reports
        .iter()
        .filter_map(|step| {
            let StepEvidence::PhysicalRecombination(report) = &step.evidence else {
                return None;
            };
            Some((
                step.step_index,
                report.protocol_lines().unwrap_or_else(|error| {
                    vec![format!("Physical exchange evidence unavailable: {error}")]
                }),
            ))
        })
        .collect::<Vec<_>>();
    let count = rows.len();
    let rows = StoredValue::new(rows);
    let page = RwSignal::new(0usize);
    (count>0).then(||view! {
        <details class="physical-recombination-evidence">
            <summary>"Completed BP/LR exchange assumptions and native evidence"</summary>
            <p class="helper">"Declared completed exchange is conditional. Reciprocal components, strand maps and modification calls do not establish yield, purification or experimental success."</p>
            <p>{format!("{count} exchange steps; complete evidence is retained in the report and protocol.")}</p>
            {move || rows.with_value(|rows|rows.iter().skip(page.get()*10).take(10).map(|(index,lines)|{
                let lines=StoredValue::new(lines.clone());let line_page=RwSignal::new(0usize);let count=lines.with_value(Vec::len);
                view! {
                    <details><summary>{format!("Step {} · physical exchange",index+1)}</summary>
                        {move ||lines.with_value(|lines|lines.iter().skip(line_page.get()*25).take(25).map(|line|view!{<p>{line.clone()}</p>}).collect_view())}
                        <button class="text-tool" disabled=move ||line_page.get()==0
                            on:click=move |_|line_page.update(|page|*page=page.saturating_sub(1))>"Previous details"</button>
                        <button class="text-tool" disabled=move ||(line_page.get()+1)*25>=count
                            on:click=move |_|line_page.update(|page|*page+=1)>"Next details"</button>
                    </details>
                }
            }).collect_view())}
            <button class="text-tool" disabled=move ||page.get()==0
                on:click=move |_|page.update(|page|*page=page.saturating_sub(1))>"Previous exchanges"</button>
            <button class="text-tool" disabled=move ||(page.get()+1)*10>=count
                on:click=move |_|page.update(|page|*page+=1)>"Next exchanges"</button>
        </details>
    })
}

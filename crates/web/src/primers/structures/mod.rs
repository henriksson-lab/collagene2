//! Readable reference-condition structure evidence shared by single and pool views.
pub(crate) mod editor;
use collagene_core::cloning::pcr::primers::thermodynamics::structure as energy;
use leptos::prelude::*;

fn energy_text(value: Option<i64>) -> String {
    value
        .map(|value| format!("{:.2} kcal/mol", value as f64 / 1_000_000.))
        .unwrap_or_else(|| "No fully evaluated structure retained".into())
}

/// Produces an owned, bounded display projection without cloning the native report.
pub(crate) fn report_view(report: &energy::Report) -> AnyView {
    let best = energy_text(report.best_evaluated_energy_microkcal_per_mol);
    let incomplete = !report.search_complete;
    let missing = !report.parameter_coverage_complete;
    let truncated = !report.trace_retention_complete || !report.best_trace_retained;
    let scope = report.scope.clone();
    let states = format!(
        "{} energy states evaluated; {} cases lacked parameters",
        report.counts.evaluated_known, report.counts.evaluated_unknown
    );
    let structures = report.retained.iter().enumerate().map(|(index, result)| {
        let total = energy_text(result.energy_microkcal_per_mol);
        let drawing = figure(&report.request, &result.structure);
        let terms = result.terms.iter().map(|term| {
            let label = term.kind.label();
            let location = format!("{} / {}", term.outer.a + 1, term.outer.b + 1);
            let motif = term.key.clone();
            let value = format!("{:+.3}", term.microkcal_per_mol as f64 / 1_000_000.);
            let citation = term.source.citation().to_string();
            view! {
                <tr><td>{label}</td><td>{location}</td><td>{motif}</td><td>{value}</td>
                    <td><details><summary>"Source"</summary><p>{citation}</p></details></td>
                </tr>
            }
        }).collect_view();
        view! {
            <details class="oligo-structure-state">
                <summary>{format!("Structure {} · {}", index + 1, total)}</summary>
                {drawing}

                <div class="oligo-structure-table"><table class="primer-analysis-table">
                    <thead><tr><th scope="col">"Contribution"</th><th scope="col">"Bases"</th><th scope="col">"Motif"</th><th scope="col">"kcal/mol"</th><th scope="col">"Reference"</th></tr></thead>
                    <tbody>{terms}</tbody>
                </table></div>
            </details>
        }
    }).collect_view();
    let missing_examples = report
        .missing_examples
        .iter()
        .map(|item| {
            let label = item.kind.label();
            let location = format!("{} / {}", item.outer.a + 1, item.outer.b + 1);
            view! { <li>{format!("{label} · bases {location}")}</li> }
        })
        .collect_view();
    view! {
        <div class="oligo-structure-evidence">
            <strong>{format!("Best evaluated state: {best}")}</strong>
            {incomplete.then(|| view! { <p>"Search limited; additional structures may be stronger."</p> })}
            {missing.then(|| view! { <p>"Some possible structures lack parameters and could not be compared."</p> })}
            {truncated.then(|| view! { <p>"Some structure details were not retained."</p> })}
            {structures}
            <details><summary>"Model and search details"</summary>
                <p>"Reference conditions: 37 °C, 1 M NaCl, no magnesium, pH 7."</p>
                <p>{states}</p><p>{scope}</p><ul>{missing_examples}</ul>
            </details>
        </div>
    }.into_any()
}

fn figure(request: &energy::Request, structure: &energy::Structure) -> AnyView {
    let hairpin = matches!(&request.mode, energy::Mode::Hairpin { .. });
    let Some(first) = request.strands.first() else {
        return view! { <p>"Oligo sequence unavailable."</p> }.into_any();
    };
    let second = if hairpin {
        Some(first)
    } else {
        request.strands.get(1)
    };
    let Some(second) = second else {
        return view! { <p>"Partner sequence unavailable."</p> }.into_any();
    };
    if structure
        .pairs
        .iter()
        .any(|pair| pair.a >= first.ordered.len() || pair.b >= second.ordered.len())
    {
        return view! { <p>"Structure coordinates unavailable."</p> }.into_any();
    }
    let width = (first.ordered.len().max(second.ordered.len()) * 12 + 60).max(200);
    let first_y = if hairpin { 105. } else { 40. };
    let first_bases = first.ordered.as_str().bytes().enumerate().map(|(index, base)| {
        let x = 30 + index * 12;
        let color = if index < first.declared_tail_length { "#7a39a6" } else { "#263a2d" };
        view! { <text x=x.to_string() y=first_y.to_string() fill=color>{char::from(base).to_string()}</text> }
    }).collect_view();
    let paired = structure.pairs.iter().map(|pair| {
        let x = 34 + pair.a * 12;
        let tooltip = if hairpin {
            format!("Bases {} and {}", pair.a + 1, pair.b + 1)
        } else { format!("First oligo base {} and partner base {}", pair.a + 1, pair.b + 1) };
        if hairpin {
            let other = 34 + pair.b * 12;
            let middle = (x + other) as f64 / 2.;
            let height = ((pair.b.abs_diff(pair.a) as f64) * 3.).clamp(15., 80.);
            view! {
                <path d=format!("M {x} 92 Q {middle} {} {other} 92", 92. - height)
                    stroke="#397c52" fill="none"><title>{tooltip}</title></path>
            }.into_any()
        } else {
            let other = 34 + (second.ordered.len() - 1 - pair.b) * 12;
            view! { <line x1=x.to_string() y1="49" x2=other.to_string() y2="90" stroke="#397c52"><title>{tooltip}</title></line> }.into_any()
        }
    }).collect_view();
    let lower_bases = (!hairpin).then(|| {
        second.ordered.as_str().bytes().enumerate().map(|(index, base)| {
            let x = 30 + (second.ordered.len() - 1 - index) * 12;
            let color = if index < second.declared_tail_length { "#7a39a6" } else { "#263a2d" };
            view! { <text x=x.to_string() y="105" fill=color>{char::from(base).to_string()}</text> }
        }).collect_view()
    });
    view! {
        <div class="oligo-structure-drawing">
            <svg width=width.to_string() height="135" viewBox=format!("0 0 {width} 135")
                role="img" aria-label=if hairpin { "Hairpin with ordered oligo base pairs" } else { "Antiparallel ordered oligos with paired bases" }
                style="font:12px monospace">
                <text x="5" y=first_y.to_string()>"5′"</text>
                <text x=(first.ordered.len() * 12 + 35).to_string() y=first_y.to_string()>"3′"</text>
                {first_bases}{paired}{lower_bases}
                {(!hairpin).then(|| view! {
                    <g><text x="5" y="105">"3′"</text>
                        <text x=(second.ordered.len() * 12 + 35).to_string() y="105">"5′"</text>
                    </g>
                })}
            </svg>
        </div>
    }.into_any()
}

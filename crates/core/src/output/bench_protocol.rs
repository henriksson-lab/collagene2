//! Practical workflow instructions projected from one fresh native verification.
//! This is an ephemeral render context, never a saved cloning plan or receipt.
use super::lab_protocol::{self, LabProtocol, Reaction, Reference};
use crate::{
    chemistry::DuplexSummary,
    planning::{oligos, workflow::Workflow},
    verification::{
        evidence::PhysicalProcessingEvidence,
        output::{CheckedProtocol, escape_html},
    },
};
use collagene_model::{Error, Topology};
use collagene_protocol_units::{Volume, VolumeUnit};
use std::{collections::BTreeSet, fmt::Write};

const MAX_SEQUENCE_TEXT: usize = 16 << 20;

pub(crate) struct BenchProtocol<'a, 'p> {
    pub checked: &'a CheckedProtocol<'p>,
    pub lab: LabProtocol,
    pub primers: Vec<(String, String)>,
    pub issues: Vec<String>,
    pub alternatives: Vec<Vec<String>>,
    pub sequence_files: Vec<(String, String)>,
    pub references: Vec<Reference>,
}

pub(crate) fn topology(topology: Topology) -> &'static str {
    if topology == Topology::Circular {
        "circular"
    } else {
        "linear"
    }
}

/// Preserve exact declared volumes, including nonterminating rational values.
pub(crate) fn volume(value: Volume) -> String {
    let Ok(value) = value.in_unit(VolumeUnit::Microliter) else {
        return format!("{} nL", value.canonical());
    };
    let (numerator, denominator) = (value.numerator(), value.denominator());
    let mut remainder = numerator % denominator;
    if remainder == 0 {
        return format!("{} µL", numerator / denominator);
    }
    let mut decimals = String::new();
    for _ in 0..19 {
        let next = remainder as u128 * 10;
        decimals.push(char::from(b'0' + (next / denominator as u128) as u8));
        remainder = (next % denominator as u128) as u64;
        if remainder == 0 {
            return format!("{}.{decimals} µL", numerator / denominator);
        }
    }
    format!("{value} µL")
}

pub(crate) fn duration(minimum: u32, maximum: u32) -> String {
    if minimum == 0 && maximum == 0 {
        return "Hold".into();
    }
    let (minimum, maximum, unit) = if minimum % 60 == 0 && maximum % 60 == 0 {
        (minimum / 60, maximum / 60, "min")
    } else {
        (minimum, maximum, "s")
    };
    if minimum == maximum {
        format!("{minimum} {unit}")
    } else {
        format!("{minimum}–{maximum} {unit}")
    }
}

pub(crate) fn reaction_rows(reaction: &Reaction) -> Vec<Vec<String>> {
    let mut rows = reaction
        .reagents
        .iter()
        .map(|reagent| {
            vec![
                reagent.name.clone(),
                reagent
                    .volume
                    .map(volume)
                    .unwrap_or_else(|| "From concentration".into()),
                reagent.amount.clone(),
            ]
        })
        .collect::<Vec<_>>();
    let mut water = volume(reaction.water.available);
    if !reaction.water.subtract.is_empty() {
        water.push_str(" − ");
        water.push_str(
            &reaction
                .water
                .subtract
                .iter()
                .map(|name| format!("{name} volume"))
                .collect::<Vec<_>>()
                .join(" − "),
        );
    }
    rows.push(vec![reaction.diluent.clone(), water, String::new()]);
    rows.push(vec!["Total".into(), volume(reaction.total), String::new()]);
    rows
}

pub(crate) fn fragment_rows(stage: &lab_protocol::Stage) -> Vec<Vec<String>> {
    stage
        .bands
        .iter()
        .map(|band| {
            vec![
                format!("{} bp", band.length),
                if band.selected {
                    "Target".into()
                } else {
                    String::new()
                },
            ]
        })
        .collect()
}

/// One grid for the complete thermal program; blank cycle cells continue a block.
pub(crate) fn program_rows(program: &[lab_protocol::Cycle]) -> Vec<Vec<String>> {
    program
        .iter()
        .flat_map(|cycle| {
            cycle.steps.iter().enumerate().map(move |(index, step)| {
                vec![
                    if index == 0 {
                        format!("{}×", cycle.repeat)
                    } else {
                        String::new()
                    },
                    step.temperature.clone(),
                    duration(step.seconds_min, step.seconds_max),
                ]
            })
        })
        .collect()
}

/// Keep actual thermal cycling in one table; simple incubations are bench steps.
pub(crate) fn has_cycling(program: &[lab_protocol::Cycle]) -> bool {
    program.iter().any(|cycle| cycle.repeat > 1)
}

pub(crate) fn stage_instructions(stage: &lab_protocol::Stage) -> Vec<String> {
    let mut instructions = Vec::new();
    if !has_cycling(&stage.program) {
        instructions.extend(stage.program.iter().flat_map(|cycle| {
            cycle.steps.iter().map(|step| {
                if step.seconds_min == 0 && step.seconds_max == 0 {
                    format!("Hold at {}.", step.temperature)
                } else {
                    format!(
                        "Incubate at {} for {}.",
                        step.temperature,
                        duration(step.seconds_min, step.seconds_max)
                    )
                }
            })
        }));
    }
    instructions.extend(stage.instructions.iter().cloned());
    instructions.extend(stage.purification.iter().cloned());
    instructions
}

fn fasta_record(output: &mut String, name: &str, sequence: &str) -> Result<(), Error> {
    let charge = sequence
        .len()
        .checked_mul(2)
        .and_then(|length| length.checked_add(8))
        .ok_or(Error::TooLarge)?;
    if output
        .len()
        .checked_add(name.len())
        .and_then(|length| length.checked_add(charge))
        .is_none_or(|length| length > MAX_SEQUENCE_TEXT)
    {
        return Err(Error::TooLarge);
    }
    let name = name.replace(['\n', '\r'], " ");
    writeln!(output, ">{name}").map_err(|_| Error::TooLarge)?;
    for bases in sequence.as_bytes().chunks(80) {
        writeln!(
            output,
            "{}",
            std::str::from_utf8(bases).map_err(|_| Error::TooLarge)?
        )
        .map_err(|_| Error::TooLarge)?;
    }
    Ok(())
}

impl<'a, 'p> BenchProtocol<'a, 'p> {
    pub fn new(checked: &'a CheckedProtocol<'p>, workflow: &Workflow) -> Result<Self, Error> {
        let mut lab = lab_protocol::build(checked.plan(), checked.report(), workflow)?;
        lab_protocol::add_digest_bands(&mut lab, checked)?;
        let orders = oligos::build(
            checked.plan(),
            checked.target(),
            &oligos::Options { deduplicate: false },
        )?;
        let mut named_sequences = BTreeSet::new();
        let primers = orders
            .oligos
            .records
            .iter()
            .filter_map(|row| row.primer.as_ref())
            .map(|primer| (primer.name.clone(), primer.ordered_sequence()))
            .filter(|pair| named_sequences.insert(pair.clone()))
            .collect();
        let mut issues =
            crate::verification::output::protocol_notes(checked.plan(), checked.report());
        issues.extend(orders.unavailable.iter().cloned());
        issues.retain(|note| {
            !note.contains(
                "Alternative products were not enumerated for reference-only sequence joins.",
            )
        });
        for issue in &mut issues {
            *issue = issue.replace(
                "Cellular repair after transformation is not simulated.",
                "Repair of remaining nicks is required after transformation.",
            );
            for input in &checked.plan().inputs {
                *issue = issue.replace(&input.revision, "source sequence");
                if input.id.len() > 3 {
                    *issue = replace_key(issue, &input.id, &input.molecule.name);
                }
            }
            *issue = issue.replace(&checked.report().plan_revision, "current design");
            if !checked.report().target_revision.is_empty() {
                *issue = issue.replace(&checked.report().target_revision, "intended product");
            }
        }
        let mut urls = BTreeSet::new();
        let references = lab
            .stages
            .iter()
            .flat_map(|stage| &stage.sources)
            .filter(|reference| urls.insert(reference.url.clone()))
            .cloned()
            .collect();
        let mut document = Self {
            checked,
            lab,
            primers,
            issues,
            alternatives: vec![],
            sequence_files: vec![],
            references,
        };
        document.collect_alternatives()?;
        Ok(document)
    }

    pub fn starting_dna(&self) -> Vec<String> {
        let mut identities = BTreeSet::new();
        let mut names = std::collections::BTreeMap::<String, usize>::new();
        let mut result = Vec::new();
        for (_, input) in self.checked.starting_materials() {
            let molecule = &input.molecule;
            // Preserve distinct material metadata even when names/bases agree.
            if !identities.insert(molecule.revision()) {
                continue;
            }
            let count = names.entry(molecule.name.clone()).or_default();
            *count += 1;
            result.push(if *count == 1 {
                molecule.name.clone()
            } else {
                format!("{} ({count})", molecule.name)
            });
        }
        result
    }

    fn collect_alternatives(&mut self) -> Result<(), Error> {
        let checked = self.checked;
        for evidence in &checked.report().physical_processing_reports {
            let step_index = evidence.step_index;
            let PhysicalProcessingEvidence::LigationOutcomes(evidence) = &evidence.evidence else {
                continue;
            };
            evidence.validate_documentary()?;
            let mut sequences = String::new();
            for (index, product) in std::iter::once(&evidence.report.intended)
                .chain(&evidence.report.alternatives)
                .enumerate()
            {
                let path = if index == 0 {
                    "Intended".into()
                } else {
                    format!("Alternative {index}")
                };
                self.alternatives.push(vec![
                    format!(
                        "Step {}: {path}",
                        lab_protocol::laboratory_product_stage(checked.plan(), step_index)
                    ),
                    format!("{} bp", product.sequence.len()),
                    topology(product.topology).into(),
                    if product.duplex.nicks.is_empty() {
                        String::new()
                    } else {
                        format!("{} nicks", product.duplex.nicks.len())
                    },
                ]);
                fasta_record(
                    &mut sequences,
                    &format!("{path} top strand"),
                    product.duplex.top.as_str(),
                )?;
                fasta_record(
                    &mut sequences,
                    &format!("{path} bottom strand"),
                    product.duplex.bottom.as_str(),
                )?;
            }
            if !evidence.report.enumeration_complete {
                self.issues.push("Additional ligation products may occur; the alternative-product search is incomplete.".into());
            }
            if !evidence.report.alternatives.is_empty() {
                self.issues.push("Other ligation products are possible. Screen colonies for the intended construct.".into());
            }
            self.sequence_file(
                format!(
                    "step-{}-ligation-products.fasta",
                    lab_protocol::laboratory_product_stage(checked.plan(), step_index)
                ),
                sequences,
            )?;
        }
        for entry in &self.checked.report().step_reports {
            let Some(crate::cloning::golden_gate::protocol::Evidence::Detailed(details)) =
                entry.golden_gate_protocol()
            else {
                continue;
            };
            for candidate in &details.candidates {
                let intended = details.accepted == Some(candidate.index);
                self.alternatives.push(vec![
                    format!(
                        "Step {}: {}",
                        lab_protocol::laboratory_product_stage(checked.plan(), entry.step_index),
                        if intended { "intended" } else { "alternative" }
                    ),
                    format!("{} bp", candidate.length),
                    topology(candidate.topology).into(),
                    candidate
                        .path
                        .iter()
                        .map(|part| {
                            let fragment = &details.fragments[part.fragment];
                            format!(
                                "source {}, fragment {}{}",
                                fragment.source_index + 1,
                                fragment.source_fragment_index + 1,
                                if part.reverse { " (reverse)" } else { "" }
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(" → "),
                ]);
            }
            if details.candidates_omitted > 0 || !details.enumeration_complete {
                self.issues.push(format!(
                    "Step {}: additional Golden Gate products may occur.",
                    lab_protocol::laboratory_product_stage(checked.plan(), entry.step_index)
                ));
            }
        }
        if let Some(appendix) = checked.appendix() {
            for (table_index, table) in appendix.tables.iter().enumerate() {
                // This appendix is a native-generated TOPO orientation projection,
                // not an imported table or a second authoring representation.
                if table.columns.len() != 8
                    || table.columns[0] != "Path"
                    || table.columns[7] != "Sequence 5′→3′"
                {
                    continue;
                }
                let mut sequences = String::new();
                for row in &table.rows {
                    let label = format!("{} orientation {}, component {}", row[0], row[1], row[2]);
                    self.alternatives.push(vec![
                        label.clone(),
                        if row[4].is_empty() {
                            "Undetermined".into()
                        } else {
                            format!("{} bp", row[4])
                        },
                        row[3].clone(),
                        if row[6] == "Transfers applied" {
                            String::new()
                        } else {
                            "Incomplete transfers".into()
                        },
                    ]);
                    if !row[7].is_empty() {
                        fasta_record(&mut sequences, &label, &row[7])?;
                    }
                }
                if !sequences.is_empty() {
                    self.sequence_file(
                        format!("topo-orientation-products-{}.fasta", table_index + 1),
                        sequences,
                    )?;
                }
            }
        }
        if let Some(product) = self.checked.report().final_product() {
            if let Some(summary) = product
                .metadata
                .get("duplex_model")
                .and_then(|value| serde_json::from_str::<DuplexSummary>(value).ok())
            {
                if !summary.nicks.is_empty() {
                    self.issues.push(format!(
                        "Final product retains {} nicks.",
                        summary.nicks.len()
                    ));
                }
            }
        }
        let mut unique = BTreeSet::new();
        self.issues.retain(|issue| unique.insert(issue.clone()));
        Ok(())
    }

    fn sequence_file(&mut self, name: String, text: String) -> Result<(), Error> {
        let used = self
            .sequence_files
            .iter()
            .try_fold(text.len(), |used, (_, text)| {
                used.checked_add(text.len()).ok_or(Error::TooLarge)
            })?;
        if used > MAX_SEQUENCE_TEXT {
            return Err(Error::TooLarge);
        }
        self.sequence_files.push((name, text));
        Ok(())
    }

    pub fn html(&self) -> Result<String, Error> {
        let e = escape_html;
        let mut body = format!(
            "<h1>{}</h1><p>{} · {} bp · {}</p>",
            e(&self.checked.plan().name),
            e(&self.checked.target().name),
            self.checked.target().sequence.len(),
            topology(self.checked.target().topology)
        );
        if !self.issues.is_empty() {
            body.push_str("<aside><h2>Before starting</h2><ul>");
            for issue in &self.issues {
                write!(body, "<li>{}</li>", e(issue)).map_err(|_| Error::TooLarge)?;
            }
            body.push_str("</ul></aside>");
        }
        body.push_str("<h2>DNA</h2><ul>");
        for name in self.starting_dna() {
            write!(body, "<li>{}</li>", e(&name)).map_err(|_| Error::TooLarge)?;
        }
        body.push_str("</ul>");
        if !self.primers.is_empty() {
            body.push_str("<h2>Primers</h2><div class=\"primers\">");
            let rows = self
                .primers
                .iter()
                .map(|(name, sequence)| {
                    vec![name.clone(), sequence.clone(), sequence.len().to_string()]
                })
                .collect::<Vec<_>>();
            html_table(&mut body, &["Primer", "Sequence 5′→3′", "nt"], &rows);
            body.push_str("</div>");
        }
        for (number, stage) in self.lab.stages.iter().enumerate() {
            write!(
                body,
                "<section><h2>{}. {}</h2>",
                number + 1,
                e(&stage.title)
            )
            .map_err(|_| Error::TooLarge)?;
            if let Some(reason) = &stage.unsupported {
                write!(body, "<p class=\"required\">{}</p>", e(reason))
                    .map_err(|_| Error::TooLarge)?;
            }
            for instruction in &stage.setup {
                write!(body, "<p class=\"setup\">{}</p>", e(instruction))
                    .map_err(|_| Error::TooLarge)?;
            }
            if let Some(reaction) = &stage.reaction {
                html_table(
                    &mut body,
                    &["Reagent", "Volume", "Amount / final concentration"],
                    &reaction_rows(reaction),
                );
            }
            if has_cycling(&stage.program) {
                html_table(
                    &mut body,
                    &["Cycles", "Temperature", "Time"],
                    &program_rows(&stage.program),
                );
            }
            if !stage.bands.is_empty() {
                html_table(&mut body, &["Expected fragment", ""], &fragment_rows(stage));
            }
            let instructions = stage_instructions(stage);
            if !instructions.is_empty() {
                body.push_str("<ol>");
                for instruction in &instructions {
                    write!(body, "<li>{}</li>", e(instruction)).map_err(|_| Error::TooLarge)?;
                }
                body.push_str("</ol>");
            }
            body.push_str("</section>");
            if body.len() > 32 << 20 {
                return Err(Error::TooLarge);
            }
        }
        if !self.alternatives.is_empty() {
            body.push_str("<h2>Intended and alternative products</h2>");
            html_table(
                &mut body,
                &["Product", "Length", "Topology", "Notes"],
                &self.alternatives,
            );
        }
        for (name, sequence) in &self.sequence_files {
            write!(
                body,
                "<details><summary>{}</summary><pre>{}</pre></details>",
                e(name),
                e(sequence)
            )
            .map_err(|_| Error::TooLarge)?;
            if body.len() > 32 << 20 {
                return Err(Error::TooLarge);
            }
        }
        if !self.references.is_empty() {
            body.push_str("<h2>Protocols</h2><ul>");
            for reference in &self.references {
                if reference.url.starts_with("https://") || reference.url.starts_with("http://") {
                    write!(
                        body,
                        "<li><a href=\"{}\">{}</a></li>",
                        e(&reference.url),
                        e(&reference.label())
                    )
                    .map_err(|_| Error::TooLarge)?;
                }
            }
            body.push_str("</ul>");
        }
        if body.len() > 32 << 20 {
            return Err(Error::TooLarge);
        }
        Ok(format!(
            "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width\"><title>{}</title><style>body{{font:14px/1.45 system-ui;color:#172c31;max-width:900px;margin:32px auto;padding:0 24px}}h1{{font-size:24px}}h2{{font-size:18px;margin-top:24px}}table{{border-collapse:collapse;width:100%;margin:8px 0 16px}}th,td{{border:1px solid #bdc9d2;padding:7px 10px;text-align:left;vertical-align:top;overflow-wrap:anywhere}}th{{background:#edf2f7}}pre{{white-space:pre-wrap;overflow-wrap:anywhere}}.primers td:nth-child(2){{font-family:monospace;width:62%;word-break:break-all}}aside,.required{{border-left:3px solid #b65b31;padding-left:12px}}section{{margin-top:24px}}.setup{{margin:0}}a{{color:#245d85}}@media print{{body{{margin:0;max-width:none}}h2{{break-after:avoid}}tr{{break-inside:avoid}}}}</style>{body}</html>",
            e(&self.checked.plan().name)
        ))
    }
}

fn replace_key(text: &str, key: &str, label: &str) -> String {
    let identifier =
        |character: char| character.is_alphanumeric() || matches!(character, '_' | '-' | ':' | '.');
    let mut result = String::new();
    let mut used = 0;
    for (index, _) in text.match_indices(key) {
        let end = index + key.len();
        if text[..index].chars().next_back().is_some_and(identifier)
            || text[end..].chars().next().is_some_and(identifier)
        {
            continue;
        }
        result.push_str(&text[used..index]);
        result.push_str(label);
        used = end;
    }
    result.push_str(&text[used..]);
    result
}

fn html_table(output: &mut String, headers: &[&str], rows: &[Vec<String>]) {
    output.push_str("<table><thead><tr>");
    for header in headers {
        let _ = write!(output, "<th scope=\"col\">{}</th>", escape_html(header));
    }
    output.push_str("</tr></thead><tbody>");
    for row in rows {
        output.push_str("<tr>");
        for cell in row {
            let _ = write!(output, "<td>{}</td>", escape_html(cell));
        }
        output.push_str("</tr>");
    }
    output.push_str("</tbody></table>");
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_protocol_units::Rational;

    #[test]
    fn repeated_captures_list_one_starting_dna_without_size() {
        use crate::{
            planning::{
                plan::{Operation, Source},
                workflow::Workflow,
            },
            sequence::analysis::Primer,
        };
        use collagene_model::{Molecule, Sequence, Topology};
        let bases = "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCAGTACCGATGACCTTGCAATCGGACTTACGATCGA";
        let molecule = Molecule::dna("pCG_demo", bases, Topology::Linear).unwrap();
        let mut workflow = Workflow::new("Example".into());
        for document in ["first", "second"] {
            workflow
                .capture(&molecule, document.into(), "event".into(), None, false)
                .unwrap();
        }
        workflow.builder = None;
        let reverse = Sequence::dna(&bases[bases.len() - 20..])
            .unwrap()
            .reverse_complement()
            .unwrap();
        workflow.plan.steps = workflow
            .plan
            .inputs
            .iter()
            .map(|input| Operation::Pcr {
                binding: None,
                template: Source::Input(input.id.clone()),
                forward: Primer::new("demo_f", &bases[..20], "").unwrap(),
                reverse: Primer::new("demo_r", reverse.as_str(), "").unwrap(),
                template_strand: crate::chemistry::Strand::Top,
                parental_template_treatment: None,
            })
            .collect();
        workflow.plan.target_revision = molecule.revision();
        let checked = CheckedProtocol::new(&workflow.plan, &molecule);
        let document = BenchProtocol::new(&checked, &workflow).unwrap();
        assert_eq!(document.starting_dna(), vec!["pCG_demo"]);
        let html = document.html().unwrap();
        assert!(html.contains("<h2>DNA</h2><ul><li>pCG_demo</li></ul>"));
        assert!(!html.contains("Ta —"));
        assert!(html.contains("PCR of pCG_demo"));
    }
    #[test]
    fn whole_pcr_program_is_one_cycle_grouped_grid() {
        use lab_protocol::{Cycle, Incubation};
        let incubation = |temperature: &str, min, max| Incubation {
            temperature: temperature.into(),
            seconds_min: min,
            seconds_max: max,
        };
        let once = |temperature: &str, min, max| Cycle {
            repeat: 1,
            steps: vec![incubation(temperature, min, max)],
        };
        let rows = program_rows(&[
            once("98 °C", 30, 30),
            Cycle {
                repeat: 30,
                steps: vec![
                    incubation("98 °C", 10, 10),
                    incubation("64 °C", 20, 20),
                    incubation("72 °C", 30, 30),
                ],
            },
            once("72 °C", 120, 120),
            once("4 °C", 0, 0),
        ]);
        assert_eq!(rows.len(), 6);
        assert_eq!(rows[1], vec!["30×", "98 °C", "10 s"]);
        assert_eq!(rows[2], vec!["", "64 °C", "20 s"]);
        assert_eq!(rows[3][0], "");
        assert_eq!(rows[5], vec!["1×", "4 °C", "Hold"]);
    }
    #[test]
    fn declared_reaction_volumes_are_displayed_without_rounding() {
        let value = |numerator, denominator| {
            Volume::from_unit(
                Rational::new(numerator, denominator).unwrap(),
                VolumeUnit::Microliter,
            )
            .unwrap()
        };
        assert_eq!(volume(value(25, 2)), "12.5 µL");
        assert_eq!(volume(value(1, 7)), "1/7 µL");
        assert_eq!(volume(value(20, 1)), "20 µL");
        assert_eq!(volume(value(1, 100)), "0.01 µL");
    }

    #[test]
    fn incubation_ranges_and_indefinite_holds_keep_their_meaning() {
        assert_eq!(duration(0, 0), "Hold");
        assert_eq!(duration(15, 30), "15–30 s");
        assert_eq!(duration(900, 3600), "15–60 min");
        assert_eq!(duration(30, 60), "30–60 s");
    }
}

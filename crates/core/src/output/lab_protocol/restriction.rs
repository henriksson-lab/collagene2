//! Exact catalog formulations and explicit reaction settings take precedence.
use super::*;
use crate::cloning::restriction::{
    catalog::{self, CatalogSelection, catalog as facts},
    conditions::ReactionConditions,
    stages,
};
use crate::planning::workflow::lab_settings::RestrictionSupplier;
use std::collections::BTreeSet;
const NEB_PROTOCOL: &str =
    "https://www.neb.com/protocols/optimizing-restriction-endonuclease-reactions";
const THERMO_PROTOCOL: &str = "https://www.thermofisher.com/us/en/home/brands/thermo-scientific/molecular-biology/thermo-scientific-restriction-modifying-enzymes/restriction-enzymes-thermo-scientific/fastdigest-thermo-scientific/reaction-conditions-for-fastdigest-enzymes.html";
// Exact-product incubation facts, independently curated from the linked vendor table.
// (product, plasmid minutes, PCR minutes). FDU is not a conventional one-hour unit.
const FASTDIGEST: &[(&str, u32, u32)] = &[
    ("FD0294", 5, 5),
    ("FD0454", 5, 5),
    ("FD1014", 5, 5),
    ("FD0054", 5, 5),
    ("FD0084", 20, 30),
    ("FD0274", 5, 20),
    ("FD0304", 5, 5),
    ("FD0504", 5, 20),
    ("FD0524", 5, 5),
    ("FD0564", 5, 5),
    ("FD0574", 10, 10),
    ("FD0584", 5, 60),
    ("FD0594", 30, 5),
    ("FD0614", 5, 30),
    ("FD0644", 5, 60),
    ("FD0684", 5, 5),
    ("FD0694", 5, 5),
    ("FD0974", 15, 5),
    ("FD1134", 15, 30),
    ("FD1254", 5, 5),
];
fn temperature(milli: i32) -> String {
    format!(
        "{} °C",
        if milli % 1000 == 0 {
            (milli / 1000).to_string()
        } else {
            format!("{:.3}", f64::from(milli) / 1000.0)
                .trim_end_matches('0')
                .to_string()
        }
    )
}
fn seconds(minutes: u32) -> Result<u32, Error> {
    minutes.checked_mul(60).ok_or(Error::TooLarge)
}
fn activity(form: &facts::Formulation, buffer: &str, temp: i32) -> bool {
    form.evidence.iter().any(|e|matches!(&e.condition,facts::Condition::BufferActivity {buffer:b,temperature_milli_c:t} if b==buffer && *t==temp) && matches!(e.value,facts::FactValue::Percent(p) if p>=75))
}
fn choose<'a>(
    catalog: &'a facts::Catalog,
    selection: &CatalogSelection,
    conditions: Option<&ReactionConditions>,
    supplier: RestrictionSupplier,
) -> Option<(Vec<&'a facts::Formulation>, String, i32)> {
    let candidates: Vec<Vec<_>> = selection
        .enzymes
        .iter()
        .map(|enzyme| {
            let explicit = conditions
                .and_then(|c| c.formulations.iter().find(|f| f.enzyme_id == enzyme.id))
                .and_then(|f| f.formulation_id.as_deref());
            catalog
                .edition()
                .formulations
                .iter()
                .filter(|form| {
                    form.enzyme == enzyme.id
                        && match explicit {
                            Some(id) => form.id == id,
                            None => match supplier {
                                RestrictionSupplier::Neb => form.vendor == "New England Biolabs",
                                RestrictionSupplier::ThermoFisher => {
                                    form.vendor == "Thermo Fisher Scientific"
                                }
                            },
                        }
                })
                .collect::<Vec<_>>()
        })
        .collect();
    if candidates.is_empty() || candidates.iter().any(|forms| forms.is_empty()) {
        return None;
    }
    if let Some(conditions) = conditions {
        // Declared conditions are authoritative even if activity is suboptimal.
        // Without an explicit formulation choose a documented product for those conditions.
        let forms = candidates
            .iter()
            .map(|forms| {
                forms
                    .iter()
                    .copied()
                    .find(|form| activity(form, &conditions.buffer, conditions.temperature_milli_c))
                    .or_else(|| {
                        if forms.len() == 1 {
                            forms.first().copied()
                        } else {
                            None
                        }
                    })
            })
            .collect::<Option<Vec<_>>>()?;
        return Some((
            forms,
            conditions.buffer.clone(),
            conditions.temperature_milli_c,
        ));
    }
    let mut keys = BTreeSet::new();
    for form in &candidates[0] {
        for evidence in &form.evidence {
            if let facts::Condition::BufferActivity {
                buffer,
                temperature_milli_c,
            } = &evidence.condition
            {
                if matches!(evidence.value,facts::FactValue::Percent(p) if p>=75) {
                    keys.insert((
                        !buffer.contains("CutSmart"),
                        buffer.clone(),
                        *temperature_milli_c,
                    ));
                }
            }
        }
    }
    for (_, buffer, temp) in keys {
        if let Some(forms) = candidates
            .iter()
            .map(|forms| {
                forms
                    .iter()
                    .copied()
                    .filter(|form| activity(form, &buffer, temp))
                    .min_by_key(|form| (!form.name.contains("HF"), form.id.as_str()))
            })
            .collect::<Option<Vec<_>>>()
        {
            return Some((forms, buffer, temp));
        }
    }
    None
}
fn is_pcr(plan: &DesignPlan, operand: &Source) -> bool {
    let mut current = operand;
    for _ in 0..plan.steps.len() {
        let Source::Step(index) = current else {
            return false;
        };
        let Some(operation) = plan.steps.get(*index) else {
            return false;
        };
        match operation {
            Operation::Pcr { .. } | Operation::PcrWithMismatches { .. } => return true,
            Operation::TreatEnds { template, .. }
            | Operation::RepairEnds { template, .. }
            | Operation::Tail3Prime { template, .. }
            | Operation::CatalogDigest { template, .. }
            | Operation::CheckedDigest { template, .. }
            | Operation::Digest { template, .. }
            | Operation::StagedDigest { template, .. }
            | Operation::DeclareSourceModifications { template, .. }
            | Operation::DeclareSourceTermini { template, .. } => {
                if matches!(template, Source::Step(previous) if previous >= index) {
                    return false;
                }
                current = template;
            }
            _ => return false,
        }
    }
    false
}
fn isolate(
    stage: &mut Stage,
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
) {
    let input = source(plan, report, template, index).map(|molecule| molecule.sequence.len());
    let output = report
        .product(index)
        .map(|molecule| molecule.sequence.len());
    if let (Some(input), Some(output)) = (input, output) {
        if output < input {
            stage.purification.push(format!(
                "Recover the {output} bp band and measure the DNA concentration."
            ));
            return;
        }
    }
    cleanup(stage, output.or(input).unwrap_or(1000));
}
pub(super) fn digest(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    selection: &CatalogSelection,
    conditions: Option<&ReactionConditions>,
    settings: &LabSettings,
) -> Result<Stage, Error> {
    digest_inner(
        plan, report, index, template, selection, conditions, settings, true, None,
    )
}
fn digest_inner(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    selection: &CatalogSelection,
    conditions: Option<&ReactionConditions>,
    settings: &LabSettings,
    isolate_output: bool,
    source_label: Option<String>,
) -> Result<Stage, Error> {
    let catalog = catalog::builtin_catalog()?;
    let Some((forms, buffer, temp)) = choose(
        &catalog,
        selection,
        conditions,
        settings.restriction_supplier,
    ) else {
        return Ok(Stage::unsupported(
            index,
            "Restriction digest",
            "Choose compatible enzyme formulations and a shared reaction buffer.",
        ));
    };
    let thermo = forms.iter().all(|form| {
        form.vendor == "Thermo Fisher Scientific"
            && FASTDIGEST
                .iter()
                .any(|record| record.0 == form.product_code)
    });
    let mut stage = Stage::new(
        index,
        format!(
            "Digest with {}",
            forms
                .iter()
                .map(|form| form.name.as_str())
                .collect::<Vec<_>>()
                .join(" + ")
        ),
    );
    let minutes = conditions.map(|c| c.incubation_minutes).unwrap_or_else(|| {
        if thermo {
            forms
                .iter()
                .filter_map(|form| {
                    FASTDIGEST
                        .iter()
                        .find(|record| record.0 == form.product_code)
                })
                .map(|record| {
                    if is_pcr(plan, template) {
                        record.2
                    } else {
                        record.1
                    }
                })
                .max()
                .unwrap_or(5)
        } else {
            60
        }
    });
    let explicit = conditions.and_then(|c| c.setup.as_ref());
    if let Some(context) = explicit {
        let Some(total) = context.final_volume else {
            stage.unsupported =
                Some("Set the final volume for the declared digest reaction.".into());
            return Ok(stage);
        };
        if context.components.is_empty() {
            stage.unsupported = Some("Add the components for the declared digest reaction.".into());
            return Ok(stage);
        }
        let reagents = context
            .components
            .iter()
            .map(|component| Reagent {
                name: component.label.clone(),
                volume: component.volume,
                amount: component
                    .enzyme
                    .as_ref()
                    .and_then(|stock| stock.units_per_microliter)
                    .map(|units| format!("{} U/µl stock", format_number(units)))
                    .unwrap_or_default(),
            })
            .collect();
        stage.reaction = Some(Reaction::new(total, reagents)?);
    } else {
        let total = if thermo { 20 } else { 50 };
        let mut reagents = vec![
            Reagent::fixed(
                format!("10× {buffer}"),
                Rational::new(total, 10).map_err(arithmetic)?,
                "1×",
            )?,
            Reagent::variable(
                source_label.unwrap_or_else(|| source_name(plan, report, template, index)),
                if thermo && is_pcr(plan, template) {
                    "0.2 µg purified PCR product"
                } else {
                    "1 µg DNA"
                },
            ),
        ];
        for form in &forms {
            reagents.push(if thermo {
                Reagent::fixed(&form.name, Rational::integer(1), "1 FDU")?
            } else {
                Reagent::variable(
                    &form.name,
                    "10 U; calculate volume from the supplied stock activity",
                )
            });
        }
        stage.reaction = Some(Reaction::new(ul(total)?, reagents)?);
    }
    stage.setup.push(format!(
        "Assemble in {buffer}, add the enzymes last and mix gently."
    ));
    stage.program.push(Cycle::once(
        temperature(temp),
        seconds(minutes)?,
        seconds(minutes)?,
    ));
    stage.sources.push(Reference::new(
        "",
        if thermo {
            "FastDigest reaction conditions"
        } else {
            "Restriction enzyme reaction setup"
        },
        if thermo {
            THERMO_PROTOCOL
        } else {
            NEB_PROTOCOL
        },
    ));
    for form in &forms {
        for citation in &form.citations {
            if let Some(source) = catalog
                .edition()
                .sources
                .iter()
                .find(|source| source.id == citation.source)
            {
                if !stage
                    .sources
                    .iter()
                    .any(|reference| reference.url == source.url)
                {
                    stage
                        .sources
                        .push(Reference::new(&form.product_code, &form.name, &source.url));
                }
            }
        }
    }
    // Heat is optional: purification is also needed to recover a chosen fragment.
    // Use a heat instruction only when every chosen product documents that temperature.
    if let Some(first) = forms
        .first()
        .and_then(|form| form.setup.as_ref())
        .and_then(|setup| setup.heat_inactivation.first())
    {
        let shared = forms
            .iter()
            .map(|form| {
                form.setup
                    .as_ref()?
                    .heat_inactivation
                    .iter()
                    .find(|heat| heat.temperature_milli_c == first.temperature_milli_c)
                    .map(|heat| heat.minutes)
            })
            .collect::<Option<Vec<_>>>();
        if let Some(durations) = shared {
            let minutes = durations.into_iter().max().unwrap_or(first.minutes);
            stage.program.push(Cycle::once(
                temperature(first.temperature_milli_c),
                seconds(minutes)?,
                seconds(minutes)?,
            ));
        }
    }
    if isolate_output {
        isolate(&mut stage, plan, report, index, template);
    }
    Ok(stage)
}
pub(super) fn named_digest(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    names: &[String],
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let catalog = catalog::builtin_catalog()?;
    let ids = names
        .iter()
        .map(|name| {
            let matches = catalog
                .edition()
                .enzymes
                .iter()
                .filter(|enzyme| enzyme.name.eq_ignore_ascii_case(name) || enzyme.id == *name)
                .collect::<Vec<_>>();
            if matches.len() == 1 {
                Some(matches[0].id.clone())
            } else {
                None
            }
        })
        .collect::<Option<Vec<_>>>();
    let Some(ids) = ids else {
        return Ok(Stage::unsupported(
            index,
            "Restriction digest",
            "Select catalog enzyme identities to obtain a supplier reaction setup.",
        ));
    };
    digest(
        plan,
        report,
        index,
        template,
        &catalog::select(&catalog, &ids)?,
        None,
        settings,
    )
}
pub(super) fn staged(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    request: &stages::Request,
    settings: &LabSettings,
) -> Result<Vec<Stage>, Error> {
    let mut output = Vec::new();
    for (number, part) in request.stages.iter().enumerate() {
        let mut stage = digest(
            plan,
            report,
            index,
            template,
            &part.selection,
            part.conditions.as_ref(),
            settings,
        )?;
        stage.title = format!(
            "Digest of {} — stage {}",
            source_name(plan, report, template, index),
            number + 1
        );
        // Intermediate cleanup/heat is explicitly declared by the staged design.
        stage.instructions.clear();
        stage.purification.clear();
        stage.program.truncate(1);
        for action in &part.after {
            match action {
                stages::Action::HeatInactivate {
                    temperature_milli_c,
                    minutes,
                    ..
                } => stage.program.push(Cycle::once(
                    temperature(*temperature_milli_c),
                    seconds(*minutes)?,
                    seconds(*minutes)?,
                )),
                stages::Action::CleanupAndRebuffer { buffer, .. } => {
                    cleanup(
                        &mut stage,
                        source(plan, report, template, index)
                            .map(|molecule| molecule.sequence.len())
                            .unwrap_or(1000),
                    );
                    stage.instructions.append(&mut stage.purification);
                    stage
                        .instructions
                        .push(format!("Use {buffer} for the next digest stage."));
                }
            }
        }
        if number > 0 {
            stage
                .setup
                .push("Use the recovered DNA from the preceding digest stage.".into());
        }
        if number + 1 == request.stages.len() {
            isolate(&mut stage, plan, report, index, template);
        }
        output.push(stage);
    }
    Ok(output)
}

/// The treatment profile pins its actual product; the free-digest supplier does not replace it.
pub(super) fn parental_treatment(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    treatment: &crate::cloning::pcr::template_carryover::Treatment,
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let catalog = catalog::builtin_catalog()?;
    let form = catalog
        .edition()
        .formulations
        .iter()
        .find(|form| form.id == treatment.profile.formulation_id)
        .ok_or_else(|| bad("The parental-template enzyme formulation is unavailable."))?;
    let conditions = if let Some(declared) = &treatment.conditions {
        declared.clone()
    } else {
        let (buffer, temperature_milli_c) = form
            .evidence
            .iter()
            .filter_map(|evidence| match (&evidence.condition, &evidence.value) {
                (
                    facts::Condition::BufferActivity {
                        buffer,
                        temperature_milli_c,
                    },
                    facts::FactValue::Percent(100),
                ) => Some((buffer.clone(), *temperature_milli_c)),
                _ => None,
            })
            .min_by_key(|(buffer, _)| (!buffer.contains("CutSmart"), buffer.clone()))
            .ok_or_else(|| bad("Set the parental-template digest buffer and incubation."))?;
        ReactionConditions {
            schema_version: 2,
            formulations: treatment
                .profile
                .selection
                .enzymes
                .iter()
                .map(
                    |enzyme| crate::cloning::restriction::conditions::ChosenFormulation {
                        enzyme_id: enzyme.id.clone(),
                        formulation_id: Some(form.id.clone()),
                    },
                )
                .collect(),
            buffer,
            temperature_milli_c,
            incubation_minutes: 60,
            minimum_activity_percent: 75,
            activity_context: None,
            temperature_context: None,
            setup: None,
        }
    };
    let mut stage = digest_inner(
        plan,
        report,
        index + 1,
        &Source::Step(index),
        &treatment.profile.selection,
        Some(&conditions),
        settings,
        false,
        report.product(index).map(|product| {
            format!(
                "{} (step {})",
                product.name,
                laboratory_first_stage(plan, index)
            )
        }),
    )?;
    stage.step_index = index;
    let target = match plan.steps.get(index) {
        Some(Operation::Pcr { template, .. }) => source_name(plan, report, template, index),
        _ => "PCR product".into(),
    };
    stage.title = format!("DpnI digest of {target} PCR product");
    if let Some(product) = report.product(index) {
        cleanup(&mut stage, product.sequence.len());
    }
    Ok(stage)
}

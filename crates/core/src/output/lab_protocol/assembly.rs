//! Supplier kit reactions for the declared assembly chemistry.
use super::*;
use crate::{
    cloning::{golden_gate::GoldenGateEnzyme, overlap::profiles::OverlapMethod},
    planning::plan::OrientedSource,
};

fn backbone_index(
    plan: &DesignPlan,
    index: usize,
    fragments: &[OrientedSource],
    lengths: &[usize],
    workflow: &Workflow,
) -> Result<usize, Error> {
    if let Some(selected) = &workflow.lab_settings.overlap_backbone {
        // A live overlap builder owns the exact component-to-fragment order.
        // Use that identity mapping before traversing ancestry: two captured
        // ranges may share one plasmid source without sharing their role.
        if index + 1 == plan.steps.len() {
            if let Some(builder) = workflow.builder.as_ref().filter(|builder| {
                builder.enabled
                    && matches!(
                        builder.method.as_ref(),
                        Some(crate::planning::workflow::BuilderMethod::Overlap(_))
                    )
            }) {
                let components = builder
                    .arrangement
                    .iter()
                    .filter_map(|placement| match placement {
                        crate::planning::workflow::Placement::Component { component, .. } => {
                            Some(component)
                        }
                        _ => None,
                    })
                    .collect::<Vec<_>>();
                if components.len() == fragments.len() {
                    if let Some(position) = components
                        .iter()
                        .position(|component| *component == selected)
                    {
                        return Ok(position);
                    }
                }
            }
        }
        let input = workflow
            .components
            .iter()
            .find(|component| &component.id == selected)
            .map(|component| component.parent_input.as_ref().unwrap_or(&component.id))
            .unwrap_or(selected);
        let matches = fragments
            .iter()
            .enumerate()
            .filter_map(|(position, fragment)| {
                let mut pending = vec![fragment.source.clone()];
                let mut visited = std::collections::BTreeSet::new();
                while let Some(source) = pending.pop() {
                    match source {
                        Source::Input(id) if &id == input => return Some(position),
                        Source::Step(step) if step < index && visited.insert(step) => {
                            if let Some(operation) = plan.steps.get(step) {
                                pending.extend(operation.sources().into_iter().cloned());
                            }
                        }
                        _ => (),
                    }
                }
                None
            })
            .collect::<Vec<_>>();
        return match matches.as_slice() {
            [position] => Ok(*position),
            [] => Err(bad("The selected backbone is not part of this assembly.")),
            _ => Err(bad(
                "The selected backbone contributes to several fragments; choose a distinct backbone component.",
            )),
        };
    }
    let maximum = lengths
        .iter()
        .copied()
        .max()
        .ok_or_else(|| bad("Arrange an assembly component."))?;
    let candidates = lengths
        .iter()
        .enumerate()
        .filter_map(|(index, length)| (*length == maximum).then_some(index))
        .collect::<Vec<_>>();
    match candidates.as_slice() {
        [position] => Ok(*position),
        _ => Err(bad(
            "Choose the backbone for this assembly; the longest fragments have equal sizes.",
        )),
    }
}

pub(super) fn overlap(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    fragments: &[OrientedSource],
    method: OverlapMethod,
    workflow: &Workflow,
) -> Result<Stage, Error> {
    let (title, catalog, url, maximum) = match method {
        OverlapMethod::Gibson => (
            "Gibson assembly",
            "E2611",
            "https://www.neb.com/protocols/gibson-assembly-master-mix-assembly",
            6,
        ),
        OverlapMethod::HiFi => (
            "NEBuilder HiFi assembly",
            "E2621",
            "https://www.neb.com/protocols/nebuilder-hifi-dna-assembly-reaction-protocol",
            12,
        ),
        OverlapMethod::InFusion => (
            "In-Fusion Snap assembly",
            "638947",
            "https://www.takarabio.com/resourcedocument/x111002",
            6,
        ),
    };
    if fragments.is_empty() || fragments.len() > maximum {
        return Ok(Stage::unsupported(
            index,
            title,
            "Use a staged assembly or a custom reaction for this fragment count.",
        ));
    }
    let mut stage = Stage::new(index, title);
    stage.sources.push(Reference::new(catalog, title, url));
    let lengths = fragments
        .iter()
        .map(|fragment| {
            source(plan, report, &fragment.source, index).map(|molecule| molecule.sequence.len())
        })
        .collect::<Option<Vec<_>>>();
    let Some(lengths) = lengths else {
        stage.unsupported =
            Some("Resolve every fragment before calculating assembly amounts.".into());
        return Ok(stage);
    };
    if method == OverlapMethod::InFusion && lengths.iter().any(|length| *length < 50) {
        stage.unsupported =
            Some("Use fragments of at least 50 bp for this In-Fusion kit profile.".into());
        return Ok(stage);
    }
    let needs_backbone = fragments.len() <= 3 || method == OverlapMethod::InFusion;
    let backbone = if needs_backbone {
        Some(backbone_index(plan, index, fragments, &lengths, workflow)?)
    } else {
        None
    };
    if let Some(backbone) = backbone {
        stage.setup.push(format!(
            "Backbone: {}.",
            source_name(plan, report, &fragments[backbone].source, index)
        ));
    }
    let weights = lengths
        .iter()
        .enumerate()
        .map(|(position, length)| {
            if Some(position) == backbone || !needs_backbone {
                1
            } else if method == OverlapMethod::InFusion {
                if *length > lengths[backbone.expect("backbone selected")] {
                    1
                } else if *length < 150 {
                    10
                } else if *length < 350 {
                    3
                } else {
                    2
                }
            } else if *length <= 200 {
                5
            } else {
                2
            }
        })
        .collect::<Vec<u64>>();
    let quantities = if method == OverlapMethod::InFusion {
        let backbone = backbone.expect("In-Fusion backbone selected");
        let base = Rational::new(
            1000,
            13u64
                .checked_mul(lengths[backbone] as u64)
                .ok_or(Error::TooLarge)?,
        )
        .map_err(arithmetic)?;
        weights
            .iter()
            .map(|weight| {
                base.checked_mul(Rational::integer(*weight))
                    .map_err(arithmetic)
            })
            .collect::<Result<Vec<_>, _>>()?
    } else if fragments.len() == 1 {
        vec![Rational::new(1, 20).map_err(arithmetic)?]
    } else {
        let total = if method == OverlapMethod::HiFi && fragments.len() > 6 {
            Rational::new(1, 2).map_err(arithmetic)?
        } else if fragments.len() >= 4 {
            Rational::new(fragments.len() as u64, 20).map_err(arithmetic)?
        } else if method == OverlapMethod::Gibson {
            Rational::new(3, 20).map_err(arithmetic)?
        } else {
            Rational::new(1, 10).map_err(arithmetic)?
        };
        let sum = weights.iter().sum::<u64>();
        weights
            .iter()
            .map(|weight| {
                total
                    .checked_mul(Rational::new(*weight, sum).map_err(arithmetic)?)
                    .map_err(arithmetic)
            })
            .collect::<Result<Vec<_>, _>>()?
    };
    let infusion = method == OverlapMethod::InFusion;
    let mut reagents = vec![Reagent::fixed(
        if infusion {
            "In-Fusion Snap Assembly 5× master mix".to_string()
        } else {
            format!("{title} 2× master mix")
        },
        Rational::integer(if infusion { 2 } else { 10 }),
        "1×",
    )?];
    for (position, fragment) in fragments.iter().enumerate() {
        reagents.push(Reagent::variable(
            source_name(plan, report, &fragment.source, index),
            dna_mass(lengths[position], quantities[position])?,
        ));
    }
    stage.reaction = Some(Reaction::new(
        ul(if infusion { 10 } else { 20 })?,
        reagents,
    )?);
    stage.setup.push("Assemble on ice.".into());
    stage.program.push(Cycle::once(
        "50 °C",
        if infusion || fragments.len() <= 3 {
            900
        } else {
            3600
        },
        if infusion || fragments.len() <= 3 {
            900
        } else {
            3600
        },
    ));
    stage.instructions.push(if infusion {
        "Place on ice, then transform the annealed DNA into competent E. coli for repair and propagation.".into()
    }else{"Place on ice; proceed to transformation.".into()});
    Ok(stage)
}

pub(super) fn golden_gate(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    templates: &[Source],
    enzyme: GoldenGateEnzyme,
) -> Result<Stage, Error> {
    if !(2..=32).contains(&templates.len()) {
        return Ok(Stage::unsupported(
            index,
            "Golden Gate assembly",
            "Arrange two to 32 DNA fragments for this reaction.",
        ));
    }
    let high = templates.len() >= 7;
    let (name, stock, volume, units, temperature) = match enzyme {
        GoldenGateEnzyme::BsaI => ("BsaI-HFv2", "R3733", 1, 20, "37 °C"),
        GoldenGateEnzyme::BsmBI => (
            "BsmBI-v2",
            "R0739",
            if high { 6 } else { 3 },
            if high { 60 } else { 30 },
            "42 °C",
        ),
        GoldenGateEnzyme::BbsI => (
            "BbsI-HF",
            if high { "R3539M" } else { "R3539" },
            1,
            if high { 50 } else { 20 },
            "37 °C",
        ),
        GoldenGateEnzyme::SapI => (
            "SapI",
            "R0569",
            if high { 2 } else { 1 },
            if high { 20 } else { 10 },
            "37 °C",
        ),
    };
    let mut stage = Stage::new(index, format!("Golden Gate assembly — {name}"));
    stage.sources.push(Reference::new(
        "M1100",
        "NEBridge Ligase Master Mix",
        "https://www.neb.com/protocols/protocol-for-nebridge-ligase-master-mix-neb-m1100",
    ));
    let mut reagents = vec![
        Reagent::fixed(
            "NEBridge Ligase Master Mix (3×)",
            Rational::integer(if high { 10 } else { 5 }),
            "1×",
        )?,
        Reagent::fixed(
            format!("NEB {name} ({stock})"),
            Rational::integer(volume),
            format!("{units} U"),
        )?,
    ];
    for template in templates {
        let Some(molecule) = source(plan, report, template, index) else {
            stage.unsupported =
                Some("Resolve every Golden Gate substrate before calculating amounts.".into());
            return Ok(stage);
        };
        reagents.push(Reagent::variable(
            source_name(plan, report, template, index),
            dna_mass(
                molecule.sequence.len(),
                Rational::new(1, 20).map_err(arithmetic)?,
            )?,
        ));
    }
    stage.reaction = Some(Reaction::new(ul(if high { 30 } else { 15 })?, reagents)?);
    stage.setup.push(
        "Assemble on ice; mix gently after adding the master mix and restriction enzyme.".into(),
    );
    if templates.len() == 2 && enzyme != GoldenGateEnzyme::BsmBI {
        stage.program.push(Cycle::once(temperature, 900, 900));
    } else {
        let repeat = if templates.len() == 2 {
            15
        } else if templates.len() >= 14 {
            60
        } else {
            30
        };
        let seconds = if high { 300 } else { 60 };
        stage.program.push(Cycle {
            repeat,
            steps: vec![
                Incubation::new(temperature, seconds, seconds),
                Incubation::new("16 °C", seconds, seconds),
            ],
        });
    }
    stage.program.push(Cycle::once("60 °C", 300, 300));
    stage
        .instructions
        .push("Place on ice; proceed to transformation.".into());
    Ok(stage)
}

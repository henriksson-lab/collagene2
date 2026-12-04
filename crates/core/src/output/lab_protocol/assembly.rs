//! Supplier kit reactions for the declared assembly chemistry.
use super::*;
use crate::{
    cloning::{golden_gate::GoldenGateEnzyme, overlap::profiles::OverlapMethod},
    planning::plan::OrientedSource,
};

pub(super) fn overlap(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    fragments: &[OrientedSource],
    method: OverlapMethod,
) -> Result<Stage, Error> {
    if method == OverlapMethod::InFusion {
        return Ok(Stage::unsupported(
            index,
            "In-Fusion assembly",
            "Add the reaction setup for the selected Takara In-Fusion kit.",
        ));
    }
    let (title, catalog, url) = match method {
        OverlapMethod::Gibson => (
            "Gibson assembly",
            "E2611",
            "https://www.neb.com/en/protocols/gibson-assembly-master-mix-assembly",
        ),
        OverlapMethod::HiFi => (
            "NEBuilder HiFi assembly",
            "E2621",
            "https://www.neb.com/en/protocols/nebuilder-hifi-dna-assembly-reaction-protocol",
        ),
        OverlapMethod::InFusion => unreachable!(),
    };
    if !(2..=6).contains(&fragments.len()) {
        return Ok(Stage::unsupported(
            index,
            title,
            "Set up a kit-specific reaction for this fragment count; these defaults cover two to six fragments.",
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
    let weights: Vec<u64> = lengths
        .iter()
        .enumerate()
        .map(|(i, length)| {
            if fragments.len() >= 4 || i == 0 {
                1
            } else if *length < 200 {
                5
            } else {
                2
            }
        })
        .collect();
    let total = if fragments.len() >= 4 {
        Rational::new(fragments.len() as u64, 20).map_err(arithmetic)?
    } else if method == OverlapMethod::Gibson {
        Rational::new(3, 20).map_err(arithmetic)?
    } else {
        Rational::new(1, 10).map_err(arithmetic)?
    };
    let sum = weights.iter().sum::<u64>();
    let mut reagents = vec![Reagent::fixed(
        format!("{title} 2× master mix"),
        Rational::integer(10),
        "1×",
    )?];
    for (i, fragment) in fragments.iter().enumerate() {
        let amount = total
            .checked_mul(Rational::new(weights[i], sum).map_err(arithmetic)?)
            .map_err(arithmetic)?;
        reagents.push(Reagent::variable(
            source_name(plan, report, &fragment.source, index),
            dna_mass(lengths[i], amount)?,
        ));
    }
    stage.reaction = Some(Reaction::new(ul(20)?, reagents)?);
    stage.setup.push("Thaw the master mix on ice, mix gently and briefly centrifuge before assembling the reaction.".into());
    stage.program.push(Cycle::once(
        "50 °C",
        if fragments.len() <= 3 { 900 } else { 3600 },
        if fragments.len() <= 3 { 900 } else { 3600 },
    ));
    stage
        .instructions
        .push("Place on ice after incubation; use the assembly in the transformation step.".into());
    Ok(stage)
}

pub(super) fn golden_gate(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    templates: &[Source],
    enzyme: GoldenGateEnzyme,
) -> Result<Stage, Error> {
    let (catalog, title, temp, url) = match enzyme {
        GoldenGateEnzyme::BsaI => (
            "E1601",
            "NEBridge Golden Gate assembly — BsaI-HFv2",
            "37 °C",
            "https://www.neb.com/en-us/protocols/golden-gate-assembly-protocol-for-using-neb-golden-gate-assembly-mix-e1601",
        ),
        GoldenGateEnzyme::BsmBI => (
            "E1602",
            "NEBridge Golden Gate assembly — BsmBI-v2",
            "42 °C",
            "https://www.neb.com/en-us/protocols/golden-gate-assembly-protocol-for-using-neb-golden-gate-assembly-kit-bsmbi-v2-neb-e1602",
        ),
        GoldenGateEnzyme::BbsI | GoldenGateEnzyme::SapI => {
            return Ok(Stage::unsupported(
                index,
                "Golden Gate assembly",
                "Choose a verified kit reaction for BbsI or SapI; the NEBridge BsaI/BsmBI recipes do not apply.",
            ));
        }
    };
    if templates.len() < 2 {
        return Ok(Stage::unsupported(
            index,
            title,
            "Specify the destination vector and at least one insert for this kit reaction.",
        ));
    }
    let mut stage = Stage::new(index, title);
    stage.sources.push(Reference::new(catalog, title, url));
    let inserts = templates.len() - 1;
    let mut reagents = vec![
        Reagent::fixed("10× T4 DNA Ligase Buffer", Rational::integer(2), "1×")?,
        Reagent::fixed(
            format!("{title} mix"),
            Rational::integer(if inserts <= 10 { 1 } else { 2 }),
            "",
        )?,
    ];
    for template in templates {
        let Some(molecule) = source(plan, report, template, index) else {
            stage.unsupported =
                Some("Resolve the assembly inputs before calculating their amounts.".into());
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
    stage.reaction = Some(Reaction::new(ul(20)?, reagents)?);
    stage.setup.push("Use purified DNA inputs and fresh, fully thawed T4 ligase buffer; mix the buffer well to dissolve any precipitate.".into());
    stage.setup.push("The NEBridge kit supplies both its restriction enzyme and ligase; shared free-enzyme choices do not replace the kit contents.".into());
    if inserts == 1 {
        stage.program.push(Cycle::once(temp, 300, 300));
    } else {
        let seconds = if inserts <= 10 { 60 } else { 300 };
        stage.program.push(Cycle {
            repeat: 30,
            steps: vec![
                Incubation::new(temp, seconds, seconds),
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

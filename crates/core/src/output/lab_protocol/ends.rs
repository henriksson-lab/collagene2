//! End processing, oligonucleotide annealing and conventional ligation recipes.
use super::*;
use crate::{
    chemistry::{DuplexSummary, EndRepairMethod, EndTreatment, Polarity},
    cloning::ligation::tailing::TailingBase,
    planning::{
        plan::OrientedSource,
        workflow::lab_settings::{Kinase, Ligase, Phosphatase},
    },
};

fn fraction(n: u64, d: u64) -> Result<Rational, Error> {
    Rational::new(n, d).map_err(arithmetic)
}
fn length(
    plan: &DesignPlan,
    report: &VerificationReport,
    template: &Source,
    index: usize,
) -> usize {
    source(plan, report, template, index).map_or(0, |m| m.sequence.len())
}
fn ends(
    plan: &DesignPlan,
    report: &VerificationReport,
    template: &Source,
    index: usize,
) -> Option<DuplexSummary> {
    let molecule = source(plan, report, template, index)?;
    serde_json::from_str(molecule.metadata.get("duplex_model")?).ok()
}

pub(super) fn treatment(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    treatment: EndTreatment,
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let dna = source_name(plan, report, template, index);
    let mut stage = Stage::new(
        index,
        match treatment {
            EndTreatment::Phosphorylate => "Phosphorylate DNA ends",
            EndTreatment::Dephosphorylate => "Dephosphorylate DNA ends",
        },
    );
    let (total, reagents, program, reference) = match treatment {
        EndTreatment::Phosphorylate => match settings.kinase {
            Kinase::NebT4 => (
                50,
                vec![
                    Reagent::variable(dna, "Up to 300 pmol 5′ ends"),
                    Reagent::fixed("10× T4 PNK Reaction Buffer", Rational::integer(5), "1×")?,
                    Reagent::fixed("ATP (10 mM)", Rational::integer(5), "1 mM")?,
                    Reagent::fixed("NEB T4 PNK (10 U/µL)", Rational::integer(1), "10 U")?,
                ],
                vec![
                    Cycle::once("37 °C", 1800, 1800),
                    Cycle::once("65 °C", 1200, 1200),
                ],
                Reference::new(
                    "M0201",
                    "NEB T4 PNK phosphorylation",
                    "https://www.neb.com/en-gb/protocols/non-radioactive-phosphorylation-with-t4-pnk-or-pnk3-phosphatase-minus",
                ),
            ),
            Kinase::ThermoT4 => (
                20,
                vec![
                    Reagent::variable(dna, "1–20 pmol 5′ ends (double-stranded DNA)"),
                    Reagent::fixed("10× T4 PNK Buffer A", Rational::integer(2), "1×")?,
                    Reagent::fixed("ATP (10 mM)", Rational::integer(2), "1 mM")?,
                    Reagent::fixed("Thermo T4 PNK (10 U/µL)", Rational::integer(1), "10 U")?,
                ],
                vec![
                    Cycle::once("37 °C", 1200, 1200),
                    Cycle::once("75 °C", 600, 600),
                ],
                Reference::new(
                    "EK0031",
                    "Thermo Fisher T4 PNK",
                    "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0011986_T4_Polynucleotide_Kinase_UG.pdf",
                ),
            ),
        },
        EndTreatment::Dephosphorylate => match settings.phosphatase {
            Phosphatase::NebQuickCip => (
                20,
                vec![
                    Reagent::variable(dna, "1 pmol DNA ends"),
                    Reagent::fixed("10× rCutSmart Buffer", Rational::integer(2), "1×")?,
                    Reagent::fixed("NEB Quick CIP", Rational::integer(1), "5 U")?,
                ],
                vec![
                    Cycle::once("37 °C", 600, 600),
                    Cycle::once("80 °C", 120, 120),
                ],
                Reference::new(
                    "M0525",
                    "NEB Quick CIP dephosphorylation",
                    "https://www.neb.com/en-fr/protocols/protocol-for-dephosphorylation-of-5-ends-of-dna-using-quick-cip-neb-m0525",
                ),
            ),
            Phosphatase::ThermoFastAp => (
                20,
                vec![
                    Reagent::variable(dna, "1 µg DNA"),
                    Reagent::fixed("10× FastAP Buffer", Rational::integer(2), "1×")?,
                    Reagent::fixed("Thermo FastAP (1 U/µL)", Rational::integer(1), "1 U")?,
                ],
                vec![
                    Cycle::once("37 °C", 600, 600),
                    Cycle::once("75 °C", 300, 300),
                ],
                Reference::new(
                    "EF0651",
                    "Thermo Fisher FastAP",
                    "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012876_FastAP_Thermo_Alkaline_Phosphatase_ef0651_UG.pdf",
                ),
            ),
        },
    };
    stage.reaction = Some(Reaction::new(ul(total)?, reagents)?);
    stage.program = program;
    stage.sources.push(reference);
    stage
        .setup
        .push("Mix gently and spin briefly before incubation.".into());
    Ok(stage)
}

pub(super) fn repair(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    method: EndRepairMethod,
) -> Result<Stage, Error> {
    if method != EndRepairMethod::Blunt {
        let compatible = ends(plan, report, template, index)
            .and_then(|summary| summary.ends)
            .is_some_and(|(left, right)| {
                let forbidden = if method == EndRepairMethod::FillFivePrimeOverhangs {
                    Polarity::ThreePrime
                } else {
                    Polarity::FivePrime
                };
                left.polarity != forbidden && right.polarity != forbidden
            });
        if !compatible {
            return Ok(Stage::unsupported(
                index,
                "Repair DNA ends",
                "Choose end-repair conditions that preserve the other overhangs.",
            ));
        }
    }
    let mut stage = Stage::new(index, "Blunt DNA ends — T4 DNA polymerase");
    stage.sources.push(Reference::new("M0203","NEB T4 DNA polymerase blunting","https://www.neb.com/en-us/protocols/protocol-for-blunting-ends-by-3-overhang-removal-and-fill-in-of-3-recessed-5-overhang-ends-using1"));
    stage.reaction = Some(Reaction::new(
        ul(20)?,
        vec![
            Reagent::variable(source_name(plan, report, template, index), "1 µg DNA"),
            Reagent::fixed("10× NEBuffer r2.1", Rational::integer(2), "1×")?,
            Reagent::fixed("dNTP mix (10 mM each)", fraction(1, 5)?, "100 µM each")?,
            Reagent::fixed("NEB T4 DNA polymerase (3 U/µL)", fraction(1, 3)?, "1 U")?,
        ],
    )?);
    stage.setup.push(
        "Assemble on ice; use a working dilution if needed to pipette ⅓ µL of enzyme accurately."
            .into(),
    );
    stage.program.push(Cycle::once("12 °C", 900, 900));
    stage
        .instructions
        .extend(["Add EDTA to 10 mM final, then incubate at 75 °C for 20 minutes.".into()]);
    cleanup(&mut stage, length(plan, report, template, index));
    Ok(stage)
}

pub(super) fn ligation(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    fragments: &[OrientedSource],
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let mut stage = Stage::new(index, "Ligate DNA");
    if fragments.is_empty() {
        return Ok(Stage::unsupported(
            index,
            "Ligate DNA",
            "Add the DNA fragments to ligate.",
        ));
    }
    let sticky = fragments.iter().all(|fragment| {
        ends(plan, report, &fragment.source, index)
            .and_then(|s| s.ends)
            .is_some_and(|(left, right)| {
                left.polarity != Polarity::Blunt
                    && right.polarity != Polarity::Blunt
                    && left.overhang.len() > 1
                    && right.overhang.len() > 1
            })
    });
    let first_length = length(plan, report, &fragments[0].source, index);
    let mut reagents = Vec::new();
    for (position, fragment) in fragments.iter().enumerate() {
        let amount = if fragments.len() > 2 {
            "Set the molar ratio for this multi-fragment ligation".into()
        } else if position == 0 {
            "50 ng".into()
        } else if first_length > 0 {
            let ng = Rational::integer(150)
                .checked_mul(fraction(
                    length(plan, report, &fragment.source, index) as u64,
                    first_length as u64,
                )?)
                .map_err(arithmetic)?;
            format!("{} ng (3:1 molar ratio to first DNA)", format_number(ng))
        } else {
            "3:1 molar ratio to first DNA".into()
        };
        reagents.push(Reagent::variable(
            source_name(plan, report, &fragment.source, index),
            amount,
        ));
    }
    let (total, seconds, reference) = match settings.ligase {
        Ligase::NebT4 => {
            reagents.extend([
                Reagent::fixed("10× T4 DNA Ligase Buffer", Rational::integer(2), "1×")?,
                Reagent::fixed(
                    "NEB T4 DNA ligase (400 U/µL)",
                    Rational::integer(1),
                    "400 U",
                )?,
            ]);
            (
                20,
                if sticky { 600 } else { 7200 },
                Reference::new(
                    "M0202",
                    "NEB T4 DNA ligation",
                    "https://www.neb.com/en/protocols/dna-ligation-with-t4-dna-ligase-m0202",
                ),
            )
        }
        Ligase::ThermoT4 => {
            let total = if fragments.len() == 1 { 50 } else { 20 };
            reagents.push(Reagent::fixed(
                "10× T4 DNA Ligase Buffer",
                Rational::integer(total / 10),
                "1×",
            )?);
            let dose = if sticky && fragments.len() != 1 {
                fraction(1, 5)?
            } else {
                Rational::integer(1)
            };
            reagents.push(Reagent::fixed(
                "Thermo T4 DNA ligase (5 Weiss U/µL)",
                dose,
                if sticky && fragments.len() != 1 {
                    "1 Weiss U"
                } else {
                    "5 Weiss U"
                },
            )?);
            if !sticky && fragments.len() != 1 {
                reagents.push(Reagent::fixed(
                    "PEG 4000 (50% w/v)",
                    Rational::integer(2),
                    "5% w/v",
                )?);
            }
            (
                total,
                if sticky || fragments.len() == 1 {
                    600
                } else {
                    3600
                },
                Reference::new(
                    "EL0011",
                    "Thermo Fisher T4 DNA ligase",
                    "https://www.thermofisher.com/TFS-Assets/LSG/manuals/MAN0011987_T4_DNA_Ligase_5_Weiss_1000_Weiss_U_UG.pdf",
                ),
            )
        }
    };
    stage.setup.push("Thaw the ligase buffer completely and mix it well. Add ligase last, mix gently and spin briefly.".into());
    if fragments.len() > 2 {
        stage.unsupported =
            Some("Set the DNA molar ratios for this multi-fragment ligation.".into());
    }
    stage.reaction = Some(Reaction::new(ul(total)?, reagents)?);
    stage.program.push(Cycle::once(
        if settings.ligase == Ligase::ThermoT4 {
            "22 °C"
        } else {
            "Room temperature"
        },
        seconds,
        seconds,
    ));
    stage.sources.push(reference);
    if settings.ligase == Ligase::ThermoT4 && !sticky && fragments.len() != 1 {
        cleanup(
            &mut stage,
            length(plan, report, &fragments[0].source, index),
        );
    }
    Ok(stage)
}

pub(super) fn tail(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    base: TailingBase,
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let direct_pcr = matches!(template,Source::Step(previous) if matches!(plan.steps.get(*previous),Some(Operation::Pcr {..}|Operation::PcrWithMismatches {..})));
    tail_prepared(
        index,
        source_name(plan, report, template, index),
        length(plan, report, template, index),
        base,
        settings,
        direct_pcr,
    )
}

pub(super) fn tail_prepared(
    index: usize,
    label: String,
    length: usize,
    base: TailingBase,
    settings: &LabSettings,
    direct_pcr: bool,
) -> Result<Stage, Error> {
    if base != TailingBase::A {
        return Ok(Stage::unsupported(
            index,
            &format!("Add 3′ {} tails", base.as_str()),
            "Add a validated single-nucleotide tailing recipe for this base.",
        ));
    }
    let mut stage = Stage::new(index, "Add 3′ A tails");
    if settings.pcr_polymerase.adds_a_overhang() && direct_pcr {
        stage.sources.push(Reference::new("K1071","Thermo Fisher DreamTaq PCR","https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012702_DreamTaq_K1071_UG.pdf"));
        stage.setup.push(format!(
            "Continue with {} in the same PCR tube; add no further reagents.",
            label
        ));
        stage
            .program
            .extend([Cycle::once("72 °C", 300, 900), Cycle::once("4 °C", 0, 0)]);
    } else {
        stage.sources.push(Reference::new(
            "M0267",
            "NEB A-tailing with Taq polymerase",
            "https://www.neb.com/protocols/a-tailing-with-taq-polymerase",
        ));
        stage
            .setup
            .push("Use purified DNA; remove any proofreading polymerase before A-tailing.".into());
        stage.reaction = Some(Reaction::new(
            ul(50)?,
            vec![
                Reagent::variable(label, "Purified DNA"),
                Reagent::fixed("10× ThermoPol Reaction Buffer", Rational::integer(5), "1×")?,
                Reagent::fixed("dATP (1 mM working stock)", Rational::integer(10), "200 µM")?,
                Reagent::fixed("NEB Taq DNA polymerase", fraction(1, 5)?, "1 U")?,
            ],
        )?);
        stage.program.push(Cycle::once("72 °C", 1200, 1200));
    }
    if settings.pcr_polymerase.adds_a_overhang()
        && direct_pcr
        && settings.pcr_cleanup
            == crate::planning::workflow::lab_settings::PcrCleanup::GelExtraction
    {
        stage.instructions.push(format!(
            "Recover the {} bp band and measure the DNA concentration.",
            length
        ));
    } else {
        cleanup(&mut stage, length);
    }
    Ok(stage)
}

pub(super) fn anneal(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    top: &Source,
    bottom: &Source,
) -> Result<Stage, Error> {
    let mut stage = Stage::new(index, "Anneal oligonucleotides");
    stage.sources.push(Reference::new(
        "B7202",
        "NEB oligonucleotide annealing",
        "https://www.neb.com/en/tools-and-resources/usage-guidelines/cloning-guide",
    ));
    stage.reaction = Some(Reaction::new(
        ul(50)?,
        vec![
            Reagent::fixed(
                format!(
                    "{} (100 µM working stock)",
                    source_name(plan, report, top, index)
                ),
                Rational::integer(10),
                "20 µM",
            )?,
            Reagent::fixed(
                format!(
                    "{} (100 µM working stock)",
                    source_name(plan, report, bottom, index)
                ),
                Rational::integer(10),
                "20 µM",
            )?,
            Reagent::fixed("10× NEBuffer r2.1", Rational::integer(5), "1×")?,
        ],
    )?);
    stage.program.push(Cycle::once("95 °C", 300, 300));
    stage.instructions.push(
        "Allow the tube to cool slowly to room temperature to anneal the oligonucleotides.".into(),
    );
    Ok(stage)
}

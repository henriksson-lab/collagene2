//! Supplier-specific ready-mix PCR recipes; no proprietary buffer Ta is inferred.
use super::*;
use crate::{planning::workflow::lab_settings::PcrPolymerase, sequence::analysis::Primer};
struct Profile {
    catalog: &'static str,
    url: &'static str,
    total: u64,
    primer_final: Rational,
    template: &'static str,
    initial_temp: &'static str,
    initial_seconds: u32,
    cycles: u16,
    denature_temp: &'static str,
    denature_seconds: u32,
    anneal: &'static str,
    anneal_seconds: u32,
    extension_min: u32,
    extension_max: u32,
    final_min: u32,
    final_max: u32,
}
fn profile(enzyme: PcrPolymerase) -> Profile {
    let mut profile = Profile {
        catalog: "M0492",
        url: "https://www.neb.com/en/protocols/protocol-for-q5-high-fidelity-2x-master-mix-m0492",
        total: 50,
        primer_final: Rational::new(1, 2).expect("fixed fraction"),
        template: "Plasmid-derived: 1 pg–10 ng; genomic: 1–1,000 ng",
        initial_temp: "98 °C",
        initial_seconds: 30,
        cycles: 30,
        denature_temp: "98 °C",
        denature_seconds: 10,
        anneal: "Ta — choose for Q5",
        anneal_seconds: 20,
        extension_min: 20,
        extension_max: 30,
        final_min: 120,
        final_max: 120,
    };
    match enzyme {
        PcrPolymerase::NebQ5MasterMix => (),
        PcrPolymerase::NebQ5HotStartMasterMix => {
            profile.catalog = "M0494";
            profile.url = "https://www.neb.com/en/protocols/protocol-for-q5-hot-start-high-fidelity-2x-master-mix-m0494";
        }
        PcrPolymerase::NebPhusionHfMasterMix => {
            profile.catalog = "M0531";
            profile.url = "https://www.neb.com/en/protocols/protocol-phusion-high-fidelity-pcr-master-mix-with-hf-buffer-m0531";
            profile.template = "Plasmid-derived: 1 pg–10 ng; genomic: 50–250 ng";
            profile.anneal = "Ta — choose for Phusion HF";
            profile.extension_min = 15;
            profile.final_min = 300;
            profile.final_max = 600;
        }
        PcrPolymerase::ThermoPhusionHfMasterMix => {
            profile.catalog = "F-531";
            profile.url = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012771_Phusion_HiFi_PCR_MasterMix_100rxn_UG.pdf";
            profile.template = "Plasmid-derived: 1 pg–10 ng; genomic: 50–250 ng";
            profile.anneal = "Ta — choose for Phusion HF";
            profile.extension_min = 15;
            profile.final_min = 300;
            profile.final_max = 600;
        }
        PcrPolymerase::ThermoPlatinumSuperFiIIMasterMix => {
            profile.catalog = "12368010";
            profile.url = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018860_Platinum_SuperFi_II_PCR_MM_UG.pdf";
            profile.template = "Plasmid-derived: 0.1–10 ng; genomic: 5–100 ng";
            profile.anneal = "60 °C";
            profile.anneal_seconds = 10;
            profile.extension_min = 15;
            profile.final_min = 300;
            profile.final_max = 300;
        }
        PcrPolymerase::ThermoDreamTaqMasterMix => {
            profile.catalog = "K1071";
            profile.url = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012702_DreamTaq_K1071_UG.pdf";
            profile.template = "10 pg–1,000 ng";
            profile.initial_temp = "95 °C";
            profile.initial_seconds = 180;
            profile.denature_temp = "95 °C";
            profile.denature_seconds = 30;
            profile.anneal = "Ta = lower primer Tm − 5 °C";
            profile.anneal_seconds = 30;
            profile.extension_min = 60;
            profile.extension_max = 60;
            profile.final_min = 300;
            profile.final_max = 900;
        }
        PcrPolymerase::KapaHiFiHotStartReadyMix => {
            profile.catalog = "KK2601";
            profile.url = "https://rochesequencingstore.com/wp-content/uploads/2023/02/KAPA-HiFi-HotStart-ReadyMix-PCR-Kit-Technical-Data-Sheet_v14-22.pdf";
            profile.total = 25;
            profile.primer_final = Rational::new(3, 10).expect("fixed fraction");
            profile.template = "Plasmid-derived: 0.1–1 ng; genomic: 10–100 ng";
            profile.initial_temp = "95 °C";
            profile.initial_seconds = 180;
            profile.cycles = 25;
            profile.denature_seconds = 20;
            profile.anneal = "65 °C";
            profile.anneal_seconds = 15;
            profile.extension_min = 30;
            profile.extension_max = 60;
            profile.final_min = 60;
            profile.final_max = 60;
        }
    }
    profile
}
fn extension(length: usize, rate: u32) -> Result<u32, Error> {
    let seconds = (length as u64)
        .checked_mul(u64::from(rate))
        .and_then(|n| n.checked_add(999))
        .ok_or(Error::TooLarge)?
        / 1000;
    u32::try_from(seconds.max(10)).map_err(|_| Error::TooLarge)
}
pub(super) fn stage(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    forward: &Primer,
    reverse: &Primer,
    settings: &LabSettings,
) -> Result<Stage, Error> {
    let Some(product) = report.product(index) else {
        return Ok(Stage::unsupported(
            index,
            "PCR",
            "Resolve the PCR product before calculating its cycling program.",
        ));
    };
    let polymerase = settings.pcr_polymerase;
    let profile = profile(polymerase);
    let mut stage = Stage::new(index, format!("PCR — {}", polymerase.label()));
    stage.sources.push(Reference::new(
        profile.catalog,
        polymerase.label(),
        profile.url,
    ));
    let primer_volume = Rational::integer(profile.total)
        .checked_mul(profile.primer_final)
        .and_then(|n| n.checked_div(Rational::integer(10)))
        .map_err(arithmetic)?;
    stage.reaction = Some(Reaction::new(
        ul(profile.total)?,
        vec![
            Reagent::fixed(
                polymerase.label(),
                Rational::new(profile.total, 2).map_err(arithmetic)?,
                "1×",
            )?,
            Reagent::fixed(
                format!("{} (10 µM working stock)", forward.name),
                primer_volume,
                format!("{} µM final", format_number(profile.primer_final)),
            )?,
            Reagent::fixed(
                format!("{} (10 µM working stock)", reverse.name),
                primer_volume,
                format!("{} µM final", format_number(profile.primer_final)),
            )?,
            Reagent::variable(source_name(plan, report, template, index), profile.template),
        ],
    )?);
    let start_text = if polymerase == PcrPolymerase::NebQ5HotStartMasterMix {
        "Mix the PCR reagents gently; this hot-start formulation needs no separate activation incubation."
    } else if matches!(
        polymerase,
        PcrPolymerase::NebPhusionHfMasterMix | PcrPolymerase::ThermoPhusionHfMasterMix
    ) {
        "Assemble on ice and add the Phusion master mix last. Mix gently and spin briefly."
    } else {
        "Assemble the PCR reaction on ice, mix gently and spin briefly."
    };
    stage.setup.push(start_text.into());
    if matches!(
        polymerase,
        PcrPolymerase::NebQ5MasterMix
            | PcrPolymerase::NebQ5HotStartMasterMix
            | PcrPolymerase::NebPhusionHfMasterMix
    ) {
        stage.sources.push(Reference::new(
            "",
            "NEB annealing-temperature calculator",
            "https://tmcalculator.neb.com/",
        ));
        stage.setup.push("Set Ta using the selected polymerase and the template-binding primer sequences in the NEB calculator.".into());
    } else if polymerase == PcrPolymerase::ThermoPhusionHfMasterMix {
        stage.sources.push(Reference::new(
            "",
            "Thermo Fisher annealing-temperature calculator",
            "https://www.thermofisher.com/tmcalculator",
        ));
        stage.setup.push(
            "Set Ta for Phusion HF with the Thermo Fisher calculator or a temperature gradient."
                .into(),
        );
    } else if polymerase == PcrPolymerase::ThermoDreamTaqMasterMix {
        stage.setup.push("Set Ta five degrees below the lower template-binding primer Tm; use a gradient if necessary.".into());
    }
    let mut low = extension(product.sequence.len(), profile.extension_min)?;
    let mut high = extension(product.sequence.len(), profile.extension_max)?;
    if polymerase == PcrPolymerase::KapaHiFiHotStartReadyMix && product.sequence.len() <= 1000 {
        low = 15;
        high = 15;
    }
    let extension_temp =
        if polymerase == PcrPolymerase::ThermoDreamTaqMasterMix && product.sequence.len() > 6000 {
            "68 °C"
        } else {
            "72 °C"
        };
    stage.program = vec![
        Cycle::once(
            profile.initial_temp,
            profile.initial_seconds,
            profile.initial_seconds,
        ),
        Cycle {
            repeat: profile.cycles,
            steps: vec![
                Incubation::new(
                    profile.denature_temp,
                    profile.denature_seconds,
                    profile.denature_seconds,
                ),
                Incubation::new(
                    profile.anneal,
                    profile.anneal_seconds,
                    profile.anneal_seconds,
                ),
                Incubation::new(extension_temp, low, high),
            ],
        },
    ];
    if polymerase.adds_a_overhang() {
        stage.instructions.push(
            "Continue in the same PCR tube with the declared A-tailing/final-extension step."
                .into(),
        );
    } else {
        let final_seconds = if polymerase == PcrPolymerase::KapaHiFiHotStartReadyMix {
            extension(product.sequence.len(), 60)?.max(60)
        } else {
            profile.final_min
        };
        stage.program.push(Cycle::once(
            "72 °C",
            final_seconds,
            if polymerase == PcrPolymerase::KapaHiFiHotStartReadyMix {
                final_seconds
            } else {
                profile.final_max
            },
        ));
        stage.program.push(Cycle::once("4 °C", 0, 0));
        cleanup(&mut stage, product.sequence.len());
    }
    Ok(stage)
}

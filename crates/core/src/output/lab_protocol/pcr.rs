//! Supplier-specific PCR recipes using the same binding/Ta projection as the editor.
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

            profile.extension_min = 15;
            profile.final_min = 300;
            profile.final_max = 600;
        }
        PcrPolymerase::ThermoPhusionHfMasterMix => {
            profile.catalog = "F-531";
            profile.url = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012771_Phusion_HiFi_PCR_MasterMix_100rxn_UG.pdf";
            profile.template = "Plasmid-derived: 1 pg–10 ng; genomic: 50–250 ng";

            profile.extension_min = 15;
            profile.final_min = 300;
            profile.final_max = 600;
        }
        PcrPolymerase::ThermoPlatinumSuperFiIIMasterMix => {
            profile.catalog = "12368010";
            profile.url = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018860_Platinum_SuperFi_II_PCR_MM_UG.pdf";
            profile.template = "Plasmid-derived: 0.1–10 ng; genomic: 5–100 ng";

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
    analyses: &crate::planning::workflow::primer_analysis::Frame<'_>,
) -> Result<Stage, Error> {
    let Some(product) = report.product(index) else {
        return Ok(Stage::unsupported(
            index,
            "PCR",
            "Resolve the PCR product before calculating its cycling program.",
        ));
    };
    stage_for_product(
        plan, report, index, template, forward, reverse, analyses, product,
    )
}

/// The TOPO engine already retains its exact preparatory PCR product. Reuse
/// the same recipe renderer without pretending it is the final TOPO contour.
pub(super) fn stage_for_product(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    template: &Source,
    forward: &Primer,
    reverse: &Primer,
    analyses: &crate::planning::workflow::primer_analysis::Frame<'_>,
    product: &Molecule,
) -> Result<Stage, Error> {
    let workflow = analyses.workflow();
    let settings = &workflow.lab_settings;
    let binding = match plan.steps.get(index) {
        Some(Operation::Pcr { binding, .. }) => binding.clone(),
        _ => None,
    };
    let polymerase = settings.pcr_polymerase;
    let profile = profile(polymerase);
    let target = source_name(plan, report, template, index);
    let target = if let Some(binding) = &binding {
        let source_length = source(plan, report, template, index)
            .map(|molecule| molecule.sequence.len())
            .unwrap_or(0);
        if source_length > 0 && (binding.start != 0 || binding.end != source_length) {
            let end = binding.end.saturating_sub(1) % source_length + 1;
            format!(
                "{} ({}–{end})",
                source_name(plan, report, template, index),
                binding.start + 1
            )
        } else {
            target
        }
    } else {
        target
    };
    let title = format!("PCR of {target}");
    let (a, b) = if matches!(
        plan.steps.get(index),
        Some(Operation::Pcr {
            template_strand: crate::chemistry::Strand::Bottom,
            ..
        })
    ) {
        (reverse, forward)
    } else {
        (forward, reverse)
    };
    let binding_options = match plan.steps.get(index) {
        Some(Operation::PcrWithMismatches { options, .. }) => options.binding.clone(),
        _ => Default::default(),
    };
    let Some(template_sequence) = source(plan, report, template, index) else {
        return Ok(Stage::unsupported(
            index,
            &title,
            "PCR template is unavailable.",
        ));
    };
    let forward_analysis = crate::planning::workflow::preparation::OrderedPrimer::from_primer(a)
        .map_err(Error::Format)?;
    let reverse_analysis = crate::planning::workflow::preparation::OrderedPrimer::from_primer(b)
        .map_err(Error::Format)?;
    let analysis = match analyses.analyze_template(
        template,
        &binding,
        &forward_analysis,
        &reverse_analysis,
        template_sequence,
        &binding_options,
    ) {
        Ok(analysis) => analysis,
        Err(error) => return Ok(Stage::unsupported(index, &title, &error)),
    };
    let Some(annealing) = analysis.annealing_temperature(settings) else {
        return Ok(Stage::unsupported(
            index,
            &title,
            &format!("Set the annealing temperature for {title}."),
        ));
    };
    let mut stage = Stage::new(index, title);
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
    let start_text = if matches!(
        polymerase,
        PcrPolymerase::NebPhusionHfMasterMix | PcrPolymerase::ThermoPhusionHfMasterMix
    ) {
        "Assemble on ice, adding the Phusion master mix last."
    } else {
        "Assemble on ice."
    };
    stage.setup.push(start_text.into());
    if let Some(url) = polymerase.calculator_url() {
        stage.sources.push(Reference::new(
            "",
            if url.contains("neb.com") {
                "NEB Tm Calculator"
            } else {
                "Thermo Fisher Tm calculator"
            },
            url,
        ));
    }
    if annealing.estimated && polymerase != PcrPolymerase::ThermoDreamTaqMasterMix {
        stage.sources.push(Reference::new("","Q5/Phusion annealing-temperature estimate","https://support.snapgene.com/hc/en-us/articles/10242720499220-Can-I-configure-SnapGene-to-show-primer-Tm-values-suitable-for-PCR-polymerases-such-as-Phusion-Phire-and-Q5"));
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
                    annealing.label(),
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
        let parental_treatment = matches!(
            plan.steps.get(index),
            Some(Operation::Pcr {
                parental_template_treatment: Some(_),
                ..
            })
        );
        if !parental_treatment {
            if settings.pcr_cleanup
                == crate::planning::workflow::lab_settings::PcrCleanup::GelExtraction
            {
                stage.instructions.push(format!(
                    "Recover the {} bp band and measure the DNA concentration.",
                    product.sequence.len()
                ));
            } else {
                cleanup(&mut stage, product.sequence.len());
            }
        }
    }
    Ok(stage)
}

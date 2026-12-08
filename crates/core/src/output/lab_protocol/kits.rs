//! Practical kit instructions for already declared TOPO and Gateway chemistry.
use super::*;
use crate::cloning::{
    recombination::{self, reference::Reaction as GatewayReaction},
    topo::{
        self, MaterialRecipe,
        physical::{Geometry, Step},
    },
};
use crate::planning::plan::TopoSource;

pub(super) fn topo_stage_count(request: &topo::Request) -> usize {
    1 + request
        .recipe
        .materials
        .iter()
        .map(|material| match material {
            MaterialRecipe::ExactPcr { tail, .. } => 1 + usize::from(tail.is_some()),
            _ => 0,
        })
        .sum::<usize>()
}

pub(super) fn topo(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    sources: &[TopoSource],
    request: &topo::Request,
    analyses: &crate::planning::workflow::primer_analysis::Frame<'_>,
) -> Result<Vec<Stage>, Error> {
    let workflow = analyses.workflow();
    let directional=request.steps.iter().any(|step|matches!(step,Step::Transfer(transfer) if transfer.geometry==Geometry::DirectionalCacc));
    let ta = request.steps.iter().any(
        |step| matches!(step,Step::Transfer(transfer) if transfer.geometry==Geometry::ThreePrimeTA),
    );
    if directional == ta {
        return Err(bad(
            "Choose a TA or directional CACC TOPO preparation for kit instructions.",
        ));
    }
    let fresh = report
        .step_reports
        .iter()
        .find(|entry| entry.step_index == index)
        .and_then(|entry| entry.topo())
        .ok_or_else(|| bad("Resolve the TOPO preparation before exporting its protocol."))?;
    let mut stages = Vec::new();
    let mut inserts = Vec::new();
    let mut vector = "TOPO-activated vector".to_string();
    for material in &request.recipe.materials {
        match material {
            MaterialRecipe::Prepared { strands, .. } => {
                if let Some(role) = strands
                    .first()
                    .and_then(|strand| strand.segments.first())
                    .map(|segment| &segment.source_role)
                {
                    if let Some(binding) = sources.iter().find(|binding| &binding.role == role) {
                        let name = source_name(plan, report, &binding.source, index);
                        if strands.iter().any(|strand| {
                            matches!(
                                strand.three_prime,
                                topo::physical::ThreePrime::Phosphotyrosyl { .. }
                            )
                        }) {
                            vector = format!("TOPO-activated {name}");
                        } else {
                            inserts.push(name);
                        }
                    }
                }
            }
            MaterialRecipe::ExactPcr {
                material_id,
                template_role,
                forward,
                reverse,
                tail,
            } => {
                if workflow.lab_settings.pcr_cleanup
                    == crate::planning::workflow::lab_settings::PcrCleanup::DpnI
                {
                    return Err(bad(
                        "Choose purification or gel purification for this TOPO PCR preparation.",
                    ));
                }
                let binding = sources
                    .iter()
                    .find(|binding| binding.role == *template_role)
                    .ok_or_else(|| bad("TOPO PCR template binding is unavailable."))?;
                let strand_indices = fresh
                    .preparation
                    .substrates
                    .strands
                    .iter()
                    .enumerate()
                    .filter(|(_, strand)| {
                        strand.role == *material_id && strand.id.ends_with("/top")
                    })
                    .map(|(index, _)| index)
                    .collect::<Vec<_>>();
                let [strand_index] = strand_indices.as_slice() else {
                    return Err(bad("TOPO PCR material is not uniquely bound."));
                };
                let length = fresh
                    .preparation
                    .maps
                    .iter()
                    .find_map(|mapping| {
                        if mapping.strand != *strand_index {
                            return None;
                        }
                        match &mapping.origin {
                            topo::Origin::ExactPcrCopy { reverse: false, .. } => {
                                Some(mapping.length)
                            }
                            _ => None,
                        }
                    })
                    .ok_or_else(|| bad("TOPO PCR preparation has no exact product mapping."))?;
                let bases = fresh.preparation.substrates.strands[*strand_index]
                    .sequence
                    .as_str()
                    .get(..length)
                    .ok_or_else(|| bad("TOPO PCR product bounds are inconsistent."))?;
                let product = Molecule::dna(
                    format!("{material_id} PCR product"),
                    bases,
                    collagene_model::Topology::Linear,
                )?;
                stages.push(pcr::stage_for_product(
                    plan,
                    report,
                    index,
                    &binding.source,
                    forward,
                    reverse,
                    analyses,
                    &product,
                )?);
                let mut label = format!(
                    "{} (step {})",
                    product.name,
                    laboratory_first_stage(plan, index) + stages.len() - 1
                );
                if let Some(base) = tail {
                    stages.push(ends::tail_prepared(
                        index,
                        label,
                        product.sequence.len(),
                        *base,
                        &workflow.lab_settings,
                        true,
                    )?);
                    label = format!(
                        "{}-tailed {} (step {})",
                        base.as_str(),
                        product.name,
                        laboratory_first_stage(plan, index) + stages.len() - 1
                    );
                }
                inserts.push(label);
            }
            MaterialRecipe::SavedGraph { .. } => (),
        }
    }
    if inserts.len() != 1 {
        return Err(bad(
            "The standard TOPO kit reaction requires one declared PCR insert.",
        ));
    }
    let title = if directional {
        "Directional TOPO cloning"
    } else {
        "TOPO TA cloning"
    };
    let url = if directional {
        "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/pentr_dtopo_man.pdf"
    } else {
        "https://www.thermofisher.com/us/en/home/references/protocols/nucleic-acid-amplification-and-expression-profiling/pcr-protocol/cloning-of-taq-polymerase-amplified-pcr-products.html"
    };
    let mut stage = Stage::new(index, format!("{title} of {}", plan.name));
    stage.sources.push(Reference::new(
        if directional { "K2400-20" } else { "K4500" },
        title,
        url,
    ));
    stage.reaction = Some(Reaction::new(
        ul(6)?,
        vec![
            Reagent::fixed(vector, Rational::integer(1), "Supplied activated vector")?,
            Reagent::fixed(
                "TOPO Salt Solution",
                Rational::integer(1),
                "1×; chemical transformation",
            )?,
            Reagent::variable(
                inserts.remove(0),
                if directional {
                    "0.5–4 µL; 0.5:1–2:1 molar insert:vector"
                } else {
                    "0.5–4 µL fresh A-tailed PCR product"
                },
            ),
        ],
    )?);
    stage.setup.push("Mix gently.".into());
    stage
        .program
        .push(Cycle::once("Room temperature (22–23 °C)", 300, 300));
    stage
        .instructions
        .push("Place on ice; proceed to chemical transformation.".into());
    stages.push(stage);
    Ok(stages)
}

fn gateway_destination<'a>(
    report: &VerificationReport,
    index: usize,
    selection: &recombination::Selection,
    sources: &'a [TopoSource],
    family: recombination::reference::Family,
) -> Option<&'a Source> {
    let mut selected = None;
    for entry in &report.step_reports {
        if entry.step_index != index {
            continue;
        }
        let Some(physical) = entry.physical_recombination() else {
            continue;
        };
        let sites = match &physical.reference.batch {
            recombination::physical::ReferenceBatch::TwoParent(batch) => batch
                .reference
                .candidates
                .get(selection.candidate_id)?
                .sites
                .to_vec(),
            recombination::physical::ReferenceBatch::MultiSite(batch) => batch
                .reference
                .candidates
                .get(selection.candidate_id)?
                .sites
                .clone(),
        };
        let roles = physical
            .sources
            .iter()
            .map(|source| source.role.clone())
            .collect::<Vec<_>>();
        selected = Some((sites, roles));
        break;
    }
    if selected.is_none() {
        for entry in &report.reference_step_reports {
            if entry.step_index != index {
                continue;
            }
            let crate::verification::evidence::ReferenceStepEvidence::MultiSiteRecombination {
                batch,
                ..
            } = &entry.evidence;
            let sites = batch
                .reference
                .candidates
                .get(selection.candidate_id)?
                .sites
                .clone();
            let roles = batch
                .sources
                .iter()
                .map(|source| source.role.clone())
                .collect::<Vec<_>>();
            selected = Some((sites, roles));
            break;
        }
    }
    let (sites, roles) = selected?;
    let candidates = (0..roles.len())
        .filter(|input| {
            let input_sites = sites
                .iter()
                .filter(|site| site.input == *input)
                .collect::<Vec<_>>();
            input_sites.len() >= 2 && input_sites.iter().all(|site| site.family == family)
        })
        .collect::<Vec<_>>();
    let [input] = candidates.as_slice() else {
        return None;
    };
    let role = roles.get(*input)?;
    sources
        .iter()
        .find(|source| &source.role == role)
        .map(|binding| &binding.source)
}

pub(super) fn gateway(
    plan: &DesignPlan,
    report: &VerificationReport,
    index: usize,
    operation: &Operation,
) -> Result<Stage, Error> {
    let (sources, reaction, destination) = match operation {
        Operation::RecombineReference { .. } => {
            return Ok(Stage::unsupported(
                index,
                "Gateway recombination",
                "Choose a completed Gateway exchange for the kit protocol.",
            ));
        }
        Operation::MultiSiteRecombineReference {
            sources,
            request,
            selection,
        } => (
            sources
                .iter()
                .map(|binding| binding.source.clone())
                .collect::<Vec<_>>(),
            request.reaction.reaction,
            gateway_destination(
                report,
                index,
                selection,
                sources,
                recombination::reference::Family::R,
            )
            .cloned(),
        ),
        Operation::PhysicalRecombine { sources, request } => match &request.exchange {
            recombination::physical::Exchange::TwoParent(exchange) => (
                sources
                    .iter()
                    .map(|binding| binding.source.clone())
                    .collect::<Vec<_>>(),
                exchange.reaction,
                gateway_destination(
                    report,
                    index,
                    &request.selection,
                    sources,
                    if exchange.reaction == GatewayReaction::BP {
                        recombination::reference::Family::P
                    } else {
                        recombination::reference::Family::R
                    },
                )
                .cloned(),
            ),
            recombination::physical::Exchange::MultiSite(exchange) => (
                sources
                    .iter()
                    .map(|binding| binding.source.clone())
                    .collect::<Vec<_>>(),
                exchange.reaction.reaction,
                gateway_destination(
                    report,
                    index,
                    &request.selection,
                    sources,
                    recombination::reference::Family::R,
                )
                .cloned(),
            ),
        },
        _ => return Err(bad("Choose a Gateway recombination operation.")),
    };
    let multi = sources.len() > 2;
    if !(2..=5).contains(&sources.len()) || (multi && reaction == GatewayReaction::BP) {
        return Ok(Stage::unsupported(
            index,
            "Gateway recombination",
            "Use separate BP reactions for these entry clones.",
        ));
    }
    let Some(destination) = destination else {
        return Err(bad(
            "Choose a unique attR destination vector for the Gateway reaction.",
        ));
    };
    let (enzyme, catalog, url) = if reaction == GatewayReaction::BP {
        (
            "Gateway BP Clonase II",
            "11789020",
            "https://www.thermofisher.com/us/en/home/life-science/cloning/gateway-cloning/protocols.html",
        )
    } else if multi {
        (
            "Gateway LR Clonase II Plus",
            "12538120",
            "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0001087_GatewayLR_ClonaseIIPlusEnzymeMix_UG.pdf",
        )
    } else {
        (
            "Gateway LR Clonase II",
            "11791020",
            "https://www.thermofisher.com/us/en/home/life-science/cloning/gateway-cloning/protocols.html",
        )
    };
    let mut stage = Stage::new(
        index,
        format!(
            "{} recombination for {}",
            if reaction == GatewayReaction::BP {
                "BP"
            } else {
                "LR"
            },
            plan.name
        ),
    );
    stage.sources.push(Reference::new(catalog, enzyme, url));
    let mut reagents = vec![Reagent::fixed(enzyme, Rational::integer(2), "Enzyme mix")?];
    for source_ref in &sources {
        let is_destination = source_ref == &destination;
        let amount = if multi {
            let length = source(plan, report, source_ref, index)
                .ok_or_else(|| bad("Resolve every Gateway substrate."))?
                .sequence
                .len();
            dna_mass(
                length,
                Rational::new(1, if is_destination { 50 } else { 100 }).map_err(arithmetic)?,
            )?
        } else if is_destination {
            "150 ng".into()
        } else if reaction == GatewayReaction::BP {
            "20–50 fmol attB-flanked DNA".into()
        } else {
            "50–150 ng entry clone".into()
        };
        reagents.push(Reagent::variable(
            source_name(plan, report, source_ref, index),
            amount,
        ));
    }
    stage.reaction = Some(Reaction::new(ul(10)?, reagents)?.with_diluent("TE buffer, pH 8.0"));
    stage.setup.push(
        "Use TE buffer, pH 8.0, as the diluent. Add thawed Clonase mix last and mix briefly."
            .into(),
    );
    stage.program.push(Cycle::once(
        "25 °C",
        if multi { 57600 } else { 3600 },
        if multi { 57600 } else { 3600 },
    ));
    stage.instructions.extend([
        "Add 1 µL Proteinase K (2 µg/µL) and mix.".into(),
        "Incubate at 37 °C for 10 min.".into(),
        "Proceed to transformation.".into(),
    ]);
    Ok(stage)
}

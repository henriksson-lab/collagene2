use collagene_core::cloning::topo;
use collagene_core::planning::plan::Source;
use collagene_core::planning::plan::{Operation, PlanInput, TopoSource};

use leptos::prelude::*;

fn conditions_description(
    options: Option<&collagene_core::cloning::restriction::conditions::ReactionConditions>,
) -> String {
    let Some(options) = options else {
        return "No supplier reaction setup declared.".into();
    };
    let catalogue = collagene_core::cloning::restriction::catalog::browsing_catalog().ok();
    let choices = options
        .formulations
        .iter()
        .map(|choice| {
            let enzyme = catalogue.as_ref().and_then(|catalogue| {
                catalogue
                    .edition()
                    .enzymes
                    .iter()
                    .find(|enzyme| enzyme.id == choice.enzyme_id)
            });
            let stock = catalogue.as_ref().and_then(|catalogue| {
                catalogue.edition().formulations.iter().find(|stock| {
                    Some(stock.id.as_str()) == choice.formulation_id.as_deref()
                        && stock.enzyme == choice.enzyme_id
                })
            });
            match (enzyme, stock) {
                (_, Some(stock)) => format!("{} ({})", stock.name, stock.product_code),
                (Some(enzyme), None) => format!("{}: unspecified formulation", enzyme.name),
                (None, None) => "unspecified enzyme formulation".into(),
            }
        })
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "{choices} · {} · {:.3} °C · {} min",
        options.buffer,
        options.temperature_milli_c as f64 / 1000.0,
        options.incubation_minutes,
    )
}

fn number(index: usize) -> String {
    index
        .checked_add(1)
        .map(|n| n.to_string())
        .unwrap_or_else(|| "out of range".into())
}
fn call_description(call: topo::physical::Call) -> String {
    format!(
        "prepared strand {}, base {}",
        number(call.strand),
        number(call.index)
    )
}
fn source_description(s: &Source, inputs: &[PlanInput]) -> String {
    match s {
        Source::Input(id) => {
            let mut matches = inputs
                .iter()
                .enumerate()
                .filter(|(_, input)| input.id == *id);
            let resolved = matches.next();
            if matches.next().is_some() {
                "saved source".into()
            } else {
                resolved
                    .map(|(index, input)| {
                        format!("source {}: {}", number(index), input.molecule.name)
                    })
                    .unwrap_or_else(|| "saved source".into())
            }
        }
        Source::Step(index) => format!("product of step {}", number(*index)),
    }
}
fn topo_description(
    request: &topo::Request,
    sources: &[TopoSource],
    inputs: &[PlanInput],
) -> String {
    let label = |role: &str| {
        sources
            .iter()
            .find(|s| s.role == role)
            .map(|s| source_description(&s.source, inputs))
            .unwrap_or_else(|| "saved source".into())
    };
    let mut lines = Vec::new();
    for (index, material) in request.recipe.materials.iter().enumerate() {
        match material {
            topo::MaterialRecipe::Prepared {
                assumption,
                strands,
                pairing,
                ..
            } => {
                lines.push(format!(
                    "Declared material {}: {} strands · {} paired spans. {}",
                    index + 1,
                    strands.len(),
                    pairing.len(),
                    assumption
                ));
                for (strand_index, strand) in strands.iter().enumerate() {
                    let intervals = strand
                        .segments
                        .iter()
                        .map(|interval| {
                            format!(
                                "{}: start {}, {} bases{}",
                                label(&interval.source_role),
                                number(interval.start),
                                interval.length,
                                if interval.reverse {
                                    " · reverse complement"
                                } else {
                                    ""
                                }
                            )
                        })
                        .collect::<Vec<_>>()
                        .join("; ");
                    let five=match strand.five_prime {
                        topo::physical::FivePrime::Hydroxyl=>"5′ hydroxyl",
                        topo::physical::FivePrime::Phosphate=>"5′ phosphate",
                        topo::physical::FivePrime::Blocked=>"blocked 5′ end",
                        topo::physical::FivePrime::Unknown=>"unknown 5′ chemistry",
                    };
                    let three=match &strand.three_prime {
                        topo::physical::ThreePrime::Hydroxyl=>"3′ hydroxyl",
                        topo::physical::ThreePrime::Phosphate=>"3′ phosphate",
                        topo::physical::ThreePrime::Blocked=>"blocked 3′ end",
                        topo::physical::ThreePrime::Unknown=>"unknown 3′ chemistry",
                        topo::physical::ThreePrime::Phosphotyrosyl{enzyme:topo::physical::Enzyme::VacciniaTypeIBTyr274,..}=>"3′ vaccinia type-IB phosphotyrosyl activation",
                        topo::physical::ThreePrime::Phosphotyrosyl{..}=>"3′ activation with uncharacterized enzyme",
                    };
                    lines.push(format!("Declared strand {}: {} · {} / {}", strand_index + 1, intervals,five,three));
                }
                for pair in pairing {
                    lines.push(format!("Declared pairing: strand {} from base {} ↔ strand {} from base {}, {} antiparallel bases",number(pair.strand_a),number(pair.start_a),number(pair.strand_b),number(pair.start_b),pair.length));
                }
            }
            topo::MaterialRecipe::ExactPcr {
                template_role,
                forward,
                reverse,
                tail,
                ..
            } => lines.push(format!(
                "PCR material {} from {}: F annealing {} / 5′ tail {} · R annealing {} / 5′ tail {}{}",
                index + 1,
                label(template_role),
                forward.annealing.as_str(),
                if forward.tail.is_empty() {"none"} else {&forward.tail},
                reverse.annealing.as_str(),
                if reverse.tail.is_empty() {"none"} else {&reverse.tail},
                tail.as_ref()
                    .map(|base| format!(" · declared {} tailing", base.as_str()))
                    .unwrap_or_default()
            )),
            topo::MaterialRecipe::SavedGraph { .. } => lines.push(format!(
                "Material {}: reuse the retained whole graph, including its byproducts.",
                index + 1
            )),
        }
    }
    for (index, step) in request.steps.iter().enumerate() {
        let action = match step {
            topo::physical::Step::Transfer(transfer) => format!(
                "Transfer {} to {} · {}",
                call_description(transfer.donor),
                call_description(transfer.acceptor),
                match transfer.geometry {
                    topo::physical::Geometry::NickReseal => "reseal a templated nick",
                    topo::physical::Geometry::Flush => "flush ends",
                    topo::physical::Geometry::ThreePrimeTA => "3′ T/A ends",
                    topo::physical::Geometry::DirectionalCacc => "directional CACC geometry",
                }
            ),
            topo::physical::Step::Process(
                topo::physical::processing::Action::CleaveThreePrimeFlap {
                    bond,
                    displacement_step,
                    assumption,
                    ..
                },
            ) => format!(
                "Cleave the 3′ flap between {} and {} after transfer {}. {}",
                call_description(bond.upstream),
                call_description(bond.downstream),
                number(*displacement_step),
                assumption
            ),
            topo::physical::Step::Process(topo::physical::processing::Action::SealNick {
                selection,
                ligase_assumption,
            }) => format!(
                "Seal the nick between {} and {}. {}",
                call_description(selection.three),
                call_description(selection.five),
                ligase_assumption
            ),
        };
        lines.push(format!("Action {}: {}", index + 1, action));
    }
    lines.push(
        if request
            .projection_options
            .require_all_requested_steps_applied
        {
            "Every requested action must apply before accepting the component."
        } else {
            "A component may retain unapplied actions."
        }
        .into(),
    );
    lines.push(
        if request.projection_options.require_known_terminal_chemistry {
            "Component acceptance requires known terminal chemistry."
        } else {
            "Unknown terminal chemistry may remain."
        }
        .into(),
    );
    lines.join("\n")
}
fn acceptance_description(policy: &topo::AcceptancePolicy) -> String {
    let mut allowances = Vec::new();
    if policy.allow_nicks {
        allowances.push("nicks");
    }
    if policy.allow_unknown_terminal_chemistry {
        allowances.push("unknown terminal chemistry");
    }
    if policy.allow_unapplied_steps {
        allowances.push("unapplied actions");
    }
    if policy.allow_other_components {
        allowances.push("other retained components");
    }
    if policy.allow_circular_rotation {
        allowances.push("circular reference rotation");
    }
    if policy.allow_reverse_complement {
        allowances.push("reverse-complement reference orientation");
    }
    if allowances.is_empty() {
        "No additional target-check allowances declared.".into()
    } else {
        format!("Target-check allowances: {}.", allowances.join(", "))
    }
}

pub(crate) fn describe_step(step: &Operation, inputs: &[PlanInput]) -> String {
    let source = |s: &Source| source_description(s, inputs);
    match step {
        Operation::PhysicalRecombine { sources, request } => {
            let family = match &request.exchange {
                collagene_core::cloning::recombination::physical::Exchange::TwoParent(_) => {
                    "two-parent"
                }
                collagene_core::cloning::recombination::physical::Exchange::MultiSite(_) => {
                    "multi-parent"
                }
            };
            let collagene_core::cloning::recombination::physical::ActivityAssumption::DeclaredActive { rationale } = &request.hypothesis.substrate_activity;
            format!(
                "Completed {family} BP/LR exchange under declared assumptions\n{}\nActivity rationale: {}\nSelected path {}, component {}",
                sources
                    .iter()
                    .enumerate()
                    .map(|(index, parent)| format!(
                        "Parent {}: {}",
                        index + 1,
                        source(&parent.source)
                    ))
                    .collect::<Vec<_>>()
                    .join("\n"),
                rationale,
                number(request.selection.candidate_id),
                number(request.selection.component_id)
            )
        }
        Operation::OverlapExtension {
            left,
            right,
            options,
        } => format!(
            "Reciprocal overlap extension of {} ({}) / {} ({})\nSelected terminal homology: {} bp\nRetain actual source strands and extend paired 3′ ends; alternative terminal pairings remain diagnostic.",
            source(&left.source),
            if left.reverse {
                "reverse complement"
            } else {
                "forward"
            },
            source(&right.source),
            if right.reverse {
                "reverse complement"
            } else {
                "forward"
            },
            options.overlap
        ),
        Operation::ReconstructMaterial { template, .. } => format!(
            "Reconstruct the saved PCR/digest preparation from {}.",
            source(template)
        ),

        Operation::ReconstructRunProduct { template, origin } => format!(
            "Reconstruct saved material from {} · product from step {}.\nRetain its recorded recipe, target, ends, modifications and incomplete findings.",
            source(template),
            number(origin.selection.step_index)
        ),
        Operation::StagedDigest { template, request } => format!(
            "{}-stage full-pool digest of {}\nMode: {}\nIntended path: {}\nAll fragments continue to the next stage.",
            request.stages.len(),
            source(template),
            request.mode.label(),
            if request.selected_path.is_empty() {
                "not selected".into()
            } else {
                request
                    .selected_path
                    .iter()
                    .map(|index| (index + 1).to_string())
                    .collect::<Vec<_>>()
                    .join(" → ")
            },
        ),
        Operation::CatalogDigest {
            conditions,
            template,
            selection,
            fragment_index,
        } => format!(
            "Catalog-pinned complete digest of {}\nEnzymes: {}\nCatalog edition: {}\nSelected fragment: {}\nCleavage assumes compatible conditions and no blocking methylation.\n{}",
            source(template),
            selection
                .enzymes
                .iter()
                .map(|e| e.enzyme.name.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            selection.catalog_edition,
            number(*fragment_index),
            conditions_description(conditions.as_ref()),
        ),
        Operation::DeclareSourceTermini {
            generation,
            template,
            left,
            right,
        } => {
            format!(
                "Original intact linear duplex: {}\nDeclared left terminus: {:?}\nDeclared right terminus: {:?}",
                source(template),
                left,
                right
            ) + &generation
                .as_ref()
                .map(|assumptions| {
                    format!(
                        " · Dam {:?}, Dcm {:?}, CpG {:?}",
                        assumptions.dam, assumptions.dcm, assumptions.cpg
                    )
                })
                .unwrap_or_default()
        }
        Operation::TopoActions { sources, request } => format!(
            "TOPO cleavage and nick processing\n{}\n{}\nSelected component {} · reference seed {}",
            sources
                .iter()
                .enumerate()
                .map(|(i, s)| format!("Source {}: {}", i + 1, source(&s.source)))
                .collect::<Vec<_>>()
                .join("\n"),
            topo_description(&request.preparation, sources, inputs),
            number(request.selection.component),
            call_description(request.selection.reference_seed),
        ),
        Operation::CheckedTopo {
            sources,
            request,
            selection,
            policy,
        } => format!(
            "TOPO reconstruction with independent-target check\n{}\n{}\nSelected component {} · reference seed {}\n{}",
            sources
                .iter()
                .enumerate()
                .map(|(i, s)| format!("Source {}: {}", i + 1, source(&s.source)))
                .collect::<Vec<_>>()
                .join("\n"),
            topo_description(request, sources, inputs),
            number(selection.component),
            call_description(selection.reference_seed),
            acceptance_description(policy),
        ),
        Operation::Topo {
            sources,
            request,
            selection,
        } => format!(
            "TOPO strand-transfer reconstruction\n{}\n{}\nSelected component {} · reference seed {}",
            sources
                .iter()
                .enumerate()
                .map(|(i, s)| format!("Source {}: {}", i + 1, source(&s.source)))
                .collect::<Vec<_>>()
                .join("\n"),
            topo_description(request, sources, inputs),
            number(selection.component),
            call_description(selection.reference_seed),
        ),
        Operation::MultiSiteRecombineReference {
            sources,
            request,
            selection,
        } => format!(
            "Multi-parent {:?} reference exchange\n{}\nProfile {} / {}\nSpecificities {:?}\nSelected path {}, component {}. Reciprocal components retained.",
            request.reaction.reaction,
            sources
                .iter()
                .enumerate()
                .map(|(index, s)| format!("Parent {}: {}", index + 1, source(&s.source)))
                .collect::<Vec<_>>()
                .join("\n"),
            request.reaction.profile.id,
            request.reaction.profile.edition,
            request.reaction.specificities,
            number(selection.candidate_id),
            number(selection.component_id)
        ),
        Operation::RecombineReference {
            sources,
            request,
            selection,
        } => format!(
            "Reference-only {:?} exchange of {} and {}\nProfile {} / {}\nSelected path {}, component {}.\nReciprocal components retained. Reference-only mode.",
            request.reaction,
            source(&sources[0]),
            source(&sources[1]),
            request.profile.profile.id,
            request.profile.profile.edition,
            number(selection.candidate_id),
            number(selection.component_id)
        ),
        Operation::DeclareSourceModifications {
            template,
            assumptions,
        } => format!(
            "Declare source generation for {}\nDam: {}\nDcm: {}\nCpG: {}",
            source(template),
            crate::cloning::methods::checked_cloning::state_label(assumptions.dam),
            crate::cloning::methods::checked_cloning::state_label(assumptions.dcm),
            crate::cloning::methods::checked_cloning::state_label(assumptions.cpg)
        ),
        Operation::CheckedDigest {
            conditions,
            template,
            selection,
            options,
            fragment_index,
        } => format!(
            "Checked restriction digest of {}\nEnzymes: {}\nEnzyme catalog and review limits: {}\nSelect fragment {} in ascending reference top-cut order. Unknown or impaired sites withhold undetermined products; blocked sites remain uncut under this model. \n{}",
            source(template),
            selection
                .enzymes
                .iter()
                .map(|e| e.enzyme.name.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            format!(
                "{} · {} comparisons / {} sites",
                selection.catalog_edition, options.max_comparisons, options.max_sites
            ),
            fragment_index
                .checked_add(1)
                .map(|n| n.to_string())
                .unwrap_or_else(|| "out of range".into()),
            conditions_description(conditions.as_ref()),
        ),
        Operation::Tail3Prime { template, base } => format!(
            "Substrate: {}\nAdd one non-templated {} to both actual 3′ ends. Source end chemistry and nicks are retained; enzyme activity and completion are assumptions.",
            source(template),
            base.as_str()
        ),
        Operation::ResectThreePrime {
            source: substrate,
            cuts,
        } => format!(
            "Explicit 3′ resection of {}\nLeft bottom-strand cut: {} bp · right top-strand cut: {} bp\nAccessible 3′ suffixes are removed; original 5′ groups remain. No fill or sealing is inferred.",
            source(substrate),
            cuts.left,
            cuts.right
        ),
        Operation::HomologyAnnealing {
            fragments, policy, ..
        } => format!(
            "3′ resection and homology annealing\n{} oriented fragments · {:?}\nJoining homology: {:?} bp\nExplicit cuts: {:?}\nIncomplete joined reference: gaps and nicks remain.",
            fragments.len(),
            policy.topology,
            policy.overlaps,
            policy.cuts
        ),
        Operation::HomologyAssembly {
            fragments, policy, ..
        } => format!(
            "Physical homology assembly\n{} oriented fragments · {:?}\nJoining homology: {:?} bp\n5′ resection: {:?}\nOuter-end policy: {:?}\n",
            fragments.len(),
            policy.topology,
            policy.overlaps,
            policy.resection,
            policy.outer_end_policy
        ),
        Operation::ProfiledOverlap {
            fragments,
            overlaps,
            circular,
            options,
            ..
        } => format!(
            "{:?} overlap profile\nOrdered fragments: {}\nJunction homology: {:?}bp\nTopology: {}",
            options.method,
            fragments
                .iter()
                .map(|f| format!(
                    "{} ({})",
                    source(&f.source),
                    if f.reverse {
                        "reverse complement"
                    } else {
                        "forward"
                    }
                ))
                .collect::<Vec<_>>()
                .join(" → "),
            overlaps,
            if *circular { "circular" } else { "linear" }
        ),
        Operation::RepairEnds { template, method } => format!(
            "Substrate: {}\nEnd repair: {:?}\nOnly modeled 3′ fill-in/exonuclease changes occur; 5′ chemistry and internal nicks remain explicit.",
            source(template),
            method
        ),
        Operation::AnnealOligos {
            top,
            bottom,
            options,
            candidate_index,
        } => format!(
            "Oligos: {} / {}\nExplicit zero-based annealing candidate {}\nDeclared chemistry/search policy: {:?}\nAnnealing creates no new phosphodiester bonds.",
            source(top),
            source(bottom),
            candidate_index,
            options
        ),
        Operation::PcrWithMismatches {
            template,
            forward,
            reverse,
            options,
        } => format!(
            "Template: {}\nOligos: {} / {}\nBinding/search policy: {:?}",
            source(template),
            forward.ordered_sequence(),
            reverse.ordered_sequence(),
            options
        ),
        Operation::SelectedGoldenGate {
            templates,
            options,
            candidate_index,
            directed_sequence_key,
            physical_sequence_key,
        } => format!(
            "Golden Gate inputs: {}\nExplicit zero-based candidate {}\nDirected sequence key {}\nPhysical sequence key {}\nPolicy: {:?}",
            templates.iter().map(source).collect::<Vec<_>>().join(", "),
            candidate_index,
            directed_sequence_key,
            physical_sequence_key,
            options
        ),
        Operation::GoldenGate {
            templates,
            options,
            candidate_index,
        } => format!(
            "Golden Gate inputs: {}\nExplicit zero-based candidate {}\nPolicy: {:?}",
            templates.iter().map(source).collect::<Vec<_>>().join(", "),
            candidate_index,
            options
        ),
        Operation::Pcr {
            template_strand,
            template,
            forward,
            reverse,
            ..
        } => format!(
            "Template: {} · {:?} strand frame\nForward primer {}: {}\nReverse primer {}: {}",
            source(template),
            template_strand,
            forward.name,
            forward.ordered_sequence(),
            reverse.name,
            reverse.ordered_sequence()
        ),
        Operation::Digest {
            template,
            enzymes,
            fragment_index,
        } => format!(
            "Template: {}\nComplete digest with: {}\nSelected zero-based fragment index: {} (ascending top-cut order)",
            source(template),
            enzymes.join(", "),
            fragment_index
        ),
        Operation::TreatEnds {
            template,
            treatment,
        } => format!(
            "Substrate: {}\nTerminal treatment: {:?}\nInternal nick repair is not assumed.",
            source(template),
            treatment
        ),
        Operation::Ligate {
            fragments,
            circular,
            allow_nicked,
            options,
        } => format!(
            "Ordered substrates: {}\nProduct topology: {}\nRetained nicks explicitly allowed: {}\nAlternative-enumeration bounds: {:?}",
            fragments
                .iter()
                .map(|f| format!(
                    "{} ({})",
                    source(&f.source),
                    if f.reverse { "reversed" } else { "forward" }
                ))
                .collect::<Vec<_>>()
                .join(" → "),
            if *circular { "circular" } else { "linear" },
            allow_nicked,
            options
        ),
        Operation::Overlap {
            fragments,
            overlaps,
            circular,
        } => format!(
            "Fragment order: {}\nJunction overlaps (bp): {}\nProduct topology: {}",
            fragments.iter().map(source).collect::<Vec<_>>().join(" → "),
            overlaps
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(", "),
            if *circular { "circular" } else { "linear" }
        ),
    }
}

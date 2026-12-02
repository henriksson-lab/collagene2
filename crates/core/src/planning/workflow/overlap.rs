//! PCR preparation for ordered homology assembly, independent of the target DNA.
use super::{Placement, Workflow};
use crate::{
    cloning::overlap::{
        annealing, assembly,
        profiles::{OverlapMethod, ProfileOptions},
        resection,
    },
    planning::plan::{Operation, OrientedSource, Source},
};
use collagene_model::Topology;

pub(super) fn validate(overlap: usize) -> Result<(), String> {
    if !(12..=80).contains(&overlap) {
        return Err("Choose an overlap of 12–80 bases.".into());
    }
    Ok(())
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn compile(
    workflow: &Workflow,
    method: OverlapMethod,
    overlap: usize,
) -> Result<Vec<Operation>, String> {
    validate(overlap)?;
    let builder = workflow.builder.as_ref().ok_or("No builder attached.")?;
    let mut components = Vec::new();
    let mut prefixes = Vec::new();
    let mut pending = String::new();
    for placement in &builder.arrangement {
        match placement {
            Placement::Spacer { bases } => pending.push_str(bases),
            Placement::Component { component, reverse } => {
                components.push((component, *reverse, workflow.piece(component, *reverse)?));
                prefixes.push(std::mem::take(&mut pending));
            }
        }
    }
    if components.is_empty() || components.len() > 32 {
        return Err("Arrange 1–32 components before choosing an assembly method.".into());
    }
    if (components.len() > 1 || builder.circular)
        && components
            .iter()
            .any(|(_, _, bases)| bases.len() < overlap + 12)
    {
        return Err(format!(
            "Choose components of at least {} bases for this overlap.",
            overlap + 12
        ));
    }
    if builder.circular {
        prefixes[0] = format!("{}{}", pending, prefixes[0]);
        pending.clear();
    }
    let mut steps = Vec::new();
    for (i, (component, reverse, _)) in components.iter().enumerate() {
        let mut prefix = String::new();
        if i > 0 || builder.circular {
            let previous = &components[if i > 0 { i - 1 } else { components.len() - 1 }].2;
            prefix.push_str(&previous[previous.len() - overlap..]);
        }
        prefix.push_str(&prefixes[i]);
        let suffix = if i + 1 == components.len() {
            pending.as_str()
        } else {
            ""
        };
        let mut pcr = workflow.default_pcr(component, *reverse, &prefix, suffix)?;
        if components.len() == 1 && !builder.circular && *reverse {
            // The input is a reference, not a previously reconstructed bottom
            // strand. Declare its paired source with unknown methylation before
            // copying the actual bottom frame; this is not another PCR reaction.
            steps.push(Operation::DeclareSourceModifications {
                template: Source::Input((*component).clone()),
                assumptions: Default::default(),
            });
            if let Operation::Pcr {
                forward,
                reverse,
                template_strand,
                template,
                ..
            } = &mut pcr
            {
                std::mem::swap(forward, reverse);
                *template_strand = crate::chemistry::Strand::Bottom;
                *template = Source::Step(0);
            }
        }
        if let Operation::Pcr {
            forward, reverse, ..
        } = &mut pcr
        {
            let label = &workflow.component(component)?.label;
            forward.name = format!("{label} forward");
            reverse.name = format!("{label} reverse");
        }
        steps.push(pcr);
    }
    // A single linear amplicon is already the requested construct.
    if components.len() == 1 && !builder.circular {
        return Ok(steps);
    }
    let fragments = components
        .iter()
        .enumerate()
        .map(|(i, (_, reverse, _))| OrientedSource {
            source: Source::Step(i),
            reverse: *reverse,
        })
        .collect();
    let options = ProfileOptions {
        method,
        ..Default::default()
    };
    let topology = if builder.circular {
        Topology::Circular
    } else {
        Topology::Linear
    };
    let overlaps = vec![overlap; components.len() - 1 + usize::from(builder.circular)];
    if method == OverlapMethod::InFusion {
        // In-Fusion uses the existing 3′-processing/annealing owner. Cellular
        // rescue is declared, not replaced by an invented ligation reaction.
        let cuts = (0..components.len())
            .map(|i| resection::Cuts {
                left: if i > 0 || builder.circular {
                    overlap
                } else {
                    0
                },
                right: if i + 1 < components.len() || builder.circular {
                    overlap
                } else {
                    0
                },
            })
            .collect();
        steps.push(Operation::HomologyAnnealing {
            fragments,
            options,
            policy: annealing::Options {
                overlaps,
                topology,
                cuts,
                min_paired_bases: 12,
                max_comparisons: 20_000_000,
                max_candidates: 100,
                planned_rescue: Some(annealing::PlannedRescue::EcoliTransformation),
            },
        });
    } else {
        steps.push(Operation::HomologyAssembly {
            fragments,
            options,
            policy: assembly::Options {
                overlaps,
                topology,
                ..Default::default()
            },
        });
    }
    Ok(steps)
}

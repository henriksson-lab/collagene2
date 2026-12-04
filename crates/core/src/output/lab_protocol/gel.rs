//! Gel bands from the same reconstructed source chemistry as the checked plan.
use super::*;
use crate::{
    chemistry::tracked_duplex::{self, CheckedDigestOptions, CleavageBudget},
    cloning::restriction::catalog,
    verification::{evidence::PhysicalProcessingEvidence, output::CheckedProtocol},
};

pub(super) fn add_digest_bands(
    lab: &mut LabProtocol,
    checked: &CheckedProtocol<'_>,
) -> Result<(), Error> {
    let mut budget = CleavageBudget::new(100_000_000)?;
    for (index, operation) in checked.plan().steps.iter().enumerate() {
        if checked.report().product(index).is_none() {
            continue;
        }
        let (lengths, selected) = match operation {
            Operation::StagedDigest { .. } => {
                let Some(report) = checked
                    .report()
                    .physical_processing_reports
                    .iter()
                    .filter(|entry| entry.step_index == index)
                    .find_map(|entry| match &entry.evidence {
                        PhysicalProcessingEvidence::StagedDigest(report) => Some(report),
                        _ => None,
                    })
                else {
                    continue;
                };
                if !report.complete {
                    continue;
                }
                let Some(selected) = report.selected else {
                    continue;
                };
                (
                    report
                        .products
                        .iter()
                        .map(|product| product.fragment.duplex.top_length)
                        .collect::<Vec<_>>(),
                    selected,
                )
            }
            Operation::Digest {
                template,
                enzymes,
                fragment_index,
            } => {
                let material = checked.source_material(template)?;
                let available = crate::sequence::analysis::starter_enzymes();
                let enzymes = enzymes
                    .iter()
                    .map(|name| {
                        available
                            .iter()
                            .find(|enzyme| enzyme.name.eq_ignore_ascii_case(name))
                            .cloned()
                            .ok_or_else(|| bad("A digest enzyme is unavailable."))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let fragments =
                    tracked_duplex::digest_with_budget(&material, &enzymes, &mut budget)?;
                (
                    fragments
                        .iter()
                        .map(|fragment| fragment.duplex.duplex.top.len())
                        .collect(),
                    *fragment_index,
                )
            }
            Operation::CatalogDigest {
                template,
                selection,
                fragment_index,
                ..
            } => {
                let material = checked.source_material(template)?;
                let catalog = catalog::builtin_catalog()?;
                let enzymes = selection.assumed_cleavage_enzymes(&catalog)?;
                let fragments =
                    tracked_duplex::digest_with_budget(&material, &enzymes, &mut budget)?;
                (
                    fragments
                        .iter()
                        .map(|fragment| fragment.duplex.duplex.top.len())
                        .collect(),
                    *fragment_index,
                )
            }
            Operation::CheckedDigest {
                template,
                selection,
                options,
                fragment_index,
                ..
            } => {
                let material = checked.source_material(template)?;
                let report = tracked_duplex::checked_digest_with_budget(
                    &material,
                    &CheckedDigestOptions {
                        selection: selection.clone(),
                        max_comparisons: usize::try_from(options.max_comparisons)
                            .map_err(|_| Error::TooLarge)?,
                        max_sites: options.max_sites,
                    },
                    &mut budget,
                )?;
                if !report.complete || !report.products_determined {
                    return Err(bad("Expected digest bands could not be determined."));
                }
                if report.fragments.len() > options.max_fragments {
                    return Err(Error::TooLarge);
                }
                (
                    report
                        .fragments
                        .iter()
                        .map(|fragment| fragment.duplex.duplex.top.len())
                        .collect(),
                    *fragment_index,
                )
            }
            _ => continue,
        };
        if lengths.get(selected).copied()
            != checked
                .report()
                .product(index)
                .map(|product| product.sequence.len())
        {
            return Err(bad(
                "Expected digest bands differ from the selected product.",
            ));
        }
        let stage = lab
            .stages
            .iter_mut()
            .rev()
            .find(|stage| stage.step_index == index)
            .ok_or_else(|| bad("Digest instructions are unavailable."))?;
        set_bands(stage, lengths, selected)?;
    }
    Ok(())
}

fn set_bands(stage: &mut Stage, lengths: Vec<usize>, selected: usize) -> Result<(), Error> {
    if lengths.len() > 10_000 {
        return Err(Error::TooLarge);
    }
    let target = *lengths
        .get(selected)
        .ok_or_else(|| bad("The selected digest band is unavailable."))?;
    let same_size = lengths.iter().filter(|length| **length == target).count();
    stage.bands = lengths
        .into_iter()
        .enumerate()
        .map(|(index, length)| Band {
            length,
            selected: index == selected,
        })
        .collect();
    stage
        .bands
        .sort_by_key(|band| std::cmp::Reverse(band.length));
    if stage.bands.len() > 1 {
        stage.purification.clear();
        if same_size > 1 {
            stage.purification.push(format!(
                "The target {target} bp band also contains another fragment of the same size."
            ));
        } else {
            stage.purification.push(format!(
                "Recover the {target} bp band and measure the DNA concentration."
            ));
        }
    }
    Ok(())
}

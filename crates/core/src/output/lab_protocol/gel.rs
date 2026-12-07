//! Gel bands from the same reconstructed source chemistry as the checked plan.
use super::*;
use crate::verification::{evidence::PhysicalProcessingEvidence, output::CheckedProtocol};

pub(super) fn add_digest_bands(
    lab: &mut LabProtocol,
    checked: &CheckedProtocol<'_>,
) -> Result<(), Error> {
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
            Operation::Digest { .. }
            | Operation::CatalogDigest { .. }
            | Operation::CheckedDigest { .. } => {
                let bands = checked.digest_bands(index)?;
                (bands.lengths.clone(), bands.selected)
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

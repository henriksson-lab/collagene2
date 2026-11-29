//! Optional PCR treatment evidence from this execution's private material.
use super::{operation::MaterialBudget, *};
use crate::cloning::pcr::template_carryover::{self as carryover, Binding, Treatment};
use crate::verification::evidence::StepEvidence;

pub(super) const MAX_ADVICE_BYTES: usize = 2 * 1024 * 1024;
const ASSESSED_BYTES: usize = MAX_ADVICE_BYTES - 512 * 1024;

#[allow(clippy::too_many_arguments)]
pub(super) fn review(
    plan_revision: &str,
    pcr_step: usize,
    parent_source: &Source,
    treatment: &Treatment,
    parent: Option<&TrackedDuplex>,
    product: &TrackedDuplex,
    budget: &mut MaterialBudget,
    scientific: &mut ReplayBudget<'_>,
) -> Result<StepReport, Error> {
    let binding = Binding {
        plan_revision: plan_revision.into(),
        pcr_step,
        parent: parent_source.clone(),
    };
    let assessment = match parent {
        Some(parent) => carryover::assess(
            &binding, parent, product, treatment, &mut scientific.parental_template,
        ),
        None => Err(Error::Unsupported(
            "Actual parental modification state is unavailable; declare source modifications or reconstruct its saved native origin before PCR.".into(),
        )),
    };
    let mut assessment = match assessment {
        Ok(review) => review,
        Err(error) => {
            let mut reason = String::new();
            for character in error
                .to_string()
                .chars()
                .filter(|character| !character.is_control())
            {
                if reason.len() + character.len_utf8() > 512 {
                    break;
                }
                reason.push(character);
            }
            if reason.trim().is_empty() {
                reason = "Eligibility is unavailable within the admitted scientific scope.".into();
            }
            carryover::unavailable(&binding, treatment, &reason)?
        }
    };
    let fits = evidence_bytes(&assessment, carryover::MAX_REVIEW_BYTES)
        .ok()
        .is_some_and(|bytes| budget.parental_review_bytes.saturating_add(bytes) <= ASSESSED_BYTES);
    if !fits {
        assessment = carryover::unavailable(
            &binding,
            treatment,
            "The shared treatment-evidence budget was reached; the reconstructed PCR product is preserved and template absence remains unestablished.",
        )?;
    }
    let bytes = evidence_bytes(&assessment, carryover::MAX_REVIEW_BYTES)?;
    budget.parental_review_bytes = budget
        .parental_review_bytes
        .checked_add(bytes)
        .filter(|bytes| *bytes <= MAX_ADVICE_BYTES)
        .ok_or(Error::TooLarge)?;
    Ok(StepReport {
        step_index: pcr_step,
        evidence: StepEvidence::ParentalTemplate(assessment),
    })
}

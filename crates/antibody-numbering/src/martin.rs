//! Independently encoded Martin framework rules. Boundaries are actual invariant
//! reference or already admitted window correspondences, never motif guesses.
use super::*;
use crate::{
    alternate_tracks::{Issue, IssueKind, Scope},
    domain_candidates::Candidate,
    domain_tracks::{Assignment, AssignmentEvidence, NumberingScheme, Residue},
    v_mapping::Locus,
};

const PAPER: &str = "http://www.bioinf.org.uk/publications/freepdf/numbering.pdf";
const AUTHOR: &str = "http://www.bioinf.org.uk/abs/info.html#martinnum";

data! {
    pub enum Framework {
        Fr1,
        Fr2,
        Fr3,
        /// Only the actual admitted J extent; no inferred biological FR4 tail.
        Fr4
    }
}
impl Framework {
    /// Conditional source-order labels under separately established boundaries.
    /// Table II/III framework facts are independently encoded, not a conversion
    /// of existing integer labels. The disputed short heavy FR1 is refused.
    pub fn layout(&self, locus: &Locus, length: usize) -> Result<Vec<Position>> {
        let heavy = *locus == Locus::Heavy;
        let (first, last, insertion, deleted) = match (heavy, self, length) {
            (true, Self::Fr1, 30..=34) => (1, 30, Some((8, length - 30)), None),
            (true, Self::Fr1, 29) => {
                return Err(Error::Invalid(
                    "conflicting primary heavy FR1 deletion at 8 or 9",
                ));
            }
            (true, Self::Fr2, 13) => (36, 49, None, Some(42)),
            (true, Self::Fr2, 14) => (36, 49, None, None),
            (true, Self::Fr3, 30..=34) => (66, 94, Some((72, length - 29)), None),
            (false, Self::Fr1, 22) => (1, 23, None, Some(10)),
            (false, Self::Fr1, 23) => (1, 23, None, None),
            (false, Self::Fr2, 14) => (35, 49, None, Some(41)),
            (false, Self::Fr2, 15..=16) => (35, 49, Some((40, length - 15)), None),
            (false, Self::Fr3, 31) => (57, 88, None, Some(68)),
            (false, Self::Fr3, 32..=40) => (57, 88, Some((68, length - 32)), None),
            // Human current admitted J references establish these actual extents.
            // Table III's longer light tail is not inferred from source length.
            (true, Self::Fr4, 11) => (103, 113, None, None),
            (false, Self::Fr4, 10) => (98, 107, None, None),
            _ => {
                return Err(Error::Invalid(
                    "unsupported published Martin framework profile",
                ));
            }
        };
        let mut labels = Vec::with_capacity(length);
        for number in first..=last {
            if deleted != Some(number) {
                labels.push(position(number));
            }
            if let Some((site, count)) = insertion.filter(|(site, _)| *site == number) {
                labels.extend((0..count).map(|i| Position {
                    number: site,
                    insertion: Insertion::Letters(char::from(b'A' + i as u8).to_string()),
                }));
            }
        }
        if labels.len() != length {
            return Err(Error::Binding);
        }
        Ok(labels)
    }
}

pub fn catalog_revision() -> String {
    hash(b"antibody-martin-rules-1\0", &(
        PAPER, AUTHOR,
        "author-submitted SHA256 48ad146a5030511e588f9f5ee276b6939e0ac9e0d9edb3f73d0ddce3332efa5a; TableII/III p6; baseline pre1989/post1997 L30; HFR1 30..34 insert8,29 conflict refused; HFR2 13..14 delete42; HFR3 30..34 insert72; LFR1 22..23 delete10; LFR2 14..16 insert40/delete41; LFR3 31..40 insert68/delete68; no inferred light FR4 occupancy; actual admitted J only; same finite Chothia1997 first/junction profiles; light MiddleLoop1..8 with before52 deletion and52A..E insertion; unchanged invariant CDR2 boundary/tail correspondences retained; no generic label conversion",
    ), 65536).expect("fixed Martin primary rules")
}
fn invariant(raw: &[Residue], number: u16) -> Option<usize> {
    raw.iter()
        .find(|row| {
            row.assignment.as_ref().is_some_and(|a| {
                a.evidence == AssignmentEvidence::InvariantVReference
                    && a.position == position(number)
            })
        })
        .map(|row| row.source_index)
}
fn established(rows: &[Residue], number: u16) -> Option<usize> {
    rows.iter()
        .find(|row| {
            row.assignment.as_ref().is_some_and(|a| {
                a.evidence == AssignmentEvidence::PublishedWindowRule
                    && a.position == position(number)
            })
        })
        .map(|row| row.source_index)
}

pub(crate) fn project(
    raw: &[Residue],
    rows: &mut [Residue],
    candidate: &Candidate,
) -> Result<Vec<Issue>> {
    let start = rows.first().ok_or(Error::Binding)?.source_index;
    let heavy = candidate.locus == Locus::Heavy;
    // Snapshot all bounds before assigning. A later segment never borrows a
    // newly allocated Martin label as an independent boundary witness.
    let bounds = [
        (
            Framework::Fr1,
            invariant(raw, 1).zip(if heavy {
                established(rows, 30)
            } else {
                invariant(raw, 23)
            }),
        ),
        (
            Framework::Fr2,
            invariant(raw, 41).zip(invariant(raw, if heavy { 54 } else { 55 })),
        ),
        (
            Framework::Fr3,
            invariant(raw, if heavy { 75 } else { 70 }).zip(if heavy {
                established(rows, 94)
            } else {
                invariant(raw, 104)
            }),
        ),
        (
            Framework::Fr4,
            candidate
                .fr4
                .first()
                .zip(candidate.fr4.last())
                .map(|(a, b)| (a.source_index, b.source_index)),
        ),
    ];
    let mut issues = Vec::new();
    for (framework, extent) in bounds {
        let reason = |issue| Issue {
            numbering_scheme: NumberingScheme::Martin2008,
            scope: Scope::Framework(framework.clone()),
            issue,
        };
        let Some((first, last)) = extent else {
            issues.push(reason(IssueKind::MissingFrameworkBoundaries));
            continue;
        };
        let Some(length) = last.checked_sub(first).and_then(|n| n.checked_add(1)) else {
            issues.push(reason(IssueKind::MissingFrameworkBoundaries));
            continue;
        };
        let first_row = first.checked_sub(start).ok_or(Error::Binding)?;
        let end_row = first_row.checked_add(length).ok_or(Error::Binding)?;
        let segment = rows.get_mut(first_row..end_row).ok_or(Error::Binding)?;
        for row in segment.iter_mut() {
            row.assignment = None;
        }
        if segment.iter().any(|row| row.residue == '*') {
            issues.push(reason(IssueKind::InterruptedFramework));
            continue;
        }
        let labels = match framework.layout(&candidate.locus, length) {
            Ok(labels) => labels,
            Err(Error::Invalid(_)) => {
                issues.push(reason(
                    if heavy && framework == Framework::Fr1 && length == 29 {
                        IssueKind::ConflictingHeavyFr1Deletion
                    } else {
                        IssueKind::UnsupportedLength { residues: length }
                    },
                ));
                continue;
            }
            Err(error) => return Err(error),
        };
        for (row, label) in segment.iter_mut().zip(labels) {
            row.assignment = Some(Assignment {
                position: label,
                evidence: if framework == Framework::Fr4 {
                    AssignmentEvidence::JFr4Reference
                } else {
                    AssignmentEvidence::PublishedFrameworkCorrespondence
                },
            });
        }
    }
    Ok(issues)
}

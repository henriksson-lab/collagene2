//! Independently sourced AHo immunoglobulin anchor profiles. No first-loop
//! conversion, representative-path assignment or inferred biological folding.
use super::*;
use crate::{
    alternate_tracks::{Issue, IssueKind, Scope},
    domain_candidates::Candidate,
    domain_tracks::{Assignment, AssignmentEvidence, NumberingScheme, Residue},
    v_mapping::Locus,
};
use std::collections::BTreeSet;
mod panel;

data! {
    pub enum Segment {
        Fr1,
        FirstLoop,
        Fr2,
        MiddleLoop,
        Fr3a,
        Fr3Hairpin,
        Fr3b,
        Junction,
        JFr4
    }
}

pub fn catalog_revision() -> String {
    hash(b"antibody-aho-primary-rules-1\0", &(
        "https://doi.org/10.1006/jmbi.2001.4662; author PDF SHA2568d05cafb7cd53a085a7ac056c08e3eff62e665f91445733eeefbd653a7d35a98",
        "primary Numbering1.gif SHA2567f19098b5600f4e7af63cba8fdc721a0eaf6a62e4d43aa5bffbd48e5dad409c3; Numbering2.gif SHA256a0391ca14abf73c73cc8f4cf6fa9e81b4914825e820b5d30ef141b6ad024fc9a",
        &panel::REFERENCES,
        "Fr1 positions1..23 gap8 for22-call heavy/lambda; kappa23-call continuous; FirstLoop24..30 center28,31,32..42 center36; Fr2 I41..55=>AHo43..57; MiddleLoop I55/I66=>58..68 center63; Fr3a I66..72=>69..75,I74..80=>76..82; Hairpin I80/I87=>83..88 center86; Fr3b I87..104=>89..106; Junction C106/J139=>107..138 center123; J native118..128=>139..149 only; gap first=center-floor(removed/2), ascending source order; human IG installed scope only; invariant actual current IMGT framework correspondences composed through published structural flanks, not the author's superseded1997 IMGT row; actual C23/W43/internal31; heavy N-half gap28 plus invariant actual current IG IMGT30, kappa27/28 plus invariant actual current IG IMGT29, lambda exact primary source windows only; two independent centers28/36; middle63, FR3hairpin86, junction123; source order; no long-loop insertion letters or inferred J tail; no TCR/nonhuman admission",
    ), 65536).expect("fixed AHo primary facts")
}

pub fn known_fact_id(id: &str) -> bool {
    matches!(id, "primary-heavy-gap28" | "primary-kappa-gaps27-28")
        || panel::REFERENCES.iter().any(|reference| reference.id == id)
}

/// A private source-coordinate projection over the same admitted native report.
/// Each section retains one bounded refusal; no imported payload supplies anchors.
pub(crate) struct Projection {
    pub rows: Vec<Residue>,
    pub issues: Vec<Issue>,
    start: usize,
}
impl Projection {
    pub fn build(
        raw: &[Residue],
        candidate: &Candidate,
        bytes: &[u8],
        invariants: &[crate::v_mapping::Correspondence],
        cancel: &mut impl FnMut() -> bool,
    ) -> Result<Self> {
        let start = raw.first().ok_or(Error::Binding)?.source_index;
        let mut result = Self {
            rows: raw
                .iter()
                .map(|row| Residue {
                    source_index: row.source_index,
                    residue: row.residue,
                    assignment: None,
                    region: None,
                })
                .collect(),
            issues: Vec::new(),
            start,
        };
        if cancel() {
            return Err(Error::Cancelled);
        }
        result.fr1(raw, &candidate.locus)?;
        result.first_loop(raw, &candidate.locus, bytes, invariants)?;
        result.fixed(raw, Segment::Fr2, (41..=55).map(|n| (n, n + 2)))?;
        result.gap(raw, Segment::MiddleLoop, (55, 66), (58, 68, 63), bytes)?;
        result.fixed(
            raw,
            Segment::Fr3a,
            (66..=72)
                .map(|n| (n, n + 3))
                .chain((74..=80).map(|n| (n, n + 2))),
        )?;
        result.gap(raw, Segment::Fr3Hairpin, (80, 87), (83, 88, 86), bytes)?;
        result.fixed(raw, Segment::Fr3b, (87..=104).map(|n| (n, n + 2)))?;
        if cancel() {
            return Err(Error::Cancelled);
        }
        result.junction(raw, candidate, bytes)?;
        result.j(candidate, bytes)?;
        let mut labels = BTreeSet::new();
        if result
            .rows
            .iter()
            .filter_map(|row| row.assignment.as_ref())
            .any(|a| !labels.insert(a.position.to_string()))
        {
            return Err(Error::Binding);
        }
        Ok(result)
    }
    fn refuse(&mut self, segment: Segment, issue: IssueKind) {
        self.issues.push(Issue {
            numbering_scheme: NumberingScheme::AHo2001,
            scope: Scope::AHo(segment),
            issue,
        });
    }
    fn set(&mut self, index: usize, label: u16, evidence: AssignmentEvidence) -> Result<()> {
        let row = self
            .rows
            .get_mut(index.checked_sub(self.start).ok_or(Error::Binding)?)
            .ok_or(Error::Binding)?;
        let target = position(label);
        if row.source_index != index
            || row
                .assignment
                .as_ref()
                .is_some_and(|a| a.position != target)
        {
            return Err(Error::Binding);
        }
        row.assignment = Some(Assignment {
            position: target,
            evidence,
        });
        Ok(())
    }
    fn fr1(&mut self, raw: &[Residue], locus: &Locus) -> Result<()> {
        let Some((first, last)) = invariant(raw, 1).zip(invariant(raw, 23)) else {
            self.refuse(Segment::Fr1, IssueKind::MissingFrameworkBoundaries);
            return Ok(());
        };
        let Some(length) = last.checked_sub(first).and_then(|n| n.checked_add(1)) else {
            self.refuse(Segment::Fr1, IssueKind::NonContiguousFlanks);
            return Ok(());
        };
        let gap = match (locus, length) {
            (Locus::Heavy | Locus::Lambda, 22) => Some(8),
            (Locus::Kappa, 23) => None,
            _ => {
                self.refuse(
                    Segment::Fr1,
                    IssueKind::UnsupportedLength { residues: length },
                );
                return Ok(());
            }
        };
        for (offset, label) in (1..=23).filter(|n| Some(*n) != gap).enumerate() {
            self.set(
                first + offset,
                label,
                AssignmentEvidence::PublishedFrameworkCorrespondence,
            )?;
        }
        Ok(())
    }
    fn first_loop(
        &mut self,
        raw: &[Residue],
        locus: &Locus,
        bytes: &[u8],
        invariants: &[crate::v_mapping::Correspondence],
    ) -> Result<()> {
        let Some((left, right)) = invariant(raw, 23).zip(invariant(raw, 41)) else {
            self.refuse(Segment::FirstLoop, IssueKind::MissingFrameworkBoundaries);
            return Ok(());
        };
        let Some(window) = bytes.get(left..=right) else {
            return Err(Error::Binding);
        };
        if window.first() != Some(&b'C') || window.last() != Some(&b'W') || window.contains(&b'*') {
            self.refuse(Segment::FirstLoop, IssueKind::NonCanonicalAnchors);
            return Ok(());
        }
        self.set(
            left,
            23,
            AssignmentEvidence::PublishedFrameworkCorrespondence,
        )?;
        self.set(
            right,
            43,
            AssignmentEvidence::PublishedFrameworkCorrespondence,
        )?;
        let anchor = match locus {
            Locus::Heavy => Some((7, "primary-heavy-gap28")),
            Locus::Kappa => Some((6, "primary-kappa-gaps27-28")),
            Locus::Lambda => match panel::anchor(window) {
                Ok(anchor) => anchor,
                Err(()) => {
                    self.refuse(
                        Segment::FirstLoop,
                        IssueKind::AmbiguousPrimaryInternalAnchor,
                    );
                    return Ok(());
                }
            },
            _ => return Err(Error::Invalid("AHo source/locus profile not admitted")),
        };
        if let Some((expected_offset, _)) = anchor.filter(|_| *locus != Locus::Lambda) {
            let named = position(if *locus == Locus::Heavy { 30 } else { 29 });
            let mut found = false;
            let mut conflicting = false;
            for correspondence in invariants.iter().filter(|m| m.reference_position == named) {
                found = true;
                conflicting |=
                    left.checked_add(expected_offset) != Some(correspondence.source_index);
            }
            if !found || conflicting {
                self.refuse(
                    Segment::FirstLoop,
                    if conflicting {
                        IssueKind::AmbiguousPrimaryInternalAnchor
                    } else {
                        IssueKind::MissingPrimaryInternalAnchor
                    },
                );
                return Ok(());
            }
        }
        let Some((offset, id)) = anchor else {
            self.refuse(Segment::FirstLoop, IssueKind::MissingPrimaryInternalAnchor);
            return Ok(());
        };
        let Some(middle) = left.checked_add(offset).filter(|&i| i > left && i < right) else {
            self.refuse(
                Segment::FirstLoop,
                IssueKind::UnsupportedLength {
                    residues: window.len().saturating_sub(2),
                },
            );
            return Ok(());
        };
        let Some(a) = centered(24, 30, 28, middle - left - 1) else {
            self.refuse(
                Segment::FirstLoop,
                IssueKind::UnsupportedLength {
                    residues: middle - left - 1,
                },
            );
            return Ok(());
        };
        let Some(b) = centered(32, 42, 36, right - middle - 1) else {
            self.refuse(
                Segment::FirstLoop,
                IssueKind::UnsupportedLength {
                    residues: right - middle - 1,
                },
            );
            return Ok(());
        };
        for (index, label) in ((left + 1)..middle)
            .zip(a)
            .chain(((middle + 1)..right).zip(b))
        {
            self.set(index, label, AssignmentEvidence::PublishedWindowRule)?;
        }
        self.set(
            middle,
            31,
            AssignmentEvidence::PrimaryAHoAnchor {
                fact_id: id.to_owned(),
            },
        )?;
        Ok(())
    }
    fn fixed(
        &mut self,
        raw: &[Residue],
        segment: Segment,
        pairs: impl IntoIterator<Item = (u16, u16)>,
    ) -> Result<()> {
        let mut missing = Vec::new();
        let mut indices = Vec::new();
        for (source, target) in pairs {
            if let Some(index) = invariant(raw, source) {
                indices.push(index);
                self.set(
                    index,
                    target,
                    AssignmentEvidence::PublishedFrameworkCorrespondence,
                )?;
            } else {
                missing.push(source);
            }
        }
        if !missing.is_empty() {
            self.refuse(
                segment,
                IssueKind::MissingInvariantPositions { positions: missing },
            );
        } else if indices
            .windows(2)
            .any(|pair| pair[0].checked_add(1) != Some(pair[1]))
        {
            self.refuse(segment, IssueKind::NonContiguousFlanks);
        }
        Ok(())
    }
    fn gap(
        &mut self,
        raw: &[Residue],
        segment: Segment,
        anchors: (u16, u16),
        labels: (u16, u16, u16),
        bytes: &[u8],
    ) -> Result<()> {
        let Some((left, right)) = invariant(raw, anchors.0).zip(invariant(raw, anchors.1)) else {
            self.refuse(segment, IssueKind::MissingFrameworkBoundaries);
            return Ok(());
        };
        self.interval(segment, left, right, labels, bytes)
    }
    fn interval(
        &mut self,
        segment: Segment,
        left: usize,
        right: usize,
        labels: (u16, u16, u16),
        bytes: &[u8],
    ) -> Result<()> {
        let Some(length) = right.checked_sub(left).and_then(|n| n.checked_sub(1)) else {
            self.refuse(segment, IssueKind::NonContiguousFlanks);
            return Ok(());
        };
        let body = bytes.get(left + 1..right).ok_or(Error::Binding)?;
        if body.contains(&b'*') {
            self.refuse(segment, IssueKind::NonCanonicalAnchors);
            return Ok(());
        }
        let Some(layout) = centered(labels.0, labels.1, labels.2, length) else {
            self.refuse(segment, IssueKind::UnsupportedLength { residues: length });
            return Ok(());
        };
        for (index, label) in ((left + 1)..right).zip(layout) {
            self.set(index, label, AssignmentEvidence::PublishedWindowRule)?;
        }
        Ok(())
    }
    fn junction(&mut self, raw: &[Residue], candidate: &Candidate, bytes: &[u8]) -> Result<()> {
        let Some(left) = invariant(raw, 104) else {
            self.refuse(Segment::Junction, IssueKind::MissingFrameworkBoundaries);
            return Ok(());
        };
        let right = candidate.cdr3.end;
        if bytes.get(left) != Some(&b'C') || !matches!(bytes.get(right), Some(b'F' | b'W')) {
            self.refuse(Segment::Junction, IssueKind::NonCanonicalAnchors);
            return Ok(());
        }
        self.interval(Segment::Junction, left, right, (107, 138, 123), bytes)
    }
    fn j(&mut self, candidate: &Candidate, bytes: &[u8]) -> Result<()> {
        let mut complete = true;
        for (offset, row) in candidate.fr4.iter().enumerate() {
            let expected = 118usize.checked_add(offset).ok_or(Error::Binding)?;
            if row.position.insertion != Insertion::None
                || row.position.number as usize != expected
                || expected > 128
            {
                complete = false;
                continue;
            }
            if bytes.get(row.source_index).copied() != Some(row.residue as u8) {
                return Err(Error::Binding);
            }
            self.set(
                row.source_index,
                (139 + offset) as u16,
                AssignmentEvidence::JFr4Reference,
            )?;
        }
        if !complete {
            self.refuse(
                Segment::JFr4,
                IssueKind::UnsupportedLength {
                    residues: candidate.fr4.len(),
                },
            );
        }
        Ok(())
    }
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
/// Reserved primary positions only. The center grows alternately left/right;
/// unsupported excess loops never receive guessed insertion letters.
fn centered(first: u16, last: u16, center: u16, length: usize) -> Option<Vec<u16>> {
    let width = usize::from(last.checked_sub(first)?.checked_add(1)?);
    if length == 0 || length > width {
        return None;
    }
    let removed = width - length;
    let begin = center.checked_sub((removed / 2) as u16)?;
    let end = begin.checked_add(removed as u16)?;
    if removed != 0 && (begin < first || end.checked_sub(1)? > last) {
        return None;
    }
    Some(
        (first..=last)
            .filter(|&n| removed == 0 || n < begin || n >= end)
            .collect(),
    )
}

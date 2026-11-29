//! Conditional alternate labels from invariant framework correspondences and
//! verified window contexts. CDR definitions are chosen independently.
use super::*;
use crate::{domain_candidates as d, domain_tracks::*, numbering_windows as w, v_mapping::Locus};
data! {
    pub enum Scope {
        Window(w::Window),
        Framework(crate::martin::Framework),
        AHo(crate::aho::Segment)
    }
}
data! {
    pub enum IssueKind {
        MissingInvariantPositions { positions: Vec<u16> },
        NonContiguousFlanks,
        UnsupportedLength { residues: usize },
        NonCanonicalAnchors,
        MissingFrameworkBoundaries,
        ConflictingHeavyFr1Deletion,
        InterruptedFramework,
        UnresolvedJCorrespondence {
            source_index: usize,
            reference_position: Position
        },
        MissingPrimaryInternalAnchor,
        AmbiguousPrimaryInternalAnchor
    }
}
data! {
    pub struct Issue {
        pub numbering_scheme: NumberingScheme,
        pub scope: Scope,
        pub issue: IssueKind
    }
}
pub fn catalog_revision() -> String {
    hash(b"antibody-alternate-track-rules-6\0", &(
        w::catalog_revision(),
        crate::martin::catalog_revision(),
        crate::aho::catalog_revision(),
        "http://www.bioinf.org.uk/abs/info.html#cdrid SHA256e7071542a5f77bf903d9ab913382f07a507aae7a9d57984eab0799b30b30d224; DOI10.1080/19420862.2024.2322533 Methods; primary author pre1989/post1997 Chothia; AbM light24..34/50..56/89..97 heavy26..35/50..58/95..102; insertions follow established source order; independent numbering/region projection",
        crate::north::catalog_revision(),
        "https://www.imgt.org/PDF/DCI/27_55-77_2003.pdf; Table2 framework correspondences",
        ["https://www.imgt.org/IMGTScientificChart/Numbering/CDR1-IMGTgaps.html", "https://www.imgt.org/IMGTScientificChart/Numbering/CDR2-IMGTgaps.html", "https://www.imgt.org/IMGTScientificChart/Numbering/CDR3-IMGTgaps.html"],
        "ChothiaCanonical H1 26..32 L1 kappa26..32 lambda25..32; H2 after plain52 through55 includes52letters; L2 50..52; H3 96..101 L3 91..96; only established Chothia1997 labels; complete intervals require corresponding supported window and exact endpoints",
        "heavy I1..9=K1..9 I11..26=K10..25 I41..55=K36..50 I66..72=K58..64 I74..91=K65..82 I92..94=K82ABC I95..104=K83..92; light I1..26=K1..26 I39..55=K33..49 I66..72=K53..59 I74..80=K60..66 I83..104=K67..88; J actual named IMGT118..128=heavy103..113, IMGT118..127=light98..107; extra J calls remain unresolved; invariant references only; CysTrp requires adjacent23/24/25/26 and39/40/41; no invented framework insertions; IMGT and Kabat definitions via independent source labels",
    ),65536).expect("fixed alternate track rules")
}
fn fixed(locus: &Locus, p: &Position) -> Option<Position> {
    if p.insertion != Insertion::None {
        return None;
    }
    let n = p.number;
    let target = if *locus == Locus::Heavy {
        match n {
            1..=9 => n,
            11..=26 => n - 1,
            41..=55 => n - 5,
            66..=72 => n - 8,
            74..=91 => n - 9,
            92..=94 => {
                return Some(Position {
                    number: 82,
                    insertion: Insertion::Letters(char::from(b'A' + (n - 92) as u8).to_string()),
                });
            }
            95..=104 => n - 12,
            _ => return None,
        }
    } else {
        match n {
            1..=26 => n,
            39..=55 => n - 6,
            66..=72 => n - 13,
            74..=80 => n - 14,
            83..=104 => n - 16,
            _ => return None,
        }
    };
    Some(position(target))
}
fn reference_index(rows: &[Residue], number: u16) -> Option<usize> {
    rows.iter()
        .find(|r| {
            r.assignment.as_ref().is_some_and(|a| {
                a.evidence == AssignmentEvidence::InvariantVReference
                    && a.position == position(number)
            })
        })
        .map(|r| r.source_index)
}
fn put(
    rows: &mut [Residue],
    start: usize,
    index: usize,
    p: Position,
    evidence: AssignmentEvidence,
) -> Result<()> {
    let row = rows
        .get_mut(index.checked_sub(start).ok_or(Error::Binding)?)
        .ok_or(Error::Binding)?;
    if row.assignment.as_ref().is_some_and(|a| a.position != p) {
        return Err(Error::Binding);
    }
    row.assignment = Some(Assignment {
        position: p,
        evidence,
    });
    Ok(())
}
fn window(
    raw: &[Residue],
    rows: &mut [Residue],
    candidate: &d::Candidate,
    scheme: &NumberingScheme,
    kind: w::Window,
    bytes: &[u8],
) -> Result<Option<Issue>> {
    let start = rows.first().ok_or(Error::Binding)?.source_index;
    let required: &[u16] = match kind {
        w::Window::CysToTrp => &[23, 24, 25, 26, 39, 40, 41],
        w::Window::MiddleLoop => &[55, 66],
        w::Window::CysToJ => &[104],
    };
    let positions = required
        .iter()
        .map(|&n| reference_index(raw, n))
        .collect::<Vec<_>>();
    let missing = required
        .iter()
        .zip(&positions)
        .filter_map(|(&n, p)| p.is_none().then_some(n))
        .collect::<Vec<_>>();
    let issue = |reason| {
        Some(Issue {
            numbering_scheme: scheme.clone(),
            scope: Scope::Window(kind.clone()),
            issue: reason,
        })
    };
    if !missing.is_empty() {
        return Ok(issue(IssueKind::MissingInvariantPositions {
            positions: missing,
        }));
    }
    let p = positions
        .into_iter()
        .map(Option::unwrap)
        .collect::<Vec<_>>();
    let (left, right) = match kind {
        w::Window::CysToTrp => {
            if p[0] + 1 != p[1]
                || p[1] + 1 != p[2]
                || p[2] + 1 != p[3]
                || p[4] + 1 != p[5]
                || p[5] + 1 != p[6]
            {
                return Ok(issue(IssueKind::NonContiguousFlanks));
            }
            (p[0], p[6])
        }
        w::Window::MiddleLoop => (p[0], p[1]),
        w::Window::CysToJ => (p[0], candidate.cdr3.end),
    };
    let begin = left.checked_add(1).ok_or(Error::Binding)?;
    let length = right.checked_sub(begin).ok_or(Error::Binding)?;
    let body = bytes.get(left..=right).ok_or(Error::Binding)?;
    let heavy = candidate.locus == Locus::Heavy;
    let canonical = match kind {
        w::Window::CysToTrp => bytes[left] == b'C' && bytes[right] == b'W',
        w::Window::MiddleLoop => true,
        w::Window::CysToJ => bytes[left] == b'C' && bytes[right] == if heavy { b'W' } else { b'F' },
    };
    if !canonical || body.contains(&b'*') {
        return Ok(issue(IssueKind::NonCanonicalAnchors));
    }
    let convention = match scheme {
        NumberingScheme::Kabat1991 => w::Convention::Kabat1991,
        NumberingScheme::Chothia1997 => w::Convention::Chothia1997,
        NumberingScheme::Martin2008 => w::Convention::Martin2008,
        NumberingScheme::Imgt | NumberingScheme::AHo2001 => return Err(Error::Binding),
    };
    let labels = match w::layout(&convention, &candidate.locus, &kind, length) {
        Ok(l) => l,
        Err(Error::Invalid(_) | Error::Limit(_)) => {
            return Ok(issue(IssueKind::UnsupportedLength { residues: length }));
        }
        Err(e) => return Err(e),
    };
    for (i, label) in labels.residues.into_iter().enumerate() {
        put(
            rows,
            start,
            begin + i,
            label,
            AssignmentEvidence::PublishedWindowRule,
        )?;
    }
    Ok(None)
}
fn converted(
    raw: &[Residue],
    candidate: &d::Candidate,
    scheme: &NumberingScheme,
    bytes: &[u8],
) -> Result<(Vec<Residue>, Vec<Issue>)> {
    let mut rows = raw
        .iter()
        .map(|r| Residue {
            source_index: r.source_index,
            residue: r.residue,
            assignment: None,
            region: None,
        })
        .collect::<Vec<_>>();
    let start = rows.first().ok_or(Error::Binding)?.source_index;
    for r in raw {
        if let Some(a) = r
            .assignment
            .as_ref()
            .filter(|a| a.evidence == AssignmentEvidence::InvariantVReference)
        {
            if let Some(p) = fixed(&candidate.locus, &a.position) {
                // The middle-window excludes its fixed boundaries and trailing
                // CDR2 calls. These invariant primary-chart correspondences are
                // unchanged by Martin's framework indels. All actual Martin
                // frameworks themselves are allocated as complete source spans.
                if *scheme == NumberingScheme::Martin2008 {
                    let unchanged = if candidate.locus == Locus::Heavy {
                        p.number == 50 || (58..=65).contains(&p.number)
                    } else {
                        (53..=56).contains(&p.number)
                    };
                    if !unchanged {
                        continue;
                    }
                }
                put(
                    &mut rows,
                    start,
                    r.source_index,
                    p,
                    AssignmentEvidence::PublishedFrameworkCorrespondence,
                )?;
            }
        }
    }
    let mut issues = vec![];
    if *scheme != NumberingScheme::Martin2008 {
        for residue in &candidate.fr4 {
            // A named J reference position establishes correspondence. Its
            // ordinal in a longer/partial match never creates a new label.
            let last = if candidate.locus == Locus::Heavy {
                128
            } else {
                127
            };
            let first_label = if candidate.locus == Locus::Heavy {
                103
            } else {
                98
            };
            if residue.position.insertion == Insertion::None
                && (118..=last).contains(&residue.position.number)
            {
                put(
                    &mut rows,
                    start,
                    residue.source_index,
                    position(first_label + residue.position.number - 118),
                    AssignmentEvidence::JFr4Reference,
                )?;
            } else {
                issues.push(Issue {
                    numbering_scheme: scheme.clone(),
                    scope: Scope::Framework(crate::martin::Framework::Fr4),
                    issue: IssueKind::UnresolvedJCorrespondence {
                        source_index: residue.source_index,
                        reference_position: residue.position.clone(),
                    },
                });
            }
        }
    }
    for kind in [
        w::Window::CysToTrp,
        w::Window::MiddleLoop,
        w::Window::CysToJ,
    ] {
        if let Some(issue) = window(raw, &mut rows, candidate, scheme, kind, bytes)? {
            issues.push(issue);
        }
    }
    if *scheme == NumberingScheme::Martin2008 {
        issues.extend(crate::martin::project(raw, &mut rows, candidate)?);
    }
    let mut labels = std::collections::BTreeSet::new();
    if rows
        .iter()
        .filter_map(|r| r.assignment.as_ref())
        .any(|a| !labels.insert(a.position.to_string()))
    {
        return Err(Error::Binding);
    }
    Ok((rows, issues))
}
fn defined_region(
    definition: &RegionDefinition,
    locus: &Locus,
    label: &Position,
) -> Result<Region> {
    match definition {
        RegionDefinition::Kabat1991 => kabat_region(locus, label),
        RegionDefinition::AbM => abm_region(locus, label),
        RegionDefinition::ChothiaCanonical => chothia_canonical_region(locus, label),
        RegionDefinition::North2011 => Err(Error::Invalid(
            "North requires invariant IMGT framework flanks",
        )),
        RegionDefinition::Imgt => Err(Error::Invalid(
            "alternate definition requires its own labels",
        )),
    }
}
fn defined_cdrs(
    rows: &[Residue],
    issues: &[Issue],
    locus: &Locus,
    definition: &RegionDefinition,
) -> Result<Vec<CdrRegion>> {
    let heavy = *locus == Locus::Heavy;
    // The first endpoint is excluded only for canonical heavy CDR2. Plain52
    // is framework; any 52-letter insertions immediately after it are CDR.
    let bounds = match definition {
        RegionDefinition::Kabat1991 => [
            (
                if heavy { 31 } else { 24 },
                if heavy { 35 } else { 34 },
                false,
            ),
            (50, if heavy { 65 } else { 56 }, false),
            (
                if heavy { 95 } else { 89 },
                if heavy { 102 } else { 97 },
                false,
            ),
        ],
        RegionDefinition::AbM => [
            (
                if heavy { 26 } else { 24 },
                if heavy { 35 } else { 34 },
                false,
            ),
            (50, if heavy { 58 } else { 56 }, false),
            (
                if heavy { 95 } else { 89 },
                if heavy { 102 } else { 97 },
                false,
            ),
        ],
        RegionDefinition::ChothiaCanonical => [
            (if *locus == Locus::Lambda { 25 } else { 26 }, 32, false),
            (
                if heavy { 52 } else { 50 },
                if heavy { 55 } else { 52 },
                heavy,
            ),
            (
                if heavy { 96 } else { 91 },
                if heavy { 101 } else { 96 },
                false,
            ),
        ],
        RegionDefinition::Imgt => return Err(Error::Invalid("alternate CDR definition")),
        RegionDefinition::North2011 => {
            return Err(Error::Invalid("North requires its source-bound projection"));
        }
    };
    [
        (Region::Cdr1, w::Window::CysToTrp),
        (Region::Cdr2, w::Window::MiddleLoop),
        (Region::Cdr3, w::Window::CysToJ),
    ]
    .into_iter()
    .zip(bounds)
    .map(|((kind, window), (first, last, exclude_first))| {
        let members = rows
            .iter()
            .enumerate()
            .filter_map(|(i, r)| {
                r.assignment.as_ref().map(|a| {
                    defined_region(definition, locus, &a.position).map(|region| (i, region))
                })
            })
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .filter_map(|(i, region)| (region == kind).then_some(i))
            .collect::<Vec<_>>();
        let endpoint = |number| {
            rows.iter()
                .find(|r| {
                    r.assignment
                        .as_ref()
                        .is_some_and(|a| a.position == position(number))
                })
                .map(|r| r.source_index)
        };
        let complete_endpoints = endpoint(first).zip(endpoint(last));
        let mut complete = complete_endpoints.is_some()
            && !issues
                .iter()
                .any(|i| i.scope == Scope::Window(window.clone()));
        let status = if let Some((&a, &b)) = members.first().zip(members.last()) {
            if exclude_first {
                complete &= endpoint(first).is_some_and(|left| left + 1 == rows[a].source_index);
            }
            // Interior holes must not turn a partial assignment into a CDR sequence.
            for row in &rows[a..=b] {
                complete &= row
                    .assignment
                    .as_ref()
                    .map(|a| defined_region(definition, locus, &a.position))
                    .transpose()?
                    .as_ref()
                    == Some(&kind);
            }
            if complete {
                CdrStatus::Mapped {
                    start: rows[a].source_index,
                    end: rows[b].source_index + 1,
                }
            } else {
                CdrStatus::Unresolved
            }
        } else {
            CdrStatus::Unresolved
        };
        Ok(CdrRegion { kind, status })
    })
    .collect()
}
fn imgt_cdrs(candidate: &d::Candidate) -> Vec<CdrRegion> {
    let status = |a: &d::LoopAssignment| match a {
        d::LoopAssignment::Numbered(n) => CdrStatus::Mapped {
            start: n.start,
            end: n.end,
        },
        d::LoopAssignment::Unresolved { .. } => CdrStatus::Unresolved,
    };
    vec![
        CdrRegion {
            kind: Region::Cdr1,
            status: status(&candidate.cdr1),
        },
        CdrRegion {
            kind: Region::Cdr2,
            status: status(&candidate.cdr2),
        },
        CdrRegion {
            kind: Region::Cdr3,
            status: CdrStatus::Mapped {
                start: candidate.cdr3.start,
                end: candidate.cdr3.end,
            },
        },
    ]
}
pub(crate) fn assemble(
    raw: &[Residue],
    candidate: &d::Candidate,
    selection: &Selection,
    bytes: &[u8],
    invariants: &[crate::v_mapping::Correspondence],
    cancel: &mut impl FnMut() -> bool,
) -> Result<(Vec<Residue>, Vec<Issue>, Vec<CdrRegion>)> {
    if cancel() {
        return Err(Error::Cancelled);
    }
    let need_kabat = selection.numbering_scheme == NumberingScheme::Kabat1991
        || selection.region_definition == RegionDefinition::Kabat1991;
    let kabat = if need_kabat {
        Some(converted(
            raw,
            candidate,
            &NumberingScheme::Kabat1991,
            bytes,
        )?)
    } else {
        None
    };
    let chothia = if selection.numbering_scheme == NumberingScheme::Chothia1997
        || selection.region_definition == RegionDefinition::ChothiaCanonical
    {
        Some(converted(
            raw,
            candidate,
            &NumberingScheme::Chothia1997,
            bytes,
        )?)
    } else {
        None
    };
    let martin = if selection.numbering_scheme == NumberingScheme::Martin2008
        || selection.region_definition == RegionDefinition::AbM
    {
        Some(converted(
            raw,
            candidate,
            &NumberingScheme::Martin2008,
            bytes,
        )?)
    } else {
        None
    };
    let aho = if selection.numbering_scheme == NumberingScheme::AHo2001 {
        Some(crate::aho::Projection::build(
            raw, candidate, bytes, invariants, cancel,
        )?)
    } else {
        None
    };
    let mut rows = match selection.numbering_scheme {
        NumberingScheme::Imgt => raw.to_vec(),
        NumberingScheme::Kabat1991 => kabat.as_ref().ok_or(Error::Binding)?.0.clone(),
        NumberingScheme::Chothia1997 => chothia.as_ref().ok_or(Error::Binding)?.0.clone(),
        NumberingScheme::Martin2008 => martin.as_ref().ok_or(Error::Binding)?.0.clone(),
        NumberingScheme::AHo2001 => aho.as_ref().ok_or(Error::Binding)?.rows.clone(),
    };
    let north = if selection.region_definition == RegionDefinition::North2011 {
        Some(crate::north::Projection::build(
            raw,
            &candidate.locus,
            cancel,
        )?)
    } else {
        None
    };
    for (i, row) in rows.iter_mut().enumerate() {
        if cancel() {
            return Err(Error::Cancelled);
        }
        row.region = match selection.region_definition {
            RegionDefinition::Imgt => raw[i].region.clone(),
            RegionDefinition::Kabat1991 => kabat.as_ref().ok_or(Error::Binding)?.0[i]
                .assignment
                .as_ref()
                .map(|a| kabat_region(&candidate.locus, &a.position))
                .transpose()?,
            RegionDefinition::ChothiaCanonical => chothia.as_ref().ok_or(Error::Binding)?.0[i]
                .assignment
                .as_ref()
                .map(|a| chothia_canonical_region(&candidate.locus, &a.position))
                .transpose()?,
            RegionDefinition::AbM => martin.as_ref().ok_or(Error::Binding)?.0[i]
                .assignment
                .as_ref()
                .map(|a| abm_region(&candidate.locus, &a.position))
                .transpose()?,
            RegionDefinition::North2011 => north.as_ref().ok_or(Error::Binding)?.regions[i].clone(),
        };
    }
    let cdrs = match selection.region_definition {
        RegionDefinition::Imgt => imgt_cdrs(candidate),
        RegionDefinition::Kabat1991 => {
            let (rows, issues) = kabat.as_ref().ok_or(Error::Binding)?;
            defined_cdrs(rows, issues, &candidate.locus, &selection.region_definition)?
        }
        RegionDefinition::ChothiaCanonical => {
            let (rows, issues) = chothia.as_ref().ok_or(Error::Binding)?;
            defined_cdrs(rows, issues, &candidate.locus, &selection.region_definition)?
        }
        RegionDefinition::AbM => {
            let (rows, issues) = martin.as_ref().ok_or(Error::Binding)?;
            defined_cdrs(rows, issues, &candidate.locus, &selection.region_definition)?
        }
        RegionDefinition::North2011 => north.as_ref().ok_or(Error::Binding)?.cdrs.clone(),
    };
    let mut issues = vec![];
    if let Some((_, i)) = kabat {
        issues.extend(i);
    }
    if let Some((_, i)) = chothia {
        issues.extend(i);
    }
    if let Some((_, i)) = martin {
        issues.extend(i);
    }
    if let Some(aho) = aho {
        issues.extend(aho.issues);
    }
    if let Some(north) = north {
        issues.extend(north.issues);
    }
    Ok((rows, issues, cdrs))
}

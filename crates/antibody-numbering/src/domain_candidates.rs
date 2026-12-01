//! Conditional V/J pairing and IMGT CDR1/2/3 reconstruction. This composes existing
//! verified reference calculations; it is not a calibrated domain classifier.
use super::*;
use crate::{imgt_loops, references, v_mapping};
use std::collections::BTreeMap;
pub const CANDIDATE_ENGINE: &str = "antibody-vj-candidates-7";
pub const MAX_CANDIDATES: usize = 64;
pub const MAX_SCAN_WINDOWS: usize = 2_000_000;
data! {
    pub struct Options {
        pub references: v_mapping::ReferenceSelection,
        pub v_scoring: v_mapping::Scoring,
        pub min_cdr3_residues: usize,
        pub max_cdr3_residues: usize,
        /// Substitutions outside invariant J-anchor/motif positions only. No indels.
        pub max_fr4_mismatches: usize,
    }
}
data! {
    pub struct Limits {
        pub v_mapping: v_mapping::Limits,
        pub max_scan_windows: usize,
        pub max_candidates: usize,
    }
}
data! {
    pub struct Mismatch {
        pub source_index: usize,
        pub observed: char,
        pub reference: char
    }
}
data! {
    pub struct JMatch {
        pub reference_protein: String,
        pub allele_refs: Vec<String>,
        pub mismatches: Vec<Mismatch>,
    }
}
data! {
    pub enum LoopIssue {
        MissingInvariantBoundaries { positions: Vec<u16> },
        UnsupportedLength { residues: usize },
    }
}
data! {
    pub enum LoopAssignment {
        Numbered(imgt_loops::ConditionalLoop),
        Unresolved {
            kind: imgt_loops::Kind,
            issue: LoopIssue
        },
    }
}
data! {
    pub struct Candidate {
        pub id: String,
        pub locus: v_mapping::Locus,
        pub v_endpoint: usize,
        pub representative_v_start: usize,
        pub source_end: usize,
        /// Internal V positions can remain ambiguous even with a fixed C104 anchor.
        pub v_projection_issue: Option<v_mapping::ProjectionIssue>,
        pub cdr1: LoopAssignment,
        pub cdr2: LoopAssignment,
        pub cdr3: ConditionalCdr3,
        pub fr4: Vec<NumberedResidue>,
        pub j_matches: Vec<JMatch>,
    }
}
data! {
    pub struct VEndpoint {
        pub locus: v_mapping::Locus,
        pub end: usize
    }
}
data! {
    pub struct BlockedV {
        pub endpoint: VEndpoint,
        pub issue: v_mapping::ProjectionIssue,
    }
}
data! {
    pub struct Report {
        pub engine: String,
        pub source_revision: String,
        pub context_revision: String,
        pub options: Options,
        pub limits: Limits,
        pub v_evidence: v_mapping::Report,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 256>")]
        pub reference_diagnostics: Vec<String>,
        pub windows_examined: usize,
        /// Exact pair count within retained, invariant-terminal-anchor V endpoints only.
        pub qualified_pairs_in_retained_v: usize,
        pub matching_j_groups: usize,
        pub v_retention_truncated: bool,
        pub pair_retention_truncated: bool,
        pub blocked_v_endpoints: Vec<BlockedV>,
        pub v_endpoints_without_j: Vec<VEndpoint>,
        pub candidates: Vec<Candidate>,
    }
}
pub(crate) fn validate_inputs(options: &Options, limits: &Limits) -> Result<()> {
    options.references.validate()?;
    options.v_scoring.validate()?;
    if limits.v_mapping.max_cells == 0
        || limits.v_mapping.max_cells > profile::MAX_CELLS
        || limits.v_mapping.max_endpoints_per_locus > profile::MAX_ENDPOINTS
        || limits.v_mapping.max_trace_states > profile::MAX_TRACE_STATES
    {
        return Err(Error::Limit("V-reference aggregate cells"));
    }
    if options.min_cdr3_residues < 2
        || options.max_cdr3_residues < options.min_cdr3_residues
        || options.max_cdr3_residues > MAX_CDR3_RESIDUES
        || options.max_fr4_mismatches > 3
    {
        return Err(Error::Invalid("V/J loop or substitution scope"));
    }
    if limits.max_candidates > MAX_CANDIDATES
        || limits.max_scan_windows == 0
        || limits.max_scan_windows > MAX_SCAN_WINDOWS
    {
        return Err(Error::Limit("V/J retention or scan work"));
    }
    Ok(())
}
fn locus_bucket(locus: &v_mapping::Locus) -> usize {
    match locus {
        v_mapping::Locus::Heavy => 0,
        v_mapping::Locus::Kappa => 1,
        v_mapping::Locus::Lambda => 2,
        v_mapping::Locus::TcrAlpha => 3,
        v_mapping::Locus::TcrBeta => 4,
        v_mapping::Locus::TcrGamma => 5,
        v_mapping::Locus::TcrDelta => 6,
    }
}
fn assign_loop(
    source: &Molecule,
    kind: &imgt_loops::Kind,
    invariants: &[v_mapping::Correspondence],
    revision: &str,
    v_context: &str,
) -> Result<LoopAssignment> {
    let (left, right) = match kind {
        imgt_loops::Kind::Cdr1 => (26, 39),
        imgt_loops::Kind::Cdr2 => (55, 66),
    };
    let boundaries = [left, right].map(|number| {
        invariants
            .iter()
            .find(|p| p.reference_position == position(number))
    });
    let missing = boundaries
        .iter()
        .zip([left, right])
        .filter_map(|(b, n)| b.is_none().then_some(n))
        .collect::<Vec<_>>();
    if !missing.is_empty() {
        return Ok(LoopAssignment::Unresolved {
            kind: kind.clone(),
            issue: LoopIssue::MissingInvariantBoundaries { positions: missing },
        });
    }
    let [left, right] = boundaries.map(Option::unwrap);
    let start = left.source_index.checked_add(1).ok_or(Error::Binding)?;
    let length = right
        .source_index
        .checked_sub(start)
        .ok_or(Error::Binding)?;
    if imgt_loops::positions(kind.clone(), length).is_err() {
        return Ok(LoopAssignment::Unresolved {
            kind: kind.clone(),
            issue: LoopIssue::UnsupportedLength { residues: length },
        });
    }
    let anchors = imgt_loops::Anchors {
        source_revision: revision.into(),
        left_index: left.source_index,
        right_index: right.source_index,
        provenance: format!(
            "{}; all-optimal invariant V boundaries; context {}",
            CANDIDATE_ENGINE, v_context
        ),
    };
    Ok(LoopAssignment::Numbered(imgt_loops::number_validated_loop(
        source, kind, &anchors, revision,
    )?))
}
fn bounded_loop(value: &LoopAssignment) -> bool {
    match value {
        LoopAssignment::Numbered(n) => n.residues.len() <= 12,
        LoopAssignment::Unresolved {
            issue: LoopIssue::MissingInvariantBoundaries { positions },
            ..
        } => positions.len() <= 2,
        LoopAssignment::Unresolved { .. } => true,
    }
}
/// Exhaustive complete-FR4 substitution windows inside the declared loop range
/// for retained, invariant-anchor best-per-end V results. Suboptimal V paths and
/// omitted V endpoints are not silently treated as searched or absent domains.
#[cfg(not(target_arch = "wasm32"))]
pub fn find_candidates(
    source: &Molecule,
    options: &Options,
    limits: &Limits,
    cancel: &mut impl FnMut() -> bool,
) -> Result<Report> {
    if cancel() {
        return Err(Error::Cancelled);
    }
    validate_inputs(options, limits)?;
    let v_evidence = v_mapping::map_query(
        source,
        &options.references,
        &options.v_scoring,
        &limits.v_mapping,
        cancel,
    )?;
    let corpus = references::load(&options.references.corpus)?;
    if options.references.corpus.content_hash != v_evidence.corpus_revision {
        return Err(Error::Binding);
    }
    let context_revision = hash(
        b"antibody-vj-candidate-context-7\0",
        &(
            CANDIDATE_ENGINE,
            v_mapping::MAPPING_ENGINE,
            profile::ENDPOINT_ENGINE,
            ENGINE,
            catalog_revision(),
            imgt_loops::LOOP_ENGINE,
            imgt_loops::catalog_revision(),
            references::REFERENCE_ENGINE,
            &v_evidence.context_revision,
            options,
            limits,
            "CDR1/2 from invariant26/39 and55/66; unsupported loops stay unresolved; retained invariant terminal C104 anchors; internal V ambiguity retained; all complete J FR4 windows grouped by actual matched end/length; literal locus anchor and G119/G121; bounded substitutions; no indels; source-order retention; no biological classification",
        ),
        65536,
    )?;
    let mut templates: [BTreeMap<String, Vec<String>>; 7] =
        std::array::from_fn(|_| BTreeMap::new());
    for entry in corpus.j_entries() {
        let bucket = match corpus.sources()[entry.source].locus.as_str() {
            "IGH" => 0,
            "IGK" => 1,
            "IGL" => 2,
            "TRA" => 3,
            "TRB" => 4,
            "TRG" => 5,
            "TRD" => 6,
            _ => return Err(Error::Invalid("unsupported actual J source locus")),
        };
        templates[bucket]
            .entry(entry.fr4_protein.clone())
            .or_default()
            .push(entry.allele_ref.clone());
    }
    let bytes = source.sequence.as_str().as_bytes();
    let mut windows_examined = 0;
    let mut qualified_pairs_in_retained_v = 0;
    let mut matching_j_groups = 0;
    let mut blocked_v_endpoints = vec![];
    let mut v_endpoints_without_j = vec![];
    let mut candidates = vec![];
    let v_retention_truncated = v_evidence.mappings.iter().any(|m| m.alignment.truncated);
    for mapping in &v_evidence.mappings {
        let index = locus_bucket(&mapping.locus);
        for (endpoint, projected) in mapping.alignment.endpoints.iter().zip(&mapping.projections) {
            if cancel() {
                return Err(Error::Cancelled);
            }
            if endpoint.end != projected.end {
                return Err(Error::Binding);
            }
            let Some(invariants) = &projected.invariant_correspondences else {
                blocked_v_endpoints.push(BlockedV {
                    endpoint: VEndpoint {
                        locus: mapping.locus.clone(),
                        end: endpoint.end,
                    },
                    issue: projected.projection_issue.clone().ok_or(Error::Binding)?,
                });
                continue;
            };
            let anchor = invariants
                .iter()
                .find(|m| m.reference_position == position(104))
                .ok_or(Error::Binding)?;
            if anchor.reference_position != position(104) || anchor.residue != 'C' {
                return Err(Error::Binding);
            }
            let cysteine = anchor.source_index;
            if cysteine + 1 != endpoint.end || bytes[cysteine] != b'C' {
                return Err(Error::Binding);
            }
            let loop_start = cysteine + 1;
            let first = loop_start + options.min_cdr3_residues;
            let stop = bytes[loop_start..]
                .iter()
                .position(|&b| b == b'*')
                .map_or(bytes.len(), |n| loop_start + n);
            let last = (loop_start + options.max_cdr3_residues).min(stop);
            let mut found = false;
            for j_start in first..=last {
                if cancel() {
                    return Err(Error::Cancelled);
                }
                let mut matches_by_length = BTreeMap::<usize, Vec<JMatch>>::new();
                for (reference_protein, allele_refs) in &templates[index] {
                    let Some(observed) = bytes.get(j_start..j_start + reference_protein.len())
                    else {
                        continue;
                    };
                    windows_examined += 1;
                    if windows_examined > limits.max_scan_windows {
                        return Err(Error::Limit("V/J scan windows"));
                    }
                    if observed[0] != if index == 0 { b'W' } else { b'F' }
                        || observed[1] != b'G'
                        || observed[3] != b'G'
                        || observed.contains(&b'*')
                    {
                        continue;
                    }
                    let mismatches = observed
                        .iter()
                        .zip(reference_protein.bytes())
                        .enumerate()
                        .filter_map(|(i, (&a, b))| {
                            (a != b).then_some(Mismatch {
                                source_index: j_start + i,
                                observed: a as char,
                                reference: b as char,
                            })
                        })
                        .collect::<Vec<_>>();
                    if mismatches.len() <= options.max_fr4_mismatches {
                        matches_by_length
                            .entry(reference_protein.len())
                            .or_default()
                            .push(JMatch {
                                reference_protein: reference_protein.clone(),
                                allele_refs: allele_refs.clone(),
                                mismatches,
                            });
                    }
                }
                if matches_by_length.is_empty() {
                    continue;
                }
                found = true;
                // Distinct actual matched ends remain separate candidates. Never
                // truncate a longer J to the shortest retained reference tail.
                for (fr4_length, j_matches) in matches_by_length {
                    qualified_pairs_in_retained_v += 1;
                    matching_j_groups += j_matches.len();
                    if candidates.len() >= limits.max_candidates {
                        continue;
                    }
                    let end = j_start + fr4_length;
                    let anchors = Anchors {
                        source_revision: v_evidence.source_revision.clone(),
                        cysteine_index: cysteine,
                        j_anchor_index: j_start,
                        provenance: format!(
                            "{}; conditional {:?} V end {}; V context {}; J corpus {}",
                            CANDIDATE_ENGINE,
                            mapping.locus,
                            endpoint.end,
                            v_evidence.context_revision,
                            v_evidence.corpus_revision
                        ),
                    };
                    let cdr1 = assign_loop(
                        source,
                        &imgt_loops::Kind::Cdr1,
                        invariants,
                        &v_evidence.source_revision,
                        &v_evidence.context_revision,
                    )?;
                    let cdr2 = assign_loop(
                        source,
                        &imgt_loops::Kind::Cdr2,
                        invariants,
                        &v_evidence.source_revision,
                        &v_evidence.context_revision,
                    )?;
                    let cdr3 =
                        number_validated_imgt_cdr3(source, &anchors, &v_evidence.source_revision)?;
                    let fr4 = bytes[j_start..end]
                        .iter()
                        .enumerate()
                        .map(|(i, &b)| NumberedResidue {
                            source_index: j_start + i,
                            residue: b as char,
                            position: position(118 + i as u16),
                        })
                        .collect();
                    let id = hash(
                        b"antibody-vj-candidate-id-7\0",
                        &(
                            &context_revision,
                            &mapping.locus,
                            endpoint.end,
                            j_start,
                            end,
                        ),
                        65536,
                    )?;
                    candidates.push(Candidate {
                        id,
                        locus: mapping.locus.clone(),
                        v_endpoint: endpoint.end,
                        representative_v_start: endpoint.upper.start,
                        v_projection_issue: projected.projection_issue.clone(),
                        source_end: end,
                        cdr1,
                        cdr2,
                        cdr3,
                        fr4,
                        j_matches,
                    });
                }
            }
            if !found {
                v_endpoints_without_j.push(VEndpoint {
                    locus: mapping.locus.clone(),
                    end: endpoint.end,
                });
            }
        }
    }
    if cancel() {
        return Err(Error::Cancelled);
    }
    let pair_retention_truncated = qualified_pairs_in_retained_v > candidates.len();
    Ok(Report {
        engine: CANDIDATE_ENGINE.into(),
        source_revision: v_evidence.source_revision.clone(),
        context_revision,
        options: options.clone(),
        limits: limits.clone(),
        reference_diagnostics: references::diagnostics(&options.references.corpus)?.to_vec(),
        v_evidence,
        windows_examined,
        qualified_pairs_in_retained_v,
        matching_j_groups,
        v_retention_truncated,
        pair_retention_truncated,
        blocked_v_endpoints,
        v_endpoints_without_j,
        candidates,
    })
}
impl Report {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_for(
        &self,
        source: &Molecule,
        options: &Options,
        limits: &Limits,
    ) -> Result<()> {
        if self.engine != CANDIDATE_ENGINE
            || self.reference_diagnostics.len() > 256
            || self
                .reference_diagnostics
                .iter()
                .any(|note| note.len() > 2048)
            || self.candidates.len() > MAX_CANDIDATES
            || self.candidates.iter().any(|c| {
                !bounded_loop(&c.cdr1)
                    || !bounded_loop(&c.cdr2)
                    || c.fr4.len() > 12
                    || c.cdr3.residues.len() > MAX_CDR3_RESIDUES
                    || c.j_matches.len() > 23
            })
            || *self != find_candidates(source, options, limits, &mut || false)?
        {
            return Err(Error::Binding);
        }
        Ok(())
    }
}

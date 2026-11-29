//! Compact assay-class scope from the SAME native complete-digest pool.
//! No report decoder restores this evidence into physical material.
use super::{GoldenGateReport, fusion_design::EndScope};
use crate::chemistry::{
    End, FivePrime, Polarity, Strand, ThreePrime,
    tracked_duplex::{CallState, Chemical, PositionEvidence, TrackedDuplex},
};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

const MAX_CAPTURE_STEPS: usize = 8;
const MAX_ENDS: usize = 256;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum EndClass {
    /// Literal 5-prime cohesive end of the admitted assay length and chemistry.
    AssayCompatible,
    /// Still physically present; this assay does not score its ligation class.
    OutsideAssay,
    /// Same cohesive class, but its chemistry cannot be scored by this assay.
    UnsupportedChemistry,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PhysicalEnd {
    pub fragment_index: usize,
    pub source_index: usize,
    pub left: bool,
    pub end: End,
    pub class: EndClass,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PositionEvidence, 4>")]
    pub relevant_calls: Vec<PositionEvidence>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Unavailable {
    IncompleteCleavage,
    MissingSelectedPath,
    UnsupportedChemistry,
    UnsupportedModification,
    UnsupportedSelectedJoin,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PathPart {
    pub source_index: usize,
    pub fragment_index: usize,
    pub reverse: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct FragmentGeometry {
    pub source_index: usize,
    pub fragment_index: usize,
    pub top_start: usize,
    pub bottom_start: i64,
    pub top_length: usize,
    pub bottom_length: usize,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct CutGeometry {
    pub recognition_start: usize,
    pub reverse: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub top_cut: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub bottom_cut: Option<usize>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceGeometry {
    pub source_index: usize,
    pub reference_revision: String,
    pub state_revision: String,
    pub site_count: usize,
    /// Only the exact two-site mutable preparation domain needs individual cuts.
    /// Larger immutable pools retain their count and actual fragment geometry.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CutGeometry, 2>")]
    pub two_cuts: Vec<CutGeometry>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Scope {
    pub checked_profile_revision: String,
    pub enzyme: super::GoldenGateEnzyme,
    pub circular: bool,
    pub selected_index: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PhysicalEnd, 256>")]
    pub ends: Vec<PhysicalEnd>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, FragmentGeometry, 128>")]
    pub fragments: Vec<FragmentGeometry>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceGeometry, 32>")]
    pub source_geometry: Vec<SourceGeometry>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PathPart, 32>")]
    pub selected_path: Vec<PathPart>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 32>")]
    pub carryover_sources: Vec<usize>,
    pub enumeration_complete: bool,
    pub scoring: EndScope,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub unavailable: Option<Unavailable>,
}
fn unavailable(message: &str) -> Error {
    Error::Unsupported(format!("Golden Gate full-pool assay scope: {message}"))
}
fn class(end: &End, k: usize) -> EndClass {
    if end.polarity != Polarity::FivePrime || end.overhang.len() != k {
        EndClass::OutsideAssay
    } else if end.chemistry.five_prime != FivePrime::Phosphate
        || end.chemistry.three_prime != ThreePrime::Hydroxyl
        || !end
            .overhang
            .bytes()
            .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T'))
    {
        EndClass::UnsupportedChemistry
    } else {
        EndClass::AssayCompatible
    }
}
/// Called only on the fresh report produced by the native reaction invocation.
/// Every pool end is retained; only literal compatible ends enter the published
/// cohesive-class calculation. No end is invented from a reverse orientation.
fn capture(
    report: &GoldenGateReport,
    fragments: &[TrackedDuplex],
    selected_index: usize,
    work: &mut ScopeWork,
) -> Result<Scope, Error> {
    if report.model != super::MODEL
        || report.fragments.len() > 128
        || report.sources.len() > 32
        || report.carryover_sources.len() > 32
    {
        return Err(Error::TooLarge);
    }
    let profile = report.options.enzyme.profile();
    let k = usize::try_from(
        profile.mechanism.require_single_pair()?.bottom
            - profile.mechanism.require_single_pair()?.top,
    )
    .map_err(|_| Error::TooLarge)?;
    let mut scope = Scope {
        checked_profile_revision: report.profile_revision.clone(),
        enzyme: report.options.enzyme,
        circular: report.options.circular,
        selected_index,
        ends: Vec::new(),
        fragments: Vec::new(),
        source_geometry: Vec::new(),
        selected_path: Vec::new(),
        carryover_sources: report.carryover_sources.clone(),
        enumeration_complete: report.enumeration_complete,
        scoring: EndScope {
            intended_junctions: Vec::new(),
            physical_competitors: Vec::new(),
        },
        unavailable: None,
    };
    if !report.products_determined
        || report.source_cleavage.len() != report.sources.len()
        || report.source_cleavage.iter().any(|e| !e.complete)
    {
        scope.unavailable = Some(Unavailable::IncompleteCleavage);
        return Ok(scope);
    }
    if fragments.len() != report.fragments.len() {
        return Err(unavailable("native tracked pool count changed"));
    }
    scope.source_geometry = report
        .source_cleavage
        .iter()
        .enumerate()
        .map(|(source_index, cleavage)| {
            let two_cuts = if cleavage.sites.len() == 2 {
                cleavage
                    .sites
                    .iter()
                    .map(|site| {
                        let [cut] = site.cuts.as_slice() else {
                            return Err(unavailable(
                                "Golden Gate requires one paired break per recognition occurrence",
                            ));
                        };
                        cut.raw.require_pair()?;
                        let pair = cut.bounded.map(|cut| cut.require_pair()).transpose()?;
                        Ok(CutGeometry {
                            recognition_start: site.recognition_start,
                            reverse: site.reverse,
                            top_cut: pair.map(|pair| pair.top as usize),
                            bottom_cut: pair.map(|pair| pair.bottom as usize),
                        })
                    })
                    .collect::<Result<Vec<_>, Error>>()?
            } else {
                Vec::new()
            };
            Ok(SourceGeometry {
                source_index,
                reference_revision: report.sources[source_index].revision.clone(),
                state_revision: cleavage.source_revision.clone(),
                site_count: cleavage.sites.len(),
                two_cuts,
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let mut physical = BTreeSet::new();
    for (fragment_index, fragment) in report.fragments.iter().enumerate() {
        scope.fragments.push(FragmentGeometry {
            source_index: fragment.source_index,
            fragment_index: fragment.fragment_index,
            top_start: fragment.top_start,
            bottom_start: fragment.bottom_start,
            top_length: fragment.duplex.top.len(),
            bottom_length: fragment.duplex.bottom.len(),
        });
        for (left, end) in [(true, &fragment.left_end), (false, &fragment.right_end)] {
            let Some(end) = end else {
                continue;
            };
            // Admit before cloning even unusual native ragged endpoint strings.
            if scope.ends.len() == MAX_ENDS || end.overhang.len() > 128 {
                return Err(Error::TooLarge);
            }
            let status = class(end, k);
            let relevant_calls = if matches!(
                status,
                EndClass::AssayCompatible | EndClass::UnsupportedChemistry
            ) {
                let tracked = &fragments[fragment_index];
                // A 5-prime cohesive left overhang is the actual stored Top
                // prefix; a right overhang is the actual stored Bottom prefix.
                let strand = if left { Strand::Top } else { Strand::Bottom };
                let sequence = if left {
                    &tracked.duplex.top
                } else {
                    &tracked.duplex.bottom
                };
                if sequence.len() < k {
                    return Err(unavailable("native cohesive strand shorter than its end"));
                }
                let mut calls = Vec::new();
                for index in 0..k {
                    let chemical = match sequence.as_str().as_bytes()[index] {
                        b'A' => Chemical::N6A,
                        b'C' => Chemical::C5C,
                        _ => continue,
                    };
                    work.charge()?;
                    let state = tracked.state_at(strand, chemical, index)?.ok_or_else(|| {
                        unavailable("native modification/base correspondence changed")
                    })?;
                    if state != CallState::Unmodified {
                        scope.unavailable = Some(Unavailable::UnsupportedModification);
                    }
                    calls.push(PositionEvidence {
                        strand,
                        index,
                        chemical,
                        state,
                    });
                }
                calls
            } else {
                Vec::new()
            };
            match status {
                EndClass::AssayCompatible => {
                    physical.insert(end.overhang.clone());
                }
                EndClass::UnsupportedChemistry => {
                    scope.unavailable = Some(Unavailable::UnsupportedChemistry);
                }
                EndClass::OutsideAssay => {}
            }
            scope.ends.push(PhysicalEnd {
                fragment_index,
                source_index: fragment.source_index,
                left,
                end: end.clone(),
                class: status,
                relevant_calls,
            });
        }
    }
    scope.scoring.physical_competitors = physical.into_iter().collect();
    let Some(selected) = report.candidates.get(selected_index) else {
        scope.unavailable = Some(Unavailable::MissingSelectedPath);
        return Ok(scope);
    };
    if selected.path.is_empty() || selected.path.len() > 32 {
        return Err(unavailable(
            "selected path is outside the bounded native domain",
        ));
    }
    scope.selected_path = selected
        .path
        .iter()
        .map(|choice| {
            let fragment = report
                .fragments
                .get(choice.fragment)
                .ok_or_else(|| unavailable("selected fragment out of pool"))?;
            Ok(PathPart {
                source_index: fragment.source_index,
                fragment_index: fragment.fragment_index,
                reverse: choice.reverse,
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let (joining, unsupported) = scope.joining_scope()?;
    scope.scoring.intended_junctions = joining;
    if unsupported {
        scope.unavailable = Some(Unavailable::UnsupportedSelectedJoin);
    }
    Ok(scope)
}

/// Invocation-local observer. A nested replay with a different plan identity
/// cannot overwrite the enclosing plan's selected reaction scope.
#[derive(Clone, Debug)]
pub(crate) struct ResolvedSelection {
    pub candidate_index: usize,
    pub directed_sequence_key: String,
    pub physical_sequence_key: String,
}

pub(crate) struct Capture {
    plan_revision: String,
    selected_steps: BTreeSet<usize>,
    pub scopes: BTreeMap<usize, Result<Scope, Error>>,
    work: ScopeWork,
    preparations: BTreeSet<usize>,
    pub pcr: BTreeMap<usize, Result<PcrFrame, Error>>,
    resolution_paths: BTreeMap<usize, Vec<PathPart>>,
    pub resolutions: BTreeMap<usize, ResolvedSelection>,
}
impl Capture {
    pub fn new(
        plan_revision: String,
        steps: impl IntoIterator<Item = usize>,
        preparations: impl IntoIterator<Item = usize>,
    ) -> Result<Self, Error> {
        let selected_steps: BTreeSet<_> = steps.into_iter().collect();
        let preparations: BTreeSet<_> = preparations.into_iter().collect();
        if preparations.len() > super::hierarchical_fusion::MAX_VARIABLES {
            return Err(Error::TooLarge);
        }
        if selected_steps.is_empty()
            || selected_steps.len() > MAX_CAPTURE_STEPS
            || plan_revision.len() != 64
            || !plan_revision
                .bytes()
                .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
        {
            return Err(unavailable("invalid bounded plan/step scope"));
        }
        Ok(Self {
            plan_revision,
            selected_steps,
            scopes: BTreeMap::new(),
            work: ScopeWork {
                used: 0,
                limit: super::fusion_design::MAX_SEARCH_WORK,
            },
            preparations,
            pcr: BTreeMap::new(),
            resolution_paths: BTreeMap::new(),
            resolutions: BTreeMap::new(),
        })
    }
    pub fn for_step<'a>(&'a mut self, plan_revision: &str, step: usize) -> Option<Target<'a>> {
        (self.plan_revision == plan_revision && self.selected_steps.contains(&step)).then_some(
            Target {
                capture: self,
                step,
            },
        )
    }
    pub fn begin(&mut self, plan_revision: String) -> Result<(), Error> {
        if plan_revision.len() != 64
            || !plan_revision
                .bytes()
                .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
        {
            return Err(unavailable("invalid plan identity"));
        }
        self.plan_revision = plan_revision;
        self.scopes.clear();
        self.pcr.clear();
        self.resolution_paths.clear();
        self.resolutions.clear();
        Ok(())
    }
    /// Private counterfactual probe: physical paths, never target sequence or
    /// numeric enumeration positions, select intermediate native materials.
    pub(crate) fn resolving_paths(&self) -> bool {
        !self.resolution_paths.is_empty()
    }
    pub fn begin_resolution(
        &mut self,
        plan_revision: String,
        paths: BTreeMap<usize, Vec<PathPart>>,
    ) -> Result<(), Error> {
        if paths.len() != self.selected_steps.len()
            || paths.iter().any(|(step, path)| {
                !self.selected_steps.contains(step) || path.is_empty() || path.len() > 32
            })
        {
            return Err(unavailable("invalid native path-resolution roster"));
        }
        self.begin(plan_revision)?;
        self.resolution_paths = paths;
        Ok(())
    }
    pub fn record_pcr(
        &mut self,
        plan_revision: &str,
        step: usize,
        source: &crate::planning::plan::Source,
        frame: crate::cloning::pcr::source::Template<'_>,
        geometry: &crate::sequence::analysis::PcrGeometryProduct,
        forward: &crate::sequence::analysis::Primer,
        reverse: &crate::sequence::analysis::Primer,
    ) {
        if self.plan_revision != plan_revision || !self.preparations.contains(&step) {
            return;
        }
        let receipt = if forward.name == reverse.name
            || !geometry.product.primer_witnesses.iter().any(|w| {
                w.forward_index == 0
                    && w.reverse_index == 1
                    && w.forward_primer == forward.name
                    && w.reverse_primer == reverse.name
            }) {
            Err(unavailable(
                "alternate/self oligo role cannot provide the declared mutable producer geometry",
            ))
        } else {
            Ok(PcrFrame {
                source: source.clone(),
                strand: frame.strand,
                frame_length: frame.sequence.len(),
                topology: frame.topology,
                forward_start: geometry.product.forward_start,
                reverse_start: geometry.product.reverse_start,
                forward_tail_length: geometry.forward_tail_length,
                reverse_tail_length: geometry.reverse_tail_length,
                product_length: geometry.product.sequence.len(),
            })
        };
        self.pcr.insert(step, receipt);
    }
    pub fn endpoint_work(&self) -> usize {
        self.work.used
    }
    pub fn restrict_endpoint_remaining(&mut self, remaining: usize) {
        self.work.limit = self
            .work
            .limit
            .min(self.work.used.saturating_add(remaining));
    }
    pub fn endpoint_limited(&self) -> bool {
        self.work.used == self.work.limit
    }
}
/// Private binding from the one actual unique exact-PCR result. No product DNA
/// is copied and this receipt is never accepted from a serialized payload.
#[derive(Clone)]
pub(crate) struct PcrFrame {
    pub source: crate::planning::plan::Source,
    pub strand: Strand,
    pub frame_length: usize,
    pub topology: collagene_model::Topology,
    pub forward_start: usize,
    pub reverse_start: usize,
    pub forward_tail_length: usize,
    pub reverse_tail_length: usize,
    pub product_length: usize,
}
struct ScopeWork {
    used: usize,
    limit: usize,
}
impl ScopeWork {
    fn charge(&mut self) -> Result<(), Error> {
        if self.used == self.limit {
            return Err(Error::TooLarge);
        }
        self.used += 1;
        Ok(())
    }
}
pub(crate) struct Target<'a> {
    capture: &'a mut Capture,
    step: usize,
}
impl Target<'_> {
    pub fn resolution_path(&self) -> Option<&[PathPart]> {
        self.capture
            .resolution_paths
            .get(&self.step)
            .map(Vec::as_slice)
    }
    pub fn record(self, report: &GoldenGateReport, fragments: &[TrackedDuplex], selected: usize) {
        if self.capture.resolution_paths.contains_key(&self.step) {
            if let Some(candidate) = report.candidates.get(selected) {
                self.capture.resolutions.insert(
                    self.step,
                    ResolvedSelection {
                        candidate_index: selected,
                        directed_sequence_key: candidate.directed_sequence_key.clone(),
                        physical_sequence_key: candidate.physical_sequence_key.clone(),
                    },
                );
            }
        }
        let scope = capture(report, fragments, selected, &mut self.capture.work);
        self.capture.scopes.insert(self.step, scope);
    }
}

#[cfg(test)]
mod tests;

impl Scope {
    fn selected_ends(&self, part: &PathPart) -> Result<(&End, &End), Error> {
        let pool = self
            .fragments
            .iter()
            .position(|fragment| {
                fragment.source_index == part.source_index
                    && fragment.fragment_index == part.fragment_index
            })
            .ok_or_else(|| unavailable("selected fragment is out of pool"))?;
        let left = &self
            .ends
            .iter()
            .find(|end| end.fragment_index == pool && end.left)
            .ok_or_else(|| unavailable("selected left endpoint missing"))?
            .end;
        let right = &self
            .ends
            .iter()
            .find(|end| end.fragment_index == pool && !end.left)
            .ok_or_else(|| unavailable("selected right endpoint missing"))?
            .end;
        Ok(if part.reverse {
            (right, left)
        } else {
            (left, right)
        })
    }
    /// One derivation of selected intended joins for both capture and readonly
    /// structure validation. Reverse changes the end position, not its molecule.
    fn joining_scope(&self) -> Result<(Vec<String>, bool), Error> {
        if self.selected_path.is_empty() {
            return Ok((Vec::new(), false));
        }
        let k = usize::try_from(
            self.enzyme
                .profile()
                .mechanism
                .require_single_pair()?
                .bottom
                - self.enzyme.profile().mechanism.require_single_pair()?.top,
        )
        .map_err(|_| Error::TooLarge)?;
        let count = self.selected_path.len() - usize::from(!self.circular);
        let mut joins = Vec::new();
        let mut unsupported = count == 0;
        for index in 0..count {
            let (_, right) = self.selected_ends(&self.selected_path[index])?;
            let (left, _) =
                self.selected_ends(&self.selected_path[(index + 1) % self.selected_path.len()])?;
            if !matches!(class(right, k), EndClass::AssayCompatible)
                || !matches!(class(left, k), EndClass::AssayCompatible)
                || right
                    .overhang
                    .bytes()
                    .zip(left.overhang.bytes().rev())
                    .any(|(a, b)| {
                        a != collagene_model::complement(b, collagene_model::Alphabet::Dna)
                    })
            {
                unsupported = true;
            } else {
                joins.push(right.overhang.clone());
            }
        }
        Ok((joins, unsupported))
    }
    pub fn validate(&self) -> Result<(), Error> {
        if self.checked_profile_revision.len() != 64
            || !self
                .checked_profile_revision
                .bytes()
                .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
        {
            return Err(unavailable("checked physical profile pin changed"));
        }
        if self.ends.len() > MAX_ENDS
            || self.fragments.len() > 128
            || self.selected_path.len() > 32
            || self.carryover_sources.len() > 32
            || self.source_geometry.len() > 32
            || self.scoring.intended_junctions.len() > 32
            || self.scoring.physical_competitors.len() > MAX_ENDS
        {
            return Err(Error::TooLarge);
        }
        let k = usize::try_from(
            self.enzyme
                .profile()
                .mechanism
                .require_single_pair()?
                .bottom
                - self.enzyme.profile().mechanism.require_single_pair()?.top,
        )
        .map_err(|_| Error::TooLarge)?;
        let mut positions = BTreeSet::new();
        let mut physical = BTreeSet::new();
        let mut uncertain = false;
        for end in &self.ends {
            let fragment = self
                .fragments
                .get(end.fragment_index)
                .ok_or_else(|| unavailable("endpoint fragment is out of range"))?;
            if !positions.insert((end.fragment_index, end.left))
                || fragment.source_index != end.source_index
                || end.end.overhang.len() > 128
            {
                return Err(unavailable("endpoint identity changed"));
            }
            let expected = class(&end.end, k);
            if std::mem::discriminant(&expected) != std::mem::discriminant(&end.class) {
                return Err(unavailable("endpoint assay class changed"));
            }
            match expected {
                EndClass::OutsideAssay => {
                    if !end.relevant_calls.is_empty() {
                        return Err(unavailable(
                            "outside-assay endpoint has invented comparable calls",
                        ));
                    }
                }
                EndClass::AssayCompatible | EndClass::UnsupportedChemistry => {
                    let bases: Vec<_> = end
                        .end
                        .overhang
                        .bytes()
                        .enumerate()
                        .filter_map(|(index, base)| match base {
                            b'A' => Some((index, Chemical::N6A)),
                            b'C' => Some((index, Chemical::C5C)),
                            _ => None,
                        })
                        .collect();
                    if bases.len() != end.relevant_calls.len()
                        || bases
                            .iter()
                            .zip(&end.relevant_calls)
                            .any(|((index, chemical), call)| {
                                call.index != *index
                                    || call.chemical != *chemical
                                    || call.strand
                                        != if end.left {
                                            Strand::Top
                                        } else {
                                            Strand::Bottom
                                        }
                            })
                    {
                        return Err(unavailable("relevant cohesive-call evidence changed"));
                    }
                    uncertain |= end
                        .relevant_calls
                        .iter()
                        .any(|call| call.state != CallState::Unmodified)
                        || matches!(expected, EndClass::UnsupportedChemistry);
                    if matches!(expected, EndClass::AssayCompatible) {
                        physical.insert(end.end.overhang.clone());
                    }
                }
            }
        }
        if self.scoring.physical_competitors != physical.into_iter().collect::<Vec<_>>() {
            return Err(unavailable("literal physical competitor set changed"));
        }
        if uncertain && self.unavailable.is_none() {
            return Err(unavailable(
                "uncertain endpoint assay comparability was promoted",
            ));
        }
        for (index, source) in self.source_geometry.iter().enumerate() {
            if source.reference_revision.len() != 64
                || source.state_revision.len() != 64
                || !source
                    .reference_revision
                    .bytes()
                    .chain(source.state_revision.bytes())
                    .all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
                || source.source_index != index
                || source.two_cuts.len() != if source.site_count == 2 { 2 } else { 0 }
            {
                return Err(unavailable("checked source-cut descriptor changed"));
            }
        }
        for part in &self.selected_path {
            if !self.fragments.iter().any(|fragment| {
                fragment.source_index == part.source_index
                    && fragment.fragment_index == part.fragment_index
            }) {
                return Err(unavailable("selected source-fragment occurrence missing"));
            }
        }
        let (joins, unsupported) = self.joining_scope()?;
        if joins != self.scoring.intended_junctions || (unsupported && self.unavailable.is_none()) {
            return Err(unavailable("selected intended joining set changed"));
        }
        let reason_matches = match self.unavailable {
            None => true,
            Some(Unavailable::UnsupportedChemistry) => self
                .ends
                .iter()
                .any(|end| matches!(end.class, EndClass::UnsupportedChemistry)),
            Some(Unavailable::UnsupportedModification) => self
                .ends
                .iter()
                .flat_map(|end| &end.relevant_calls)
                .any(|call| call.state != CallState::Unmodified),
            Some(Unavailable::UnsupportedSelectedJoin) => unsupported,
            Some(Unavailable::MissingSelectedPath) => self.selected_path.is_empty(),
            Some(Unavailable::IncompleteCleavage) => {
                self.selected_path.is_empty() && self.fragments.is_empty()
            }
        };
        if !reason_matches {
            return Err(unavailable(
                "assay-unavailability reason has no retained witness",
            ));
        }
        crate::cloning::ligation::fidelity::physical_scope(
            k,
            &self.scoring.intended_junctions,
            &self.scoring.physical_competitors,
        )?;
        Ok(())
    }
}

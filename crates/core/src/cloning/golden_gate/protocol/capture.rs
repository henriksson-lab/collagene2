//! Admission and copying from an already-owned native pool. No chemistry rerun.
use super::*;
use crate::verification::replay_budget::ReplayBudget;
use serde::ser::{SerializeSeq, Serializer};

const PIN_SPACE: &str = "0000000000000000000000000000000000000000000000000000000000000000";
#[derive(Serialize)]
struct SourceView<'a> {
    source: &'a Source,
    reference_revision: &'a str,
    state_revision: &'a str,
    recognition_sites: usize,
    cleavage_complete: bool,
}
#[derive(Serialize)]
struct FragmentView<'a> {
    source_index: usize,
    source_fragment_index: usize,
    top_start: usize,
    bottom_start: i64,
    top_length: usize,
    bottom_length: usize,
    topology: Topology,
    left: Option<&'a End>,
    right: Option<&'a End>,
}
#[derive(Serialize)]
struct CandidateView<'a> {
    index: usize,
    path: &'a [super::super::OrientedFragment],
    directed_sequence_key: &'a str,
    physical_sequence_key: &'a str,
    length: usize,
    topology: Topology,
    recut_sites: usize,
    recut_complete: bool,
    restriction_site_free: bool,
}
impl<'a> CandidateView<'a> {
    fn new(index: usize, candidate: &'a super::super::GoldenGateCandidate) -> Self {
        Self {
            index,
            path: &candidate.path,
            directed_sequence_key: &candidate.directed_sequence_key,
            physical_sequence_key: &candidate.physical_sequence_key,
            length: candidate.duplex.top.len(),
            topology: candidate.duplex.topology,
            recut_sites: candidate.recut_sites.len(),
            recut_complete: candidate.cleavage.complete,
            restriction_site_free: candidate.restriction_site_free,
        }
    }
}
struct CandidateViews<'a> {
    pool: &'a super::super::GoldenGateReport,
    indices: &'a [usize],
}
impl Serialize for CandidateViews<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.indices.len()))?;
        for index in self.indices {
            sequence
                .serialize_element(&CandidateView::new(*index, &self.pool.candidates[*index]))?;
        }
        sequence.end()
    }
}
/// Exactly the owned Details encoding, with source/path/text data borrowed.
#[derive(Serialize)]
struct DetailsView<'a> {
    engine_version: &'a str,
    pool_model: &'a str,
    profile_revision: &'a str,
    options: &'a GoldenGateOptions,
    sources: &'a [SourceView<'a>],
    fragments: &'a [FragmentView<'a>],
    candidates: CandidateViews<'a>,
    candidate_count: usize,
    candidates_omitted: usize,
    accepted: Option<usize>,
    carryover_sources: &'a [usize],
    products_determined: bool,
    enumeration_complete: bool,
    capture_complete: bool,
    states_examined: usize,
    cleavage_comparisons: usize,
    warnings: &'a [String],
    truncation_reasons: &'a [String],
    statement: &'a str,
    revision: &'a str,
}
impl<'a> DetailsView<'a> {
    fn new(
        pool: &'a super::super::GoldenGateReport,
        sources: &'a [SourceView<'a>],
        fragments: &'a [FragmentView<'a>],
        indices: &'a [usize],
        accepted: Option<usize>,
    ) -> Self {
        DetailsView {
            engine_version: ENGINE_VERSION,
            pool_model: &pool.model,
            profile_revision: &pool.profile_revision,
            options: &pool.options,
            sources,
            fragments,
            candidates: CandidateViews { pool, indices },
            candidate_count: pool.candidates.len(),
            candidates_omitted: pool.candidates.len() - indices.len(),
            accepted,
            carryover_sources: &pool.carryover_sources,
            products_determined: pool.products_determined,
            enumeration_complete: pool.enumeration_complete,
            capture_complete: indices.len() == pool.candidates.len(),
            states_examined: pool.states_examined,
            cleavage_comparisons: pool.comparisons,
            warnings: &pool.warnings,
            truncation_reasons: &pool.truncation_reasons,
            statement: STATEMENT,
            revision: PIN_SPACE,
        }
    }
}
fn measure(
    pool: &super::super::GoldenGateReport,
    templates: &[Source],
    accepted: Option<usize>,
    remaining: usize,
) -> Result<(Vec<usize>, usize), Error> {
    if pool.sources.len() != templates.len()
        || pool.source_cleavage.len() != templates.len()
        || templates.len() > 32
        || pool.fragments.len() > 128
        || pool.candidates.len() > 1000
        || pool.warnings.len() > 64
        || pool.truncation_reasons.len() > 64
        || pool
            .warnings
            .iter()
            .chain(&pool.truncation_reasons)
            .any(|text| text.len() > 1024)
        || accepted.is_some_and(|index| index >= pool.candidates.len())
    {
        return Err(Error::TooLarge);
    }
    // Bounded reference-only descriptors; no original model or product DNA.
    let sources = pool
        .sources
        .iter()
        .zip(&pool.source_cleavage)
        .zip(templates)
        .map(|((source, state), binding)| SourceView {
            source: binding,
            reference_revision: &source.revision,
            state_revision: &state.source_revision,
            recognition_sites: source.recognition_sites.len(),
            cleavage_complete: state.complete,
        })
        .collect::<Vec<_>>();
    let fragments = pool
        .fragments
        .iter()
        .map(|fragment| FragmentView {
            source_index: fragment.source_index,
            source_fragment_index: fragment.fragment_index,
            top_start: fragment.top_start,
            bottom_start: fragment.bottom_start,
            top_length: fragment.duplex.top.len(),
            bottom_length: fragment.duplex.bottom.len(),
            topology: fragment.duplex.topology,
            left: fragment.left_end.as_ref(),
            right: fragment.right_end.as_ref(),
        })
        .collect::<Vec<_>>();
    let maximum = remaining.min(MAX_STEP_BYTES);
    let base = bounded_json::size(
        &DetailsView::new(pool, &sources, &fragments, &[], accepted),
        maximum,
    )?;
    // Scalar widths may shrink as candidates_omitted decreases. Keep a
    // small conservative allowance while choosing rows; measure exact final
    // bytes before any owned source/end/path/string copy below.
    let mut used = base.checked_add(32).ok_or(Error::TooLarge)?;
    let mut indices = Vec::with_capacity(pool.candidates.len());
    for index in accepted
        .into_iter()
        .chain((0..pool.candidates.len()).filter(|index| Some(*index) != accepted))
    {
        let row = bounded_json::size(
            &CandidateView::new(index, &pool.candidates[index]),
            MAX_STEP_BYTES,
        )?;
        let proposed = used
            .checked_add(row)
            .and_then(|n| n.checked_add(1))
            .ok_or(Error::TooLarge)?;
        if proposed > maximum {
            if Some(index) == accepted {
                return Err(Error::TooLarge);
            }
            break;
        }
        used = proposed;
        indices.push(index);
    }
    let bytes = bounded_json::size(
        &DetailsView::new(pool, &sources, &fragments, &indices, accepted),
        maximum,
    )?;
    Ok((indices, bytes))
}

struct PendingSource {
    reference_revision: String,
    state_revision: String,
    recognition_sites: usize,
    cleavage_complete: bool,
}
/// Ownership-only staging. Keys, native path vectors, endpoints and pins MOVE
/// out of an intermediate pool; no source/product DNA or phase cap is copied.
/// Actual source-locator/static-text copies are admitted only after native phase
/// assessment, using the final envelope and shared copy-work allowance.
pub(crate) struct Pending {
    pool_model: String,
    profile_revision: String,
    options: GoldenGateOptions,
    sources: Vec<PendingSource>,
    fragments: Vec<Fragment>,
    candidates: Vec<Candidate>,
    candidate_count: usize,
    candidates_omitted: usize,
    accepted: Option<usize>,
    carryover_sources: Vec<usize>,
    products_determined: bool,
    enumeration_complete: bool,
    states_examined: usize,
    cleavage_comparisons: usize,
    warnings: Vec<String>,
    truncation_reasons: Vec<String>,
    pub bytes: usize,
}
struct BoundSources<'a> {
    sources: &'a [PendingSource],
    templates: &'a [Source],
}
impl Serialize for BoundSources<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.sources.len()))?;
        for (source, template) in self.sources.iter().zip(self.templates) {
            sequence.serialize_element(&SourceView {
                source: template,
                reference_revision: &source.reference_revision,
                state_revision: &source.state_revision,
                recognition_sites: source.recognition_sites,
                cleavage_complete: source.cleavage_complete,
            })?;
        }
        sequence.end()
    }
}
struct PendingView<'a> {
    pending: &'a Pending,
    templates: &'a [Source],
}
impl Serialize for PendingView<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let Pending {
            pool_model,
            profile_revision,
            options,
            sources,
            fragments,
            candidates,
            candidate_count,
            candidates_omitted,
            accepted,
            carryover_sources,
            products_determined,
            enumeration_complete,
            states_examined,
            cleavage_comparisons,
            warnings,
            truncation_reasons,
            bytes: _,
        } = self.pending;
        let mut state = serializer.serialize_struct("Details", 22)?;
        state.serialize_field("engine_version", ENGINE_VERSION)?;
        state.serialize_field("pool_model", pool_model)?;
        state.serialize_field("profile_revision", profile_revision)?;
        state.serialize_field("options", options)?;
        state.serialize_field(
            "sources",
            &BoundSources {
                sources,
                templates: self.templates,
            },
        )?;
        state.serialize_field("fragments", fragments)?;
        state.serialize_field("candidates", candidates)?;
        state.serialize_field("candidate_count", candidate_count)?;
        state.serialize_field("candidates_omitted", candidates_omitted)?;
        state.serialize_field("accepted", accepted)?;
        state.serialize_field("carryover_sources", carryover_sources)?;
        state.serialize_field("products_determined", products_determined)?;
        state.serialize_field("enumeration_complete", enumeration_complete)?;
        state.serialize_field("capture_complete", &(*candidates_omitted == 0))?;
        state.serialize_field("states_examined", states_examined)?;
        state.serialize_field("cleavage_comparisons", cleavage_comparisons)?;
        state.serialize_field("warnings", warnings)?;
        state.serialize_field("truncation_reasons", truncation_reasons)?;
        state.serialize_field("statement", STATEMENT)?;
        state.serialize_field("revision", PIN_SPACE)?;
        state.end()
    }
}
fn moved_candidate(index: usize, candidate: super::super::GoldenGateCandidate) -> Candidate {
    Candidate {
        index,
        path: candidate.path,
        directed_sequence_key: candidate.directed_sequence_key,
        physical_sequence_key: candidate.physical_sequence_key,
        length: candidate.duplex.top.len(),
        topology: candidate.duplex.topology,
        recut_sites: candidate.recut_sites.len(),
        recut_complete: candidate.cleavage.complete,
        restriction_site_free: candidate.restriction_site_free,
    }
}
fn moved_fragment(fragment: super::super::GoldenGateFragment) -> Fragment {
    Fragment {
        source_index: fragment.source_index,
        source_fragment_index: fragment.fragment_index,
        top_start: fragment.top_start,
        bottom_start: fragment.bottom_start,
        top_length: fragment.duplex.top.len(),
        bottom_length: fragment.duplex.bottom.len(),
        topology: fragment.duplex.topology,
        left: fragment.left_end,
        right: fragment.right_end,
    }
}
impl Pending {
    pub(crate) fn from_pool(
        pool: super::super::GoldenGateReport,
        templates: &[Source],
        accepted: Option<usize>,
        remaining: usize,
    ) -> Option<Self> {
        let (indices, bytes) = measure(&pool, templates, accepted, remaining).ok()?;
        let selected: BTreeSet<_> = indices.into_iter().collect();
        let count = pool.candidates.len();
        Some(Self {
            pool_model: pool.model,
            profile_revision: pool.profile_revision,
            options: pool.options,
            sources: pool
                .sources
                .into_iter()
                .zip(pool.source_cleavage)
                .map(|(source, state)| PendingSource {
                    reference_revision: source.revision,
                    state_revision: state.source_revision,
                    recognition_sites: source.recognition_sites.len(),
                    cleavage_complete: state.complete,
                })
                .collect(),
            fragments: pool.fragments.into_iter().map(moved_fragment).collect(),
            candidates: pool
                .candidates
                .into_iter()
                .enumerate()
                .filter(|(index, _)| selected.contains(index))
                .map(|(index, candidate)| moved_candidate(index, candidate))
                .collect(),
            candidate_count: count,
            candidates_omitted: count - selected.len(),
            accepted,
            carryover_sources: pool.carryover_sources,
            products_determined: pool.products_determined,
            enumeration_complete: pool.enumeration_complete,
            states_examined: pool.states_examined,
            cleavage_comparisons: pool.comparisons,
            warnings: pool.warnings,
            truncation_reasons: pool.truncation_reasons,
            bytes,
        })
    }
    fn into_details(self, templates: &[Source]) -> Result<Details, Error> {
        let mut details = Details {
            engine_version: ENGINE_VERSION.into(),
            pool_model: self.pool_model,
            profile_revision: self.profile_revision,
            options: self.options,
            sources: self
                .sources
                .into_iter()
                .zip(templates)
                .map(|(source, template)| SourceBinding {
                    source: template.clone(),
                    reference_revision: source.reference_revision,
                    state_revision: source.state_revision,
                    recognition_sites: source.recognition_sites,
                    cleavage_complete: source.cleavage_complete,
                })
                .collect(),
            fragments: self.fragments,
            candidates: self.candidates,
            candidate_count: self.candidate_count,
            candidates_omitted: self.candidates_omitted,
            accepted: self.accepted,
            carryover_sources: self.carryover_sources,
            products_determined: self.products_determined,
            enumeration_complete: self.enumeration_complete,
            capture_complete: self.candidates_omitted == 0,
            states_examined: self.states_examined,
            cleavage_comparisons: self.cleavage_comparisons,
            warnings: self.warnings,
            truncation_reasons: self.truncation_reasons,
            statement: STATEMENT.into(),
            revision: PIN_SPACE.into(),
        };
        details.revision = details.identity()?;
        details.validate_documentary()?;
        Ok(details)
    }
    pub(crate) fn finish(
        self,
        templates: &[Source],
        available: usize,
        scientific: &mut ReplayBudget<'_>,
    ) -> Result<Details, LimitReason> {
        if templates.len() != self.sources.len() {
            return Err(LimitReason::Budget);
        }
        let bytes = bounded_json::size(
            &PendingView {
                pending: &self,
                templates,
            },
            available.min(MAX_STEP_BYTES),
        )
        .map_err(|_| LimitReason::Budget)?;
        if bytes != self.bytes {
            return Err(LimitReason::Budget);
        }
        scientific
            .retain_documentary(bytes)
            .map_err(|_| LimitReason::CaptureWork)?;
        self.into_details(templates)
            .map_err(|_| LimitReason::Budget)
    }
}

/// The final native full pool stays owned by Evaluation for existing consumers.
/// Its compact metadata copies occur ONLY after phase assessment and admission.
pub(crate) fn capture_final(
    pool: &super::super::GoldenGateReport,
    templates: &[Source],
    accepted: Option<usize>,
    remaining: usize,
    scientific: &mut ReplayBudget<'_>,
) -> Result<(Details, usize), LimitReason> {
    let (indices, bytes) =
        measure(pool, templates, accepted, remaining).map_err(|_| LimitReason::Budget)?;
    scientific
        .retain_documentary(bytes)
        .map_err(|_| LimitReason::CaptureWork)?;
    let pending = Pending {
        pool_model: pool.model.clone(),
        profile_revision: pool.profile_revision.clone(),
        options: pool.options.clone(),
        sources: pool
            .sources
            .iter()
            .zip(&pool.source_cleavage)
            .map(|(source, state)| PendingSource {
                reference_revision: source.revision.clone(),
                state_revision: state.source_revision.clone(),
                recognition_sites: source.recognition_sites.len(),
                cleavage_complete: state.complete,
            })
            .collect(),
        fragments: pool
            .fragments
            .iter()
            .map(|fragment| Fragment {
                source_index: fragment.source_index,
                source_fragment_index: fragment.fragment_index,
                top_start: fragment.top_start,
                bottom_start: fragment.bottom_start,
                top_length: fragment.duplex.top.len(),
                bottom_length: fragment.duplex.bottom.len(),
                topology: fragment.duplex.topology,
                left: fragment.left_end.clone(),
                right: fragment.right_end.clone(),
            })
            .collect(),
        candidates: indices
            .iter()
            .map(|index| {
                let candidate = &pool.candidates[*index];
                Candidate {
                    index: *index,
                    path: candidate.path.clone(),
                    directed_sequence_key: candidate.directed_sequence_key.clone(),
                    physical_sequence_key: candidate.physical_sequence_key.clone(),
                    length: candidate.duplex.top.len(),
                    topology: candidate.duplex.topology,
                    recut_sites: candidate.recut_sites.len(),
                    recut_complete: candidate.cleavage.complete,
                    restriction_site_free: candidate.restriction_site_free,
                }
            })
            .collect(),
        candidate_count: pool.candidates.len(),
        candidates_omitted: pool.candidates.len() - indices.len(),
        accepted,
        carryover_sources: pool.carryover_sources.clone(),
        products_determined: pool.products_determined,
        enumeration_complete: pool.enumeration_complete,
        states_examined: pool.states_examined,
        cleavage_comparisons: pool.comparisons,
        warnings: pool.warnings.clone(),
        truncation_reasons: pool.truncation_reasons.clone(),
        bytes,
    };
    pending
        .into_details(templates)
        .map(|details| (details, bytes))
        .map_err(|_| LimitReason::Budget)
}

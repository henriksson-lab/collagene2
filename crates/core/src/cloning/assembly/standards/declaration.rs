//! Advisory original-source declarations resolved into the existing standards checker.
//! No physical operation, implicit coordinate conversion or product gate lives here.
use super::{Report, Request, SourceBinding, SourcePart};
use crate::{
    chemistry::{Strand, tracked_duplex::TrackedDuplex},
    encoding::bounded_json,
    planning::plan::{DesignPlan, PlanInput, Source},
    verification::evidence::{StepOutcome, StepState},
};
use collagene_assembly_standards::{assessment::Limits, profile::Profile};
use collagene_model::{Alphabet, Error, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
};

pub const DECLARED_ENGINE: &str = "declared-source-standard-review-2";
pub const MAX_DECLARATION_BYTES: usize = 128 * 1024;
pub(crate) const MIN_REVIEW_BYTES: usize = 4096;
const REVIEW_OVERHEAD: usize = 256 * 1024;
pub const MAX_DECLARED_REVIEW_BYTES: usize = super::MAX_REPORT_BYTES + 256 * 1024;
const MAX_REQUEST_BYTES: usize = 16 * 1024 * 1024;
const MAX_PLAN_BYTES: usize = 32 * 1024 * 1024;
const SCOPE: &str = "Advisory sequence-format review of explicitly declared original-reference or freshly reconstructed stored-strand part intervals and body boundaries only. Prepared Top/Bottom axes include their actual literal additions and overhang calls; they are not inherited-original coordinates. Native grammar, site facts, additions, certainty and search limits are retained. This is not physical end validation, cleavage, assembly, coding-frame/function/expression or full-standard/vector compliance. Nick and pairing geometry is context, never a chemical compatibility pass. Products, chemistry, independent target checks and global cloning status are unchanged by this advice.";
macro_rules! value {
    ($item:item) => {
        #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
macro_rules! data {
    ($item:item) => {
        #[derive(Debug, Clone, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
value! {
    pub struct ProfileRef {
        pub profile_id: String,
        pub profile_identity: String,
    }
}
value! {
    #[derive(Copy)]
    pub enum PartAxis {
        OriginalReference,
        PreparedTop,
        PreparedBottom,
    }
}
value! {
    #[derive(Copy)]
    pub enum PartInterval {
        Full,
        Range { start: usize, length: usize },
    }
}
impl PartInterval {
    fn resolve(self, length: usize) -> (usize, usize) {
        match self {
            Self::Full => (0, length),
            Self::Range { start, length } => (start, length),
        }
    }
}
value! {
    pub struct DeclaredPart {
        pub role: String,
        /// Exact declared row/root dependency, not inheritance of every prepared call.
        pub input_id: String,
        pub source_revision: String,
        pub axis: PartAxis,
        /// Filled from the actual native compiler row. Unresolved recipe intents
        /// carry None; no original input is silently promoted to prepared stock.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub prepared_source: Option<Source>,
        pub interval: PartInterval,
        pub reverse: bool,
        pub slot: String,
        pub body_start: usize,
        pub body_end: usize,
    }
}
value! {
    pub struct DuplexGeometry {
        pub top_length: usize,
        pub bottom_length: usize,
        pub bottom_start: i64,
        pub nick_count: usize,
    }
}
value! {
    pub enum CoordinateBinding {
        OriginalReference {
            input_id: String,
            source_revision: String,
            source_length: usize,
            topology: Topology,
        },
        PreparedStrand {
            input_id: String,
            source_revision: String,
            step_index: usize,
            product_revision: String,
            state_revision: String,
            view_revision: String,
            strand: Strand,
            source_length: usize,
            topology: Topology,
            geometry: DuplexGeometry,
        },
    }
}
impl CoordinateBinding {
    fn source_length(&self) -> usize {
        match self {
            Self::OriginalReference { source_length, .. }
            | Self::PreparedStrand { source_length, .. } => *source_length,
        }
    }
    fn topology(&self) -> Topology {
        match self {
            Self::OriginalReference { topology, .. } | Self::PreparedStrand { topology, .. } => {
                *topology
            }
        }
    }
    fn view_revision(&self) -> &str {
        match self {
            Self::OriginalReference {
                source_revision, ..
            } => source_revision,
            Self::PreparedStrand { view_revision, .. } => view_revision,
        }
    }
    fn axis(&self) -> PartAxis {
        match self {
            Self::OriginalReference { .. } => PartAxis::OriginalReference,
            Self::PreparedStrand {
                strand: Strand::Top,
                ..
            } => PartAxis::PreparedTop,
            Self::PreparedStrand {
                strand: Strand::Bottom,
                ..
            } => PartAxis::PreparedBottom,
        }
    }
}
impl CoordinateBinding {
    fn validate(&self) -> Result<(), Error> {
        let (input, revision) = match self {
            Self::OriginalReference {
                input_id,
                source_revision,
                ..
            }
            | Self::PreparedStrand {
                input_id,
                source_revision,
                ..
            } => (input_id, source_revision),
        };
        if !text(input, 128)
            || !hash(revision)
            || self.source_length() == 0
            || self.source_length() > collagene_model::MAX_SEQUENCE_LEN
        {
            return Err(bad("invalid original/native coordinate binding"));
        }
        if let Self::PreparedStrand {
            step_index,
            product_revision,
            state_revision,
            view_revision,
            strand,
            geometry,
            ..
        } = self
        {
            let n = match strand {
                Strand::Top => geometry.top_length,
                Strand::Bottom => geometry.bottom_length,
            };
            if *step_index >= 1000
                || !hash(product_revision)
                || !hash(state_revision)
                || !hash(view_revision)
                || n != self.source_length()
                || geometry.top_length > 1_000_000
                || geometry.bottom_length > 1_000_000
                || geometry.bottom_start.unsigned_abs() > collagene_model::MAX_SEQUENCE_LEN as u64
                || geometry.nick_count > 10_000
            {
                return Err(bad("invalid native stored-strand geometry/pins"));
            }
        }
        Ok(())
    }
    fn validate_part(&self, part: &DeclaredPart) -> Result<(), Error> {
        self.validate()?;
        let (input, revision) = match self {
            Self::OriginalReference {
                input_id,
                source_revision,
                ..
            }
            | Self::PreparedStrand {
                input_id,
                source_revision,
                ..
            } => (input_id, source_revision),
        };
        if input != &part.input_id || revision != &part.source_revision || self.axis() != part.axis
        {
            return Err(bad("coordinate source differs from declared root/axis"));
        }
        match self {
            Self::OriginalReference { .. } if part.prepared_source.is_some() => {
                Err(bad("original axis names a prepared locator"))
            }
            Self::PreparedStrand { step_index, .. }
                if part.prepared_source != Some(Source::Step(*step_index)) =>
            {
                Err(bad(
                    "prepared producer differs from declared native locator",
                ))
            }
            _ => Ok(()),
        }
    }
}
value! {
    pub struct MappedInterval {
        pub part_index: usize,
        pub axis: PartAxis,
        pub start: usize,
        pub end: usize,
        pub reverse: bool,
    }
}
/// Borrowed private native products/state from THIS execution. Never serialized,
/// restored from reports or built by external callers from molecule metadata.
pub(crate) struct NativeContext<'a> {
    outcomes: &'a [StepOutcome],
    tracked: &'a [Option<TrackedDuplex>],
    maximum_review_bytes: usize,
}
impl<'a> NativeContext<'a> {
    pub(crate) fn new(
        outcomes: &'a [StepOutcome],
        tracked: &'a [Option<TrackedDuplex>],
        maximum_review_bytes: usize,
    ) -> Self {
        Self {
            outcomes,
            tracked,
            maximum_review_bytes: maximum_review_bytes.min(MAX_DECLARED_REVIEW_BYTES),
        }
    }
}
value! {
    pub struct Declaration {
        pub profile: ProfileRef,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, DeclaredPart, 128>")]
        pub parts: Vec<DeclaredPart>,
        pub limits: Limits,
    }
}
fn bad(message: &str) -> Error {
    Error::Format(format!("declared source standard: {message}"))
}
fn text(value: &str, maximum: usize) -> bool {
    !value.is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
fn hash(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
impl Declaration {
    /// Iterative fixed-size descriptors are admitted before any plan/source hash or clone.
    pub fn validate(&self) -> Result<(), Error> {
        if self.parts.is_empty() || self.parts.len() > 128 {
            return Err(Error::TooLarge);
        }
        bounded_json::preflight(self, MAX_DECLARATION_BYTES)?;
        self.limits.validate().map_err(super::lib_error)?;
        if !text(&self.profile.profile_id, 128) || !hash(&self.profile.profile_identity) {
            return Err(bad("invalid profile reference"));
        }
        let mut roles = BTreeSet::new();
        for part in &self.parts {
            if !text(&part.role, 96)
                || !roles.insert(part.role.as_str())
                || !text(&part.input_id, 128)
                || !hash(&part.source_revision)
                || !text(&part.slot, 96)
            {
                return Err(bad("invalid or duplicate role/input/profile declaration"));
            }
            if let Some(source) = &part.prepared_source {
                match source {
                    Source::Input(id) if !text(id, 128) => {
                        return Err(bad("invalid prepared input locator"));
                    }
                    Source::Step(index) if *index >= 1000 => return Err(Error::TooLarge),
                    _ => {}
                }
            }
        }
        Ok(())
    }
    /// Bind the explicit prepared-axis choice at the canonical compiler's actual
    /// row stage, after its treatment/repair/tail operations. This generated field
    /// never comes from UI step arithmetic or sequence/name matching.
    pub(crate) fn bind_prepared_rows<'a>(
        &mut self,
        rows: impl IntoIterator<Item = (&'a str, &'a str, &'a Source)>,
    ) {
        let mut bindings = BTreeMap::new();
        for (role, input, source) in rows {
            if bindings.insert(role, Some((input, source))).is_some() {
                bindings.insert(role, None);
            }
        }
        for part in &mut self.parts {
            part.prepared_source = if part.axis == PartAxis::OriginalReference {
                None
            } else {
                bindings
                    .get(part.role.as_str())
                    .and_then(|binding| *binding)
                    .filter(|(input, _)| *input == part.input_id)
                    .map(|(_, source)| source.clone())
            };
        }
    }
    /// Revalidate compiler-generated locators against its actual retained rows.
    /// This checks structural compilation output; no chemistry is rerun.
    pub(crate) fn validate_prepared_rows<'a>(
        &self,
        rows: impl IntoIterator<Item = (&'a str, &'a str, &'a Source)>,
    ) -> Result<(), Error> {
        self.validate()?;
        let mut expected = self.clone();
        expected.bind_prepared_rows(rows);
        if &expected != self {
            return Err(bad(
                "compiled prepared part locators differ from actual native rows",
            ));
        }
        Ok(())
    }
    /// Check exact authoring intent against compiler-resolved source locators.
    /// This is structural association, not a fresh material/coordinate proof.
    pub fn validate_compiled_intent(
        &self,
        intent: &Declaration,
        plan: &DesignPlan,
    ) -> Result<(), Error> {
        self.validate()?;
        intent.validate()?;
        if self.profile != intent.profile
            || self.limits != intent.limits
            || self.parts.len() != intent.parts.len()
        {
            return Err(bad("compiled standard differs from declared intent"));
        }
        let mut work = 0;
        for (part, expected) in self.parts.iter().zip(&intent.parts) {
            if part.role != expected.role
                || part.input_id != expected.input_id
                || part.source_revision != expected.source_revision
                || part.axis != expected.axis
                || part.interval != expected.interval
                || part.reverse != expected.reverse
                || part.slot != expected.slot
                || part.body_start != expected.body_start
                || part.body_end != expected.body_end
                || expected
                    .prepared_source
                    .as_ref()
                    .is_some_and(|source| Some(source) != part.prepared_source.as_ref())
            {
                return Err(bad("compiled source format intent changed"));
            }
            if let Some(source) = &part.prepared_source {
                if !depends_on(plan, source, &part.input_id, &mut work)? {
                    return Err(bad("compiled preparation has a foreign declared root"));
                }
            }
        }
        Ok(())
    }
    pub fn revision(&self) -> Result<String, Error> {
        self.validate()?;
        bounded_json::hash(&(DECLARED_ENGINE, self))
    }
}

/// One in-process allowance shared by native grammar reviews, including refusals.
/// Not serializable and never restored from retained documentary evidence.
#[derive(Debug)]
pub struct DeclarationBudget {
    limit: usize,
    charged: usize,
    observed: usize,
}
impl DeclarationBudget {
    pub fn new(limit: usize) -> Result<Self, Error> {
        if limit > 64_000_000 {
            return Err(Error::TooLarge);
        }
        Ok(Self {
            limit,
            charged: 0,
            observed: 0,
        })
    }
    /// Includes explicit reservations whose native failure returned no counter.
    pub fn charged(&self) -> usize {
        self.charged
    }
    /// Measured comparisons from successful, validated native reports only.
    pub fn observed_comparisons(&self) -> usize {
        self.observed
    }
    pub fn remaining(&self) -> usize {
        self.limit - self.charged
    }
    fn reserve(&mut self, amount: usize) -> Result<(), Error> {
        self.charged = self
            .charged
            .checked_add(amount)
            .filter(|n| *n <= self.limit)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    fn settle(&mut self, reserved: usize, observed: usize) -> Result<(), Error> {
        if observed > reserved || reserved > self.charged {
            return Err(bad("native comparison ledger differs"));
        }
        let measured = self.observed.checked_add(observed).ok_or(Error::TooLarge)?;
        self.charged -= reserved - observed;
        self.observed = measured;
        Ok(())
    }
}
value! {
    pub enum Charge {
        NotRun,
        Observed { comparisons: usize },
        /// Native error returned without its internal counter. Retain the reserved
        /// allowance, explicitly not an assertion that all these comparisons ran.
        ReservedOnNativeRefusal { allowance: usize },
    }
}
impl Charge {
    pub fn charged(&self) -> usize {
        match self {
            Self::NotRun => 0,
            Self::Observed { comparisons } => *comparisons,
            Self::ReservedOnNativeRefusal { allowance } => *allowance,
        }
    }
}
value! {
    pub enum UnavailableKind {
        MissingInput,
        DuplicateInput,
        SourceRevisionMismatch,
        InvalidSource,
        InvalidInterval,
        InvalidBody,
        UnsupportedCoordinateScope,
        UnresolvedPreparation,
        MissingPreparedStep,
        PreparedStepUnavailable,
        PreparedStateUnavailable,
        UnrelatedPreparedSource,
        UnsupportedProfile,
        ProfileIdentityMismatch,
        ResourceLimit,
        SharedBudgetExhausted,
        NativeRefusal,
    }
}
value! {
    pub struct ReviewUnavailable {
        pub kind: UnavailableKind,
        pub part_index: Option<usize>,
        pub message: String,
    }
}
data! {
    pub enum DeclaredReviewState {
        Assessed(Report),
        Unavailable {
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReviewUnavailable, 128>")]
            reasons: Vec<ReviewUnavailable>,
        },
    }
}
data! {
    pub struct DeclaredReview {
        pub engine_version: String,
        pub plan_revision: String,
        pub declaration_revision: String,
        pub requested_limits: Limits,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub effective_limits: Option<Limits>,
        pub shared_remaining_before: usize,
        pub maximum_review_bytes: usize,
        pub charge: Charge,
        pub state: DeclaredReviewState,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CoordinateBinding, 128>")]
        pub coordinates: Vec<CoordinateBinding>,
        pub scope: String,
        pub review_revision: String,
    }
}
fn unavailable(
    kind: UnavailableKind,
    part_index: Option<usize>,
    message: &str,
) -> DeclaredReviewState {
    DeclaredReviewState::Unavailable {
        reasons: vec![ReviewUnavailable {
            kind,
            part_index,
            message: message.into(),
        }],
    }
}
fn reason(
    reasons: &mut Vec<ReviewUnavailable>,
    kind: UnavailableKind,
    index: usize,
    message: &str,
) {
    reasons.push(ReviewUnavailable {
        kind,
        part_index: Some(index),
        message: message.into(),
    });
}
enum ResolvedSource<'a> {
    Original(&'a Molecule),
    Prepared {
        sequence: &'a Sequence,
        topology: Topology,
    },
}
struct ResolvedPart<'a> {
    source: ResolvedSource<'a>,
    coordinate: CoordinateBinding,
    start: usize,
    length: usize,
}
impl ResolvedPart<'_> {
    fn materialize(&self) -> Result<Molecule, Error> {
        match &self.source {
            ResolvedSource::Original(molecule) => Ok((*molecule).clone()),
            ResolvedSource::Prepared { sequence, topology } => {
                // A sequence view, not fabricated reference stock or inherited
                // annotation authority. Actual state/event pins are separate.
                let mut view = Molecule::dna("Native prepared strand view", "N", *topology)?;
                view.sequence = (*sequence).clone();
                Ok(view)
            }
        }
    }
}
fn source_binding(
    part: &DeclaredPart,
    coordinate: &CoordinateBinding,
    start: usize,
    length: usize,
) -> SourceBinding {
    SourceBinding {
        id: part.role.clone(),
        revision: coordinate.view_revision().into(),
        start,
        length,
        reverse: part.reverse,
        source_length: coordinate.source_length(),
        topology: coordinate.topology(),
    }
}
/// Typed computational dependency only: primer additions and other literal calls
/// are not thereby claimed to be inherited from this declared root.
fn depends_on(
    plan: &DesignPlan,
    source: &Source,
    input: &str,
    work: &mut usize,
) -> Result<bool, Error> {
    let mut pending = vec![source.clone()];
    let mut visited = BTreeSet::new();
    while let Some(source) = pending.pop() {
        *work = work
            .checked_add(1)
            .filter(|n| *n <= 100_000)
            .ok_or(Error::TooLarge)?;
        match source {
            Source::Input(id) if id == input => return Ok(true),
            Source::Input(_) => {}
            Source::Step(index) => {
                if !visited.insert(index) {
                    continue;
                }
                let operation = plan
                    .steps
                    .get(index)
                    .ok_or_else(|| bad("prepared source step is missing"))?;
                for dependency in operation.sources() {
                    if matches!(&dependency, Source::Step(previous) if *previous >= index) {
                        return Err(bad("prepared dependency is not an earlier native step"));
                    }
                    pending.push((*dependency).clone());
                }
            }
        }
    }
    Ok(false)
}
fn source_admission<'a>(
    plan: &'a DesignPlan,
    declaration: &Declaration,
    native: &NativeContext<'a>,
) -> Result<Vec<ResolvedPart<'a>>, DeclaredReviewState> {
    let mut inputs = BTreeMap::new();
    for input in &plan.inputs {
        if inputs.insert(input.id.as_str(), input).is_some() {
            return Err(unavailable(
                UnavailableKind::DuplicateInput,
                None,
                "Plan input identifiers are not unique; source format is unresolved.",
            ));
        }
    }
    let mut reasons = vec![];
    let mut resolved = Vec::with_capacity(declaration.parts.len());
    let mut bases = 0usize;
    let mut dependency_work = 0usize;
    // State hashes are computed once per actual selected native slot in this job.
    let mut stamps = BTreeMap::<usize, Result<(String, String, DuplexGeometry), ()>>::new();
    let mut root_status = BTreeMap::<&str, (bool, bool)>::new();
    for (index, part) in declaration.parts.iter().enumerate() {
        let Some(input) = inputs.get(part.input_id.as_str()).copied() else {
            reason(
                &mut reasons,
                UnavailableKind::MissingInput,
                index,
                "The exact declared root input is unavailable.",
            );
            continue;
        };
        let (revision_matches, valid_source) =
            *root_status.entry(input.id.as_str()).or_insert_with(|| {
                (
                    input.molecule.revision() == input.revision,
                    input.molecule.sequence.alphabet() == Alphabet::Dna
                        && input.molecule.validate().is_ok(),
                )
            });
        if input.revision != part.source_revision || !revision_matches {
            reason(
                &mut reasons,
                UnavailableKind::SourceRevisionMismatch,
                index,
                "The declared root revision differs from the exact plan input.",
            );
            continue;
        }
        if !valid_source {
            reason(
                &mut reasons,
                UnavailableKind::InvalidSource,
                index,
                "A valid DNA root reference is required.",
            );
            continue;
        }
        let (source, coordinate) = match part.axis {
            PartAxis::OriginalReference => {
                if part.prepared_source.is_some()
                    || crate::chemistry::has_unmapped_physical_evidence(&input.molecule)
                {
                    reason(
                        &mut reasons,
                        UnavailableKind::UnsupportedCoordinateScope,
                        index,
                        "Original-reference advice cannot interpret a prepared/saved material marker as reference coordinates; choose an actual native prepared strand.",
                    );
                    continue;
                }
                (
                    ResolvedSource::Original(&input.molecule),
                    CoordinateBinding::OriginalReference {
                        input_id: input.id.clone(),
                        source_revision: input.revision.clone(),
                        source_length: input.molecule.sequence.len(),
                        topology: input.molecule.topology,
                    },
                )
            }
            PartAxis::PreparedTop | PartAxis::PreparedBottom => {
                let Some(Source::Step(step_index)) = part.prepared_source.as_ref() else {
                    reason(
                        &mut reasons,
                        UnavailableKind::UnresolvedPreparation,
                        index,
                        "The prepared axis needs an actual compiler-bound native producing step; no input or metadata is promoted to prepared state.",
                    );
                    continue;
                };
                if *step_index >= plan.steps.len() {
                    reason(
                        &mut reasons,
                        UnavailableKind::MissingPreparedStep,
                        index,
                        "The exact prepared producing step is unavailable.",
                    );
                    continue;
                }
                match depends_on(
                    plan,
                    &Source::Step(*step_index),
                    &part.input_id,
                    &mut dependency_work,
                ) {
                    Ok(true) => {}
                    Ok(false) => {
                        reason(
                            &mut reasons,
                            UnavailableKind::UnrelatedPreparedSource,
                            index,
                            "The native prepared step does not depend on the exact declared input; equal DNA or labels do not associate sources.",
                        );
                        continue;
                    }
                    Err(_) => {
                        reason(
                            &mut reasons,
                            UnavailableKind::ResourceLimit,
                            index,
                            "The bounded native source-dependency correspondence could not be established.",
                        );
                        continue;
                    }
                }
                let Some(outcome) = native.outcomes.get(*step_index).filter(|outcome| {
                    outcome.step_index == *step_index && outcome.state == StepState::Reconstructed
                }) else {
                    reason(
                        &mut reasons,
                        UnavailableKind::PreparedStepUnavailable,
                        index,
                        "The prepared step was not freshly reconstructed; failed, blocked, withheld and partial slots provide no native axis.",
                    );
                    continue;
                };
                let Some(product) = outcome.product.as_ref() else {
                    reason(
                        &mut reasons,
                        UnavailableKind::PreparedStepUnavailable,
                        index,
                        "The reconstructed prepared source has no native product.",
                    );
                    continue;
                };
                let Some(tracked) = native.tracked.get(*step_index).and_then(Option::as_ref) else {
                    reason(
                        &mut reasons,
                        UnavailableKind::PreparedStateUnavailable,
                        index,
                        "No fresh tracked material accompanies this step; imported/reference-only summaries cannot supply strand coordinates.",
                    );
                    continue;
                };
                if !stamps.contains_key(step_index) {
                    // Validate and pin each actual immutable slot only once.
                    // Refusal is cached too; later roles cannot repeat that work.
                    let stamp = tracked
                        .state_revision()
                        .map(|state_revision| {
                            (
                                product.revision(),
                                state_revision,
                                DuplexGeometry {
                                    top_length: tracked.duplex.top.len(),
                                    bottom_length: tracked.duplex.bottom.len(),
                                    bottom_start: tracked.duplex.bottom_start,
                                    nick_count: tracked.duplex.nicks.len(),
                                },
                            )
                        })
                        .map_err(|_| ());
                    stamps.insert(*step_index, stamp);
                }
                let Ok((product_revision, state_revision, geometry)) = &stamps[step_index] else {
                    reason(
                        &mut reasons,
                        UnavailableKind::PreparedStateUnavailable,
                        index,
                        "The exact native tracked state/geometry could not be admitted and pinned; repeated roles do not retry that refusal.",
                    );
                    continue;
                };
                let strand = if part.axis == PartAxis::PreparedTop {
                    Strand::Top
                } else {
                    Strand::Bottom
                };
                let sequence = match strand {
                    Strand::Top => &tracked.duplex.top,
                    Strand::Bottom => &tracked.duplex.bottom,
                };
                (
                    ResolvedSource::Prepared {
                        sequence,
                        topology: tracked.duplex.topology,
                    },
                    CoordinateBinding::PreparedStrand {
                        input_id: input.id.clone(),
                        source_revision: input.revision.clone(),
                        step_index: *step_index,
                        product_revision: product_revision.clone(),
                        state_revision: state_revision.clone(),
                        view_revision: String::new(),
                        strand,
                        source_length: sequence.len(),
                        topology: tracked.duplex.topology,
                        geometry: geometry.clone(),
                    },
                )
            }
        };
        let (start, length) = part.interval.resolve(coordinate.source_length());
        // The actual view revision is filled only after bounded materialization;
        // interval validation here uses the already exact root pin as a shape hash.
        let mut bound = source_binding(part, &coordinate, start, length);
        bound.revision = part.source_revision.clone();
        if bound.validate().is_err() {
            reason(
                &mut reasons,
                UnavailableKind::InvalidInterval,
                index,
                "The explicit interval is outside its declared original/native stored-strand axis.",
            );
        } else if part.body_start >= part.body_end || part.body_end > length {
            reason(
                &mut reasons,
                UnavailableKind::InvalidBody,
                index,
                "Explicit oriented body boundaries must lie inside the selected axis interval.",
            );
        } else {
            bases = bases.checked_add(length).unwrap_or(usize::MAX);
            resolved.push(ResolvedPart {
                source,
                coordinate,
                start,
                length,
            });
        }
    }
    if !reasons.is_empty() {
        return Err(DeclaredReviewState::Unavailable { reasons });
    }
    if bases > declaration.limits.max_bases
        || declaration.parts.len() > declaration.limits.max_parts
    {
        return Err(unavailable(
            UnavailableKind::ResourceLimit,
            None,
            "Declared parts exceed the explicit aggregate native base/part bounds.",
        ));
    }
    struct Remaining(usize);
    impl Write for Remaining {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.0 = self
                .0
                .checked_sub(bytes.len())
                .ok_or_else(|| std::io::Error::other("declared standard source request bound"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Remaining(MAX_REQUEST_BYTES - MAX_DECLARATION_BYTES);
    for part in &resolved {
        let result = match &part.source {
            ResolvedSource::Original(molecule) => serde_json::to_writer(&mut count, molecule),
            ResolvedSource::Prepared { sequence, .. } => {
                if count.0 < 512 {
                    return Err(unavailable(
                        UnavailableKind::ResourceLimit,
                        None,
                        "Native strand views exceed the bounded request representation.",
                    ));
                }
                count.0 -= 512; // Conservative empty model/view structure overhead.
                serde_json::to_writer(&mut count, sequence)
            }
        };
        if result.is_err() {
            return Err(unavailable(
                UnavailableKind::ResourceLimit,
                None,
                "Declared source views exceed the bounded native request representation.",
            ));
        }
    }
    Ok(resolved)
}

/// The optional declaration is advice within the one current plan, never a
/// physical operation or a second plan/protocol representation.
pub(crate) fn assess_declared(
    plan: &DesignPlan,
    budget: &mut DeclarationBudget,
    native: &NativeContext<'_>,
) -> Result<Option<DeclaredReview>, Error> {
    let Some(declaration) = plan.standard.as_ref() else {
        return Ok(None);
    };
    declaration.validate()?;
    // Canonical enclosing-plan resource admission precedes local identity work.
    crate::material::capsule::plan_resource_preflight(plan)?;
    bounded_json::preflight(plan, MAX_PLAN_BYTES)?;
    if native.maximum_review_bytes < MIN_REVIEW_BYTES {
        return Err(Error::TooLarge);
    }
    let declaration_revision = declaration.revision()?;
    let mut review = DeclaredReview {
        engine_version: DECLARED_ENGINE.into(),
        plan_revision: plan.revision(),
        declaration_revision,
        requested_limits: declaration.limits.clone(),
        effective_limits: None,
        shared_remaining_before: budget.remaining(),
        maximum_review_bytes: native.maximum_review_bytes,
        charge: Charge::NotRun,
        state: unavailable(
            UnavailableKind::SharedBudgetExhausted,
            None,
            "Shared grammar-review allowance exhausted; no format/absence claim.",
        ),
        coordinates: vec![],
        scope: SCOPE.into(),
        review_revision: String::new(),
    };
    if native.maximum_review_bytes < REVIEW_OVERHEAD + 4096 {
        review.state = unavailable(
            UnavailableKind::ResourceLimit,
            None,
            "The enclosing native verification report has room only for compact advisory refusal; material products and status are unchanged.",
        );
    } else if budget.remaining() != 0 {
        review.state = match evaluate(
            plan,
            declaration,
            budget,
            &mut review.effective_limits,
            &mut review.charge,
            native,
            &mut review.coordinates,
        ) {
            Ok(state) => state,
            Err(_) => {
                // An unexpected native retention refusal is advice, not a
                // physical failure. Keep any existing reservation charged.
                if review.charge == Charge::NotRun {
                    review.effective_limits = None;
                } else if let Some(limits) = &review.effective_limits {
                    review.charge = Charge::ReservedOnNativeRefusal {
                        allowance: limits.max_comparisons,
                    };
                }
                unavailable(
                    UnavailableKind::NativeRefusal,
                    None,
                    "Native advisory evaluation could not retain bounded evidence; no format conformity or absence claim.",
                )
            }
        };
    }
    // Native report payload is capped by super::MAX_REPORT_BYTES; this envelope
    // reserves an additional 256 KiB for its bounded pins/limits/charge/scope. If
    // late native association or retention fails, replace only advisory detail
    // with a compact typed refusal and retain the native reservation.
    let retained = review.identity().and_then(|revision| {
        review.review_revision = revision;
        review.validate_binding(&review.plan_revision, declaration)?;
        bounded_json::preflight(&review, native.maximum_review_bytes)
    });
    if retained.is_err() {
        if let Some(limits) = &review.effective_limits {
            review.charge = Charge::ReservedOnNativeRefusal {
                allowance: limits.max_comparisons,
            };
        }
        review.coordinates.clear();
        review.state = unavailable(
            UnavailableKind::ResourceLimit,
            None,
            "Native advisory evidence could not be retained or associated within its bounds; no conformity claim.",
        );
        review.review_revision = review.identity()?;
        review.validate_binding(&review.plan_revision, declaration)?;
        bounded_json::preflight(&review, native.maximum_review_bytes)?;
    }
    // Settle only AFTER final native association/hash/size validation. A late
    // refusal keeps the prior reservation even though no review is published.
    if let Charge::Observed { comparisons } = review.charge {
        let reserved = review
            .effective_limits
            .as_ref()
            .ok_or_else(|| bad("missing effective native allowance"))?
            .max_comparisons;
        budget.settle(reserved, comparisons)?;
    }
    Ok(Some(review))
}
fn evaluate(
    plan: &DesignPlan,
    declaration: &Declaration,
    budget: &mut DeclarationBudget,
    effective: &mut Option<Limits>,
    charge: &mut Charge,
    native: &NativeContext<'_>,
    coordinates: &mut Vec<CoordinateBinding>,
) -> Result<DeclaredReviewState, Error> {
    let catalog = crate::cloning::restriction::catalog::builtin_catalog()?;
    let profile = match Profile::builtin(&declaration.profile.profile_id, &catalog) {
        Ok(profile) => profile,
        Err(_) => {
            return Ok(unavailable(
                UnavailableKind::UnsupportedProfile,
                None,
                "The declared installed profile is unavailable for the current catalogue.",
            ));
        }
    };
    if profile.identity() != declaration.profile.profile_identity {
        return Ok(unavailable(
            UnavailableKind::ProfileIdentityMismatch,
            None,
            "The exact installed profile/data identity changed; it was not repinned by name.",
        ));
    }
    let inputs = match source_admission(plan, declaration, native) {
        Ok(inputs) => inputs,
        Err(state) => return Ok(state),
    };
    let mut limits = declaration.limits.clone();
    limits.max_comparisons = limits.max_comparisons.min(budget.remaining());
    limits.max_report_bytes = limits
        .max_report_bytes
        .min(native.maximum_review_bytes.saturating_sub(REVIEW_OVERHEAD));
    *effective = Some(limits.clone());
    let mut parts = Vec::with_capacity(inputs.len());
    let mut mapped = Vec::with_capacity(inputs.len());
    for (part, resolved) in declaration.parts.iter().zip(inputs) {
        let molecule = resolved.materialize()?;
        let mut coordinate = resolved.coordinate;
        if let CoordinateBinding::PreparedStrand { view_revision, .. } = &mut coordinate {
            *view_revision = molecule.revision();
        }
        parts.push(SourcePart {
            id: part.role.clone(),
            molecule,
            start: resolved.start,
            length: resolved.length,
            reverse: part.reverse,
            slot: part.slot.clone(),
            body_start: part.body_start,
            body_end: part.body_end,
        });
        mapped.push(coordinate);
    }
    *coordinates = mapped;
    let request = Request {
        profile_id: declaration.profile.profile_id.clone(),
        profile_identity: declaration.profile.profile_identity.clone(),
        parts,
        limits,
    };
    // The native checker shares one comparison allowance across all declared
    // parts. Reserve before calling so late native failure cannot reset it.
    let reserved = request.limits.max_comparisons;
    budget.reserve(reserved)?;
    *charge = Charge::ReservedOnNativeRefusal {
        allowance: reserved,
    };
    match super::assess(&request) {
        Ok(report) => {
            *charge = Charge::Observed {
                comparisons: report.assessment.comparisons,
            };
            Ok(DeclaredReviewState::Assessed(report))
        }
        Err(error) => Ok(unavailable(
            if matches!(error, Error::TooLarge) {
                UnavailableKind::ResourceLimit
            } else {
                UnavailableKind::NativeRefusal
            },
            None,
            &error.to_string().chars().take(1024).collect::<String>(),
        )),
    }
}
impl DeclaredReview {
    fn identity(&self) -> Result<String, Error> {
        bounded_json::preflight(
            &(
                &self.engine_version,
                &self.plan_revision,
                &self.declaration_revision,
                &self.requested_limits,
                &self.effective_limits,
                self.shared_remaining_before,
                self.maximum_review_bytes,
                &self.charge,
                &self.state,
                &self.coordinates,
                &self.scope,
            ),
            MAX_DECLARED_REVIEW_BYTES,
        )?;
        bounded_json::hash(&(
            &self.engine_version,
            &self.plan_revision,
            &self.declaration_revision,
            &self.requested_limits,
            &self.effective_limits,
            self.shared_remaining_before,
            self.maximum_review_bytes,
            &self.charge,
            &self.state,
            &self.coordinates,
            &self.scope,
        ))
    }
    /// Standalone current evidence shape/integrity. A plan-bound consumer must
    /// additionally call validate_binding with its exact declaration.
    pub fn validate_documentary(&self) -> Result<(), Error> {
        if !(MIN_REVIEW_BYTES..=MAX_DECLARED_REVIEW_BYTES).contains(&self.maximum_review_bytes)
            || self.coordinates.len() > 128
        {
            return Err(bad("invalid bounded advisory output allowance"));
        }
        bounded_json::preflight(self, self.maximum_review_bytes)?;
        for coordinate in &self.coordinates {
            coordinate.validate()?;
        }
        self.requested_limits.validate().map_err(super::lib_error)?;
        if self.engine_version != DECLARED_ENGINE
            || !hash(&self.plan_revision)
            || !hash(&self.declaration_revision)
            || self.scope != SCOPE
            || self.review_revision != self.identity()?
            || self.shared_remaining_before > 64_000_000
            || self.charge.charged() > self.shared_remaining_before
        {
            return Err(bad("invalid standalone advisory evidence"));
        }
        if let Some(effective) = &self.effective_limits {
            effective.validate().map_err(super::lib_error)?;
            let mut expected = self.requested_limits.clone();
            expected.max_comparisons = expected.max_comparisons.min(self.shared_remaining_before);
            expected.max_report_bytes = expected
                .max_report_bytes
                .min(self.maximum_review_bytes.saturating_sub(REVIEW_OVERHEAD));
            if effective != &expected || self.charge.charged() > effective.max_comparisons {
                return Err(bad("invalid effective advisory allowance"));
            }
        } else if self.charge != Charge::NotRun {
            return Err(bad("unexecuted advisory review has charges"));
        }
        match &self.state {
            DeclaredReviewState::Assessed(report) => {
                report.validate_binding(&report.context_revision)?;
                if report.sources.len() != self.coordinates.len()
                    || Some(&report.assessment.limits) != self.effective_limits.as_ref()
                    || self.charge
                        != (Charge::Observed {
                            comparisons: report.assessment.comparisons,
                        })
                {
                    return Err(bad("native advisory charge/report disagreement"));
                }
                for (source, coordinate) in report.sources.iter().zip(&self.coordinates) {
                    if source.revision != coordinate.view_revision()
                        || source.source_length != coordinate.source_length()
                        || source.topology != coordinate.topology()
                    {
                        return Err(bad("native advisory source/axis disagreement"));
                    }
                }
            }
            DeclaredReviewState::Unavailable { reasons } => {
                if reasons.is_empty()
                    || reasons.len() > 128
                    || reasons.iter().any(|reason| {
                        !text(&reason.message, 4096)
                            || reason.part_index.is_some_and(|index| index >= 128)
                            || reason.kind == UnavailableKind::SharedBudgetExhausted
                                && self.shared_remaining_before != 0
                    })
                    || matches!(self.charge, Charge::Observed { .. })
                    || self.charge == Charge::NotRun && self.effective_limits.is_some()
                {
                    return Err(bad("invalid unavailable advisory evidence"));
                }
                if let Charge::ReservedOnNativeRefusal { allowance } = self.charge {
                    if self
                        .effective_limits
                        .as_ref()
                        .map(|limits| limits.max_comparisons)
                        != Some(allowance)
                    {
                        return Err(bad("invalid advisory refusal allowance"));
                    }
                }
            }
        }
        Ok(())
    }
    /// Bounded historical association/integrity, not current scientific authority.
    pub fn validate_binding(
        &self,
        expected_plan: &str,
        declaration: &Declaration,
    ) -> Result<(), Error> {
        declaration.validate()?;
        self.validate_documentary()?;
        if !self.coordinates.is_empty() {
            if self.coordinates.len() != declaration.parts.len() {
                return Err(bad(
                    "partial coordinate roster is not a complete declared part association",
                ));
            }
            for (coordinate, part) in self.coordinates.iter().zip(&declaration.parts) {
                coordinate.validate_part(part)?;
            }
        }
        if self.engine_version != DECLARED_ENGINE
            || !hash(expected_plan)
            || self.plan_revision != expected_plan
            || self.declaration_revision != declaration.revision()?
            || self.requested_limits != declaration.limits
            || self.scope != SCOPE
            || self.review_revision != self.identity()?
            || self.shared_remaining_before > 64_000_000
            || self.charge.charged() > self.shared_remaining_before
        {
            return Err(bad("review context/identity differs"));
        }
        if let Some(effective) = &self.effective_limits {
            effective.validate().map_err(super::lib_error)?;
            let mut expected = self.requested_limits.clone();
            expected.max_comparisons = expected.max_comparisons.min(self.shared_remaining_before);
            expected.max_report_bytes = expected
                .max_report_bytes
                .min(self.maximum_review_bytes.saturating_sub(REVIEW_OVERHEAD));
            if effective != &expected || self.charge.charged() > effective.max_comparisons {
                return Err(bad("effective comparison allowance differs"));
            }
        } else if self.charge != Charge::NotRun {
            return Err(bad("unexecuted review has a native charge"));
        }
        match &self.state {
            DeclaredReviewState::Assessed(report) => {
                report.validate_binding(&report.context_revision)?;
                if report.profile.profile_id != declaration.profile.profile_id
                    || report.profile.profile_identity != declaration.profile.profile_identity
                    || Some(&report.assessment.limits) != self.effective_limits.as_ref()
                    || self.charge
                        != (Charge::Observed {
                            comparisons: report.assessment.comparisons,
                        })
                    || report.sources.len() != declaration.parts.len()
                    || self.coordinates.len() != declaration.parts.len()
                {
                    return Err(bad("native report differs from declared review binding"));
                }
                for (((source, part), assessed), coordinate) in report
                    .sources
                    .iter()
                    .zip(&declaration.parts)
                    .zip(&report.assessment.parts)
                    .zip(&self.coordinates)
                {
                    let (start, length) = part.interval.resolve(coordinate.source_length());
                    coordinate.validate_part(part)?;
                    if source.id != part.role
                        || source.revision != coordinate.view_revision()
                        || source.start != start
                        || source.length != length
                        || source.reverse != part.reverse
                        || source.source_length != coordinate.source_length()
                        || source.topology != coordinate.topology()
                        || assessed.slot != part.slot
                        || assessed.body_start != part.body_start
                        || assessed.body_end != part.body_end
                    {
                        return Err(bad("native source/body/slot/axis correspondence differs"));
                    }
                }
            }
            DeclaredReviewState::Unavailable { reasons } => {
                if (self.charge == Charge::NotRun && self.effective_limits.is_some())
                    || reasons
                        .iter()
                        .any(|reason| reason.kind == UnavailableKind::SharedBudgetExhausted)
                        && self.shared_remaining_before != 0
                {
                    return Err(bad(
                        "unavailable review has contradictory execution evidence",
                    ));
                }
                if reasons.is_empty()
                    || reasons.len() > 128
                    || reasons.iter().any(|r| {
                        !text(&r.message, 4096)
                            || r.part_index.is_some_and(|i| i >= declaration.parts.len())
                    })
                    || matches!(self.charge, Charge::Observed { .. })
                {
                    return Err(bad("invalid unavailable-review evidence"));
                }
                if let Charge::ReservedOnNativeRefusal { allowance } = self.charge {
                    if self.effective_limits.as_ref().map(|l| l.max_comparisons) != Some(allowance)
                    {
                        return Err(bad("refusal reservation differs from effective allowance"));
                    }
                }
            }
        }
        Ok(())
    }
    /// Recheck grammar against an already fresh native execution context. This
    /// never reconstructs chemistry or treats retained evidence as native state.
    pub(crate) fn validate_native(
        &self,
        plan: &DesignPlan,
        native: &NativeContext<'_>,
    ) -> Result<(), Error> {
        let declaration = plan
            .standard
            .as_ref()
            .ok_or_else(|| bad("plan has no declared standard"))?;
        self.validate_binding(&plan.revision(), declaration)?;
        let context =
            NativeContext::new(native.outcomes, native.tracked, self.maximum_review_bytes);
        let fresh = assess_declared(
            plan,
            &mut DeclarationBudget::new(self.shared_remaining_before)?,
            &context,
        )?
        .ok_or_else(|| bad("declared review unavailable"))?;
        if fresh.review_revision != self.review_revision {
            return Err(bad("fresh native-axis grammar review differs"));
        }
        Ok(())
    }
    pub fn map_interval(
        &self,
        part_index: usize,
        start: usize,
        end: usize,
    ) -> Result<Vec<MappedInterval>, Error> {
        match &self.state {
            DeclaredReviewState::Assessed(report) => {
                let coordinate = self
                    .coordinates
                    .get(part_index)
                    .ok_or_else(|| bad("coordinate axis unavailable"))?;
                let source = report
                    .sources
                    .get(part_index)
                    .ok_or_else(|| bad("part index unavailable"))?;
                coordinate.validate()?;
                if source.revision != coordinate.view_revision()
                    || source.source_length != coordinate.source_length()
                    || source.topology != coordinate.topology()
                {
                    return Err(bad("local source/axis binding changed"));
                }
                Ok(source
                    .map_interval(start, end)?
                    .into_iter()
                    .map(|(start, end)| MappedInterval {
                        part_index,
                        axis: coordinate.axis(),
                        start,
                        end,
                        reverse: source.reverse,
                    })
                    .collect())
            }
            DeclaredReviewState::Unavailable { .. } => Err(Error::Unsupported(
                "No resolved original/native stored-strand interval is available.".into(),
            )),
        }
    }
}

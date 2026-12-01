//! Native phase/context advice. Documentary reports never construct private witnesses.
use super::{AssessmentPayload, ProfileSummary, SourceBinding};
use crate::{
    chemistry::{Strand, tracked_duplex::TrackedDuplex},
    encoding::bounded_json,
    planning::plan::{DesignPlan, Source},
    verification::evidence::{StepOutcome, StepState},
};
use collagene_assembly_standards::{
    assessment::{Limits, Severity},
    input::{Axis, Context, Input, Item, Span},
    profile::Profile,
    rules::{PriorUse, ResolvedProducer, RuleIssue},
};
use collagene_model::{Alphabet, Error, Topology};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[cfg(test)]
use collagene_assembly_standards::rules::ProducerRef;

pub const DECLARED_ENGINE: &str = "declared-source-standard-review-4";
pub const MAX_DECLARATION_BYTES: usize = 128 * 1024;
pub const MAX_REVIEW_PROFILES: usize = 32;
pub(crate) const MIN_REVIEW_BYTES: usize = 4096;
pub const MAX_DECLARED_REVIEW_BYTES: usize = super::MAX_REPORT_BYTES + 256 * 1024;
const OVERHEAD: usize = 128 * 1024;
const SCOPE: &str = concat!(
    "Advisory native sequence-format phases and explicit source/context/prior-product ",
    "predicates only. Original references and actual stored Top/Bottom axes are distinct. ",
    "Private same-execution body projections may discharge only matching prior requirements; ",
    "retained JSON and dependency ancestry provide no physical proof. No chemistry, cleavage, ",
    "expression, experimental success, stock availability or full-vector guarantee is ",
    "established. Molecular products, independent target agreement and global cloning status ",
    "are unchanged.",
);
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
mod assessment;
mod budget;
#[cfg(test)]
mod emma_tests;
mod limits;
mod model;
#[cfg(test)]
mod phase_tests;
mod resolve;
mod review;
mod witness;
#[cfg(test)]
mod ytk_tests;
#[cfg(not(target_arch = "wasm32"))]
pub(crate) use assessment::assess_declared;
pub(super) use assessment::measured;
pub use assessment::minimum_review_bytes;
pub use budget::{Charge, DeclarationBudget};
pub use limits::DeclarationLimits;
pub use model::{
    CoordinateBinding, Declaration, DeclaredContext, DeclaredItem, DuplexGeometry, InputAnchor,
    MappedInterval, PartAxis, PartInterval, PriorBinding, ProducerBinding, ProfileRef,
    ReviewDeclaration, ViewDeclaration, ViewRole,
};
pub use review::{
    DeclaredReview, DeclaredReviewState, PhaseReview, PriorFinding, PriorVerdict, ReviewOutcome,
    ReviewUnavailable, UnavailableKind,
};
pub(crate) use witness::{
    DeclaredAssessment, NativeContext, NativePhaseWitness, NativePriorResolver,
    PriorProjectionQuery, ProjectionProof, ProjectionSegment,
};

fn bad(message: &str) -> Error {
    Error::Format(format!("declared native phase: {message}"))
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

pub(crate) use model::CompiledRole;

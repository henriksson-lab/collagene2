//! Joint placement search over one existing live native assembly plan.
//! Published pairing scores are conditional assay comparisons, never success
//! probabilities. Source binding and native eligibility precede retention.
mod objective;
mod search;
pub use search::{Counters, Stop};
mod assessment;
mod native;
mod rebind;
use super::{fusion_design, fusion_rank};
pub use crate::verification::ancestry::CaptureUsage;
use crate::{
    material::lineage::{EventBinding, InputEventBinding},
    planning::plan::DesignPlan,
};
pub use assessment::{Materialized, Report, revision, selection_revision};
#[cfg(not(target_arch = "wasm32"))]
pub use assessment::{inspect, materialize};
use collagene_model::Error;
pub use objective::{Deficit, Objective, PositiveWeight};
use serde::{Deserialize, Serialize};

pub const ENGINE_VERSION: &str = "joint-golden-gate-fusion-1";
pub const MAX_REACTIONS: usize = 8;
pub const MAX_VARIABLES: usize = 128;
pub const MAX_REPORT_BYTES: usize = 32 << 20;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Reaction {
    pub assembly_step: usize,
    pub profile: crate::cloning::ligation::profiles::ProfileRef,
    pub enzyme_formulation: String,
    pub weight: PositiveWeight,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, fusion_design::Window, 32>"
    )]
    pub windows: Vec<fusion_design::Window>,
    pub constraints: fusion_design::Constraints,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Limits {
    pub max_states: usize,
    pub max_candidates: usize,
    pub max_search_work: usize,
    pub max_scoring_work: usize,
    pub max_report_bytes: usize,
    pub max_native_evaluations: usize,
    pub max_capture_work_bytes: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_states: fusion_design::MAX_STATES,
            max_candidates: 64,
            max_search_work: fusion_design::MAX_SEARCH_WORK,
            max_scoring_work: fusion_design::MAX_SCORING_WORK,
            max_report_bytes: MAX_REPORT_BYTES,
            max_native_evaluations: 16,
            max_capture_work_bytes: 64 << 20,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_states == 0
            || self.max_states > fusion_design::MAX_STATES
            || self.max_candidates == 0
            || self.max_candidates > fusion_design::MAX_CANDIDATES
            || self.max_search_work == 0
            || self.max_search_work > fusion_design::MAX_SEARCH_WORK
            || self.max_scoring_work == 0
            || self.max_scoring_work > fusion_design::MAX_SCORING_WORK
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
            || self.max_native_evaluations == 0
            || self.max_native_evaluations > 64
            || self.max_capture_work_bytes == 0
            || self.max_capture_work_bytes > 64 << 20
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub plan: DesignPlan,
    pub target: EventBinding,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, InputEventBinding, 64>")]
    pub inputs: Vec<InputEventBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Reaction, 8>")]
    pub reactions: Vec<Reaction>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 128>")]
    pub mutable_preparations: Vec<usize>,
    pub limits: Limits,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Placement {
    pub assembly_step: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, i32, 32>")]
    pub shifts: Vec<i32>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Selection {
    pub context_revision: String,
    pub candidate_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Placement, 8>")]
    pub placements: Vec<Placement>,
    pub acknowledge_incomplete: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ReactionScore {
    pub assembly_step: usize,
    pub weight: PositiveWeight,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub score: Option<fusion_rank::Score>,
    pub scope: super::pool_scope::Scope,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Candidate {
    pub selection: Selection,
    pub edited_plan_revision: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReactionScore, 8>")]
    pub reactions: Vec<ReactionScore>,
    pub objective: Objective,
    /// A native consistency status, not a yield or experimental-selection claim.
    pub status: crate::verification::evidence::Status,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReboundBinding, 128>")]
    pub rebound_bindings: Vec<ReboundBinding>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ReboundBinding {
    pub review_id: String,
    pub view_id: String,
    pub source: crate::planning::plan::Source,
    pub source_positions_checked: usize,
}

#[cfg(test)]
pub(super) mod tests;

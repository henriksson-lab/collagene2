use super::*;
use crate::sequence::{crispr::ReferenceRecord, template::GuideBinding};
use serde::{Deserialize, Serialize};
macro_rules! data { ($($item:tt)*) => {
    #[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
    #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
    #[serde(deny_unknown_fields)] $($item)*
}; }
data! {
    pub struct ProfilePin {
        pub id: String,
        pub revision: String,
    }
}
data! { pub enum Ortholog {
    AcidaminococcusCpf1,
} }
data! { pub enum TerminalRepeat {
    Absent,
} }
data! {
    pub struct Profile {
        pub pin: ProfilePin,
        pub ortholog: Ortholog,
        pub guide_profile_revision: String,
        pub repeat_rna: String,
        pub spacer_length: usize,
        pub repeat_before_each_spacer: bool,
        pub terminal_repeat: TerminalRepeat,
        pub source_url: String,
        pub source_sha256: String,
        pub source_top_oligos: Vec<String>,
        pub repeat_intervals_in_top_oligos: Vec<Vec<Interval>>,
        pub citations: Vec<Citation>,
    }
}
data! {
    pub struct Citation {
        pub url: String,
        pub locator: String,
        pub scope: String,
    }
}
data! {
    pub struct Interval {
        pub start: usize,
        pub end: usize,
    }
}
data! {
    pub struct Limits {
        /// Actual examined rows plus emitted repeat/spacer calls. Borrowed model
        /// admission, fixed per-guide regeneration (<=80 calls), hashes and JSON
        /// retain independent source/request byte caps.
        pub max_work: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: 20_000_000,
            max_report_bytes: MAX_REPORT_BYTES,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_work == 0
            || self.max_work > 20_000_000
            || !(4096..=MAX_REPORT_BYTES).contains(&self.max_report_bytes)
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
data! {
    pub struct BoundGuide {
        pub occurrence_id: String,
        pub source_id: String,
        pub source_revision: String,
        pub guide: GuideBinding,
    }
}
data! {
    pub struct Request {
        pub profile: ProfilePin,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, BoundGuide, 64>")]
        pub guides: Vec<BoundGuide>,
        pub limits: Limits,
    }
}
data! { pub enum State {
    Ready,
    Unsupported,
    Unresolved,
} }
data! {
    pub struct Row {
        pub index: usize,
        pub occurrence_id: String,
        pub source_id: String,
        pub source_revision: String,
        pub candidate_id: String,
        pub state: State,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub message: Option<String>,
    }
}
data! { pub enum ComponentKind {
    Repeat,
    Spacer,
} }
data! {
    pub struct Call {
        pub position: usize,
        pub reverse: bool,
    }
}
data! {
    pub struct Component {
        pub occurrence_index: usize,
        pub kind: ComponentKind,
        pub start: usize,
        pub end: usize,
        /// Spacer calls refer to the exact occurrence source; repeat literals
        /// have no genomic source calls.
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Call, 23>")]
        pub source_calls: Vec<Call>,
    }
}
data! {
    pub struct Output {
        pub rna: String,
        pub dna_encoding: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Component, 128>")]
        pub components: Vec<Component>,
    }
}
data! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub request: Request,
        pub profile: Profile,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReferenceRecord, 64>")]
        pub sources: Vec<ReferenceRecord>,
        pub source_collection_revision: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Row, 64>")]
        pub rows: Vec<Row>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub output: Option<Output>,
        pub work_used: usize,
        pub statement: String,
        pub report_revision: String,
    }
}

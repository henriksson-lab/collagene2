use super::*;
use crate::{
    chemistry::Strand,
    sequence::{literal_edit::Edit, template::GuideBinding},
};
use collagene_model::Topology;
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
data! {
    pub struct Citation {
        pub url: String,
        pub locator: String,
        pub scope: String,
    }
}
data! {
    pub struct ScaffoldRecord {
        pub source_url: String,
        pub entry: String,
        pub entry_version: String,
        pub entity: usize,
        pub author_chain: String,
        pub raw_rna: String,
        pub raw_sequence_sha256: String,
        pub scaffold_start: usize,
        pub scaffold_end: usize,
    }
}
data! {
    pub struct Profile {
        pub pin: ProfilePin,
        pub guide_profile_revision: String,
        pub nick_offset: usize,
        pub scaffold_rna: String,
        pub record: ScaffoldRecord,
        pub citations: Vec<Citation>,
    }
}
data! {
    pub struct Limits {
        /// Actual original/edited/profile call reads, target/reference comparison
        /// calls and post-edit homology calls. Small conversions, model admission
        /// and hashes have separate source/request byte ceilings.
        pub max_work: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: MAX_WORK,
            max_report_bytes: MAX_REPORT_BYTES,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_work == 0
            || self.max_work > MAX_WORK
            || !(4096..=MAX_REPORT_BYTES).contains(&self.max_report_bytes)
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
data! {
    pub struct Request {
        pub source_revision: String,
        pub intended_target_revision: String,
        pub guide: GuideBinding,
        pub profile: ProfilePin,
        pub edit: Edit,
        pub pbs_length: usize,
        pub rtt_length: usize,
        pub post_edit_homology: usize,
        pub limits: Limits,
    }
}
data! {
    pub struct ReferencePin {
        pub revision: String,
        pub length: usize,
        pub topology: Topology,
    }
}
data! {
    pub struct Nick {
        pub strand: Strand,
        /// Zero-based stored-reference boundary; circular origin is zero.
        pub stored_boundary: usize,
        pub primer_three_prime_position: usize,
    }
}
data! {
    pub enum Origin {
        SourceCall {
            position: usize,
            reverse: bool,
        },
        Replacement {
            offset: usize,
            reverse: bool,
        },
        ProfileScaffold {
            offset: usize,
        },
    }
}
data! {
    pub enum ComponentKind {
        Spacer,
        Scaffold,
        Rtt,
        Pbs,
    }
}
data! {
    pub struct Component {
        pub kind: ComponentKind,
        pub start: usize,
        pub end: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Origin, 8192>")]
        pub origins: Vec<Origin>,
    }
}
data! {
    pub struct Checks {
        pub pbs_complement_matches: bool,
        pub rtt_reverse_transcription_matches: bool,
        pub entire_edit_covered: bool,
        pub post_edit_homology_matches: bool,
        pub intended_target_matches: bool,
        pub reference_changes: bool,
    }
}
data! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub request: Request,
        pub profile: Profile,
        pub source: ReferencePin,
        pub intended_target: ReferencePin,
        pub nick: Nick,
        pub rna: String,
        pub dna_encoding: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Component, 4>")]
        pub components: Vec<Component>,
        pub encoded_extension_dna: String,
        pub checks: Checks,
        pub work_used: usize,
        pub statement: String,
        pub report_revision: String,
    }
}

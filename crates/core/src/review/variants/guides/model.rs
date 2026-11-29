use crate::sequence::crispr;
use serde::{Deserialize, Serialize};
macro_rules! dto {
    ($($t:tt)*) => {
        #[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $($t)*
    };
}
dto! {
    pub struct Mapping {
        pub id: String,
        pub reference_name: String,
        pub expected_reference_revision: String,
        /// Global zero-based coordinate of the first supplied forward-reference base.
        pub source_start: u64,
    }
}
dto! {
    pub enum PhasePolicy {
        ExplicitPhaseSet,
        AllowImplicitContigPhaseSet,
    }
}
dto! {
    pub enum ContextRequest {
        Allele { mapping_id: String, record_index: usize, alternative_index: usize },
        Phased {
            mapping_id: String,
            sample: String,
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 64>")]
            record_indices: Vec<usize>,
            policy: PhasePolicy,
        },
    }
}
impl ContextRequest {
    pub fn mapping_id(&self) -> &str {
        match self {
            Self::Allele { mapping_id, .. } | Self::Phased { mapping_id, .. } => mapping_id,
        }
    }
}
dto! {
    pub struct Limits {
        pub max_contexts: usize,
        pub max_context_bases: usize,
        pub max_total_bases: usize,
        pub max_queries: usize,
        pub max_comparisons: usize,
        pub max_record_admission_bytes: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_contexts: 128,
            max_context_bases: 4096,
            max_total_bases: 1_000_000,
            max_queries: 64,
            max_comparisons: 100_000_000,
            max_record_admission_bytes: 64 << 20,
            max_report_bytes: 4 << 20,
        }
    }
}
dto! {
    pub struct Request {
        pub source_blake3: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Mapping, 64>")]
        pub mappings: Vec<Mapping>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ContextRequest, 128>")]
        pub contexts: Vec<ContextRequest>,
        /// Reference bases either side of all selected records, clipped to supplied DNA.
        pub flank_bases: usize,
        pub guide: crispr::GuideOptions,
        /// Intended-target tagging is not invented for selected allele contexts.
        pub screening: crispr::OffTargetOptions,
        pub limits: Limits,
    }
}
dto! {
    pub enum PhaseIdentity {
        Explicit { sample: String, contig: String, ps: i32 },
        Implicit { sample: String, contig: String },
    }
}
dto! { pub struct CalledAllele { pub record_index: usize, pub allele_index: usize } }
dto! {
    pub struct Edit {
        pub record_index: usize,
        pub allele_index: usize,
        pub reference_start: u64,
        pub reference_end: u64,
        pub reference: String,
        pub alternative: String,
    }
}
dto! {
    pub enum Origin {
        Reference { start: u64 },
        /// Literal file ALT calls have no invented one-to-one reference correspondence.
        Replacement { record_index: usize, allele_index: usize, allele_offset: usize },
    }
}
dto! { pub struct Segment { pub start: usize, pub end: usize, pub origin: Origin } }
dto! {
    pub struct ReplacedReferenceSpan {
        pub record_index: usize,
        pub start: u64,
        pub end: u64,
        pub alternative_length: usize,
    }
}
dto! {
    pub enum ContextState {
        Assessed,
        Unsupported { reason: String },
        Limited { reason: String },
    }
}
dto! {
    pub struct Context {
        pub id: String,
        pub request_index: usize,
        pub mapping_id: String,
        pub haplotype_index: Option<usize>,
        pub phase: Option<PhaseIdentity>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CalledAllele, 64>")]
        pub calls: Vec<CalledAllele>,
        pub state: ContextState,
        pub reference_start: Option<u64>,
        pub reference_end: Option<u64>,
        pub sequence: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Edit, 64>")]
        pub edits: Vec<Edit>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Segment, 193>")]
        pub segments: Vec<Segment>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReplacedReferenceSpan, 64>")]
        pub replaced_reference: Vec<ReplacedReferenceSpan>,
        pub guides: Option<crispr::GuideReport>,
    }
}
dto! {
    pub enum ScreeningDomain {
        SelectedAlleleContexts,
        SuppliedReferenceRecords,
    }
}
impl ScreeningDomain {
    pub fn scope(&self) -> &'static str {
        match self {
            Self::SelectedAlleleContexts => {
                "Explicit constructed allele-context occurrences; matches are not automatically undesirable genomic off-targets"
            }
            Self::SuppliedReferenceRecords => {
                "Exact selected supplied reference records only; no whole-genome coverage"
            }
        }
    }
}
dto! {
    pub struct Screening {
        pub context_id: String,
        pub guide_id: String,
        pub domain: ScreeningDomain,
        pub report: crispr::OffTargetReport,
    }
}
dto! {
    pub struct Work {
        pub actual_comparisons: usize,
        /// Unknown actual work after a kernel error consumes its granted allowance.
        pub error_reserved_comparisons: usize,
        pub constructed_bases: usize,
        pub queries_attempted: usize,
        pub allele_base_admission: usize,
        pub record_admission_bytes: usize,
        /// Repeated screening admission is charged before every native call.
        pub screening_reference_bases: usize,
    }
}
dto! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub report_revision: String,
        pub request: Request,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, crispr::ReferenceRecord, 64>")]
        pub sources: Vec<crispr::ReferenceRecord>,
        pub requested_contexts: usize,
        pub expected_context_occurrences: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 128>")]
        pub context_counts: Vec<usize>,
        pub emitted_contexts: usize,
        pub assessed_contexts: usize,
        pub unsupported_contexts: usize,
        pub limited_contexts: usize,
        pub omitted_context_occurrences: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Context, 512>")]
        pub contexts: Vec<Context>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Screening, 2304>")]
        pub screenings: Vec<Screening>,
        pub work: Work,
        pub complete: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub limits: Vec<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub notices: Vec<String>,
    }
}
dto! {
    pub struct Exported {
        pub revision: String,
        pub context_revision: String,
        pub report_revision: String,
        pub content_blake3: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, u8, 16777216>")]
        pub bytes: Vec<u8>,
    }
}

use super::*;
use crate::{material::lineage::EventBinding, sequence::codon_design};
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};

macro_rules! dto {
    ($($item:item)*) => {$(
        #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    )*};
}
dto! {
    pub struct Limits {
        pub max_residues: usize,
        pub max_annotation_bytes: usize,
        pub max_report_bytes: usize,
        pub max_reserved_coding_work: u64,
    }
    pub struct Source {
        pub id: String,
        pub event: EventBinding,
    }
    pub struct Segment {
        pub id: String,
        pub kind: SegmentKind,
    }
    pub enum SegmentKind {
        Source {
            source_id: String,
            start: usize,
            end: usize,
        },
        Linker {
            sequence: String,
        },
    }
    pub struct Variant {
        pub id: String,
        pub options: codon_design::DesignOptions,
    }
    pub struct Request {
        pub name: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 32>")]
        pub sources: Vec<Source>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Segment, 128>")]
        pub segments: Vec<Segment>,
        pub terminal_stop: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Variant, 4>")]
        pub variants: Vec<Variant>,
        pub limits: Limits,
    }
    pub struct BoundSource {
        pub id: String,
        pub event: EventBinding,
        pub name: String,
        pub length: usize,
        pub feature_count: usize,
    }
    pub struct SegmentMapping {
        pub segment_id: String,
        pub target_start: usize,
        pub target_end: usize,
        pub kind: SegmentKind,
    }
    pub struct AnnotationBinding {
        pub source_feature_index: usize,
        pub target_feature_index: usize,
    }
    pub struct AnnotationMapping {
        pub segment_id: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, AnnotationBinding, 4096>")]
        pub mapped: Vec<AnnotationBinding>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 4096>")]
        pub unmapped: Vec<usize>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, 4096>")]
        pub dropped: Vec<usize>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 257>")]
        pub warnings: Vec<String>,
    }
    pub struct VariantReport {
        pub id: String,
        pub design: codon_design::DesignReport,
    }
    pub struct WorkSummary {
        /// Admission covers native search AND checker even if a failed checker is unretained.
        pub reserved_coding_work: u64,
        pub search_work: u64,
        /// Work on retained successful checker evidence only, not all spent checking work.
        pub retained_check_work: u64,
    }
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub workspace_fingerprint: String,
        pub request: Request,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, BoundSource, 32>")]
        pub sources: Vec<BoundSource>,
        pub target: Molecule,
        pub coding_source_revision: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SegmentMapping, 128>")]
        pub segments: Vec<SegmentMapping>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, AnnotationMapping, 128>")]
        pub annotations: Vec<AnnotationMapping>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, VariantReport, 4>")]
        pub variants: Vec<VariantReport>,
        pub work: WorkSummary,
        pub statement: String,
        pub report_revision: String,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_residues: 10_000,
            max_annotation_bytes: 2 << 20,
            max_report_bytes: 8 << 20,
            max_reserved_coding_work: 200_000_000,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_residues == 0
            || self.max_residues > codon_design::MAX_RESIDUES
            || self.max_annotation_bytes == 0
            || self.max_annotation_bytes > 8 << 20
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
            || self.max_reserved_coding_work == 0
            || self.max_reserved_coding_work > 800_000_000
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}

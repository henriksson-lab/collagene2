//! Source-backed phase predicates. These describe sequence/layout, never stock authority.
use crate::profile::{Phase, Requirement};
use crate::{Result, require, text};
use collagene_model::Topology;
use serde::{Deserialize, Serialize};

macro_rules! data {
    ($item:item) => {
        #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
data! {
    pub struct Motif {
        pub id: String,
        pub recognition: String,
        #[serde(deserialize_with = "crate::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub enzyme_id: Option<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub source_ids: Vec<String>,
    }
}
data! {
    pub enum Coverage {
        FullAxis,
        SelectedInterval,
    }
}
data! {
    pub struct ContextClass {
        pub id: String,
        pub topology: Topology,
        pub coverage: Coverage,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub source_ids: Vec<String>,
    }
}
data! {
    pub enum Side {
        Left,
        Right,
    }
}
data! {
    pub enum MotifOrientation {
        Forward,
        Reverse,
        Either,
    }
}
data! {
    pub enum Direction {
        Forward,
        Reverse,
    }
}
data! {
    pub enum LayoutCoverage {
        DeclaredMembers,
        CompletePartition,
    }
}
data! {
    pub enum Subject {
        AllSlotBodies,
        SlotBody {
            slot_id: String,
        },
        SlotWhole {
            slot_id: String,
        },
        Context {
            context_id: String,
        },
    }
}
data! {
    pub enum Landmark {
        SubjectStart,
        SubjectEnd,
        MemberBoundary {
            slot_id: String,
            side: Side,
        },
    }
}
data! {
    pub struct Position {
        pub landmark: Landmark,
        pub offset: i32,
    }
}
data! {
    pub struct ReservedSite {
        pub position: Position,
        pub orientation: MotifOrientation,
    }
}
data! {
    pub enum Occurrences {
        Absent,
        ExactlyAt {
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReservedSite, 16>")]
            reserved: Vec<ReservedSite>,
        },
        Count {
            minimum: usize,
            maximum: usize,
        },
    }
}
data! {
    pub enum Predicate {
        /// Required geometric orientation relative to a declared context, never transcription.
        MemberOrientation {
            context_id: String,
            slot_id: String,
            reverse: bool,
        },
        /// A local literal constraint; repeated occurrences elsewhere are allowed.
        SequenceAt {
            subject: Subject,
            position: Position,
            sequence: String,
        },
        /// Exact context extent on another admitted, oriented context of the same axis.
        ContextBounds {
            context_id: String,
            relative_to_context_id: String,
            start: Position,
            end: Position,
            direction: Direction,
        },
        ExactSequence {
            subject: Subject,
            length: usize,
            blake3: String,
        },
        Sites {
            subject: Subject,
            motif_id: String,
            occurrences: Occurrences,
        },
        Spacing {
            context_id: String,
            from: Position,
            to: Position,
            direction: Direction,
            minimum: usize,
            maximum: usize,
        },
        Layout {
            context_id: String,
            require_disjoint_bodies: bool,
            coverage: LayoutCoverage,
        },
    }
}
data! {
    pub struct Rule {
        pub id: String,
        pub requirement: Requirement,
        pub predicate: Predicate,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub source_ids: Vec<String>,
    }
}
data! {
    pub enum ProducerRef {
        ThisDefinition {
            phase_id: String,
            output_context_id: String,
        },
        Installed {
            profile_id: String,
            profile_identity: String,
            phase_id: String,
            output_context_id: String,
        },
    }
}
data! {
    pub enum PriorUse {
        ExactSourceOccurrence,
        CompleteBodyProjection {
            allow_introduced_calls: bool,
        },
    }
}
data! {
    pub struct PriorRequirement {
        pub id: String,
        pub consumer_slot: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ProducerRef, 4>")]
        pub producers: Vec<ProducerRef>,
        pub use_policy: PriorUse,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub source_ids: Vec<String>,
    }
}
/// Borrowed exact identity for one allowed manufacture path. This grants no
/// native authority; callers still need the selected private receipt proof.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct ResolvedProducer<'a> {
    pub profile_id: &'a str,
    pub profile_identity: &'a str,
    pub phase_id: &'a str,
    pub output_context_id: &'a str,
}
impl ProducerRef {
    pub fn resolve<'a>(
        &'a self,
        this_profile_id: &'a str,
        this_profile_identity: &'a str,
    ) -> ResolvedProducer<'a> {
        match self {
            Self::ThisDefinition {
                phase_id,
                output_context_id,
            } => ResolvedProducer {
                profile_id: this_profile_id,
                profile_identity: this_profile_identity,
                phase_id,
                output_context_id,
            },
            Self::Installed {
                profile_id,
                profile_identity,
                phase_id,
                output_context_id,
            } => ResolvedProducer {
                profile_id,
                profile_identity,
                phase_id,
                output_context_id,
            },
        }
    }
}
impl PriorRequirement {
    /// Exact structural membership only; never substitutes for native proof.
    pub fn allows(
        &self,
        this_profile_id: &str,
        this_profile_identity: &str,
        actual: ResolvedProducer<'_>,
    ) -> bool {
        self.producers
            .iter()
            .any(|producer| producer.resolve(this_profile_id, this_profile_identity) == actual)
    }
}
impl Subject {
    fn validate(&self, phase: &Phase) -> Result<bool> {
        match self {
            Self::AllSlotBodies => Ok(false),
            Self::SlotBody { slot_id } | Self::SlotWhole { slot_id } => {
                require(phase.grammar.slot(slot_id).is_some(), "rule slot")?;
                Ok(false)
            }
            Self::Context { context_id } => {
                require(
                    phase.contexts.iter().any(|class| class.id == *context_id),
                    "rule context",
                )?;
                Ok(true)
            }
        }
    }
}
impl Position {
    pub(crate) fn validate(&self, phase: &Phase, context: bool) -> Result<()> {
        require(self.offset.unsigned_abs() <= 2_000_000, "landmark offset")?;
        if let Landmark::MemberBoundary { slot_id, .. } = &self.landmark {
            require(
                context && phase.grammar.slot(slot_id).is_some(),
                "member landmark",
            )?;
        }
        Ok(())
    }
}
impl Rule {
    pub(crate) fn validate(&self, phase: &Phase, motifs: &[Motif]) -> Result<()> {
        require(text(&self.id, 96), "rule identity")?;
        let context_exists = |id: &str| phase.contexts.iter().any(|class| class.id == id);
        match &self.predicate {
            Predicate::MemberOrientation {
                context_id,
                slot_id,
                ..
            } => {
                require(
                    context_exists(context_id) && phase.grammar.slot(slot_id).is_some(),
                    "member orientation context/slot",
                )?;
            }
            Predicate::SequenceAt {
                subject,
                position,
                sequence,
            } => {
                let context = subject.validate(phase)?;
                position.validate(phase, context)?;
                require(crate::concrete(sequence, 64), "anchored literal")?;
            }
            Predicate::ContextBounds {
                context_id,
                relative_to_context_id,
                start,
                end,
                ..
            } => {
                require(
                    context_id != relative_to_context_id
                        && context_exists(context_id)
                        && context_exists(relative_to_context_id),
                    "related context identities",
                )?;
                start.validate(phase, true)?;
                end.validate(phase, true)?;
            }
            Predicate::ExactSequence {
                subject,
                length,
                blake3,
            } => {
                subject.validate(phase)?;
                require(
                    (1..=2_000_000).contains(length) && crate::profile::hex(blake3),
                    "exact sequence identity",
                )?;
            }
            Predicate::Sites {
                subject,
                motif_id,
                occurrences,
            } => {
                let motif = motifs
                    .iter()
                    .find(|motif| motif.id == *motif_id)
                    .ok_or(crate::Error::Invalid("rule motif"))?;
                let context = subject.validate(phase)?;
                match occurrences {
                    Occurrences::Absent => {}
                    Occurrences::Count { minimum, maximum } => {
                        require(
                            minimum <= maximum && *maximum <= 2_000_000,
                            "site cardinality",
                        )?;
                    }
                    Occurrences::ExactlyAt { reserved } => {
                        require(
                            !reserved.is_empty() && reserved.len() <= 16,
                            "reserved sites",
                        )?;
                        let reverse = motif
                            .recognition
                            .as_bytes()
                            .iter()
                            .rev()
                            .map(|&b| {
                                collagene_model::complement(b, collagene_model::Alphabet::Dna)
                            })
                            .collect::<Vec<_>>();
                        for site in reserved {
                            site.position.validate(phase, context)?;
                            require(
                                !(reverse.as_slice() == motif.recognition.as_bytes()
                                    && site.orientation == MotifOrientation::Reverse),
                                "palindromic reverse-only site",
                            )?;
                        }
                    }
                }
            }
            Predicate::Spacing {
                context_id,
                from,
                to,
                minimum,
                maximum,
                ..
            } => {
                require(
                    context_exists(context_id) && minimum <= maximum && *maximum <= 2_000_000,
                    "spacing bounds/context",
                )?;
                from.validate(phase, true)?;
                to.validate(phase, true)?;
            }
            Predicate::Layout { context_id, .. } => {
                require(context_exists(context_id), "layout context")?
            }
        }
        Ok(())
    }
}

data! {
    pub enum RuleIssue {
        MemberNotPlaced {
            context_id: String,
            item_id: String,
        },
        MemberOrientation {
            context_id: String,
            item_id: String,
            actual_reverse: bool,
            expected_reverse: bool,
        },
        SequenceAt {
            start: usize,
            end: usize,
            expected: String,
            #[serde(deserialize_with = "crate::required_option")]
            #[cfg_attr(feature = "json-schema", schemars(required))]
            certainty: Option<crate::assessment::Certainty>,
            wraps: bool,
        },
        ContextAxisMismatch {
            context_id: String,
            relative_to_context_id: String,
        },
        ContextBounds {
            context_id: String,
            actual: crate::input::Span,
            actual_reverse: bool,
            expected: crate::input::Span,
            expected_reverse: bool,
        },
        SequenceLength {
            actual: usize,
            expected: usize,
        },
        SequenceDigest {
            actual: String,
            expected: String,
            ambiguous: bool,
        },
        Site {
            start: usize,
            end: usize,
            reverse: bool,
            certainty: crate::assessment::Certainty,
            wraps: bool,
            unexpected: bool,
        },
        MissingReserved {
            index: usize,
        },
        Count {
            certain: usize,
            possible: usize,
            minimum: usize,
            maximum: usize,
        },
        PriorUnassessed {
            requirement_id: String,
        },
        Partition {
            covered: usize,
            expected: usize,
        },
        LandmarkUnavailable,
        LandmarkOutOfBounds,
        Spacing {
            actual: usize,
            minimum: usize,
            maximum: usize,
        },
        OverlappingBodies {
            left: String,
            right: String,
        },
    }
}
data! {
    pub enum ContextIssue {
        Missing,
        Topology,
        IncompleteCoverage,
        MemberAxisMismatch {
            item_id: String,
        },
        MemberOutside {
            item_id: String,
        },
        CircularGrammarUnbound,
    }
}

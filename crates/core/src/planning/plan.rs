//! The single typed cloning plan and its owned dependency/identity behavior.
use crate::planning::editing::{MAX_INPUTS, MAX_SOURCES_PER_STEP, MAX_STEPS};
use crate::{
    chemistry::{self, EndTreatment, tracked_duplex::GenerationAssumptions},
    sequence::analysis::Primer,
};
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PlanInput {
    pub id: String,
    pub revision: String,
    pub molecule: Molecule,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Source {
    Input(String),
    Step(usize),
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct OrientedSource {
    pub source: Source,
    pub reverse: bool,
}
/// Explicit ordered role binding for a fresh TOPO preparation hypothesis.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct TopoSource {
    pub role: String,
    pub source: Source,
}

/// Explicit occurrence of one component's copied PCR interval. These coordinates
/// address the original top reference, even when native PCR uses the bottom strand.
/// The declaration never substitutes for native primer/physical reconstruction.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PcrBinding {
    /// A current builder occurrence, absent for an appended or manual interval.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub component: Option<String>,
    pub start: usize,
    pub end: usize,
}
impl PcrBinding {
    pub fn validate(&self) -> Result<(), collagene_model::Error> {
        if self.component.as_ref().is_some_and(|component| {
            component.is_empty() || component.len() > 256 || component.chars().any(char::is_control)
        }) || self.start >= self.end
            || self.end > collagene_model::MAX_SEQUENCE_LEN.saturating_mul(2)
        {
            return Err(collagene_model::Error::Format(
                "Invalid PCR component binding.".into(),
            ));
        }
        Ok(())
    }
    pub fn validate_source(&self, source: &Molecule) -> Result<(), collagene_model::Error> {
        self.validate()?;
        let length = source.sequence.len();
        if self.start >= length
            || self.end - self.start > length
            || (self.end > length && source.topology != collagene_model::Topology::Circular)
        {
            return Err(collagene_model::Error::Format(
                "PCR component interval is outside its template.".into(),
            ));
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn validate_primers(
        &self,
        source: &Molecule,
        forward: &Primer,
        reverse: &Primer,
        strand: chemistry::Strand,
    ) -> Result<(), collagene_model::Error> {
        self.validate_source(source)?;
        let (forward, reverse) = match strand {
            chemistry::Strand::Top => (forward, reverse),
            chemistry::Strand::Bottom => (reverse, forward),
        };
        let bases = source.sequence.as_str().as_bytes();
        let copied = self.end - self.start;
        let f = forward.annealing.as_str().as_bytes();
        let r = reverse.annealing.as_str().as_bytes();
        if f.is_empty()
            || r.is_empty()
            || f.len() > copied
            || r.len() > copied
            || f.len() > crate::cloning::pcr::primers::MAX_OLIGO
            || r.len() > crate::cloning::pcr::primers::MAX_OLIGO
        {
            return Err(collagene_model::Error::Format(
                "PCR primer domains exceed their copied interval.".into(),
            ));
        }
        let reverse_domain = (self.end - r.len()..self.end)
            .map(|index| bases[index % bases.len()] as char)
            .collect::<String>();
        let reverse_domain =
            collagene_model::Sequence::dna(&reverse_domain)?.reverse_complement()?;
        if !f
            .iter()
            .enumerate()
            .all(|(offset, base)| *base == bases[(self.start + offset) % bases.len()])
            || r != reverse_domain.as_str().as_bytes()
        {
            return Err(collagene_model::Error::Format(
                "PCR primer copy domains differ from their component interval.".into(),
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Operation {
    Pcr {
        template: Source,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        binding: Option<PcrBinding>,
        forward: Primer,
        reverse: Primer,
        template_strand: chemistry::Strand,
        /// Advisory treatment of this exact template and freshly synthesized
        /// product; it neither removes material nor changes the PCR product.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        parental_template_treatment: Option<crate::cloning::pcr::template_carryover::Treatment>,
    },
    /// An explicit ordered candidate, not an exhaustive assembly search.
    Overlap {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, MAX_SOURCES_PER_STEP>"
        )]
        fragments: Vec<Source>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, MAX_SOURCES_PER_STEP>"
        )]
        overlaps: Vec<usize>,
        circular: bool,
    },
    /// Sequential full-DNA-pool stages; a single stage is simultaneous digestion.
    StagedDigest {
        template: Source,
        request: crate::cloning::restriction::stages::Request,
    },
    /// Complete digestion; select a zero-based fragment in ascending top-cut order.
    Digest {
        template: Source,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        enzymes: Vec<String>,
        fragment_index: usize,
    },
    TreatEnds {
        template: Source,
        treatment: EndTreatment,
    },
    /// Declared intended ligation and bounded one-copy alternatives, with explicit orientation and nick acceptance.
    Ligate {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, OrientedSource, MAX_SOURCES_PER_STEP>"
        )]
        fragments: Vec<OrientedSource>,
        circular: bool,
        allow_nicked: bool,
        options: crate::cloning::ligation::outcomes::Options,
    },
    PcrWithMismatches {
        template: Source,
        forward: Primer,
        reverse: Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    GoldenGate {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, MAX_SOURCES_PER_STEP>"
        )]
        templates: Vec<Source>,
        options: crate::cloning::golden_gate::GoldenGateOptions,
        candidate_index: usize,
    },
    RepairEnds {
        template: Source,
        method: chemistry::EndRepairMethod,
    },
    /// Two explicitly declared linear 5′→3′ ssDNA oligo inputs. Terminal chemistry
    /// is an explicit plan assumption, never inferred from imported metadata.
    AnnealOligos {
        top: Source,
        bottom: Source,
        options: chemistry::AnnealOptions,
        candidate_index: usize,
    },
    Tail3Prime {
        template: Source,
        base: crate::cloning::ligation::tailing::TailingBase,
    },
    ProfiledOverlap {
        /// Exact operand role for laboratory quantities; independent of source ancestry.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        backbone_fragment: Option<usize>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, OrientedSource, MAX_SOURCES_PER_STEP>"
        )]
        fragments: Vec<OrientedSource>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, usize, MAX_SOURCES_PER_STEP>"
        )]
        overlaps: Vec<usize>,
        circular: bool,
        options: crate::cloning::overlap::profiles::ProfileOptions,
    },
    /// Explicit closed Dam/Dcm/CpG generation model on an original immutable input.
    DeclareSourceModifications {
        template: Source,
        assumptions: GenerationAssumptions,
    },
    /// Positional modification-aware cleavage under an explicitly pinned profile.
    CheckedDigest {
        template: Source,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        conditions: Option<crate::cloning::restriction::conditions::ReactionConditions>,
        fragment_index: usize,
    },
    /// Bounded reference-sequence exchange only. No chemical duplex state is established.
    RecombineReference {
        sources: [Source; 2],
        request: crate::cloning::recombination::Request,
        selection: crate::cloning::recombination::Selection,
    },
    /// Fresh full physical graph. A proven contour is only a restrictive reference
    /// view; no target acceptance or downstream chemical state is inferred.
    Topo {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, MAX_SOURCES_PER_STEP>"
        )]
        sources: Vec<TopoSource>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
    },
    /// Final-only independent-target acceptance under an explicit physical policy.
    /// Accepted reference coordinates never establish downstream duplex authority.
    CheckedTopo {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, MAX_SOURCES_PER_STEP>"
        )]
        sources: Vec<TopoSource>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
        policy: crate::cloning::topo::AcceptancePolicy,
    },
    /// Operator hypothesis for an original intact linear duplex only; never a
    /// measurement, synthesis, repair or restoration of imported physical state.
    DeclareSourceTermini {
        template: Source,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        generation: Option<GenerationAssumptions>,
        left: chemistry::Terminus,
        right: chemistry::Terminus,
    },
    /// Complete cleavage under an exact embedded-catalog identity/geometry pin.
    /// Supplier documentary data never establishes reaction completion.
    CatalogDigest {
        template: Source,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        conditions: Option<crate::cloning::restriction::conditions::ReactionConditions>,
        fragment_index: usize,
    },
    /// Explicit path identity checked against the same fresh native enumeration.
    /// Neither an imported report nor correspondence to the target chooses a path.
    SelectedGoldenGate {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, MAX_SOURCES_PER_STEP>"
        )]
        templates: Vec<Source>,
        options: crate::cloning::golden_gate::GoldenGateOptions,
        candidate_index: usize,
        directed_sequence_key: String,
        physical_sequence_key: String,
    },
    /// Accounted explicit graph actions; includes every retained byproduct.
    TopoActions {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, MAX_SOURCES_PER_STEP>"
        )]
        sources: Vec<TopoSource>,
        request: crate::cloning::topo::actions::Request,
    },
    /// Complete declared multi-parent reference network; no physical duplex authority.
    MultiSiteRecombineReference {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, MAX_SOURCES_PER_STEP>"
        )]
        sources: Vec<TopoSource>,
        request: crate::cloning::recombination::multisite::Request,
        selection: crate::cloning::recombination::Selection,
    },
    /// Reexecute a saved product's closed origin scope. Metadata on the selected
    /// input never restores material; the private tracked state is freshly built.
    ReconstructRunProduct {
        template: Source,
        origin: crate::material::capsule::Capsule,
    },
    /// Explicit reciprocal polymerase extension of two intact overlapping duplexes.
    /// Products arise from the selected physical strands, never the intended target.
    OverlapExtension {
        left: OrientedSource,
        right: OrientedSource,
        options: crate::cloning::overlap::extension::Options,
    },
    /// Fresh physical resection/pairing/fill/seal under a versioned declared model.
    /// Historical ProfiledOverlap remains a sequence-reference operation.
    HomologyAssembly {
        /// Exact operand role for laboratory quantities; independent of source ancestry.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        backbone_fragment: Option<usize>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, OrientedSource, MAX_SOURCES_PER_STEP>"
        )]
        fragments: Vec<OrientedSource>,
        options: crate::cloning::overlap::profiles::ProfileOptions,
        policy: crate::cloning::overlap::assembly::Options,
    },
    /// Explicit hydrolytic3′ shortening of an actual intact tracked operand.
    ResectThreePrime {
        source: Source,
        cuts: crate::cloning::overlap::resection::Cuts,
    },
    /// Generic3′ processing/exposed5′tail annealing only. Every joined strand
    /// remains separate; no polymerase, ligase or cellular rescue is inferred.
    HomologyAnnealing {
        /// Exact operand role for laboratory quantities; independent of source ancestry.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        backbone_fragment: Option<usize>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, OrientedSource, MAX_SOURCES_PER_STEP>"
        )]
        fragments: Vec<OrientedSource>,
        options: crate::cloning::overlap::profiles::ProfileOptions,
        policy: crate::cloning::overlap::annealing::Options,
    },

    /// Replay a target-free typed derivation; serialized summaries confer no material.
    ReconstructMaterial {
        template: Source,
        origin: crate::material::derivation::Capsule,
    },
    /// Complete, explicitly assumed active lambda-derived exchange. Physical
    /// strands are inherited from the same freshly selected reciprocal graph.
    PhysicalRecombine {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, TopoSource, 5>")]
        sources: Vec<TopoSource>,
        request: crate::cloning::recombination::physical::Request,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct DesignPlan {
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub standard: Option<crate::cloning::assembly::standards::declaration::Declaration>,
    pub name: String,
    pub target_revision: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PlanInput, MAX_INPUTS>")]
    pub inputs: Vec<PlanInput>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Operation, MAX_STEPS>")]
    pub steps: Vec<Operation>,
}

impl Operation {
    pub fn pcr_binding(&self) -> Option<&PcrBinding> {
        match self {
            Self::Pcr { binding, .. } => binding.as_ref(),
            _ => None,
        }
    }

    /// Concise human method name; details remain in the typed operation.
    pub fn label(&self) -> &'static str {
        match self {
            Self::Pcr { .. } => "PCR",
            Self::Overlap { .. } => "Overlap assembly",
            Self::Digest { .. } => "Restriction digest",
            Self::TreatEnds { .. } => "End treatment",
            Self::Ligate { .. } => "Ligation",
            Self::PcrWithMismatches { .. } => "Mismatch PCR",
            Self::GoldenGate { .. } => "Golden Gate",
            Self::RepairEnds { .. } => "End repair",
            Self::AnnealOligos { .. } => "Oligo annealing",
            Self::Tail3Prime { .. } => "3′ tailing",
            Self::ProfiledOverlap { .. } => "Overlap assembly",
            Self::DeclareSourceModifications { .. } => "Source modifications",
            Self::CheckedDigest { .. } => "Checked digest",
            Self::RecombineReference { .. } => "Reference recombination",
            Self::Topo { .. } => "TOPO",
            Self::CheckedTopo { .. } => "Checked TOPO",
            Self::DeclareSourceTermini { .. } => "Source termini",
            Self::CatalogDigest { .. } => "Restriction digest",
            Self::SelectedGoldenGate { .. } => "Golden Gate",
            Self::MultiSiteRecombineReference { .. } => "Multi-site reference recombination",
            Self::PhysicalRecombine { .. } => "BP/LR recombination",
            Self::TopoActions { .. } => "TOPO processing",
            Self::ResectThreePrime { .. } => "3′ resection",
            Self::HomologyAnnealing { .. } => "Homology annealing",
            Self::HomologyAssembly { .. } => "Homology assembly",
            Self::OverlapExtension { .. } => "Overlap extension",
            Self::ReconstructRunProduct { .. } => "Saved product",
            Self::ReconstructMaterial { .. } => "Saved material",
            Self::StagedDigest { .. } => "Staged digest",
        }
    }

    /// Actual typed dependencies; producer metadata never supplies graph authority.
    pub fn sources(&self) -> Vec<&Source> {
        match self {
            Operation::RecombineReference { sources, .. } => sources.iter().collect(),
            Operation::Topo { sources, .. }
            | Operation::CheckedTopo { sources, .. }
            | Operation::TopoActions { sources, .. }
            | Operation::PhysicalRecombine { sources, .. }
            | Operation::MultiSiteRecombineReference { sources, .. } => {
                sources.iter().map(|s| &s.source).collect()
            }
            Operation::Pcr { template, .. }
            | Operation::PcrWithMismatches { template, .. }
            | Operation::Digest { template, .. }
            | Operation::CatalogDigest { template, .. }
            | Operation::CheckedDigest { template, .. }
            | Operation::StagedDigest { template, .. }
            | Operation::DeclareSourceModifications { template, .. }
            | Operation::DeclareSourceTermini { template, .. }
            | Operation::TreatEnds { template, .. }
            | Operation::RepairEnds { template, .. }
            | Operation::Tail3Prime { template, .. } => vec![template],
            Operation::ReconstructRunProduct { template, .. }
            | Operation::ReconstructMaterial { template, .. } => vec![template],
            Operation::ResectThreePrime { source, .. } => vec![source],
            Operation::Overlap { fragments, .. }
            | Operation::GoldenGate {
                templates: fragments,
                ..
            }
            | Operation::SelectedGoldenGate {
                templates: fragments,
                ..
            } => fragments.iter().collect(),
            Operation::Ligate { fragments, .. }
            | Operation::ProfiledOverlap { fragments, .. }
            | Operation::HomologyAssembly { fragments, .. }
            | Operation::HomologyAnnealing { fragments, .. } => {
                fragments.iter().map(|f| &f.source).collect()
            }
            Operation::OverlapExtension { left, right, .. } => vec![&left.source, &right.source],
            Operation::AnnealOligos { top, bottom, .. } => vec![top, bottom],
        }
    }

    pub fn validate_backbone(&self) -> Result<(), collagene_model::Error> {
        match self {
            Self::ProfiledOverlap {
                fragments,
                backbone_fragment,
                ..
            }
            | Self::HomologyAssembly {
                fragments,
                backbone_fragment,
                ..
            }
            | Self::HomologyAnnealing {
                fragments,
                backbone_fragment,
                ..
            } if backbone_fragment.is_some_and(|index| index >= fragments.len()) => Err(
                collagene_model::Error::Format("Assembly backbone operand is unavailable.".into()),
            ),
            _ => Ok(()),
        }
    }

    /// Mutable typed dependency references only. Callers must revalidate ordering and
    /// source membership after edits; this visitor confers no scientific authority.
    pub fn sources_mut(&mut self) -> Vec<&mut Source> {
        match self {
            Operation::RecombineReference { sources, .. } => sources.iter_mut().collect(),
            Operation::Topo { sources, .. }
            | Operation::CheckedTopo { sources, .. }
            | Operation::TopoActions { sources, .. }
            | Operation::PhysicalRecombine { sources, .. }
            | Operation::MultiSiteRecombineReference { sources, .. } => {
                sources.iter_mut().map(|s| &mut s.source).collect()
            }
            Operation::Pcr { template, .. }
            | Operation::PcrWithMismatches { template, .. }
            | Operation::Digest { template, .. }
            | Operation::CatalogDigest { template, .. }
            | Operation::CheckedDigest { template, .. }
            | Operation::StagedDigest { template, .. }
            | Operation::DeclareSourceModifications { template, .. }
            | Operation::DeclareSourceTermini { template, .. }
            | Operation::TreatEnds { template, .. }
            | Operation::RepairEnds { template, .. }
            | Operation::Tail3Prime { template, .. } => vec![template],
            Operation::ReconstructRunProduct { template, .. }
            | Operation::ReconstructMaterial { template, .. } => vec![template],
            Operation::ResectThreePrime { source, .. } => vec![source],
            Operation::Overlap { fragments, .. }
            | Operation::GoldenGate {
                templates: fragments,
                ..
            }
            | Operation::SelectedGoldenGate {
                templates: fragments,
                ..
            } => fragments.iter_mut().collect(),
            Operation::Ligate { fragments, .. }
            | Operation::ProfiledOverlap { fragments, .. }
            | Operation::HomologyAssembly { fragments, .. }
            | Operation::HomologyAnnealing { fragments, .. } => {
                fragments.iter_mut().map(|f| &mut f.source).collect()
            }
            Operation::OverlapExtension { left, right, .. } => {
                vec![&mut left.source, &mut right.source]
            }
            Operation::AnnealOligos { top, bottom, .. } => vec![top, bottom],
        }
    }
}

impl DesignPlan {
    /// Bound optional PCR advice independently of physical material budgets.
    pub(crate) fn parental_template_preflight(&self) -> Result<(), collagene_model::Error> {
        let mut treatments = Vec::new();
        for operation in &self.steps {
            if let Operation::Pcr {
                parental_template_treatment: Some(treatment),
                ..
            } = operation
            {
                if treatments.len() >= 32 {
                    return Err(collagene_model::Error::TooLarge);
                }
                treatment.validate()?;
                treatments.push(treatment);
            }
        }
        crate::encoding::bounded_json::preflight(&treatments, 128 * 1024)
    }

    /// Content identity of each physical producer, independent of consumers,
    /// the comparison target and plan-level names or advisory declarations.
    /// Missing, stale, ambiguous or non-earlier dependencies leave only their
    /// producer and descendants without identity. This is not plan acceptance.
    pub fn producer_revisions(&self) -> Result<Vec<Option<String>>, collagene_model::Error> {
        use collagene_model::Error;
        use std::collections::BTreeMap;
        if self.inputs.len() > MAX_INPUTS || self.steps.len() > MAX_STEPS {
            return Err(Error::TooLarge);
        }
        crate::encoding::bounded_json::preflight(&self.steps, 32 << 20)?;
        let mut inputs = BTreeMap::new();
        for input in &self.inputs {
            match inputs.entry(input.id.as_str()) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(Some(input));
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    entry.insert(None);
                }
            }
        }
        #[derive(Serialize)]
        enum Dependency<'a> {
            Input(&'a str, &'a str),
            Step(usize, &'a str),
        }
        let mut originals: BTreeMap<&str, Option<&str>> = BTreeMap::new();
        let mut producers: Vec<Option<String>> = Vec::with_capacity(self.steps.len());
        let mut references = 0usize;
        for (index, operation) in self.steps.iter().enumerate() {
            let sources = operation.sources();
            references = references
                .checked_add(sources.len())
                .filter(|count| *count <= 100_000)
                .ok_or(Error::TooLarge)?;
            if sources.len() > MAX_SOURCES_PER_STEP {
                return Err(Error::TooLarge);
            }
            let mut dependencies = Vec::with_capacity(sources.len());
            let mut valid = true;
            for source in sources {
                match source {
                    Source::Input(id) => {
                        if !originals.contains_key(id.as_str()) {
                            let admitted = if let Some(Some(input)) = inputs.get(id.as_str()) {
                                if id.is_empty()
                                    || id.len() > 128
                                    || id.chars().any(char::is_control)
                                    || input.revision.len() != 64
                                    || !input.revision.bytes().all(|byte| byte.is_ascii_hexdigit())
                                {
                                    None
                                } else {
                                    collagene_model::bounds::model_preflight(&[&input.molecule])?;
                                    match input.molecule.validate() {
                                        Ok(()) if input.revision == input.molecule.revision() => {
                                            Some(input.revision.as_str())
                                        }
                                        Err(Error::TooLarge) => return Err(Error::TooLarge),
                                        _ => None,
                                    }
                                }
                            } else {
                                None
                            };
                            originals.insert(id, admitted);
                        }
                        match originals.get(id.as_str()).copied().flatten() {
                            Some(revision) => dependencies.push(Dependency::Input(id, revision)),
                            None => {
                                valid = false;
                                break;
                            }
                        }
                    }
                    Source::Step(producer) => {
                        match producers.get(*producer).and_then(Option::as_deref) {
                            Some(revision) if *producer < index => {
                                dependencies.push(Dependency::Step(*producer, revision))
                            }
                            _ => {
                                valid = false;
                                break;
                            }
                        }
                    }
                }
            }
            let revision = if valid {
                Some(crate::encoding::bounded_json::hash(&(
                    "collagene-producer-1",
                    crate::verification::ENGINE_VERSION,
                    index,
                    operation,
                    dependencies,
                ))?)
            } else {
                None
            };
            producers.push(revision);
        }
        Ok(producers)
    }

    pub fn revision(&self) -> String {
        blake3::hash(&serde_json::to_vec(self).expect("serializable plan"))
            .to_hex()
            .to_string()
    }
}

#[cfg(test)]
mod producer_tests {
    use super::*;
    use collagene_model::{Molecule, Topology};
    fn fixture() -> (DesignPlan, Molecule) {
        let source = Molecule::dna(
            "Template",
            "ACGTTGCAAGTCCGATCGTAGCTAGGCTAACCGTTAGCGA",
            Topology::Linear,
        )
        .unwrap();
        let bases = source.sequence.as_str();
        let operation = Operation::Pcr {
            binding: None,
            template: Source::Input("template".into()),
            forward: Primer::new("F", &bases[..16], "").unwrap(),
            reverse: Primer::new(
                "R",
                collagene_model::Sequence::dna(&bases[bases.len() - 16..])
                    .unwrap()
                    .reverse_complement()
                    .unwrap()
                    .as_str(),
                "",
            )
            .unwrap(),
            template_strand: chemistry::Strand::Top,
            parental_template_treatment: None,
        };
        let plan = DesignPlan {
            standard: None,
            name: "PCR".into(),
            target_revision: source.revision(),
            inputs: vec![PlanInput {
                id: "template".into(),
                revision: source.revision(),
                molecule: source.clone(),
            }],
            steps: vec![operation],
        };
        (plan, source)
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn appended_consumers_and_unrelated_plan_context_do_not_change_upstream_products() {
        let (prefix, target) = fixture();
        let before = crate::verification::engine::verify(&prefix, &target);
        let upstream = before.steps[0].product.as_ref().unwrap();
        let mut full = prefix.clone();
        full.name = "Another workflow name".into();
        let target = Molecule::dna(
            "Independent later target",
            target.sequence.as_str(),
            target.topology,
        )
        .unwrap();
        full.target_revision = target.revision();
        let unused = Molecule::dna(
            "Unrelated private input",
            "AAAACCCCGGGGTTTT",
            Topology::Circular,
        )
        .unwrap();
        full.inputs.push(PlanInput {
            id: "unused".into(),
            revision: unused.revision(),
            molecule: unused,
        });
        full.steps.push(Operation::TreatEnds {
            template: Source::Step(0),
            treatment: chemistry::EndTreatment::Phosphorylate,
        });
        let after = crate::verification::engine::verify(&full, &target);
        assert_ne!(before.plan_revision, after.plan_revision);
        assert_eq!(
            upstream.revision(),
            after.steps[0].product.as_ref().unwrap().revision()
        );
        assert!(!upstream.metadata.contains_key("plan_revision"));
        assert_eq!(
            upstream.metadata.get("producer_revision"),
            prefix.producer_revisions().unwrap()[0].as_ref()
        );
    }
    #[test]
    fn producer_indices_inputs_and_operations_are_bound_without_inventing_missing_dependencies() {
        let (mut plan, _) = fixture();
        let original = plan.producer_revisions().unwrap()[0].clone().unwrap();
        plan.steps.push(plan.steps[0].clone());
        let duplicate = plan.producer_revisions().unwrap();
        assert_ne!(duplicate[0], duplicate[1]);
        if let Operation::Pcr { forward, .. } = &mut plan.steps[0] {
            forward.tail = "GG".into();
        }
        assert_ne!(
            plan.producer_revisions().unwrap()[0].as_ref(),
            Some(&original)
        );
        let (mut changed, _) = fixture();
        changed.inputs[0].molecule.name = "Another physical source".into();
        assert!(
            changed.producer_revisions().unwrap()[0].is_none(),
            "A stale original revision cannot identify different source content"
        );
        changed.inputs[0].revision = changed.inputs[0].molecule.revision();
        assert_ne!(
            changed.producer_revisions().unwrap()[0].as_ref(),
            Some(&original)
        );
        let (mut branches, _) = fixture();
        branches.steps.push(Operation::TreatEnds {
            template: Source::Input("missing".into()),
            treatment: chemistry::EndTreatment::Phosphorylate,
        });
        branches.steps.push(Operation::TreatEnds {
            template: Source::Step(1),
            treatment: chemistry::EndTreatment::Phosphorylate,
        });
        branches.steps.push(branches.steps[0].clone());
        let identities = branches.producer_revisions().unwrap();
        assert_eq!(
            identities.iter().map(Option::is_some).collect::<Vec<_>>(),
            vec![true, false, false, true]
        );
        let (mut duplicate_ids, _) = fixture();
        duplicate_ids.inputs.push(duplicate_ids.inputs[0].clone());
        assert!(duplicate_ids.producer_revisions().unwrap()[0].is_none());
        let (mut forward, _) = fixture();
        forward.steps.insert(
            0,
            Operation::TreatEnds {
                template: Source::Step(1),
                treatment: chemistry::EndTreatment::Phosphorylate,
            },
        );
        assert_eq!(
            forward
                .producer_revisions()
                .unwrap()
                .iter()
                .map(Option::is_some)
                .collect::<Vec<_>>(),
            vec![false, true]
        );
    }
}

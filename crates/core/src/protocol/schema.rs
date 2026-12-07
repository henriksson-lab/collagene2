//! Current worker request/result schema. Variant ordering is part of the wire format.
use crate::sequence::analysis::{CutSite, Enzyme, Match};
use collagene_model::{Alphabet, Molecule};
use serde::{Deserialize, Serialize};
pub const WORKER_SCHEMA_VERSION: u16 = 172;
pub const CANDIDATE_SCHEMA_VERSION: u16 = 48;

/// Resource class is declared with each operation, beside its wire-order entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ResourceProfile {
    Ordinary,
    Workspace,
}
impl ResourceProfile {
    pub(super) fn maximum(self) -> usize {
        match self {
            Self::Ordinary => crate::formats::sequence::MAX_IMPORT_BYTES,
            Self::Workspace => super::envelope::MAX_WORKSPACE_MESSAGE_BYTES,
        }
    }
}
// One declaration emits the ordinary serde enum, a typed resource selector and
// its predecode ordinal lookup. Adding/reordering an operation cannot detach its
// allocation policy from its actual postcard variant index.
macro_rules! analysis_schema {
    ($(#[$attribute:meta])* pub enum $name:ident {
        $($(#[$before:meta])* [$profile:ident] $(#[$after:meta])* $variant:ident
            $({$($fields:tt)*})? $(($($types:tt)*))? ,)*
    }) => {
        $(#[$attribute])*
        pub enum $name {
            $($(#[$before])* $(#[$after])* $variant $({$($fields)*})? $(($($types)*))?,)*
        }
        impl $name {
            pub(super) fn resource_profile(&self) -> ResourceProfile {
                match self {
                    $(analysis_schema!(@pattern $variant $({$($fields)*})? $(($($types)*))?) => ResourceProfile::$profile,)*
                }
            }
            pub(super) fn resource_profile_for_selector(selector: u32) -> Option<ResourceProfile> {
                const PROFILES: &[ResourceProfile] = &[$(ResourceProfile::$profile,)*];
                PROFILES.get(selector as usize).copied()
            }
        }
    };
    (@pattern $variant:ident {$($fields:tt)*}) => { Self::$variant { .. } };
    (@pattern $variant:ident ($($types:tt)*)) => { Self::$variant(..) };
    (@pattern $variant:ident) => { Self::$variant };
}

analysis_schema! {
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum AnalysisJob {
    [Ordinary]
    Search {
        molecule: Molecule,
        query: String,
    },
    [Ordinary]
    Restriction {
        molecule: Molecule,
        enzyme: Enzyme,
    },
    [Ordinary]
    Pcr {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
    },
    [Ordinary]
    Verify {
        target: Molecule,
        plan: crate::planning::plan::DesignPlan,
    },
    [Ordinary]
    DuplexDigest {
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
    },
    [Ordinary]
    Translate {
        molecule: Molecule,
        options: crate::sequence::translation::TranslationOptions,
    },
    [Ordinary]
    TranslateCds {
        molecule: Molecule,
        feature_index: usize,
    },
    [Ordinary]
    FindOrfs {
        molecule: Molecule,
        options: crate::sequence::translation::OrfOptions,
    },
    [Ordinary]
    Align {
        molecule: Molecule,
        query: Molecule,
        options: crate::alignment::AlignmentOptions,
    },
    [Ordinary]
    PcrDocuments {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        template_strand: crate::chemistry::Strand,
    },
    [Ordinary]
    AnalyzePrimer {
        molecule: Molecule,
        primer: crate::sequence::analysis::Primer,
        conditions: crate::cloning::pcr::primers::ThermoConditions,
        binding_options: crate::cloning::pcr::primers::BindingOptions,
    },
    [Ordinary]
    DesignPrimers {
        molecule: Molecule,
        options: crate::cloning::pcr::primers::design::DesignOptions,
    },
    [Ordinary]
    ExportProtocolPdf {
        target: Molecule,
        plan: crate::planning::plan::DesignPlan,
    },
    [Ordinary]
    GoldenGate {
        molecule: Molecule,
        templates: Vec<Molecule>,
        options: crate::cloning::golden_gate::GoldenGateOptions,
    },
    [Ordinary]
    MismatchPcr {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    [Ordinary]
    InversePcr {
        molecule: Molecule,
        target: Molecule,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        origin: Option<crate::material::run::MaterialOrigin>,
        options: crate::cloning::pcr::mutagenesis::InversePcrOptions,
    },
    [Ordinary]
    PredictGel {
        molecule: Molecule,
        lanes: Vec<crate::output::gel::LaneInput>,
        calibration: crate::output::gel::Calibration,
    },
    [Ordinary]
    DiagnosticDigests {
        molecule: Molecule,
        candidates: Vec<Molecule>,
        options: crate::output::gel::DiagnosticOptions,
    },
    [Ordinary]
    MismatchPcrPreview {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    [Workspace]
    SaveWorkspace {
        workspace: crate::documents::workspace::Workspace,
    },
    [Workspace]
    LoadWorkspace {
        bytes: Vec<u8>,
    },
    [Ordinary]
    ValidateTraces {
        molecule: Molecule,
        reads: Vec<Molecule>,
        options: crate::review::reads::trace_validation::TraceValidationOptions,
    },
    [Ordinary]
    ScanFeatureLibrary {
        molecule: Molecule,
        library: crate::sequence::annotations::library::FeatureLibrary,
        options: crate::sequence::annotations::library::ScanOptions,
    },
    [Workspace]
    PreviewAnnotationMerge {
        molecule: Molecule,
        request: crate::sequence::annotations::merge::Request,
    },
    [Ordinary]
    ImportAnnotations {
        molecule: Molecule,
        text: String,
        format: crate::formats::annotations::AnnotationFormat,
        seqid: String,
    },
    [Workspace]
    ApplyAnnotationMerge {
        molecule: Molecule,
        request: crate::sequence::annotations::merge::Request,
    },
    [Ordinary]
    ExportAnnotations {
        molecule: Molecule,
        format: crate::formats::annotations::AnnotationFormat,
        seqid: String,
    },
    [Ordinary]
    RepairPreview {
        molecule: Molecule,
        enzymes: Vec<String>,
        fragment_index: usize,
        method: crate::chemistry::EndRepairMethod,
    },
    [Ordinary]
    AnnealPreview {
        molecule: Molecule,
        bottom: Molecule,
        options: crate::chemistry::AnnealOptions,
    },
    [Ordinary]
    AnnealedDocument {
        molecule: Molecule,
        bottom: Molecule,
        preview: crate::verification::terminal::AnnealPreview,
        candidate_index: usize,
    },
    [Ordinary]
    ViewTracks {
        molecule: Molecule,
        window: crate::tracks::view::TrackWindow,
        options: crate::tracks::view::TrackOptions,
    },
    [Ordinary]
    SearchDocument {
        molecule: Molecule,
        options: crate::sequence::search::SearchOptions,
    },
    [Ordinary]
    PrepareTracks {
        molecule: Molecule,
    },
    [Ordinary]
    CachedViewTracks {
        window: crate::tracks::view::TrackWindow,
        options: crate::tracks::view::TrackOptions,
    },
    [Ordinary]
    ImportAlignment {
        bytes: Vec<u8>,
        format: crate::formats::alignment::AlignmentFormat,
        alphabet: Alphabet,
        name: String,
    },
    [Ordinary]
    ExportAlignment {
        document: crate::formats::alignment::AlignmentDocument,
        format: crate::formats::alignment::AlignmentFormat,
    },
    [Ordinary]
    ExtractAlignmentRows {
        document: crate::formats::alignment::AlignmentDocument,
        row_ids: Vec<String>,
    },
    [Ordinary]
    SaveAlignment {
        document: crate::formats::alignment::AlignmentDocument,
    },
    [Ordinary]
    LoadAlignment {
        bytes: Vec<u8>,
    },
    [Ordinary]
    ProteinProperties {
        molecule: Molecule,
        options: crate::protein::properties::ProteinOptions,
    },
    [Ordinary]
    TailPreview {
        molecule: Molecule,
        recipe: crate::verification::terminal::TailSubstrate,
        base: crate::cloning::ligation::tailing::TailingBase,
    },
    [Ordinary]
    CheckOverlapProfile {
        molecules: Vec<Molecule>,
        reverse: Vec<bool>,
        overlaps: Vec<usize>,
        circular: bool,
        options: crate::cloning::overlap::profiles::ProfileOptions,
    },
    [Workspace]
    RecordCloningRun {
        workspace: crate::documents::workspace::Workspace,
        plan: crate::planning::plan::DesignPlan,
        target_binding: crate::material::lineage::EventBinding,
        input_bindings: Vec<crate::material::lineage::InputEventBinding>,
        allow_incomplete: bool,
    },
    [Workspace]
    ReplayCloningRun {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    [Ordinary]
    DesignCodons {
        molecule: Molecule,
        options: crate::sequence::codon_design::DesignOptions,
    },
    [Ordinary]
    CheckCodonDesign {
        source: Molecule,
        candidate: Molecule,
        options: crate::sequence::codon_design::DesignOptions,
    },
    [Ordinary]
    DotPlot {
        molecule: Molecule,
        query: Molecule,
        options: crate::alignment::dotplot::DotPlotOptions,
    },
    [Ordinary]
    AssembleContigs {
        reads: Vec<crate::review::contigs::ReadInput>,
        options: crate::review::contigs::ContigOptions,
    },
    [Ordinary]
    AssessMethylation {
        molecule: Molecule,
        options: crate::chemistry::methylation::MethylationOptions,
    },
    [Ordinary]
    DesignCrisprGuides {
        molecule: Molecule,
        options: crate::sequence::crispr::GuideOptions,
    },
    [Ordinary]
    SearchCrisprOffTargets {
        query: crate::sequence::crispr::GuideQuery,
        references: Vec<crate::sequence::crispr::ReferenceInput>,
        options: crate::sequence::crispr::OffTargetOptions,
    },
    [Ordinary]
    DesignEditTemplate {
        source: Molecule,
        target: Molecule,
        options: crate::sequence::template::EditTemplateOptions,
        guide: Option<crate::sequence::template::GuideBinding>,
    },
    [Ordinary]
    CheckEditTemplate {
        source: Molecule,
        target: Molecule,
        options: crate::sequence::template::EditTemplateOptions,
        guide: Option<crate::sequence::template::GuideBinding>,
        donor: String,
    },
    [Ordinary]
    BeginGenomeFasta {
        build: crate::tracks::genome::BuildInfo,
        options: crate::tracks::genome::IngestOptions,
        expected_source_bytes: u64,
    },
    [Ordinary]
    PushGenomeFasta {
        import_id: String,
        offset: u64,
        bytes: Vec<u8>,
    },
    [Ordinary]
    FinishGenomeFasta {
        import_id: String,
    },
    [Ordinary]
    BeginGenomeNative {
        header: Vec<u8>,
        tail: Vec<u8>,
        file_length: u64,
        manifest: Vec<u8>,
    },
    [Ordinary]
    PushGenomeNativeBlock {
        import_id: String,
        block: crate::tracks::genome::EncodedBlock,
    },
    [Ordinary]
    FinishGenomeNative {
        import_id: String,
    },
    [Ordinary]
    AbortGenomeImport {
        import_id: String,
    },
    [Ordinary]
    RegisterGenome {
        manifest: crate::tracks::genome::GenomeManifest,
    },
    [Ordinary]
    GenomeIntervalGuides {
        genome: crate::tracks::genome_session::GenomeRef,
        options: crate::tracks::crispr::GenomeGuideOptions,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    [Ordinary]
    StartGenomeSearch {
        genome: crate::tracks::genome_session::GenomeRef,
        query: crate::sequence::crispr::GuideQuery,
        options: crate::tracks::crispr::GenomeSearchOptions,
    },
    [Ordinary]
    AdvanceGenomeSearch {
        job_id: String,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    [Ordinary]
    PageGenomeSearch {
        job_id: String,
        offset: usize,
        limit: usize,
    },
    [Ordinary]
    CancelGenomeJob {
        id: String,
    },
    [Ordinary]
    ReadGenomeInterval {
        genome: crate::tracks::genome_session::GenomeRef,
        options: crate::tracks::crispr::GenomeIntervalReadOptions,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    [Ordinary]
    InspectRestriction {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    [Ordinary]
    MaterializeDigestFragment {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    [Workspace]
    InstallDigestFragment {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    [Ordinary]
    InspectCatalogRestriction {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    [Ordinary]
    MaterializeCatalogDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    [Workspace]
    InstallCatalogDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    [Ordinary]
    InspectRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
    },
    [Ordinary]
    CheckRecombinationTarget {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
        target: Molecule,
        policy: crate::cloning::recombination::reference::TargetPolicy,
    },
    [Ordinary]
    SelectRecombinationComponent {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
        selection: crate::cloning::recombination::Selection,
        target: Molecule,
        policy: crate::cloning::recombination::reference::TargetPolicy,
    },
    /// Recognition scan only; appended to preserve every older wire index.
    [Ordinary]
    ScanRestriction {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    [Ordinary]
    PrepareReadAlignments {
        bytes: Vec<u8>,
        format: crate::review::reads::session::FileFormat,
    },
    [Ordinary]
    ReadAlignmentPage {
        source_hash: String,
        start: usize,
        count: usize,
    },
    [Ordinary]
    CheckReadAlignment {
        source_hash: String,
        index: usize,
        reference: Molecule,
        options: crate::review::reads::reference::Options,
    },
    [Ordinary]
    ExportReadAlignments {
        source_hash: String,
        format: crate::review::reads::session::FileFormat,
        max_output_bytes: usize,
    },
    [Ordinary]
    DisposeReadAlignments {
        source_hash: String,
    },
    [Workspace]
    SimulateTopo {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
    },
    [Workspace]
    InspectTopoOrientations {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        vector: [usize; 2],
        insert: [usize; 2],
        directional: bool,
    },
    [Workspace]
    ProjectTopoProduct {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
    },
    [Workspace]
    CheckTopoTarget {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
        target: Molecule,
        policy: crate::cloning::topo::AcceptancePolicy,
    },
    [Ordinary]
    PrepareVariants {
        bytes: Vec<u8>,
        format: crate::review::variants::session::FileFormat,
    },
    [Ordinary]
    VariantPage {
        source_hash: String,
        start: usize,
        count: usize,
    },
    [Ordinary]
    CheckVariantReference {
        source_hash: String,
        reference: Molecule,
        options: crate::review::variants::reference::Options,
    },
    [Ordinary]
    PreviewVariantAllele {
        source_hash: String,
        reference: Molecule,
        options: crate::review::variants::reference::Options,
    },
    [Ordinary]
    ExportVariants {
        source_hash: String,
        format: crate::review::variants::session::ExportFormat,
        max_output_bytes: usize,
    },
    [Ordinary]
    DisposeVariants {
        source_hash: String,
    },
    [Ordinary]
    PreviewOverlapRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
    },
    [Ordinary]
    PreviewLigationRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::ligation::recipe::Recipe,
        policy: crate::cloning::assembly::recipe::CleavagePolicy,
    },
    [Ordinary]
    InspectAssemblyJunctions {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
        options: crate::cloning::assembly::junctions::Options,
    },
    [Ordinary]
    DesignOverlapPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::overlap::primer_design::Request,
    },
    [Workspace]
    BuildAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Ordinary]
    SelectDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        expected_batch_revision: String,
        choice: crate::cloning::restriction::cut_selection::Choice,
    },
    [Ordinary]
    ExportPlanOligos {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
        options: crate::planning::oligos::Options,
        delimiter: crate::formats::oligos::Delimiter,
    },
    [Ordinary]
    ExportProtocolHtml {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
    },
    [Workspace]
    FinalizeCloningOutputs {
        workspace: crate::documents::workspace::Workspace,
        plan: crate::planning::plan::DesignPlan,
        target: crate::material::lineage::EventBinding,
        inputs: Vec<crate::material::lineage::InputEventBinding>,
        options: crate::material::outputs::Options,
    },
    [Ordinary]
    DesignGoldenGatePrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::primers::Request,
    },
    [Ordinary]
    BuildMutationIntent {
        molecule: Molecule,
        request: crate::cloning::pcr::mutation_intent::Request,
    },
    [Workspace]
    CaptureReadCheck {
        workspace: crate::documents::workspace::Workspace,
        reference: crate::material::lineage::EventBinding,
        reads: Vec<crate::material::lineage::EventBinding>,
        options: crate::review::reads::trace_validation::TraceValidationOptions,
    },
    [Workspace]
    ReplayReadCheck {
        workspace: crate::documents::workspace::Workspace,
        attachment_hash: String,
    },
    [Workspace]
    PreviewReadReview {
        workspace: crate::documents::workspace::Workspace,
        request: crate::review::reads::review::Request,
    },
    [Workspace]
    CommitReadReview {
        workspace: crate::documents::workspace::Workspace,
        request: crate::review::reads::review::Request,
    },
    [Workspace]
    BuildEditedAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        base: crate::cloning::assembly::intent::Request,
        edits: Vec<crate::cloning::assembly::junction_edit::Edit>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Ordinary]
    DesignEditedAssemblyPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::junction_edit::Request,
    },
    [Ordinary]
    DesignSelectiveAssemblyPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::selective_edit::Request,
    },
    [Ordinary]
    DesignGoldenGateJunctionPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::junction_edit::Request,
    },
    [Ordinary]
    InspectPreparedGoldenGatePool {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::prepared::Request,
    },
    [Ordinary]
    SelectPreparedGoldenGateCandidate {
        report: Box<crate::cloning::golden_gate::prepared::Report>,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    [Ordinary]
    InspectGoldenGateReaction {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::reaction::Request,
    },
    [Ordinary]
    SelectGoldenGateReaction {
        report: Box<crate::cloning::golden_gate::reaction::Report>,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    [Ordinary]
    PreparePcrOutputs {
        request: crate::cloning::pcr::outputs::Request,
    },
    [Ordinary]
    PrepareMismatchPcrOutputs {
        request: crate::cloning::pcr::mismatch_outputs::Request,
    },
    [Ordinary]
    CompareSequences {
        reference: Molecule,
        query: Molecule,
        options: crate::alignment::review::Options,
    },
    [Ordinary]
    CopyReferenceFragment {
        request: crate::sequence::reference_transfer::RequestCopy,
    },
    [Ordinary]
    PasteReferenceFragment {
        request: crate::sequence::reference_transfer::RequestPaste,
    },
    [Ordinary]
    TranslateReference {
        request: crate::sequence::translation_reference::Request,
    },
    [Ordinary]
    PrepareTranslatedReference {
        request: crate::sequence::translation_reference::Request,
        name: String,
    },
    [Workspace]
    PredictPinnedGel {
        molecule: Molecule,
        lanes: Vec<crate::output::gel::LaneInput>,
        calibration: crate::output::gel::Calibration,
    },
    [Ordinary]
    ExportPairwiseComparison {
        record: crate::alignment::history::Record,
        reference_name: String,
        query_name: String,
        fresh: bool,
        format: crate::alignment::export::Format,
    },
    [Ordinary]
    SearchPairwiseComparison {
        report: crate::alignment::review::Report,
        pattern: String,
        options: crate::alignment::search::Options,
    },
    [Ordinary]
    PreparePairwiseContext {
        report: crate::alignment::review::Report,
        reference: Molecule,
        query: Molecule,
        translate: bool,
    },
    [Workspace]
    BeginCombinatorialBatch {
        workspace: crate::documents::workspace::Workspace,
        matrix: crate::planning::combinatorial::batch::Request,
    },
    [Ordinary]
    AdvanceCombinatorialBatch {
        context: String,
        index: usize,
    },
    [Workspace]
    CaptureCombinatorialBatch {
        workspace: crate::documents::workspace::Workspace,
        current_context: String,
    },
    [Workspace]
    BeginCombinatorialRelease {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::release::Request,
    },
    [Ordinary]
    AdvanceCombinatorialRelease {
        context: String,
        index: usize,
    },
    [Ordinary]
    InspectCombinatorialRelease {
        context: String,
        index: usize,
    },
    [Workspace]
    FinishCombinatorialRelease {
        workspace: crate::documents::workspace::Workspace,
        current_context: String,
    },
    [Workspace]
    ExportCombinatorialOutputs {
        workspace: crate::documents::workspace::Workspace,
        manifest_hash: String,
        options: crate::planning::combinatorial::export::Options,
    },
    [Ordinary]
    SearchGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_design::Request,
    },
    [Ordinary]
    MaterializeGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_design::Request,
        selection: crate::cloning::golden_gate::fusion_design::Selection,
    },
    [Ordinary]
    ScoreLigationFidelity {
        dataset: crate::cloning::ligation::fidelity::Dataset,
        ends: Vec<String>,
    },
    [Ordinary]
    InspectDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
    },
    [Ordinary]
    ProposeDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
    },
    [Ordinary]
    CheckDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
        selection: crate::cloning::golden_gate::domestication::Selection,
    },
    [Workspace]
    PrepareDomestication {
        input: crate::planning::plan::PlanInput,
        request: crate::cloning::golden_gate::domestication::preparation::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Ordinary]
    ListLigationProfiles,
    [Ordinary]
    ScorePublishedLigation {
        profile: crate::cloning::ligation::profiles::ProfileRef,
        ends: Vec<String>,
        physical_competitors: Vec<String>,
    },
    [Ordinary]
    RankGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_rank::Request,
    },
    [Ordinary]
    ScoreLigationCompetition {
        dataset: crate::cloning::ligation::fidelity::Dataset,
        ends: Vec<String>,
        physical_competitors: Vec<String>,
    },

    [Workspace]
    LoadRunEvidence {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    [Workspace]
    ProcessTopoActions {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::actions::Request,
    },

    [Ordinary]
    SimulateMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
    },
    [Ordinary]
    ProjectMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
        selection: crate::cloning::recombination::Selection,
    },
    [Ordinary]
    CheckMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
        selection: crate::cloning::recombination::Selection,
        target: Molecule,
    },
    [Workspace]
    InspectCombinatorialMultiSite {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    [Ordinary]
    PreviewTailingRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::ligation::tailing_recipe::Recipe,
    },
    [Ordinary]
    InspectPcrDigest {
        molecule: Molecule,
        request: crate::cloning::pcr::digest::Request,
    },
    [Workspace]
    InspectRunMaterial {
        workspace: crate::documents::workspace::Workspace,
        event: crate::material::lineage::EventBinding,
        selection: Option<crate::material::run::Selection>,
    },
    [Workspace]
    InspectMaterialPcrDigest {
        molecule: Molecule,
        origin: crate::material::run::MaterialOrigin,
        request: crate::cloning::pcr::digest::Request,
        workspace: crate::documents::workspace::Workspace,
    },
    [Ordinary]
    InspectRunCatalogRestriction {
        source_role: String,
        molecule: Molecule,
        origin: crate::material::capsule::Capsule,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    [Workspace]
    BuildSubstitutedAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::substitution_intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Workspace]
    InspectMismatchPcrDigest {
        molecule: Molecule,
        origin: Option<crate::material::run::MaterialOrigin>,
        request: crate::cloning::pcr::mismatch_digest::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Workspace]
    BuildContributionEditIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::edit_intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Workspace]
    DesignOverlapExtensionPrimers {
        source: Molecule,
        request: crate::cloning::overlap::extension::primers::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Workspace]
    InspectOverlapExtensionDigest {
        source: Molecule,
        origin: Option<crate::material::run::MaterialOrigin>,
        request: crate::cloning::overlap::extension::digest::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Workspace]
    DesignEditedOverlapPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::edited_primers::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    [Ordinary]
    PreviewHomologyRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
        policy: crate::cloning::overlap::assembly::Options,
    },
    [Workspace]
    PreviewAnnealingRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
        policy: crate::cloning::overlap::annealing::Options,
    },
    [Workspace]
    InspectTopoRun {
        inputs: Vec<crate::cloning::topo::Input>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        template: Option<crate::cloning::topo::run_preparation::BoundTemplate>,
        task: crate::cloning::topo::run_preparation::Task,
    },
    [Workspace]
    InspectMaterialOrigin {
        workspace: crate::documents::workspace::Workspace,
        event: crate::material::lineage::EventBinding,
        selection: Option<crate::material::run::MaterialSelection>,
    },
    [Workspace]
    MaterialPcrDocuments {
        molecule: Molecule,
        origin: crate::material::run::MaterialOrigin,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        template_strand: crate::chemistry::Strand,
    },
    [Workspace]
    PrepareMaterialPcrOutputs {
        origin: crate::material::run::MaterialOrigin,
        request: crate::cloning::pcr::outputs::Request,
    },
    [Workspace]
    ReviewSequenceExport {
        molecule: Molecule,
        format: crate::formats::sequence::export::Format,
    },
    [Workspace]
    PrepareSequenceExport {
        molecule: Molecule,
        format: crate::formats::sequence::export::Format,
        expected_context_revision: String,
        allow_omissions: bool,
    },
    [Ordinary]
    ExportScfTrace {
        molecule: Molecule,
        options: crate::formats::scf::Options,
    },
    [Workspace]
    InstallMaterialDerivation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::material::derivation::Request,
    },
    [Workspace]
    InspectMaterialDigest {
        source_role: String,
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    [Workspace]
    PrepareSavedRunReview {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    [Ordinary]
    RenderMap {
        request: crate::output::map_export::Request,
    },
    [Workspace]
    InspectMaterialMismatchPcr {
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    [Workspace]
    InspectMaterialRepair {
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        method: crate::chemistry::EndRepairMethod,
    },
    [Workspace]
    PreviewProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::layout::Request,
    },
    [Workspace]
    CaptureProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::layout::Request,
    },
    [Workspace]
    ExportProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        layout_hash: String,
        format: crate::output::layout::ExportFormat,
    },
    [Workspace]
    PreviewProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::quantities::Request,
    },
    [Workspace]
    CaptureProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::quantities::Request,
    },
    [Workspace]
    OpenProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        quantity_hash: String,
    },
    [Workspace]
    ExportProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        quantity_hash: String,
        format: crate::output::quantities::ExportFormat,
    },
    [Workspace]
    ListProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
    },
    [Workspace]
    ListTopoGraphs {
        workspace: crate::documents::workspace::Workspace,
    },
    [Workspace]
    CaptureTopoGraph {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::topo::graph_history::CaptureRequest,
    },
    [Workspace]
    InspectTopoGraph {
        workspace: crate::documents::workspace::Workspace,
        selection: crate::cloning::topo::graph_history::Selection,
    },
    [Workspace]
    InspectMaterialOverlapExtension {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        origin: crate::material::derivation::SourceOrigin,
        preparation: crate::cloning::overlap::extension::pcr::Request,
    },
    [Workspace]
    InspectMaterialTerminalProcessing {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        origin: crate::material::derivation::SourceOrigin,
        action: crate::material::derivation::TerminalAction,
    },
    [Workspace]
    InspectMaterialAnnealedOligos {
        workspace: crate::documents::workspace::Workspace,
        top: crate::material::lineage::EventBinding,
        bottom: crate::material::lineage::EventBinding,
        options: crate::chemistry::AnnealOptions,
    },
    [Workspace]
    FindSimilarSequences {
        query: crate::sequence::similarity::Source,
        subjects: Vec<crate::sequence::similarity::Source>,
        options: crate::sequence::similarity::Options,
    },
    [Ordinary]
    PrepareStructure {
        bytes: Vec<u8>,
        format: crate::protein::structure::coordinates::Format,
        selection: Option<crate::protein::structure::coordinates::scene::Selection>,
    },
    [Ordinary]
    AnalyzeRnaChemistry {
        molecule: Molecule,
        declaration: crate::rna_chemistry::Declaration,
    },
    [Ordinary]
    ScreenProteinLiabilities {
        molecule: Molecule,
        options: crate::protein_liabilities::Options,
    },
    [Ordinary]
    AnalyzeAntibody {
        molecule: Molecule,
        options: crate::antibody_numbering::domain_candidates::Options,
        limits: crate::antibody_numbering::domain_candidates::Limits,
        selection: crate::antibody_numbering::domain_tracks::Selection,
    },
    [Ordinary]
    AnalyzeAlignmentAntibody {
        alignment: crate::formats::alignment::AlignmentDocument,
        source: crate::protein::antibody_alignment::Source,
        options: crate::antibody_numbering::domain_candidates::Options,
        limits: crate::antibody_numbering::domain_candidates::Limits,
        selection: crate::antibody_numbering::domain_tracks::Selection,
    },
    [Workspace]
    MaterializeMaterialDigestFragment {
        source: Molecule,
        request: crate::material::derivation::digest_export::Request,
    },
    [Ordinary]
    PrepareTraceDisplay {
        molecule: Molecule,
    },
    [Ordinary]
    RenderGelImage {
        request: crate::output::gel_export::Request,
    },
    [Ordinary]
    PrepareImageEvidence {
        name: String,
        association: crate::documents::image_evidence::Binding,
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::documents::image_evidence::MAX_SOURCE_BYTES }>"
        )]
        original: Vec<u8>,
    },
    [Ordinary]
    ReopenImageEvidence {
        prepared: crate::documents::image_evidence::Prepared,
    },
    [Ordinary]
    AssessRestrictionConditions {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::conditions::ReactionConditions,
    },
    [Ordinary]
    AnalyzeConstructQc {
        molecule: Molecule,
        options: crate::construct_qc::Options,
    },
    [Ordinary]
    InspectAssemblyStandard {
        request: crate::cloning::assembly::standards::Request,
    },
    [Ordinary]
    SearchOligoCollection {
        request: crate::cloning::pcr::collection_binding::Request,
    },
    [Ordinary]
    ListIvtProfiles,
    [Ordinary]
    AssessIvtTemplate {
        molecule: Molecule,
        request: crate::rna_chemistry::ivt::Request,
    },
    [Ordinary]
    AnalyzeBaseEditing {
        molecule: Molecule,
        request: crate::sequence::crispr::base_editing::Request,
    },
    [Ordinary]
    ListVectorClassProfiles,
    [Ordinary]
    AssessVectorClass {
        molecule: Molecule,
        request: crate::construct_qc::vector_class::Request,
    },
    [Ordinary]
    AssessIvtLinearization {
        molecule: Molecule,
        request: crate::cloning::restriction::ivt_linearization::Request,
    },
    [Workspace]
    AssessConstructCausalQc {
        workspace: crate::documents::workspace::Workspace,
        request: crate::construct_qc::causal::Request,
    },
    [Ordinary]
    AssessScreeningStrategy {
        request: crate::cloning::screening::Request,
    },
    [Workspace]
    AssessDesignConsensus {
        workspace: crate::documents::workspace::Workspace,
        request: crate::alignment::design_consensus::Request,
    },
    [Workspace]
    BeginLibraryPrimerProposals {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::primer_proposals::Request,
    },
    [Ordinary]
    AdvanceLibraryPrimerProposals {
        context_revision: String,
        index: usize,
    },
    [Ordinary]
    InspectLibraryPrimerProposal {
        context_revision: String,
        index: usize,
    },
    [Workspace]
    ApplyLibraryPrimerProposals {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::primer_proposals::Request,
        context_revision: String,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::planning::combinatorial::primer_proposals::Decision, 256>"
        )]
        decisions: Vec<crate::planning::combinatorial::primer_proposals::Decision>,
    },
    [Ordinary]
    InspectPhysicalRecombinationGeometry {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::cloning::recombination::reference::Input, 5>"
        )]
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        exchange: crate::cloning::recombination::physical::Exchange,
    },
    [Workspace]
    CompileCombinatorialRecombination {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    [Workspace]
    ProjectAssemblyRoute {
        workspace: crate::documents::workspace::Workspace,
        request: crate::material::route::Request,
    },
    [Ordinary]
    InspectLiveGoldenGate {
        target: Molecule,
        request: crate::cloning::golden_gate::plan_reaction::Request,
    },
    [Ordinary]
    SelectLiveGoldenGate {
        target: Molecule,
        request: crate::cloning::golden_gate::plan_reaction::Request,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    [Workspace]
    InstallTopoGraphComponent {
        workspace: crate::documents::workspace::Workspace,
        graph: crate::cloning::topo::graph_history::Selection,
        selection: crate::cloning::topo::physical::projection::Selection,
        options: crate::cloning::topo::physical::projection::Options,
        name: String,
    },
    [Workspace]
    InspectHierarchicalFusion {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::golden_gate::hierarchical_fusion::Request,
    },
    [Workspace]
    MaterializeHierarchicalFusion {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::golden_gate::hierarchical_fusion::Request,
        selection: crate::cloning::golden_gate::hierarchical_fusion::Selection,
    },
    [Workspace]
    ExportSbolLibraryDesign {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        ids: crate::formats::sbol::Ids,
    },
    [Workspace]
    ExportSbolSelectedLibrary {
        workspace: crate::documents::workspace::Workspace,
        matrix: crate::planning::combinatorial::SelectedMatrix,
        ids: crate::formats::sbol::Ids,
    },
    [Workspace]
    ExportSbolImplementation {
        workspace: crate::documents::workspace::Workspace,
        claim: crate::formats::sbol::PhysicalImplementationClaim,
        ids: crate::formats::sbol::Ids,
    },
    [Ordinary]
    AssessCodonLibrary {
        molecule: Molecule,
        request: crate::sequence::codon_library::Request,
    },
    [Ordinary]
    ExportCodonLibrary {
        molecule: Molecule,
        request: crate::sequence::codon_library::Request,
        format: crate::sequence::codon_library::ExportFormat,
    },
    [Ordinary]
    AssessVariantGuideBatch {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::sequence::crispr::ReferenceInput, 64>"
        )]
        references: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::review::variants::guides::Request,
    },
    [Ordinary]
    ExportVariantGuideBatch {
        report: crate::review::variants::guides::Report,
    },
    [Ordinary]
    AssessPrimeEdit {
        source: Molecule,
        target: Molecule,
        request: crate::sequence::crispr::prime_editing::Request,
    },
    [Ordinary]
    ExportPrimeEdit {
        source: Molecule,
        target: Molecule,
        request: crate::sequence::crispr::prime_editing::Request,
        format: crate::sequence::crispr::design_export::ExportFormat,
    },
    [Ordinary]
    AssessCrisprArray {
        sources: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::sequence::crispr::arrays::Request,
    },
    [Ordinary]
    ExportCrisprArray {
        sources: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::sequence::crispr::arrays::Request,
        format: crate::sequence::crispr::design_export::ExportFormat,
    },
    [Workspace]
    InspectLinkedTranslation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::sequence::translation_reference::linked::Request,
    },
    [Workspace]
    ExportLinkedTranslation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::sequence::translation_reference::linked::Request,
        format: crate::sequence::translation_reference::linked::Format,
    },
    [Workspace]
    ProposeControlConstructs {
        candidate: crate::documents::transfer::Candidate,
        target: Molecule,
        request: crate::planning::controls::Request,
    },
    [Workspace]
    ExportControlConstructs {
        candidate: crate::documents::transfer::Candidate,
        target: Molecule,
        proposal: crate::planning::controls::Request,
        request: crate::planning::controls::export::Request,
    },
    [Workspace]
    CompileProteinDesign {
        workspace: crate::documents::workspace::Workspace,
        request: crate::protein::design::Request,
    },
    [Workspace]
    ExportProteinDesign {
        workspace: crate::documents::workspace::Workspace,
        report: crate::protein::design::Report,
        format: crate::protein::design::ExportFormat,
    },
    [Workspace]
    BeginSequenceMigration {
        workspace: crate::documents::workspace::Workspace,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_,crate::formats::migration::Entry,1000>"
        )]
        entries: Vec<crate::formats::migration::Entry>,
        limits: crate::formats::migration::Limits,
    },
    [Ordinary]
    AdvanceSequenceMigration {
        context_revision: String,
        index: usize,
        profile: crate::formats::migration::Profile,
    },
    [Ordinary]
    InspectSequenceMigration {
        context_revision: String,
        index: usize,
    },
    [Workspace]
    ApplySequenceMigration {
        workspace: crate::documents::workspace::Workspace,
        context_revision: String,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_,crate::formats::migration::Decision,1000>"
        )]
        decisions: Vec<crate::formats::migration::Decision>,
    },
    [Ordinary]
    CloseSequenceMigration {
        context_revision: String,
    },
    [Workspace]
    AnalyzePrimerPool {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::pcr::pool::Request,
    },
    [Workspace]
    InspectSnapGeneSource {
        molecule: Molecule,
    },
    [Ordinary]
    AnalyzeOligoStructures {
        request: crate::cloning::pcr::primers::thermodynamics::structure::BatchRequest,
    },
    [Workspace]
    ImportSequenceFile {
        request: crate::formats::sequence::file_service::ImportRequest,
    },
    [Workspace]
    ExportSequenceFile {
        request: crate::formats::sequence::file_service::ExportRequest,
    },
    [Workspace]
    ResolveWorkflow {
        workflow: crate::planning::workflow::Workflow,
    },

    [Workspace]
    LoadWorkflow {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::planning::workflow::MAX_FILE_BYTES }>"
        )]
        bytes: Vec<u8>,
    },
    [Workspace]
    SaveWorkflow {
        workflow: crate::planning::workflow::Workflow,
    },

    [Workspace]
    OligoFile {
        request: crate::formats::sequence::oligo_service::Request,
    },

    [Workspace]
    ImportPlanningFile {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::formats::sequence::MAX_IMPORT_BYTES }>"
        )]
        bytes: Vec<u8>,
    },
    [Workspace]
    CaptureDigestSetup {
        workspace: Box<crate::documents::workspace::Workspace>,
        recipe: crate::cloning::restriction::setups::Recipe,
        name: String,
        report: crate::material::derivation::digest::DigestPreview,
    },

    [Workspace]
    SbolFile {
        request: crate::formats::sequence::sbol_service::Request,
    },
    [Workspace]
    CaptureDocumentaryOrigins {
        workspace: Box<crate::documents::workspace::Workspace>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::material::run::MaterialSelection, 256>"
        )]
        selections: Vec<crate::material::run::MaterialSelection>,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::cloning::topo::graph_history::Selection, 256>"
        )]
        graphs: Vec<crate::cloning::topo::graph_history::Selection>,
    },
    [Workspace]
    SaveCandidate {
        candidate: crate::documents::transfer::Candidate,
    },
    [Workspace]
    ResolveCombinatorialPool {
        workspace: Box<crate::documents::workspace::Workspace>,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    [Workspace]
    WorkflowEnzymes {
        request: crate::planning::workflow::enzyme_selection::Request,
    },
    [Workspace]
    WorkflowAuthoring {
        request: crate::planning::workflow::authoring::Request,
    },
    [Workspace]
    WorkflowCapture {
        request: crate::material::workflow_outputs::Capture,
    },
    [Workspace]
    WorkflowProducts {
        request: crate::material::workflow_outputs::Request,
    },
    [Workspace]
    WorkflowCatalogDigest {
        request: crate::planning::workflow::authoring_catalog::Request,
    },
    [Workspace]
    ExportWorkflowProtocol {
        workflow: crate::planning::workflow::Workflow,
        format: crate::output::workflow_protocol::Format,
    },
    [Workspace]
    WorkflowMethodStage {
        request: crate::planning::workflow::method_stage::Request,
    },
    [Workspace]
    WorkflowPrimers {
        request: crate::planning::workflow::primer_analysis::Request,
    },
}
}
analysis_schema! {
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum AnalysisResult {
    [Ordinary]
    Search(Vec<Match>),
    [Ordinary]
    Restriction(Vec<CutSite>),
    [Ordinary]
    Error(String),
    [Ordinary]
    Pcr(Vec<crate::sequence::analysis::PcrProduct>),
    [Ordinary]
    Verification(crate::verification::evidence::VerificationReport),
    [Ordinary]
    DuplexDigest(Vec<crate::chemistry::DigestFragment>),
    [Ordinary]
    Translation(crate::sequence::translation::TranslationReport),
    [Ordinary]
    CdsTranslation(crate::sequence::translation::CdsTranslation),
    [Ordinary]
    Orfs(crate::sequence::translation::OrfReport),
    [Ordinary]
    Alignment(crate::alignment::Alignment),
    [Ordinary]
    PcrDocuments(Vec<crate::verification::pcr::PcrDocument>),
    [Ordinary]
    PrimerEvidence(PrimerEvidence),
    [Ordinary]
    PrimerDesign(crate::cloning::pcr::primers::design::DesignReport),
    [Ordinary]
    ProtocolPdf(crate::output::pdf::PdfReport),
    [Ordinary]
    GoldenGate(crate::cloning::golden_gate::GoldenGateReport),
    [Ordinary]
    MismatchPcr(crate::cloning::pcr::mutagenesis::PcrReport),
    [Ordinary]
    InversePcr(crate::cloning::pcr::mutagenesis::InversePcrDesign),
    [Ordinary]
    Gel(crate::output::gel::GelReport),
    [Ordinary]
    DiagnosticDigest(crate::output::gel::DiagnosticReport),
    [Ordinary]
    MismatchPcrPreview(crate::verification::pcr::MutagenesisPreview),
    [Workspace]
    WorkspaceSaved(Vec<u8>),
    [Workspace]
    WorkspaceLoaded(crate::documents::workspace::Workspace),
    [Ordinary]
    TraceValidation(crate::review::reads::trace_validation::TraceValidationReport),
    [Ordinary]
    FeatureLibraryScan(crate::sequence::annotations::library::ScanReport),
    [Workspace]
    AnnotationMergeApplied(crate::sequence::annotations::merge::Applied),
    [Ordinary]
    AnnotationImport(crate::formats::annotations::AnnotationImportReport),
    [Ordinary]
    AnnotationExport(AnnotationExportReport),
    [Ordinary]
    RepairPreview(crate::verification::terminal::RepairPreview),
    [Ordinary]
    AnnealPreview(crate::verification::terminal::AnnealPreview),
    [Ordinary]
    PhysicalPreviewDocument(Molecule),
    [Ordinary]
    ViewTracks(crate::tracks::view::TrackReport),
    [Ordinary]
    DocumentSearch(crate::sequence::search::SearchReport),
    [Ordinary]
    TracksPrepared(String),
    [Ordinary]
    AlignmentDocument(crate::formats::alignment::AlignmentDocument),
    [Ordinary]
    AlignmentExport(crate::formats::alignment::AlignmentExport),
    [Ordinary]
    AlignmentRows(Vec<Molecule>),
    [Ordinary]
    AlignmentSaved(Vec<u8>),
    [Ordinary]
    ProteinProperties(crate::protein::properties::ProteinReport),
    [Ordinary]
    TailPreview(crate::verification::terminal::TailPreview),
    [Ordinary]
    OverlapProfile(crate::cloning::overlap::profiles::ProfileReport),
    [Workspace]
    RunCommit(crate::material::lineage::RunCommit),
    [Workspace]
    RunReplay(crate::material::lineage::ReplayReport),
    [Ordinary]
    CodonDesign(crate::sequence::codon_design::DesignReport),
    [Ordinary]
    CodonCheck(crate::sequence::codon_design::CheckReport),
    [Ordinary]
    DotPlot(crate::alignment::dotplot::DotPlotReport),
    [Ordinary]
    Contigs(crate::review::contigs::ContigReport),
    [Ordinary]
    Methylation(crate::chemistry::methylation::MethylationReport),
    [Ordinary]
    CrisprGuides(crate::sequence::crispr::GuideReport),
    [Ordinary]
    CrisprOffTargets(crate::sequence::crispr::OffTargetReport),
    [Ordinary]
    EditTemplate(crate::sequence::template::EditTemplateReport),
    [Ordinary]
    EditTemplateCheck(crate::sequence::template::EditTemplateCheck),
    [Ordinary]
    GenomeImportStarted(crate::tracks::genome_session::ImportStarted),
    [Ordinary]
    GenomeImportProgress(crate::tracks::genome_session::ImportProgress),
    [Ordinary]
    GenomeFastaFinished(crate::tracks::genome_session::FastaFinished),
    [Ordinary]
    GenomeRegistered(crate::tracks::genome_session::RegisteredGenome),
    [Ordinary]
    GenomeIntervalGuides(crate::tracks::genome_session::IntervalGuides),
    [Ordinary]
    GenomeSearchState(crate::tracks::genome_session::SearchState),
    [Ordinary]
    GenomeSearchPage(crate::tracks::genome_session::SearchPage),
    [Ordinary]
    GenomeDisposed(crate::tracks::genome_session::Disposed),
    [Ordinary]
    GenomeIntervalRead(crate::tracks::genome_session::IntervalRead),
    [Ordinary]
    RestrictionInspection(crate::cloning::restriction::inspection::RestrictionInspection),
    [Ordinary]
    DigestProduct(crate::cloning::restriction::inspection::DigestProduct),
    [Workspace]
    DigestInstalled(crate::cloning::restriction::history::InstalledDigest),
    [Ordinary]
    CatalogRestrictionInspection(
        crate::cloning::restriction::catalog::CatalogRestrictionInspection,
    ),
    [Ordinary]
    CatalogDigestProduct(crate::cloning::restriction::catalog::CatalogDigestProduct),
    [Workspace]
    CatalogDigestInstalled(crate::cloning::restriction::catalog::CatalogDigestInstalled),
    [Ordinary]
    RecombinationInspection(crate::cloning::recombination::RecombinationReport),
    [Ordinary]
    RecombinationTargetCheck(crate::cloning::recombination::TargetAssessment),
    [Ordinary]
    RecombinationProduct(crate::cloning::recombination::CheckedProduct),
    [Ordinary]
    ReadAlignmentsPrepared(crate::review::reads::session::Prepared),
    [Ordinary]
    ReadAlignmentPage(crate::review::reads::session::Page),
    [Ordinary]
    ReadAlignmentChecked(crate::review::reads::session::Checked),
    [Ordinary]
    ReadAlignmentsExported(crate::review::reads::session::Exported),
    [Ordinary]
    ReadAlignmentsDisposed(crate::review::reads::session::Disposed),
    [Ordinary]
    TopoSimulation(crate::cloning::topo::TopoReport),
    [Ordinary]
    TopoOrientations(crate::cloning::topo::OrientationInspection),
    [Ordinary]
    TopoProjection(crate::cloning::topo::Product),
    [Ordinary]
    TopoTarget(crate::cloning::topo::TargetAssessment),
    [Ordinary]
    VariantsPrepared(crate::review::variants::session::Prepared),
    [Ordinary]
    VariantPage(crate::review::variants::session::Page),
    [Ordinary]
    VariantReferenceChecked(crate::review::variants::session::Checked),
    [Ordinary]
    VariantAllelePreview(crate::review::variants::session::Previewed),
    [Ordinary]
    VariantsExported(crate::review::variants::session::Exported),
    [Ordinary]
    VariantsDisposed(crate::review::variants::session::Disposed),
    [Ordinary]
    OverlapRecipePreview(crate::cloning::assembly::recipe::Preview),
    [Ordinary]
    LigationRecipePreview(crate::cloning::ligation::recipe::Preview),
    [Ordinary]
    AssemblyJunctionInspection(crate::cloning::assembly::junctions::Report),
    [Ordinary]
    OverlapPrimersDesigned(crate::cloning::overlap::primer_design::Report),
    [Ordinary]
    AssemblyIntent(crate::cloning::assembly::intent::Report),
    [Ordinary]
    DigestFragmentSelected(crate::cloning::restriction::cut_selection::Report),
    [Ordinary]
    PlanOligosExported(crate::planning::oligos::Exported),
    [Ordinary]
    ProtocolHtml(String),
    [Workspace]
    CloningOutputsFinalized(crate::material::outputs::Commit),
    [Ordinary]
    GoldenGatePrimersDesigned(crate::cloning::golden_gate::primers::Report),
    [Ordinary]
    MutationIntent(crate::cloning::pcr::mutation_intent::Report),
    [Workspace]
    ReadCheckCaptured(crate::review::reads::checks::Commit),
    [Ordinary]
    ReadCheckReplayed(crate::review::reads::checks::Checked),
    [Ordinary]
    ReadReviewPreview(crate::review::reads::review::Preview),
    [Workspace]
    ReadReviewCommitted(crate::review::reads::review::Commit),
    [Ordinary]
    EditedAssemblyIntent(crate::cloning::assembly::junction_edit::Intent),
    [Ordinary]
    EditedAssemblyPrimers(crate::cloning::assembly::junction_edit::Report),
    [Ordinary]
    SelectiveAssemblyPrimers(crate::cloning::assembly::selective_edit::Report),
    [Ordinary]
    GoldenGateJunctionPrimers(crate::cloning::golden_gate::junction_edit::Report),
    [Ordinary]
    PreparedGoldenGatePool(crate::cloning::golden_gate::prepared::Report),
    [Ordinary]
    PreparedGoldenGateCandidate(crate::cloning::golden_gate::prepared::SelectionReport),
    [Ordinary]
    GoldenGateReaction(crate::cloning::golden_gate::reaction::Report),
    [Ordinary]
    GoldenGateReactionCandidate(crate::cloning::golden_gate::prepared::SelectionReport),
    [Ordinary]
    PcrOutputs(crate::cloning::pcr::outputs::Prepared),
    [Ordinary]
    MismatchPcrOutputs(crate::cloning::pcr::mismatch_outputs::Prepared),
    [Ordinary]
    ReviewedComparison(crate::alignment::review::Report),
    [Ordinary]
    ReferenceFragment(crate::sequence::reference_transfer::Fragment),
    [Ordinary]
    ReferencePaste(crate::sequence::reference_transfer::Report),
    [Ordinary]
    TranslatedReference(crate::sequence::translation_reference::Report),
    [Ordinary]
    TranslatedOutputs(crate::sequence::translation_reference::Outputs),
    [Ordinary]
    PinnedGel(crate::output::gel::GelReport),
    [Ordinary]
    ExportedPairwiseComparison(crate::alignment::export::Export),
    [Ordinary]
    SearchedPairwiseComparison(crate::alignment::search::Matches),
    [Ordinary]
    PreparedPairwiseContext(crate::alignment::context::Context),
    [Ordinary]
    CombinatorialBatchStarted(crate::planning::combinatorial::batch::Progress),
    [Ordinary]
    CombinatorialBatchAdvanced(crate::planning::combinatorial::batch::Progress),
    [Workspace]
    CombinatorialBatchCaptured(crate::planning::combinatorial::batch::Commit),
    [Ordinary]
    CombinatorialReleaseStarted(crate::planning::combinatorial::release::Progress),
    [Ordinary]
    CombinatorialReleaseAdvanced(crate::planning::combinatorial::release::Progress),
    [Ordinary]
    CombinatorialReleaseInspected(crate::planning::combinatorial::release::Inspection),
    [Workspace]
    CombinatorialReleaseFinished(crate::planning::combinatorial::release::Commit),
    [Workspace]
    CombinatorialOutputsArchive(crate::planning::combinatorial::export::Archive),
    [Ordinary]
    GoldenGateFusions(crate::cloning::golden_gate::fusion_design::Report),
    [Ordinary]
    GoldenGateFusionMaterialized(crate::cloning::golden_gate::fusion_design::Materialized),
    [Ordinary]
    LigationFidelity(crate::cloning::ligation::fidelity::Report),
    [Ordinary]
    DomesticationInspected(crate::cloning::golden_gate::domestication::Inspection),
    [Ordinary]
    DomesticationProposed(crate::cloning::golden_gate::domestication::Proposal),
    [Ordinary]
    DomesticationChecked {
        report: crate::cloning::golden_gate::domestication::CheckReport,
        target: Molecule,
    },
    [Ordinary]
    DomesticationPrepared(crate::cloning::golden_gate::domestication::preparation::Prepared),
    [Ordinary]
    LigationProfiles(Vec<crate::cloning::ligation::profiles::Summary>),
    [Ordinary]
    PublishedLigationScore(crate::cloning::ligation::profiles::Report),
    [Ordinary]
    RankedGoldenGateFusions(crate::cloning::golden_gate::fusion_rank::Report),
    [Ordinary]
    LigationCompetition(crate::cloning::ligation::fidelity::CompetitionReport),
    [Ordinary]
    HistoricalRunEvidence(crate::material::evidence::Download),
    [Ordinary]
    TopoActionsProduct(crate::cloning::topo::actions::Report),
    [Ordinary]
    MultiSiteRecombination(crate::cloning::recombination::multisite::Batch),
    [Ordinary]
    MultiSiteRecombinationProduct(crate::cloning::recombination::multisite::ProductDocument),
    [Ordinary]
    MultiSiteRecombinationChecked(crate::cloning::recombination::multisite::CheckedProduct),
    [Ordinary]
    CombinatorialMultiSiteInspection(crate::planning::combinatorial::MultiSiteInspection),
    [Ordinary]
    TailingRecipePreview(crate::cloning::ligation::tailing_recipe::Preview),
    [Ordinary]
    PcrDigestInspection(crate::cloning::pcr::digest::Preview),
    [Ordinary]
    RunMaterialInspection(crate::material::run::Inspection),
    [Ordinary]
    MaterialPcrDigestInspection(crate::cloning::pcr::digest::MaterialPreview),
    [Ordinary]
    RunCatalogRestrictionInspection(crate::cloning::restriction::run_digest::Inspection),
    [Ordinary]
    SubstitutedAssemblyIntent(crate::cloning::assembly::substitution_intent::Report),
    [Ordinary]
    MismatchPcrDigestInspection(crate::cloning::pcr::mismatch_digest::Preview),
    [Ordinary]
    ContributionEditIntent(crate::cloning::assembly::edit_intent::Report),
    [Ordinary]
    OverlapExtensionPrimersDesigned(crate::cloning::overlap::extension::primers::Report),
    [Ordinary]
    OverlapExtensionDigestInspection(crate::cloning::overlap::extension::digest::Preview),
    [Ordinary]
    EditedOverlapPrimersDesigned(crate::cloning::assembly::edited_primers::Report),
    [Ordinary]
    TopoRunInspection(crate::cloning::topo::run_preparation::Inspection),
    [Ordinary]
    MaterialOriginInspection(crate::material::run::MaterialInspection),
    [Ordinary]
    MaterialPcrDocuments(Vec<crate::verification::pcr::PcrDocument>),
    [Workspace]
    MaterialPcrOutputsPrepared(crate::cloning::pcr::outputs::Prepared),
    [Workspace]
    SequenceExportAssessment(crate::formats::sequence::export::Assessment),
    [Workspace]
    SequenceExportPrepared(crate::formats::sequence::export::Prepared),
    [Workspace]
    ScfTraceExported(crate::formats::scf::DocumentExport),
    [Workspace]
    MaterialDerivationInstalled(crate::material::derivation::Installed),
    [Workspace]
    MaterialDigestInspection(crate::material::derivation::digest::DigestPreview),
    [Workspace]
    SavedRunReviewPrepared(crate::material::review::PreparedReview),
    [Ordinary]
    MapExported(crate::output::map_export::Rendered),
    [Workspace]
    MaterialMismatchPcrPreview(crate::material::derivation::pcr::MismatchPreview),
    [Workspace]
    MaterialRepairPreview(crate::material::derivation::end_repair::RepairPreview),
    [Ordinary]
    ProtocolLayoutPreview(crate::output::layout::Layout),
    [Workspace]
    ProtocolLayoutCaptured(crate::output::layout::Capture),
    [Workspace]
    ProtocolLayoutExported(crate::output::layout::Exported),
    [Ordinary]
    ProtocolQuantitiesPreview(crate::output::quantities::Preview),
    [Workspace]
    ProtocolQuantitiesCaptured(crate::output::quantities::Capture),
    [Ordinary]
    ProtocolQuantitiesOpened(crate::output::quantities::Opened),
    [Ordinary]
    ProtocolQuantitiesExported(crate::output::quantities::Exported),
    [Workspace]
    ProtocolQuantitiesListed(crate::output::quantities::Listed),
    [Ordinary]
    TopoGraphsListed(crate::cloning::topo::graph_history::Listed),
    [Workspace]
    TopoGraphCaptured(crate::cloning::topo::graph_history::PreparedCapture),
    [Ordinary]
    TopoGraphInspected(crate::cloning::topo::graph_history::Inspection),
    [Workspace]
    MaterialOverlapExtensionPreview(
        crate::material::derivation::overlap_extension::OverlapExtensionPreview,
    ),
    [Workspace]
    MaterialTerminalProcessingPreview(
        crate::material::derivation::terminal::TerminalProcessingPreview,
    ),
    [Workspace]
    MaterialAnnealedOligosPreview(crate::material::derivation::annealing::AnnealedOligosPreview),
    [Ordinary]
    SequenceSimilarity(crate::sequence::similarity::Report),
    [Workspace]
    StructurePrepared(crate::protein::structure::Prepared),
    [Ordinary]
    RnaChemistry(crate::rna_chemistry::Report),
    [Ordinary]
    ProteinLiabilities(crate::protein_liabilities::Report),
    [Ordinary]
    Antibody(crate::antibody_numbering::domain_tracks::Report),
    [Ordinary]
    AlignmentAntibody(crate::protein::antibody_alignment::Report),
    [Workspace]
    MaterialDigestProduct(crate::material::derivation::digest_export::Product),
    [Workspace]
    TraceDisplayPrepared(crate::review::reads::traces::display::PlotData),
    [Ordinary]
    GelImageExported(crate::output::gel_export::Rendered),
    [Ordinary]
    ImageEvidencePrepared(crate::documents::image_evidence::Prepared),
    [Ordinary]
    ImageEvidencePreview(crate::documents::image_evidence::Preview),
    [Ordinary]
    RestrictionConditions(crate::cloning::restriction::conditions::ConditionsReport),
    [Ordinary]
    ConstructQc(crate::construct_qc::Report),
    [Ordinary]
    AssemblyStandard(crate::cloning::assembly::standards::Report),
    [Ordinary]
    OligoCollectionBinding(crate::cloning::pcr::collection_binding::Report),
    [Ordinary]
    IvtProfiles(
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::rna_chemistry::ivt::Profile, 8>"
        )]
        Vec<crate::rna_chemistry::ivt::Profile>,
    ),
    [Ordinary]
    IvtTemplate(crate::rna_chemistry::ivt::Report),
    [Ordinary]
    BaseEditing(crate::sequence::crispr::base_editing::Report),
    [Ordinary]
    VectorClassProfiles(
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::construct_qc::vector_class::Profile, 16>"
        )]
        Vec<crate::construct_qc::vector_class::Profile>,
    ),
    [Ordinary]
    VectorClass(crate::construct_qc::vector_class::Report),
    [Ordinary]
    IvtLinearization(crate::cloning::restriction::ivt_linearization::Report),
    [Ordinary]
    ConstructCausalQc(crate::construct_qc::causal::Report),
    [Ordinary]
    ScreeningStrategy(crate::cloning::screening::Report),
    [Workspace]
    DesignConsensus(crate::alignment::design_consensus::Report),
    [Workspace]
    AnnotationMergePreview(crate::sequence::annotations::merge::Preview),
    [Ordinary]
    LibraryPrimerProposalProgress(crate::planning::combinatorial::primer_proposals::Progress),
    [Workspace]
    LibraryPrimerProposalInspection(crate::planning::combinatorial::primer_proposals::Inspection),
    [Workspace]
    LibraryPrimerProposalsApplied(crate::planning::combinatorial::primer_proposals::Applied),
    [Workspace]
    PhysicalRecombinationGeometry(crate::cloning::recombination::physical::ReferenceReport),
    [Workspace]
    CombinatorialRecombinationCompiled(crate::planning::plan::DesignPlan),
    [Ordinary]
    AssemblyRoute(crate::material::route::Report),
    [Ordinary]
    LiveGoldenGate(crate::cloning::golden_gate::plan_reaction::Report),
    [Ordinary]
    LiveGoldenGateSelected(crate::cloning::golden_gate::plan_reaction::Selected),
    [Ordinary]
    HierarchicalFusion(crate::cloning::golden_gate::hierarchical_fusion::Report),
    [Ordinary]
    HierarchicalFusionMaterialized(crate::cloning::golden_gate::hierarchical_fusion::Materialized),
    [Ordinary]
    SbolNativeExport(crate::formats::sbol::NativeExport),
    [Ordinary]
    CodonLibrary(crate::sequence::codon_library::Report),
    [Ordinary]
    CodonLibraryExport(crate::sequence::codon_library::Exported),
    [Ordinary]
    VariantGuideBatch(crate::review::variants::guides::Report),
    [Ordinary]
    VariantGuideBatchExport(crate::review::variants::guides::Exported),
    [Ordinary]
    PrimeEdit(crate::sequence::crispr::prime_editing::Report),
    [Ordinary]
    PrimeEditExport(crate::sequence::crispr::design_export::Exported),
    [Ordinary]
    CrisprArray(crate::sequence::crispr::arrays::Report),
    [Ordinary]
    CrisprArrayExport(crate::sequence::crispr::design_export::Exported),
    [Ordinary]
    LinkedTranslation(crate::sequence::translation_reference::linked::Report),
    [Ordinary]
    LinkedTranslationExport(crate::sequence::translation_reference::linked::Exported),
    [Ordinary]
    ControlConstructs(crate::planning::controls::Report),
    [Ordinary]
    ControlConstructsExport(crate::planning::controls::export::Exported),
    [Ordinary]
    ProteinDesign(crate::protein::design::Report),
    [Ordinary]
    ProteinDesignExport(crate::protein::design::Exported),
    [Ordinary]
    SequenceMigrationProgress(crate::formats::migration::Progress),
    [Ordinary]
    SequenceMigrationInspection(crate::formats::migration::Inspection),
    [Workspace]
    SequenceMigrationApplied(crate::formats::migration::Applied),
    [Ordinary]
    SequenceMigrationClosed {
        context_revision: String,
    },
    [Ordinary]
    PrimerPoolAnalysis(crate::cloning::pcr::pool::Report),
    [Ordinary]
    SnapGeneSourceEvidence(crate::formats::snapgene::inspection::Inspection),
    [Ordinary]
    OligoStructureAnalysis(crate::cloning::pcr::primers::thermodynamics::structure::BatchReport),
    [Workspace]
    SequenceFileImported(crate::formats::sequence::file_service::Imported),
    [Workspace]
    SequenceFileExported(crate::formats::sequence::file_service::Artifact),
    [Workspace]
    WorkflowResolved(crate::planning::workflow::ResolvedWorkflow),

    [Workspace]
    WorkflowLoaded(crate::planning::workflow::Workflow),

    [Workspace]
    OligoFile(crate::formats::sequence::oligo_service::Receipt),

    [Workspace]
    PlanningFileImported(crate::formats::sequence::file_service::PlanningImported),
    [Workspace]
    DigestSetupCaptured(crate::cloning::restriction::setups::CapturedSetup),

    [Workspace]
    SbolFile(crate::formats::sequence::sbol_service::Receipt),
    [Workspace]
    DocumentaryOrigins(crate::material::capsule::DocumentaryOrigins),
    [Workspace]
    CombinatorialPoolResolved(crate::planning::combinatorial::pool_resolution::PoolResolution),
    [Workspace]
    WorkflowEnzymes(crate::planning::workflow::enzyme_selection::Report),
    [Workspace]
    WorkflowAuthoring(crate::planning::workflow::authoring::Report),
    [Workspace]
    WorkflowCaptured(crate::material::workflow_outputs::Captured),
    [Workspace]
    WorkflowProducts(crate::material::workflow_outputs::Commit),
    [Workspace]
    WorkflowCatalogDigest(crate::planning::workflow::authoring_catalog::Report),
    [Workspace]
    WorkflowMethodStage(crate::planning::workflow::method_stage::Report),
    [Workspace]
    WorkflowPrimers(crate::planning::workflow::primer_analysis::Report),
}
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnnotationExportReport {
    pub text: String,
    pub warnings: Vec<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerEvidence {
    pub analysis: crate::cloning::pcr::primers::PrimerAnalysis,
    pub bindings: crate::cloning::pcr::primers::BindingReport,
}

#[cfg(test)]
mod resource_profile_tests {
    use super::*;
    use crate::{documents::workspace::Workspace, material::lineage::EventBinding};

    analysis_schema! {
        #[derive(Debug, Serialize, Deserialize)]
        pub enum AnnotatedSchema {
            /// Documentation before the resource declaration remains attached.
            [Ordinary]
            #[serde(rename = "renamed")]
            Before { value: u8 },
            [Workspace]
            /// Documentation after the resource declaration remains attached.
            After(u8),
        }
    }
    #[test]
    fn variant_attributes_preserve_serde_semantics_and_resource_order() {
        let first = AnnotatedSchema::Before { value: 7 };
        assert_eq!(
            serde_json::to_string(&first).unwrap(),
            r#"{"renamed":{"value":7}}"#
        );
        assert_eq!(postcard::to_allocvec(&first).unwrap(), [0, 7]);
        assert_eq!(first.resource_profile(), ResourceProfile::Ordinary);
        assert_eq!(
            AnnotatedSchema::resource_profile_for_selector(0),
            Some(ResourceProfile::Ordinary)
        );
        let second = AnnotatedSchema::After(9);
        assert_eq!(postcard::to_allocvec(&second).unwrap(), [1, 9]);
        assert_eq!(second.resource_profile(), ResourceProfile::Workspace);
        assert_eq!(
            AnnotatedSchema::resource_profile_for_selector(1),
            Some(ResourceProfile::Workspace)
        );
    }

    #[test]
    fn consensus_workspace_has_identical_outbound_and_predecode_resource_admission() {
        let source = Molecule::dna("reference", "ACGT", collagene_model::Topology::Linear).unwrap();
        let workspace = Workspace::from_documents("references", vec![source], 0).unwrap();
        let binding = EventBinding {
            document_id: "document".into(),
            event_id: "event".into(),
            revision: "a".repeat(64),
        };
        let job = AnalysisJob::AssessDesignConsensus {
            workspace,
            request: crate::alignment::design_consensus::Request {
                schema_version: 1,
                design: binding.clone(),
                consensus: binding,
                comparison: Default::default(),
                consensus_axis: crate::alignment::design_consensus::ConsensusAxis::StoredTopology,
                cds: vec![],
                limits: Default::default(),
            },
        };
        assert_eq!(job.resource_profile(), ResourceProfile::Workspace);
        let frame = super::super::request::Request {
            id: 1,
            revision: "a".repeat(64),
            job,
        }
        .encode()
        .unwrap();
        let ((_, _, selector), _) =
            postcard::take_from_bytes::<(u32, &str, u32)>(&frame[super::super::envelope::HEADER..])
                .unwrap();
        assert_eq!(
            AnalysisJob::resource_profile_for_selector(selector),
            Some(ResourceProfile::Workspace)
        );
        // Admission uses only the actual serialized prefix and declared length;
        // it must agree without constructing a 32+ MiB fixture in memory.
        let length = crate::formats::sequence::MAX_IMPORT_BYTES + 1;
        let mut prefix = frame[..frame.len().min(256)].to_vec();
        prefix[6..10].copy_from_slice(&(length as u32).to_le_bytes());
        assert_eq!(
            super::super::envelope::worker_limit(
                b"CGQ\0",
                &prefix,
                length + super::super::envelope::HEADER,
                AnalysisJob::resource_profile_for_selector
            )
            .unwrap(),
            ResourceProfile::Workspace.maximum()
        );
    }
}

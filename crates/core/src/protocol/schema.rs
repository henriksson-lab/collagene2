//! Current worker request/result schema. Variant ordering is part of the wire format.
use crate::sequence::analysis::{CutSite, Enzyme, Match};
use collagene_model::{Alphabet, Molecule};
use serde::{Deserialize, Serialize};
pub const WORKER_SCHEMA_VERSION: u16 = 169;
pub const CANDIDATE_SCHEMA_VERSION: u16 = 47;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum AnalysisJob {
    Search {
        molecule: Molecule,
        query: String,
    },
    Restriction {
        molecule: Molecule,
        enzyme: Enzyme,
    },
    Pcr {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
    },
    Verify {
        target: Molecule,
        plan: crate::planning::plan::DesignPlan,
    },
    DuplexDigest {
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
    },
    Translate {
        molecule: Molecule,
        options: crate::sequence::translation::TranslationOptions,
    },
    TranslateCds {
        molecule: Molecule,
        feature_index: usize,
    },
    FindOrfs {
        molecule: Molecule,
        options: crate::sequence::translation::OrfOptions,
    },
    Align {
        molecule: Molecule,
        query: Molecule,
        options: crate::alignment::AlignmentOptions,
    },
    PcrDocuments {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        template_strand: crate::chemistry::Strand,
    },
    AnalyzePrimer {
        molecule: Molecule,
        primer: crate::sequence::analysis::Primer,
        conditions: crate::cloning::pcr::primers::ThermoConditions,
        binding_options: crate::cloning::pcr::primers::BindingOptions,
    },
    DesignPrimers {
        molecule: Molecule,
        options: crate::cloning::pcr::primers::design::DesignOptions,
    },
    ExportProtocolPdf {
        target: Molecule,
        plan: crate::planning::plan::DesignPlan,
    },
    GoldenGate {
        molecule: Molecule,
        templates: Vec<Molecule>,
        options: crate::cloning::golden_gate::GoldenGateOptions,
    },
    MismatchPcr {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    InversePcr {
        molecule: Molecule,
        target: Molecule,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        origin: Option<crate::material::run::MaterialOrigin>,
        options: crate::cloning::pcr::mutagenesis::InversePcrOptions,
    },
    PredictGel {
        molecule: Molecule,
        lanes: Vec<crate::output::gel::LaneInput>,
        calibration: crate::output::gel::Calibration,
    },
    DiagnosticDigests {
        molecule: Molecule,
        candidates: Vec<Molecule>,
        options: crate::output::gel::DiagnosticOptions,
    },
    MismatchPcrPreview {
        molecule: Molecule,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    SaveWorkspace {
        workspace: crate::documents::workspace::Workspace,
    },
    LoadWorkspace {
        bytes: Vec<u8>,
    },
    ValidateTraces {
        molecule: Molecule,
        reads: Vec<Molecule>,
        options: crate::review::reads::trace_validation::TraceValidationOptions,
    },
    ScanFeatureLibrary {
        molecule: Molecule,
        library: crate::sequence::annotations::library::FeatureLibrary,
        options: crate::sequence::annotations::library::ScanOptions,
    },
    PreviewAnnotationMerge {
        molecule: Molecule,
        request: crate::sequence::annotations::merge::Request,
    },
    ImportAnnotations {
        molecule: Molecule,
        text: String,
        format: crate::formats::annotations::AnnotationFormat,
        seqid: String,
    },
    ApplyAnnotationMerge {
        molecule: Molecule,
        request: crate::sequence::annotations::merge::Request,
    },
    ExportAnnotations {
        molecule: Molecule,
        format: crate::formats::annotations::AnnotationFormat,
        seqid: String,
    },
    RepairPreview {
        molecule: Molecule,
        enzymes: Vec<String>,
        fragment_index: usize,
        method: crate::chemistry::EndRepairMethod,
    },
    AnnealPreview {
        molecule: Molecule,
        bottom: Molecule,
        options: crate::chemistry::AnnealOptions,
    },
    AnnealedDocument {
        molecule: Molecule,
        bottom: Molecule,
        preview: crate::verification::terminal::AnnealPreview,
        candidate_index: usize,
    },
    ViewTracks {
        molecule: Molecule,
        window: crate::tracks::view::TrackWindow,
        options: crate::tracks::view::TrackOptions,
    },
    SearchDocument {
        molecule: Molecule,
        options: crate::sequence::search::SearchOptions,
    },
    PrepareTracks {
        molecule: Molecule,
    },
    CachedViewTracks {
        window: crate::tracks::view::TrackWindow,
        options: crate::tracks::view::TrackOptions,
    },
    ImportAlignment {
        bytes: Vec<u8>,
        format: crate::formats::alignment::AlignmentFormat,
        alphabet: Alphabet,
        name: String,
    },
    ExportAlignment {
        document: crate::formats::alignment::AlignmentDocument,
        format: crate::formats::alignment::AlignmentFormat,
    },
    ExtractAlignmentRows {
        document: crate::formats::alignment::AlignmentDocument,
        row_ids: Vec<String>,
    },
    SaveAlignment {
        document: crate::formats::alignment::AlignmentDocument,
    },
    LoadAlignment {
        bytes: Vec<u8>,
    },
    ProteinProperties {
        molecule: Molecule,
        options: crate::protein::properties::ProteinOptions,
    },
    TailPreview {
        molecule: Molecule,
        recipe: crate::verification::terminal::TailSubstrate,
        base: crate::cloning::ligation::tailing::TailingBase,
    },
    CheckOverlapProfile {
        molecules: Vec<Molecule>,
        reverse: Vec<bool>,
        overlaps: Vec<usize>,
        circular: bool,
        options: crate::cloning::overlap::profiles::ProfileOptions,
    },
    RecordCloningRun {
        workspace: crate::documents::workspace::Workspace,
        plan: crate::planning::plan::DesignPlan,
        target_binding: crate::material::lineage::EventBinding,
        input_bindings: Vec<crate::material::lineage::InputEventBinding>,
        allow_incomplete: bool,
    },
    ReplayCloningRun {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    DesignCodons {
        molecule: Molecule,
        options: crate::sequence::codon_design::DesignOptions,
    },
    CheckCodonDesign {
        source: Molecule,
        candidate: Molecule,
        options: crate::sequence::codon_design::DesignOptions,
    },
    DotPlot {
        molecule: Molecule,
        query: Molecule,
        options: crate::alignment::dotplot::DotPlotOptions,
    },
    AssembleContigs {
        reads: Vec<crate::review::contigs::ReadInput>,
        options: crate::review::contigs::ContigOptions,
    },
    AssessMethylation {
        molecule: Molecule,
        options: crate::chemistry::methylation::MethylationOptions,
    },
    DesignCrisprGuides {
        molecule: Molecule,
        options: crate::sequence::crispr::GuideOptions,
    },
    SearchCrisprOffTargets {
        query: crate::sequence::crispr::GuideQuery,
        references: Vec<crate::sequence::crispr::ReferenceInput>,
        options: crate::sequence::crispr::OffTargetOptions,
    },
    DesignEditTemplate {
        source: Molecule,
        target: Molecule,
        options: crate::sequence::template::EditTemplateOptions,
        guide: Option<crate::sequence::template::GuideBinding>,
    },
    CheckEditTemplate {
        source: Molecule,
        target: Molecule,
        options: crate::sequence::template::EditTemplateOptions,
        guide: Option<crate::sequence::template::GuideBinding>,
        donor: String,
    },
    BeginGenomeFasta {
        build: crate::tracks::genome::BuildInfo,
        options: crate::tracks::genome::IngestOptions,
        expected_source_bytes: u64,
    },
    PushGenomeFasta {
        import_id: String,
        offset: u64,
        bytes: Vec<u8>,
    },
    FinishGenomeFasta {
        import_id: String,
    },
    BeginGenomeNative {
        header: Vec<u8>,
        tail: Vec<u8>,
        file_length: u64,
        manifest: Vec<u8>,
    },
    PushGenomeNativeBlock {
        import_id: String,
        block: crate::tracks::genome::EncodedBlock,
    },
    FinishGenomeNative {
        import_id: String,
    },
    AbortGenomeImport {
        import_id: String,
    },
    RegisterGenome {
        manifest: crate::tracks::genome::GenomeManifest,
    },
    GenomeIntervalGuides {
        genome: crate::tracks::genome_session::GenomeRef,
        options: crate::tracks::crispr::GenomeGuideOptions,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    StartGenomeSearch {
        genome: crate::tracks::genome_session::GenomeRef,
        query: crate::sequence::crispr::GuideQuery,
        options: crate::tracks::crispr::GenomeSearchOptions,
    },
    AdvanceGenomeSearch {
        job_id: String,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    PageGenomeSearch {
        job_id: String,
        offset: usize,
        limit: usize,
    },
    CancelGenomeJob {
        id: String,
    },
    ReadGenomeInterval {
        genome: crate::tracks::genome_session::GenomeRef,
        options: crate::tracks::crispr::GenomeIntervalReadOptions,
        blocks: Vec<crate::tracks::genome::EncodedBlock>,
    },
    InspectRestriction {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    MaterializeDigestFragment {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    InstallDigestFragment {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    InspectCatalogRestriction {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    MaterializeCatalogDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    InstallCatalogDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        fragment_index: usize,
    },
    InspectRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
    },
    CheckRecombinationTarget {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
        target: Molecule,
        policy: crate::cloning::recombination::reference::TargetPolicy,
    },
    SelectRecombinationComponent {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::Request,
        selection: crate::cloning::recombination::Selection,
        target: Molecule,
        policy: crate::cloning::recombination::reference::TargetPolicy,
    },
    /// Recognition scan only; appended to preserve every older wire index.
    ScanRestriction {
        source_role: String,
        molecule: Molecule,
        enzymes: Vec<Enzyme>,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    PrepareReadAlignments {
        bytes: Vec<u8>,
        format: crate::review::reads::session::FileFormat,
    },
    ReadAlignmentPage {
        source_hash: String,
        start: usize,
        count: usize,
    },
    CheckReadAlignment {
        source_hash: String,
        index: usize,
        reference: Molecule,
        options: crate::review::reads::reference::Options,
    },
    ExportReadAlignments {
        source_hash: String,
        format: crate::review::reads::session::FileFormat,
        max_output_bytes: usize,
    },
    DisposeReadAlignments {
        source_hash: String,
    },
    SimulateTopo {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
    },
    InspectTopoOrientations {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        vector: [usize; 2],
        insert: [usize; 2],
        directional: bool,
    },
    ProjectTopoProduct {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
    },
    CheckTopoTarget {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::Request,
        selection: crate::cloning::topo::Selection,
        target: Molecule,
        policy: crate::cloning::topo::AcceptancePolicy,
    },
    PrepareVariants {
        bytes: Vec<u8>,
        format: crate::review::variants::session::FileFormat,
    },
    VariantPage {
        source_hash: String,
        start: usize,
        count: usize,
    },
    CheckVariantReference {
        source_hash: String,
        reference: Molecule,
        options: crate::review::variants::reference::Options,
    },
    PreviewVariantAllele {
        source_hash: String,
        reference: Molecule,
        options: crate::review::variants::reference::Options,
    },
    ExportVariants {
        source_hash: String,
        format: crate::review::variants::session::ExportFormat,
        max_output_bytes: usize,
    },
    DisposeVariants {
        source_hash: String,
    },
    PreviewOverlapRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
    },
    PreviewLigationRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::ligation::recipe::Recipe,
        policy: crate::cloning::assembly::recipe::CleavagePolicy,
    },
    InspectAssemblyJunctions {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
        options: crate::cloning::assembly::junctions::Options,
    },
    DesignOverlapPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::overlap::primer_design::Request,
    },
    BuildAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    SelectDigestFragment {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        source_role: String,
        molecule: Molecule,
        options: crate::cloning::restriction::inspection::InspectionOptions,
        expected_batch_revision: String,
        choice: crate::cloning::restriction::cut_selection::Choice,
    },
    ExportPlanOligos {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
        options: crate::planning::oligos::Options,
        delimiter: crate::formats::oligos::Delimiter,
    },
    ExportProtocolHtml {
        plan: crate::planning::plan::DesignPlan,
        target: Molecule,
    },
    FinalizeCloningOutputs {
        workspace: crate::documents::workspace::Workspace,
        plan: crate::planning::plan::DesignPlan,
        target: crate::material::lineage::EventBinding,
        inputs: Vec<crate::material::lineage::InputEventBinding>,
        options: crate::material::outputs::Options,
    },
    DesignGoldenGatePrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::primers::Request,
    },
    BuildMutationIntent {
        molecule: Molecule,
        request: crate::cloning::pcr::mutation_intent::Request,
    },
    CaptureReadCheck {
        workspace: crate::documents::workspace::Workspace,
        reference: crate::material::lineage::EventBinding,
        reads: Vec<crate::material::lineage::EventBinding>,
        options: crate::review::reads::trace_validation::TraceValidationOptions,
    },
    ReplayReadCheck {
        workspace: crate::documents::workspace::Workspace,
        attachment_hash: String,
    },
    PreviewReadReview {
        workspace: crate::documents::workspace::Workspace,
        request: crate::review::reads::review::Request,
    },
    CommitReadReview {
        workspace: crate::documents::workspace::Workspace,
        request: crate::review::reads::review::Request,
    },
    BuildEditedAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        base: crate::cloning::assembly::intent::Request,
        edits: Vec<crate::cloning::assembly::junction_edit::Edit>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    DesignEditedAssemblyPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::junction_edit::Request,
    },
    DesignSelectiveAssemblyPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::selective_edit::Request,
    },
    DesignGoldenGateJunctionPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::junction_edit::Request,
    },
    InspectPreparedGoldenGatePool {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::prepared::Request,
    },
    SelectPreparedGoldenGateCandidate {
        report: Box<crate::cloning::golden_gate::prepared::Report>,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    InspectGoldenGateReaction {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        request: crate::cloning::golden_gate::reaction::Request,
    },
    SelectGoldenGateReaction {
        report: Box<crate::cloning::golden_gate::reaction::Report>,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    PreparePcrOutputs {
        request: crate::cloning::pcr::outputs::Request,
    },
    PrepareMismatchPcrOutputs {
        request: crate::cloning::pcr::mismatch_outputs::Request,
    },
    CompareSequences {
        reference: Molecule,
        query: Molecule,
        options: crate::alignment::review::Options,
    },
    CopyReferenceFragment {
        request: crate::sequence::reference_transfer::RequestCopy,
    },
    PasteReferenceFragment {
        request: crate::sequence::reference_transfer::RequestPaste,
    },
    TranslateReference {
        request: crate::sequence::translation_reference::Request,
    },
    PrepareTranslatedReference {
        request: crate::sequence::translation_reference::Request,
        name: String,
    },
    PredictPinnedGel {
        molecule: Molecule,
        lanes: Vec<crate::output::gel::LaneInput>,
        calibration: crate::output::gel::Calibration,
    },
    ExportPairwiseComparison {
        record: crate::alignment::history::Record,
        reference_name: String,
        query_name: String,
        fresh: bool,
        format: crate::alignment::export::Format,
    },
    SearchPairwiseComparison {
        report: crate::alignment::review::Report,
        pattern: String,
        options: crate::alignment::search::Options,
    },
    PreparePairwiseContext {
        report: crate::alignment::review::Report,
        reference: Molecule,
        query: Molecule,
        translate: bool,
    },
    BeginCombinatorialBatch {
        workspace: crate::documents::workspace::Workspace,
        matrix: crate::planning::combinatorial::batch::Request,
    },
    AdvanceCombinatorialBatch {
        context: String,
        index: usize,
    },
    CaptureCombinatorialBatch {
        workspace: crate::documents::workspace::Workspace,
        current_context: String,
    },
    BeginCombinatorialRelease {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::release::Request,
    },
    AdvanceCombinatorialRelease {
        context: String,
        index: usize,
    },
    InspectCombinatorialRelease {
        context: String,
        index: usize,
    },
    FinishCombinatorialRelease {
        workspace: crate::documents::workspace::Workspace,
        current_context: String,
    },
    ExportCombinatorialOutputs {
        workspace: crate::documents::workspace::Workspace,
        manifest_hash: String,
        options: crate::planning::combinatorial::export::Options,
    },
    SearchGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_design::Request,
    },
    MaterializeGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_design::Request,
        selection: crate::cloning::golden_gate::fusion_design::Selection,
    },
    ScoreLigationFidelity {
        dataset: crate::cloning::ligation::fidelity::Dataset,
        ends: Vec<String>,
    },
    InspectDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
    },
    ProposeDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
    },
    CheckDomestication {
        source: Molecule,
        request: crate::cloning::golden_gate::domestication::Request,
        selection: crate::cloning::golden_gate::domestication::Selection,
    },
    PrepareDomestication {
        input: crate::planning::plan::PlanInput,
        request: crate::cloning::golden_gate::domestication::preparation::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    ListLigationProfiles,
    ScorePublishedLigation {
        profile: crate::cloning::ligation::profiles::ProfileRef,
        ends: Vec<String>,
        physical_competitors: Vec<String>,
    },
    RankGoldenGateFusions {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::golden_gate::fusion_rank::Request,
    },
    ScoreLigationCompetition {
        dataset: crate::cloning::ligation::fidelity::Dataset,
        ends: Vec<String>,
        physical_competitors: Vec<String>,
    },

    LoadRunEvidence {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    ProcessTopoActions {
        inputs: Vec<crate::cloning::topo::Input>,
        request: crate::cloning::topo::actions::Request,
    },

    SimulateMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
    },
    ProjectMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
        selection: crate::cloning::recombination::Selection,
    },
    CheckMultiSiteRecombination {
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        request: crate::cloning::recombination::multisite::Request,
        selection: crate::cloning::recombination::Selection,
        target: Molecule,
    },
    InspectCombinatorialMultiSite {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    PreviewTailingRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::ligation::tailing_recipe::Recipe,
    },
    InspectPcrDigest {
        molecule: Molecule,
        request: crate::cloning::pcr::digest::Request,
    },
    InspectRunMaterial {
        workspace: crate::documents::workspace::Workspace,
        event: crate::material::lineage::EventBinding,
        selection: Option<crate::material::run::Selection>,
    },
    InspectMaterialPcrDigest {
        molecule: Molecule,
        origin: crate::material::run::MaterialOrigin,
        request: crate::cloning::pcr::digest::Request,
        workspace: crate::documents::workspace::Workspace,
    },
    InspectRunCatalogRestriction {
        source_role: String,
        molecule: Molecule,
        origin: crate::material::capsule::Capsule,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    BuildSubstitutedAssemblyIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::substitution_intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    InspectMismatchPcrDigest {
        molecule: Molecule,
        origin: Option<crate::material::run::MaterialOrigin>,
        request: crate::cloning::pcr::mismatch_digest::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    BuildContributionEditIntent {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::edit_intent::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    DesignOverlapExtensionPrimers {
        source: Molecule,
        request: crate::cloning::overlap::extension::primers::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    InspectOverlapExtensionDigest {
        source: Molecule,
        origin: Option<crate::material::run::MaterialOrigin>,
        request: crate::cloning::overlap::extension::digest::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    DesignEditedOverlapPrimers {
        inputs: Vec<crate::planning::plan::PlanInput>,
        request: crate::cloning::assembly::edited_primers::Request,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        workspace: Option<crate::documents::workspace::Workspace>,
    },
    PreviewHomologyRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
        policy: crate::cloning::overlap::assembly::Options,
    },
    PreviewAnnealingRecipe {
        inputs: Vec<crate::planning::plan::PlanInput>,
        target: Molecule,
        recipe: crate::cloning::assembly::recipe::Recipe,
        policy: crate::cloning::overlap::annealing::Options,
    },
    InspectTopoRun {
        inputs: Vec<crate::cloning::topo::Input>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        template: Option<crate::cloning::topo::run_preparation::BoundTemplate>,
        task: crate::cloning::topo::run_preparation::Task,
    },
    InspectMaterialOrigin {
        workspace: crate::documents::workspace::Workspace,
        event: crate::material::lineage::EventBinding,
        selection: Option<crate::material::run::MaterialSelection>,
    },
    MaterialPcrDocuments {
        molecule: Molecule,
        origin: crate::material::run::MaterialOrigin,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        template_strand: crate::chemistry::Strand,
    },
    PrepareMaterialPcrOutputs {
        origin: crate::material::run::MaterialOrigin,
        request: crate::cloning::pcr::outputs::Request,
    },
    ReviewSequenceExport {
        molecule: Molecule,
        format: crate::formats::sequence::export::Format,
    },
    PrepareSequenceExport {
        molecule: Molecule,
        format: crate::formats::sequence::export::Format,
        expected_context_revision: String,
        allow_omissions: bool,
    },
    ExportScfTrace {
        molecule: Molecule,
        options: crate::formats::scf::Options,
    },
    InstallMaterialDerivation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::material::derivation::Request,
    },
    InspectMaterialDigest {
        source_role: String,
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::inspection::InspectionOptions,
    },
    PrepareSavedRunReview {
        workspace: crate::documents::workspace::Workspace,
        run_id: String,
    },
    RenderMap {
        request: crate::output::map_export::Request,
    },
    InspectMaterialMismatchPcr {
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        forward: crate::sequence::analysis::Primer,
        reverse: crate::sequence::analysis::Primer,
        options: crate::cloning::pcr::mutagenesis::PcrOptions,
    },
    InspectMaterialRepair {
        source: Molecule,
        origin: crate::material::derivation::SourceOrigin,
        method: crate::chemistry::EndRepairMethod,
    },
    PreviewProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::layout::Request,
    },
    CaptureProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::layout::Request,
    },
    ExportProtocolLayout {
        workspace: crate::documents::workspace::Workspace,
        layout_hash: String,
        format: crate::output::layout::ExportFormat,
    },
    PreviewProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::quantities::Request,
    },
    CaptureProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        request: crate::output::quantities::Request,
    },
    OpenProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        quantity_hash: String,
    },
    ExportProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
        quantity_hash: String,
        format: crate::output::quantities::ExportFormat,
    },
    ListProtocolQuantities {
        workspace: crate::documents::workspace::Workspace,
    },
    ListTopoGraphs {
        workspace: crate::documents::workspace::Workspace,
    },
    CaptureTopoGraph {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::topo::graph_history::CaptureRequest,
    },
    InspectTopoGraph {
        workspace: crate::documents::workspace::Workspace,
        selection: crate::cloning::topo::graph_history::Selection,
    },
    InspectMaterialOverlapExtension {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        origin: crate::material::derivation::SourceOrigin,
        preparation: crate::cloning::overlap::extension::pcr::Request,
    },
    InspectMaterialTerminalProcessing {
        workspace: crate::documents::workspace::Workspace,
        source: crate::material::lineage::EventBinding,
        origin: crate::material::derivation::SourceOrigin,
        action: crate::material::derivation::TerminalAction,
    },
    InspectMaterialAnnealedOligos {
        workspace: crate::documents::workspace::Workspace,
        top: crate::material::lineage::EventBinding,
        bottom: crate::material::lineage::EventBinding,
        options: crate::chemistry::AnnealOptions,
    },
    FindSimilarSequences {
        query: crate::sequence::similarity::Source,
        subjects: Vec<crate::sequence::similarity::Source>,
        options: crate::sequence::similarity::Options,
    },
    PrepareStructure {
        bytes: Vec<u8>,
        format: crate::protein::structure::coordinates::Format,
        selection: Option<crate::protein::structure::coordinates::scene::Selection>,
    },
    AnalyzeRnaChemistry {
        molecule: Molecule,
        declaration: crate::rna_chemistry::Declaration,
    },
    ScreenProteinLiabilities {
        molecule: Molecule,
        options: crate::protein_liabilities::Options,
    },
    AnalyzeAntibody {
        molecule: Molecule,
        options: crate::antibody_numbering::domain_candidates::Options,
        limits: crate::antibody_numbering::domain_candidates::Limits,
        selection: crate::antibody_numbering::domain_tracks::Selection,
    },
    AnalyzeAlignmentAntibody {
        alignment: crate::formats::alignment::AlignmentDocument,
        source: crate::protein::antibody_alignment::Source,
        options: crate::antibody_numbering::domain_candidates::Options,
        limits: crate::antibody_numbering::domain_candidates::Limits,
        selection: crate::antibody_numbering::domain_tracks::Selection,
    },
    MaterializeMaterialDigestFragment {
        source: Molecule,
        request: crate::material::derivation::digest_export::Request,
    },
    PrepareTraceDisplay {
        molecule: Molecule,
    },
    RenderGelImage {
        request: crate::output::gel_export::Request,
    },
    PrepareImageEvidence {
        name: String,
        association: crate::documents::image_evidence::Binding,
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::documents::image_evidence::MAX_SOURCE_BYTES }>"
        )]
        original: Vec<u8>,
    },
    ReopenImageEvidence {
        prepared: crate::documents::image_evidence::Prepared,
    },
    AssessRestrictionConditions {
        selection: crate::cloning::restriction::catalog::CatalogSelection,
        options: crate::cloning::restriction::conditions::ReactionConditions,
    },
    AnalyzeConstructQc {
        molecule: Molecule,
        options: crate::construct_qc::Options,
    },
    InspectAssemblyStandard {
        request: crate::cloning::assembly::standards::Request,
    },
    SearchOligoCollection {
        request: crate::cloning::pcr::collection_binding::Request,
    },
    ListIvtProfiles,
    AssessIvtTemplate {
        molecule: Molecule,
        request: crate::rna_chemistry::ivt::Request,
    },
    AnalyzeBaseEditing {
        molecule: Molecule,
        request: crate::sequence::crispr::base_editing::Request,
    },
    ListVectorClassProfiles,
    AssessVectorClass {
        molecule: Molecule,
        request: crate::construct_qc::vector_class::Request,
    },
    AssessIvtLinearization {
        molecule: Molecule,
        request: crate::cloning::restriction::ivt_linearization::Request,
    },
    AssessConstructCausalQc {
        workspace: crate::documents::workspace::Workspace,
        request: crate::construct_qc::causal::Request,
    },
    AssessScreeningStrategy {
        request: crate::cloning::screening::Request,
    },
    AssessDesignConsensus {
        workspace: crate::documents::workspace::Workspace,
        request: crate::alignment::design_consensus::Request,
    },
    BeginLibraryPrimerProposals {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::primer_proposals::Request,
    },
    AdvanceLibraryPrimerProposals {
        context_revision: String,
        index: usize,
    },
    InspectLibraryPrimerProposal {
        context_revision: String,
        index: usize,
    },
    ApplyLibraryPrimerProposals {
        workspace: crate::documents::workspace::Workspace,
        request: crate::planning::combinatorial::primer_proposals::Request,
        context_revision: String,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::planning::combinatorial::primer_proposals::Decision, 256>"
        )]
        decisions: Vec<crate::planning::combinatorial::primer_proposals::Decision>,
    },
    InspectPhysicalRecombinationGeometry {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::cloning::recombination::reference::Input, 5>"
        )]
        inputs: Vec<crate::cloning::recombination::reference::Input>,
        exchange: crate::cloning::recombination::physical::Exchange,
    },
    CompileCombinatorialRecombination {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    ProjectAssemblyRoute {
        workspace: crate::documents::workspace::Workspace,
        request: crate::material::route::Request,
    },
    InspectLiveGoldenGate {
        target: Molecule,
        request: crate::cloning::golden_gate::plan_reaction::Request,
    },
    SelectLiveGoldenGate {
        target: Molecule,
        request: crate::cloning::golden_gate::plan_reaction::Request,
        selection: crate::cloning::golden_gate::prepared::Selection,
    },
    InstallTopoGraphComponent {
        workspace: crate::documents::workspace::Workspace,
        graph: crate::cloning::topo::graph_history::Selection,
        selection: crate::cloning::topo::physical::projection::Selection,
        options: crate::cloning::topo::physical::projection::Options,
        name: String,
    },
    InspectHierarchicalFusion {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::golden_gate::hierarchical_fusion::Request,
    },
    MaterializeHierarchicalFusion {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::golden_gate::hierarchical_fusion::Request,
        selection: crate::cloning::golden_gate::hierarchical_fusion::Selection,
    },
    ExportSbolLibraryDesign {
        workspace: crate::documents::workspace::Workspace,
        design: crate::planning::combinatorial::Design,
        ids: crate::formats::sbol::Ids,
    },
    ExportSbolSelectedLibrary {
        workspace: crate::documents::workspace::Workspace,
        matrix: crate::planning::combinatorial::SelectedMatrix,
        ids: crate::formats::sbol::Ids,
    },
    ExportSbolImplementation {
        workspace: crate::documents::workspace::Workspace,
        claim: crate::formats::sbol::PhysicalImplementationClaim,
        ids: crate::formats::sbol::Ids,
    },
    AssessCodonLibrary {
        molecule: Molecule,
        request: crate::sequence::codon_library::Request,
    },
    ExportCodonLibrary {
        molecule: Molecule,
        request: crate::sequence::codon_library::Request,
        format: crate::sequence::codon_library::ExportFormat,
    },
    AssessVariantGuideBatch {
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::sequence::crispr::ReferenceInput, 64>"
        )]
        references: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::review::variants::guides::Request,
    },
    ExportVariantGuideBatch {
        report: crate::review::variants::guides::Report,
    },
    AssessPrimeEdit {
        source: Molecule,
        target: Molecule,
        request: crate::sequence::crispr::prime_editing::Request,
    },
    ExportPrimeEdit {
        source: Molecule,
        target: Molecule,
        request: crate::sequence::crispr::prime_editing::Request,
        format: crate::sequence::crispr::design_export::ExportFormat,
    },
    AssessCrisprArray {
        sources: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::sequence::crispr::arrays::Request,
    },
    ExportCrisprArray {
        sources: Vec<crate::sequence::crispr::ReferenceInput>,
        request: crate::sequence::crispr::arrays::Request,
        format: crate::sequence::crispr::design_export::ExportFormat,
    },
    InspectLinkedTranslation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::sequence::translation_reference::linked::Request,
    },
    ExportLinkedTranslation {
        workspace: crate::documents::workspace::Workspace,
        request: crate::sequence::translation_reference::linked::Request,
        format: crate::sequence::translation_reference::linked::Format,
    },
    ProposeControlConstructs {
        candidate: crate::documents::transfer::Candidate,
        target: Molecule,
        request: crate::planning::controls::Request,
    },
    ExportControlConstructs {
        candidate: crate::documents::transfer::Candidate,
        target: Molecule,
        proposal: crate::planning::controls::Request,
        request: crate::planning::controls::export::Request,
    },
    CompileProteinDesign {
        workspace: crate::documents::workspace::Workspace,
        request: crate::protein::design::Request,
    },
    ExportProteinDesign {
        workspace: crate::documents::workspace::Workspace,
        report: crate::protein::design::Report,
        format: crate::protein::design::ExportFormat,
    },
    BeginSequenceMigration {
        workspace: crate::documents::workspace::Workspace,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_,crate::formats::migration::Entry,1000>"
        )]
        entries: Vec<crate::formats::migration::Entry>,
        limits: crate::formats::migration::Limits,
    },
    AdvanceSequenceMigration {
        context_revision: String,
        index: usize,
        profile: crate::formats::migration::Profile,
    },
    InspectSequenceMigration {
        context_revision: String,
        index: usize,
    },
    ApplySequenceMigration {
        workspace: crate::documents::workspace::Workspace,
        context_revision: String,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_,crate::formats::migration::Decision,1000>"
        )]
        decisions: Vec<crate::formats::migration::Decision>,
    },
    CloseSequenceMigration {
        context_revision: String,
    },
    AnalyzePrimerPool {
        workspace: crate::documents::workspace::Workspace,
        request: crate::cloning::pcr::pool::Request,
    },
    InspectSnapGeneSource {
        molecule: Molecule,
    },
    AnalyzeOligoStructures {
        request: crate::cloning::pcr::primers::thermodynamics::structure::BatchRequest,
    },
    ImportSequenceFile {
        request: crate::formats::sequence::file_service::ImportRequest,
    },
    ExportSequenceFile {
        request: crate::formats::sequence::file_service::ExportRequest,
    },
    ResolveWorkflow {
        workflow: crate::planning::workflow::Workflow,
    },

    LoadWorkflow {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::planning::workflow::MAX_FILE_BYTES }>"
        )]
        bytes: Vec<u8>,
    },
    SaveWorkflow {
        workflow: crate::planning::workflow::Workflow,
    },

    OligoFile {
        request: crate::formats::sequence::oligo_service::Request,
    },

    ImportPlanningFile {
        #[serde(
            serialize_with = "collagene_model::decode::serialize_bytes",
            deserialize_with = "collagene_model::decode::bounded_bytes::<_, { crate::formats::sequence::MAX_IMPORT_BYTES }>"
        )]
        bytes: Vec<u8>,
    },
    CaptureDigestSetup {
        workspace: Box<crate::documents::workspace::Workspace>,
        recipe: crate::cloning::restriction::setups::Recipe,
        name: String,
        report: crate::material::derivation::digest::DigestPreview,
    },

    SbolFile {
        request: crate::formats::sequence::sbol_service::Request,
    },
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
    SaveCandidate {
        candidate: crate::documents::transfer::Candidate,
    },
    ResolveCombinatorialPool {
        workspace: Box<crate::documents::workspace::Workspace>,
        design: crate::planning::combinatorial::Design,
        construct: crate::planning::combinatorial::SelectedConstruct,
    },
    WorkflowEnzymes {
        request: crate::planning::workflow::enzyme_selection::Request,
    },
    WorkflowAuthoring {
        request: crate::planning::workflow::authoring::Request,
    },
    WorkflowCapture {
        request: crate::material::workflow_outputs::Capture,
    },
    WorkflowProducts {
        request: crate::material::workflow_outputs::Request,
    },
    WorkflowCatalogDigest {
        request: crate::planning::workflow::authoring_catalog::Request,
    },
    ExportWorkflowProtocol {
        workflow: crate::planning::workflow::Workflow,
        format: crate::output::workflow_protocol::Format,
    },
    WorkflowMethodStage {
        request: crate::planning::workflow::method_stage::Request,
    },
    WorkflowPrimers {
        request: crate::planning::workflow::primer_analysis::Request,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum AnalysisResult {
    Search(Vec<Match>),
    Restriction(Vec<CutSite>),
    Error(String),
    Pcr(Vec<crate::sequence::analysis::PcrProduct>),
    Verification(crate::verification::evidence::VerificationReport),
    DuplexDigest(Vec<crate::chemistry::DigestFragment>),
    Translation(crate::sequence::translation::TranslationReport),
    CdsTranslation(crate::sequence::translation::CdsTranslation),
    Orfs(crate::sequence::translation::OrfReport),
    Alignment(crate::alignment::Alignment),
    PcrDocuments(Vec<crate::verification::pcr::PcrDocument>),
    PrimerEvidence(PrimerEvidence),
    PrimerDesign(crate::cloning::pcr::primers::design::DesignReport),
    ProtocolPdf(crate::output::pdf::PdfReport),
    GoldenGate(crate::cloning::golden_gate::GoldenGateReport),
    MismatchPcr(crate::cloning::pcr::mutagenesis::PcrReport),
    InversePcr(crate::cloning::pcr::mutagenesis::InversePcrDesign),
    Gel(crate::output::gel::GelReport),
    DiagnosticDigest(crate::output::gel::DiagnosticReport),
    MismatchPcrPreview(crate::verification::pcr::MutagenesisPreview),
    WorkspaceSaved(Vec<u8>),
    WorkspaceLoaded(crate::documents::workspace::Workspace),
    TraceValidation(crate::review::reads::trace_validation::TraceValidationReport),
    FeatureLibraryScan(crate::sequence::annotations::library::ScanReport),
    AnnotationMergeApplied(crate::sequence::annotations::merge::Applied),
    AnnotationImport(crate::formats::annotations::AnnotationImportReport),
    AnnotationExport(AnnotationExportReport),
    RepairPreview(crate::verification::terminal::RepairPreview),
    AnnealPreview(crate::verification::terminal::AnnealPreview),
    PhysicalPreviewDocument(Molecule),
    ViewTracks(crate::tracks::view::TrackReport),
    DocumentSearch(crate::sequence::search::SearchReport),
    TracksPrepared(String),
    AlignmentDocument(crate::formats::alignment::AlignmentDocument),
    AlignmentExport(crate::formats::alignment::AlignmentExport),
    AlignmentRows(Vec<Molecule>),
    AlignmentSaved(Vec<u8>),
    ProteinProperties(crate::protein::properties::ProteinReport),
    TailPreview(crate::verification::terminal::TailPreview),
    OverlapProfile(crate::cloning::overlap::profiles::ProfileReport),
    RunCommit(crate::material::lineage::RunCommit),
    RunReplay(crate::material::lineage::ReplayReport),
    CodonDesign(crate::sequence::codon_design::DesignReport),
    CodonCheck(crate::sequence::codon_design::CheckReport),
    DotPlot(crate::alignment::dotplot::DotPlotReport),
    Contigs(crate::review::contigs::ContigReport),
    Methylation(crate::chemistry::methylation::MethylationReport),
    CrisprGuides(crate::sequence::crispr::GuideReport),
    CrisprOffTargets(crate::sequence::crispr::OffTargetReport),
    EditTemplate(crate::sequence::template::EditTemplateReport),
    EditTemplateCheck(crate::sequence::template::EditTemplateCheck),
    GenomeImportStarted(crate::tracks::genome_session::ImportStarted),
    GenomeImportProgress(crate::tracks::genome_session::ImportProgress),
    GenomeFastaFinished(crate::tracks::genome_session::FastaFinished),
    GenomeRegistered(crate::tracks::genome_session::RegisteredGenome),
    GenomeIntervalGuides(crate::tracks::genome_session::IntervalGuides),
    GenomeSearchState(crate::tracks::genome_session::SearchState),
    GenomeSearchPage(crate::tracks::genome_session::SearchPage),
    GenomeDisposed(crate::tracks::genome_session::Disposed),
    GenomeIntervalRead(crate::tracks::genome_session::IntervalRead),
    RestrictionInspection(crate::cloning::restriction::inspection::RestrictionInspection),
    DigestProduct(crate::cloning::restriction::inspection::DigestProduct),
    DigestInstalled(crate::cloning::restriction::history::InstalledDigest),
    CatalogRestrictionInspection(
        crate::cloning::restriction::catalog::CatalogRestrictionInspection,
    ),
    CatalogDigestProduct(crate::cloning::restriction::catalog::CatalogDigestProduct),
    CatalogDigestInstalled(crate::cloning::restriction::catalog::CatalogDigestInstalled),
    RecombinationInspection(crate::cloning::recombination::RecombinationReport),
    RecombinationTargetCheck(crate::cloning::recombination::TargetAssessment),
    RecombinationProduct(crate::cloning::recombination::CheckedProduct),
    ReadAlignmentsPrepared(crate::review::reads::session::Prepared),
    ReadAlignmentPage(crate::review::reads::session::Page),
    ReadAlignmentChecked(crate::review::reads::session::Checked),
    ReadAlignmentsExported(crate::review::reads::session::Exported),
    ReadAlignmentsDisposed(crate::review::reads::session::Disposed),
    TopoSimulation(crate::cloning::topo::TopoReport),
    TopoOrientations(crate::cloning::topo::OrientationInspection),
    TopoProjection(crate::cloning::topo::Product),
    TopoTarget(crate::cloning::topo::TargetAssessment),
    VariantsPrepared(crate::review::variants::session::Prepared),
    VariantPage(crate::review::variants::session::Page),
    VariantReferenceChecked(crate::review::variants::session::Checked),
    VariantAllelePreview(crate::review::variants::session::Previewed),
    VariantsExported(crate::review::variants::session::Exported),
    VariantsDisposed(crate::review::variants::session::Disposed),
    OverlapRecipePreview(crate::cloning::assembly::recipe::Preview),
    LigationRecipePreview(crate::cloning::ligation::recipe::Preview),
    AssemblyJunctionInspection(crate::cloning::assembly::junctions::Report),
    OverlapPrimersDesigned(crate::cloning::overlap::primer_design::Report),
    AssemblyIntent(crate::cloning::assembly::intent::Report),
    DigestFragmentSelected(crate::cloning::restriction::cut_selection::Report),
    PlanOligosExported(crate::planning::oligos::Exported),
    ProtocolHtml(String),
    CloningOutputsFinalized(crate::material::outputs::Commit),
    GoldenGatePrimersDesigned(crate::cloning::golden_gate::primers::Report),
    MutationIntent(crate::cloning::pcr::mutation_intent::Report),
    ReadCheckCaptured(crate::review::reads::checks::Commit),
    ReadCheckReplayed(crate::review::reads::checks::Checked),
    ReadReviewPreview(crate::review::reads::review::Preview),
    ReadReviewCommitted(crate::review::reads::review::Commit),
    EditedAssemblyIntent(crate::cloning::assembly::junction_edit::Intent),
    EditedAssemblyPrimers(crate::cloning::assembly::junction_edit::Report),
    SelectiveAssemblyPrimers(crate::cloning::assembly::selective_edit::Report),
    GoldenGateJunctionPrimers(crate::cloning::golden_gate::junction_edit::Report),
    PreparedGoldenGatePool(crate::cloning::golden_gate::prepared::Report),
    PreparedGoldenGateCandidate(crate::cloning::golden_gate::prepared::SelectionReport),
    GoldenGateReaction(crate::cloning::golden_gate::reaction::Report),
    GoldenGateReactionCandidate(crate::cloning::golden_gate::prepared::SelectionReport),
    PcrOutputs(crate::cloning::pcr::outputs::Prepared),
    MismatchPcrOutputs(crate::cloning::pcr::mismatch_outputs::Prepared),
    ReviewedComparison(crate::alignment::review::Report),
    ReferenceFragment(crate::sequence::reference_transfer::Fragment),
    ReferencePaste(crate::sequence::reference_transfer::Report),
    TranslatedReference(crate::sequence::translation_reference::Report),
    TranslatedOutputs(crate::sequence::translation_reference::Outputs),
    PinnedGel(crate::output::gel::GelReport),
    ExportedPairwiseComparison(crate::alignment::export::Export),
    SearchedPairwiseComparison(crate::alignment::search::Matches),
    PreparedPairwiseContext(crate::alignment::context::Context),
    CombinatorialBatchStarted(crate::planning::combinatorial::batch::Progress),
    CombinatorialBatchAdvanced(crate::planning::combinatorial::batch::Progress),
    CombinatorialBatchCaptured(crate::planning::combinatorial::batch::Commit),
    CombinatorialReleaseStarted(crate::planning::combinatorial::release::Progress),
    CombinatorialReleaseAdvanced(crate::planning::combinatorial::release::Progress),
    CombinatorialReleaseInspected(crate::planning::combinatorial::release::Inspection),
    CombinatorialReleaseFinished(crate::planning::combinatorial::release::Commit),
    CombinatorialOutputsArchive(crate::planning::combinatorial::export::Archive),
    GoldenGateFusions(crate::cloning::golden_gate::fusion_design::Report),
    GoldenGateFusionMaterialized(crate::cloning::golden_gate::fusion_design::Materialized),
    LigationFidelity(crate::cloning::ligation::fidelity::Report),
    DomesticationInspected(crate::cloning::golden_gate::domestication::Inspection),
    DomesticationProposed(crate::cloning::golden_gate::domestication::Proposal),
    DomesticationChecked {
        report: crate::cloning::golden_gate::domestication::CheckReport,
        target: Molecule,
    },
    DomesticationPrepared(crate::cloning::golden_gate::domestication::preparation::Prepared),
    LigationProfiles(Vec<crate::cloning::ligation::profiles::Summary>),
    PublishedLigationScore(crate::cloning::ligation::profiles::Report),
    RankedGoldenGateFusions(crate::cloning::golden_gate::fusion_rank::Report),
    LigationCompetition(crate::cloning::ligation::fidelity::CompetitionReport),
    HistoricalRunEvidence(crate::material::evidence::Download),
    TopoActionsProduct(crate::cloning::topo::actions::Report),
    MultiSiteRecombination(crate::cloning::recombination::multisite::Batch),
    MultiSiteRecombinationProduct(crate::cloning::recombination::multisite::ProductDocument),
    MultiSiteRecombinationChecked(crate::cloning::recombination::multisite::CheckedProduct),
    CombinatorialMultiSiteInspection(crate::planning::combinatorial::MultiSiteInspection),
    TailingRecipePreview(crate::cloning::ligation::tailing_recipe::Preview),
    PcrDigestInspection(crate::cloning::pcr::digest::Preview),
    RunMaterialInspection(crate::material::run::Inspection),
    MaterialPcrDigestInspection(crate::cloning::pcr::digest::MaterialPreview),
    RunCatalogRestrictionInspection(crate::cloning::restriction::run_digest::Inspection),
    SubstitutedAssemblyIntent(crate::cloning::assembly::substitution_intent::Report),
    MismatchPcrDigestInspection(crate::cloning::pcr::mismatch_digest::Preview),
    ContributionEditIntent(crate::cloning::assembly::edit_intent::Report),
    OverlapExtensionPrimersDesigned(crate::cloning::overlap::extension::primers::Report),
    OverlapExtensionDigestInspection(crate::cloning::overlap::extension::digest::Preview),
    EditedOverlapPrimersDesigned(crate::cloning::assembly::edited_primers::Report),
    TopoRunInspection(crate::cloning::topo::run_preparation::Inspection),
    MaterialOriginInspection(crate::material::run::MaterialInspection),
    MaterialPcrDocuments(Vec<crate::verification::pcr::PcrDocument>),
    MaterialPcrOutputsPrepared(crate::cloning::pcr::outputs::Prepared),
    SequenceExportAssessment(crate::formats::sequence::export::Assessment),
    SequenceExportPrepared(crate::formats::sequence::export::Prepared),
    ScfTraceExported(crate::formats::scf::DocumentExport),
    MaterialDerivationInstalled(crate::material::derivation::Installed),
    MaterialDigestInspection(crate::material::derivation::digest::DigestPreview),
    SavedRunReviewPrepared(crate::material::review::PreparedReview),
    MapExported(crate::output::map_export::Rendered),
    MaterialMismatchPcrPreview(crate::material::derivation::pcr::MismatchPreview),
    MaterialRepairPreview(crate::material::derivation::end_repair::RepairPreview),
    ProtocolLayoutPreview(crate::output::layout::Layout),
    ProtocolLayoutCaptured(crate::output::layout::Capture),
    ProtocolLayoutExported(crate::output::layout::Exported),
    ProtocolQuantitiesPreview(crate::output::quantities::Preview),
    ProtocolQuantitiesCaptured(crate::output::quantities::Capture),
    ProtocolQuantitiesOpened(crate::output::quantities::Opened),
    ProtocolQuantitiesExported(crate::output::quantities::Exported),
    ProtocolQuantitiesListed(crate::output::quantities::Listed),
    TopoGraphsListed(crate::cloning::topo::graph_history::Listed),
    TopoGraphCaptured(crate::cloning::topo::graph_history::PreparedCapture),
    TopoGraphInspected(crate::cloning::topo::graph_history::Inspection),
    MaterialOverlapExtensionPreview(
        crate::material::derivation::overlap_extension::OverlapExtensionPreview,
    ),
    MaterialTerminalProcessingPreview(
        crate::material::derivation::terminal::TerminalProcessingPreview,
    ),
    MaterialAnnealedOligosPreview(crate::material::derivation::annealing::AnnealedOligosPreview),
    SequenceSimilarity(crate::sequence::similarity::Report),
    StructurePrepared(crate::protein::structure::Prepared),
    RnaChemistry(crate::rna_chemistry::Report),
    ProteinLiabilities(crate::protein_liabilities::Report),
    Antibody(crate::antibody_numbering::domain_tracks::Report),
    AlignmentAntibody(crate::protein::antibody_alignment::Report),
    MaterialDigestProduct(crate::material::derivation::digest_export::Product),
    TraceDisplayPrepared(crate::review::reads::traces::display::PlotData),
    GelImageExported(crate::output::gel_export::Rendered),
    ImageEvidencePrepared(crate::documents::image_evidence::Prepared),
    ImageEvidencePreview(crate::documents::image_evidence::Preview),
    RestrictionConditions(crate::cloning::restriction::conditions::ConditionsReport),
    ConstructQc(crate::construct_qc::Report),
    AssemblyStandard(crate::cloning::assembly::standards::Report),
    OligoCollectionBinding(crate::cloning::pcr::collection_binding::Report),
    IvtProfiles(
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::rna_chemistry::ivt::Profile, 8>"
        )]
        Vec<crate::rna_chemistry::ivt::Profile>,
    ),
    IvtTemplate(crate::rna_chemistry::ivt::Report),
    BaseEditing(crate::sequence::crispr::base_editing::Report),
    VectorClassProfiles(
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::construct_qc::vector_class::Profile, 16>"
        )]
        Vec<crate::construct_qc::vector_class::Profile>,
    ),
    VectorClass(crate::construct_qc::vector_class::Report),
    IvtLinearization(crate::cloning::restriction::ivt_linearization::Report),
    ConstructCausalQc(crate::construct_qc::causal::Report),
    ScreeningStrategy(crate::cloning::screening::Report),
    DesignConsensus(crate::alignment::design_consensus::Report),
    AnnotationMergePreview(crate::sequence::annotations::merge::Preview),
    LibraryPrimerProposalProgress(crate::planning::combinatorial::primer_proposals::Progress),
    LibraryPrimerProposalInspection(crate::planning::combinatorial::primer_proposals::Inspection),
    LibraryPrimerProposalsApplied(crate::planning::combinatorial::primer_proposals::Applied),
    PhysicalRecombinationGeometry(crate::cloning::recombination::physical::ReferenceReport),
    CombinatorialRecombinationCompiled(crate::planning::plan::DesignPlan),
    AssemblyRoute(crate::material::route::Report),
    LiveGoldenGate(crate::cloning::golden_gate::plan_reaction::Report),
    LiveGoldenGateSelected(crate::cloning::golden_gate::plan_reaction::Selected),
    HierarchicalFusion(crate::cloning::golden_gate::hierarchical_fusion::Report),
    HierarchicalFusionMaterialized(crate::cloning::golden_gate::hierarchical_fusion::Materialized),
    SbolNativeExport(crate::formats::sbol::NativeExport),
    CodonLibrary(crate::sequence::codon_library::Report),
    CodonLibraryExport(crate::sequence::codon_library::Exported),
    VariantGuideBatch(crate::review::variants::guides::Report),
    VariantGuideBatchExport(crate::review::variants::guides::Exported),
    PrimeEdit(crate::sequence::crispr::prime_editing::Report),
    PrimeEditExport(crate::sequence::crispr::design_export::Exported),
    CrisprArray(crate::sequence::crispr::arrays::Report),
    CrisprArrayExport(crate::sequence::crispr::design_export::Exported),
    LinkedTranslation(crate::sequence::translation_reference::linked::Report),
    LinkedTranslationExport(crate::sequence::translation_reference::linked::Exported),
    ControlConstructs(crate::planning::controls::Report),
    ControlConstructsExport(crate::planning::controls::export::Exported),
    ProteinDesign(crate::protein::design::Report),
    ProteinDesignExport(crate::protein::design::Exported),
    SequenceMigrationProgress(crate::formats::migration::Progress),
    SequenceMigrationInspection(crate::formats::migration::Inspection),
    SequenceMigrationApplied(crate::formats::migration::Applied),
    SequenceMigrationClosed {
        context_revision: String,
    },
    PrimerPoolAnalysis(crate::cloning::pcr::pool::Report),
    SnapGeneSourceEvidence(crate::formats::snapgene::inspection::Inspection),
    OligoStructureAnalysis(crate::cloning::pcr::primers::thermodynamics::structure::BatchReport),
    SequenceFileImported(crate::formats::sequence::file_service::Imported),
    SequenceFileExported(crate::formats::sequence::file_service::Artifact),
    WorkflowResolved(crate::planning::workflow::ResolvedWorkflow),

    WorkflowLoaded(crate::planning::workflow::Workflow),

    OligoFile(crate::formats::sequence::oligo_service::Receipt),

    PlanningFileImported(crate::formats::sequence::file_service::PlanningImported),
    DigestSetupCaptured(crate::cloning::restriction::setups::CapturedSetup),

    SbolFile(crate::formats::sequence::sbol_service::Receipt),
    DocumentaryOrigins(crate::material::capsule::DocumentaryOrigins),
    CombinatorialPoolResolved(crate::planning::combinatorial::pool_resolution::PoolResolution),
    WorkflowEnzymes(crate::planning::workflow::enzyme_selection::Report),
    WorkflowAuthoring(crate::planning::workflow::authoring::Report),
    WorkflowCaptured(crate::material::workflow_outputs::Captured),
    WorkflowProducts(crate::material::workflow_outputs::Commit),
    WorkflowCatalogDigest(crate::planning::workflow::authoring_catalog::Report),
    WorkflowMethodStage(crate::planning::workflow::method_stage::Report),
    WorkflowPrimers(crate::planning::workflow::primer_analysis::Report),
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

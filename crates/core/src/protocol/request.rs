//! Request ownership and outbound validation.
use super::{
    envelope::{
        MAX_WORKSPACE_MESSAGE_BYTES, WORKSPACE_REQUEST_SELECTORS, decode_with_limit,
        encode_with_limit, worker_limit,
    },
    schema::AnalysisJob,
};
use crate::formats::sequence::MAX_IMPORT_BYTES;
use collagene_model::Error;
use serde::{Deserialize, Serialize};
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Request {
    pub id: u32,
    pub revision: String,
    pub job: AnalysisJob,
}

impl Request {
    /// Admit and decode the current request envelope. Native execution owns
    /// operation-specific validation after callers select the allowed job kind.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn decode(bytes: &[u8]) -> Result<Self, Error> {
        let maximum = worker_limit(b"CGQ\0", bytes, bytes.len(), WORKSPACE_REQUEST_SELECTORS)?;
        let request: Self = decode_with_limit(b"CGQ\0", bytes, maximum)?;
        request.validate_native()?;
        Ok(request)
    }
    /// Full native admission before any scientific/session operation executes.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self) -> Result<(), Error> {
        if self.revision.len() > 128 {
            return Err(Error::TooLarge);
        }
        // Context fingerprints and client receipts deliberately avoid archive replay.
        // Native admission always validates the complete supplied workspace first.
        let workspace: Option<&crate::documents::workspace::Workspace> = match &self.job {
            AnalysisJob::SaveWorkspace { workspace, .. }
            | AnalysisJob::RecordCloningRun { workspace, .. }
            | AnalysisJob::ReplayCloningRun { workspace, .. }
            | AnalysisJob::InstallDigestFragment { workspace, .. }
            | AnalysisJob::InstallCatalogDigestFragment { workspace, .. }
            | AnalysisJob::FinalizeCloningOutputs { workspace, .. }
            | AnalysisJob::CaptureReadCheck { workspace, .. }
            | AnalysisJob::ReplayReadCheck { workspace, .. }
            | AnalysisJob::PreviewReadReview { workspace, .. }
            | AnalysisJob::CommitReadReview { workspace, .. }
            | AnalysisJob::BeginCombinatorialBatch { workspace, .. }
            | AnalysisJob::CaptureCombinatorialBatch { workspace, .. }
            | AnalysisJob::BeginCombinatorialRelease { workspace, .. }
            | AnalysisJob::FinishCombinatorialRelease { workspace, .. }
            | AnalysisJob::ExportCombinatorialOutputs { workspace, .. }
            | AnalysisJob::LoadRunEvidence { workspace, .. }
            | AnalysisJob::InspectCombinatorialMultiSite { workspace, .. }
            | AnalysisJob::InspectRunMaterial { workspace, .. }
            | AnalysisJob::InspectMaterialPcrDigest { workspace, .. }
            | AnalysisJob::InspectMaterialOrigin { workspace, .. }
            | AnalysisJob::InstallMaterialDerivation { workspace, .. }
            | AnalysisJob::PrepareSavedRunReview { workspace, .. }
            | AnalysisJob::PreviewProtocolLayout { workspace, .. }
            | AnalysisJob::CaptureProtocolLayout { workspace, .. }
            | AnalysisJob::ExportProtocolLayout { workspace, .. }
            | AnalysisJob::PreviewProtocolQuantities { workspace, .. }
            | AnalysisJob::CaptureProtocolQuantities { workspace, .. }
            | AnalysisJob::OpenProtocolQuantities { workspace, .. }
            | AnalysisJob::ExportProtocolQuantities { workspace, .. }
            | AnalysisJob::ListProtocolQuantities { workspace, .. }
            | AnalysisJob::ListTopoGraphs { workspace, .. }
            | AnalysisJob::CaptureTopoGraph { workspace, .. }
            | AnalysisJob::InspectTopoGraph { workspace, .. }
            | AnalysisJob::InspectMaterialOverlapExtension { workspace, .. }
            | AnalysisJob::InspectMaterialTerminalProcessing { workspace, .. }
            | AnalysisJob::InspectMaterialAnnealedOligos { workspace, .. }
            | AnalysisJob::AssessConstructCausalQc { workspace, .. }
            | AnalysisJob::AssessDesignConsensus { workspace, .. }
            | AnalysisJob::BeginLibraryPrimerProposals { workspace, .. }
            | AnalysisJob::ApplyLibraryPrimerProposals { workspace, .. }
            | AnalysisJob::CompileCombinatorialRecombination { workspace, .. }
            | AnalysisJob::ProjectAssemblyRoute { workspace, .. }
            | AnalysisJob::InstallTopoGraphComponent { workspace, .. }
            | AnalysisJob::InspectHierarchicalFusion { workspace, .. }
            | AnalysisJob::MaterializeHierarchicalFusion { workspace, .. }
            | AnalysisJob::ExportSbolLibraryDesign { workspace, .. }
            | AnalysisJob::ExportSbolSelectedLibrary { workspace, .. }
            | AnalysisJob::ExportSbolImplementation { workspace, .. }
            | AnalysisJob::InspectLinkedTranslation { workspace, .. }
            | AnalysisJob::ExportLinkedTranslation { workspace, .. }
            | AnalysisJob::CompileProteinDesign { workspace, .. }
            | AnalysisJob::ExportProteinDesign { workspace, .. }
            | AnalysisJob::BeginSequenceMigration { workspace, .. }
            | AnalysisJob::ApplySequenceMigration { workspace, .. }
            | AnalysisJob::AnalyzePrimerPool { workspace, .. } => Some(workspace),
            AnalysisJob::BuildAssemblyIntent {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::BuildEditedAssemblyIntent {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::PrepareDomestication {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::BuildSubstitutedAssemblyIntent {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::InspectMismatchPcrDigest {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::BuildContributionEditIntent {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::DesignOverlapExtensionPrimers {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::InspectOverlapExtensionDigest {
                workspace: Some(workspace),
                ..
            }
            | AnalysisJob::DesignEditedOverlapPrimers {
                workspace: Some(workspace),
                ..
            } => Some(workspace),
            AnalysisJob::ResolveCombinatorialPool { workspace, .. }
            | AnalysisJob::CaptureDigestSetup { workspace, .. }
            | AnalysisJob::CaptureDocumentaryOrigins { workspace, .. } => Some(workspace.as_ref()),
            AnalysisJob::WorkflowCapture { request } => Some(&request.workspace),
            AnalysisJob::WorkflowProducts { request } => Some(&request.workspace),
            _ => None,
        };
        if let Some(workspace) = workspace {
            workspace.validate()?;
        }
        if let AnalysisJob::ExportPairwiseComparison {
            record,
            reference_name,
            query_name,
            ..
        } = &self.job
        {
            crate::alignment::export::preflight(record, reference_name, query_name)?;
        }
        if let AnalysisJob::SearchPairwiseComparison {
            report,
            pattern,
            options,
        } = &self.job
        {
            crate::alignment::search::preflight(report, pattern, options)?;
        }
        if let AnalysisJob::PreparePairwiseContext {
            report,
            reference,
            query,
            translate,
        } = &self.job
        {
            crate::alignment::context::preflight(report, reference, query, *translate)?;
        }
        if matches!(
            &self.job,
            AnalysisJob::BeginSequenceMigration { .. }
                | AnalysisJob::AdvanceSequenceMigration { .. }
                | AnalysisJob::InspectSequenceMigration { .. }
                | AnalysisJob::ApplySequenceMigration { .. }
                | AnalysisJob::CloseSequenceMigration { .. }
        ) && (self.revision.len() != 64
            || !self
                .revision
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)))
        {
            return Err(Error::Format("Invalid import context".into()));
        }
        match &self.job {
            AnalysisJob::ResolveCombinatorialPool {
                workspace,
                design,
                construct,
            } => {
                if crate::planning::combinatorial::pool_resolution::revision(
                    design, construct, workspace,
                )? != self.revision
                {
                    return Err(Error::Format("Combinatorial pool source changed".into()));
                }
            }
            AnalysisJob::SaveCandidate { candidate } => {
                candidate.validate()?;
                if candidate.plan_revision != self.revision {
                    return Err(Error::Format("Candidate source changed".into()));
                }
            }
            AnalysisJob::CaptureDocumentaryOrigins {
                workspace,
                selections,
                graphs,
            } => {
                workspace.validate()?;
                if crate::material::capsule::DocumentaryOrigins::revision(
                    workspace, selections, graphs,
                )? != self.revision
                {
                    return Err(Error::Format("documentary source changed".into()));
                }
            }
            AnalysisJob::SbolFile { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("SBOL file source changed".into()));
                }
            }

            AnalysisJob::CaptureDigestSetup {
                workspace,
                recipe,
                name,
                report,
            } => {
                if crate::cloning::restriction::setups::capture_revision(
                    workspace, recipe, name, report,
                )? != self.revision
                {
                    return Err(Error::Format("Restriction setup context changed".into()));
                }
            }

            AnalysisJob::ImportPlanningFile { bytes } => {
                if bytes.len() > MAX_IMPORT_BYTES {
                    return Err(Error::TooLarge);
                }
                if blake3::hash(bytes).to_hex().as_str() != self.revision {
                    return Err(Error::Format("Planning file source changed".into()));
                }
            }
            AnalysisJob::OligoFile { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Oligo file source changed".into()));
                }
            }
            AnalysisJob::ImportSequenceFile { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Sequence import source changed".into()));
                }
            }
            AnalysisJob::ExportSequenceFile { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Sequence export source changed".into()));
                }
            }
            AnalysisJob::ResolveWorkflow { workflow }
            | AnalysisJob::SaveWorkflow { workflow }
            | AnalysisJob::ExportWorkflowProtocol { workflow, .. } => {
                workflow.validate_structure().map_err(Error::Format)?;
                if workflow.fingerprint().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow request source changed".into()));
                }
            }
            AnalysisJob::WorkflowPrimers { request } => {
                if request.revision().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow primer source changed".into()));
                }
            }
            AnalysisJob::WorkflowMethodStage { request } => {
                if request.revision().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow stage source changed".into()));
                }
            }
            AnalysisJob::WorkflowCatalogDigest { request } => {
                if request.revision().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow digest source changed".into()));
                }
            }
            AnalysisJob::WorkflowEnzymes { request } => {
                if request.fingerprint().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow enzyme source changed".into()));
                }
            }
            AnalysisJob::WorkflowAuthoring { request } => {
                if request.revision().map_err(Error::Format)? != self.revision {
                    return Err(Error::Format("Workflow graph changed".into()));
                }
            }
            AnalysisJob::WorkflowCapture { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Workflow capture source changed".into()));
                }
            }
            AnalysisJob::WorkflowProducts { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Workflow product source changed".into()));
                }
            }
            AnalysisJob::LoadWorkflow { bytes } => {
                if bytes.len() > crate::planning::workflow::MAX_FILE_BYTES {
                    return Err(Error::TooLarge);
                }
                if blake3::hash(bytes).to_hex().as_str() != self.revision {
                    return Err(Error::Format("Workflow file source changed".into()));
                }
            }
            _ => (),
        }
        match &self.job {
            AnalysisJob::BeginSequenceMigration {
                workspace,
                entries,
                limits,
            } => {
                if crate::formats::migration::preflight(workspace, entries, limits)?
                    != self.revision
                {
                    return Err(Error::Format("Sequence import sources changed".into()));
                }
            }
            AnalysisJob::AdvanceSequenceMigration {
                context_revision,
                index,
                ..
            }
            | AnalysisJob::InspectSequenceMigration {
                context_revision,
                index,
            } => {
                if context_revision != &self.revision
                    || *index >= crate::formats::migration::MAX_ENTRIES
                {
                    return Err(Error::TooLarge);
                }
            }
            AnalysisJob::ApplySequenceMigration {
                workspace,
                context_revision,
                decisions,
            } => {
                workspace.validate()?;
                if context_revision != &self.revision
                    || decisions.len() > crate::formats::migration::MAX_ENTRIES
                {
                    return Err(Error::TooLarge);
                }
                crate::encoding::bounded_json::preflight(
                    decisions,
                    crate::formats::migration::MAX_REPORT_BYTES,
                )?;
            }
            AnalysisJob::CloseSequenceMigration { context_revision } => {
                if context_revision != &self.revision {
                    return Err(Error::Format("Sequence import context changed".into()));
                }
            }
            _ => (),
        }
        match &self.job {
            AnalysisJob::DesignPrimers { options, .. } => options.validate_shape()?,
            AnalysisJob::AnalyzeOligoStructures { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Oligo structure inputs changed".into()));
                }
            }
            AnalysisJob::InspectSnapGeneSource { molecule } => {
                if crate::formats::snapgene::inspection::revision(molecule)? != self.revision {
                    return Err(Error::Format("SnapGene source document changed".into()));
                }
            }
            AnalysisJob::AnalyzePrimerPool { workspace, request } => {
                if crate::cloning::pcr::pool::revision(workspace, request)? != self.revision {
                    return Err(Error::Format(
                        "Primer pool sources or settings changed".into(),
                    ));
                }
            }
            AnalysisJob::CompileProteinDesign { workspace, request } => {
                if crate::protein::design::revision(workspace, request)? != self.revision {
                    return Err(Error::Format(
                        "Protein design sources, intervals or preferences changed".into(),
                    ));
                }
            }
            AnalysisJob::ExportProteinDesign {
                workspace,
                report,
                format,
            } => {
                if crate::protein::design::export_revision(workspace, report, format)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Protein design export context changed".into(),
                    ));
                }
            }
            AnalysisJob::InspectLinkedTranslation { workspace, request } => {
                if crate::sequence::translation_reference::linked::revision(workspace, request)?
                    != self.revision
                {
                    return Err(Error::Format("Linked translation context changed".into()));
                }
            }
            AnalysisJob::ExportLinkedTranslation {
                workspace,
                request,
                format,
            } => {
                if crate::sequence::translation_reference::linked::export_revision(
                    workspace,
                    request,
                    format.clone(),
                )? != self.revision
                {
                    return Err(Error::Format(
                        "Linked translation export context changed".into(),
                    ));
                }
            }

            AnalysisJob::ProposeControlConstructs {
                candidate,
                target,
                request,
            } => {
                if request.revision(candidate, target)? != self.revision {
                    return Err(Error::Format("Control proposal context changed".into()));
                }
            }
            AnalysisJob::ExportControlConstructs {
                candidate,
                target,
                proposal,
                request,
            } => {
                if request.revision(candidate, target, proposal)? != self.revision {
                    return Err(Error::Format("Control export context changed".into()));
                }
            }
            AnalysisJob::AssessCrisprArray { sources, request } => {
                let borrowed = sources
                    .iter()
                    .map(|source| crate::sequence::crispr::ReferenceBorrow {
                        id: &source.id,
                        molecule: &source.molecule,
                        build: source.build.as_deref(),
                        accession: source.accession.as_deref(),
                    })
                    .collect::<Vec<_>>();
                if crate::sequence::crispr::arrays::revision(&borrowed, request)? != self.revision {
                    return Err(Error::Format(
                        "Array sources, order or settings changed".into(),
                    ));
                }
            }
            AnalysisJob::ExportCrisprArray {
                sources,
                request,
                format,
            } => {
                let borrowed = sources
                    .iter()
                    .map(|source| crate::sequence::crispr::ReferenceBorrow {
                        id: &source.id,
                        molecule: &source.molecule,
                        build: source.build.as_deref(),
                        accession: source.accession.as_deref(),
                    })
                    .collect::<Vec<_>>();
                if crate::sequence::crispr::arrays::export_revision(&borrowed, request, *format)?
                    != self.revision
                {
                    return Err(Error::Format("Array export context changed".into()));
                }
            }
            AnalysisJob::AssessPrimeEdit {
                source,
                target,
                request,
            } => {
                if crate::sequence::crispr::prime_editing::revision(source, target, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Prime-guide source, target or settings changed".into(),
                    ));
                }
            }
            AnalysisJob::ExportPrimeEdit {
                source,
                target,
                request,
                format,
            } => {
                if crate::sequence::crispr::prime_editing::export_revision(
                    source, target, request, *format,
                )? != self.revision
                {
                    return Err(Error::Format("Prime-guide export context changed".into()));
                }
            }
            AnalysisJob::AssessVariantGuideBatch {
                references,
                request,
            } => {
                if crate::review::variants::guides::revision(references, request)? != self.revision
                {
                    return Err(Error::Format(
                        "Variant collection guide source/settings changed".into(),
                    ));
                }
            }
            AnalysisJob::ExportVariantGuideBatch { report } => {
                if crate::review::variants::guides::export_revision(report)? != self.revision {
                    return Err(Error::Format(
                        "Variant collection guide export context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessCodonLibrary { molecule, request } => {
                if crate::sequence::codon_library::revision(molecule, request)? != self.revision {
                    return Err(Error::Format(
                        "Codon library source/settings changed".into(),
                    ));
                }
            }
            AnalysisJob::ExportCodonLibrary {
                molecule,
                request,
                format,
            } => {
                if crate::sequence::codon_library::export_revision(molecule, request, *format)?
                    != self.revision
                {
                    return Err(Error::Format("Codon library export context changed".into()));
                }
            }
            AnalysisJob::ExportSbolLibraryDesign {
                workspace,
                design,
                ids,
            } => {
                if crate::formats::sbol::design_revision(workspace, design, ids)? != self.revision {
                    return Err(Error::Format("SBOL library source context changed".into()));
                }
            }
            AnalysisJob::ExportSbolSelectedLibrary {
                workspace,
                matrix,
                ids,
            } => {
                if crate::formats::sbol::selected_revision(workspace, matrix, ids)? != self.revision
                {
                    return Err(Error::Format("SBOL selected tuples context changed".into()));
                }
            }
            AnalysisJob::ExportSbolImplementation {
                workspace,
                claim,
                ids,
            } => {
                if crate::formats::sbol::implementation_revision(workspace, claim, ids)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "SBOL physical declaration context changed".into(),
                    ));
                }
            }
            AnalysisJob::InspectHierarchicalFusion { workspace, request } => {
                if crate::cloning::golden_gate::hierarchical_fusion::revision(workspace, request)?
                    != self.revision
                {
                    return Err(Error::Format("Joint search context changed".into()));
                }
            }
            AnalysisJob::MaterializeHierarchicalFusion {
                workspace,
                request,
                selection,
            } => {
                let context =
                    crate::cloning::golden_gate::hierarchical_fusion::revision(workspace, request)?;
                if crate::cloning::golden_gate::hierarchical_fusion::selection_revision(
                    &context, selection,
                )? != self.revision
                {
                    return Err(Error::Format("Joint selection context changed".into()));
                }
            }
            AnalysisJob::InspectLiveGoldenGate { target, request } => {
                if request.revision(target)? != self.revision {
                    return Err(Error::Format(
                        "Live reaction request context changed".into(),
                    ));
                }
            }
            AnalysisJob::SelectLiveGoldenGate {
                target,
                request,
                selection,
            } => {
                if request.selection_revision(target, selection)? != self.revision {
                    return Err(Error::Format(
                        "Live reaction selection context changed".into(),
                    ));
                }
            }
            AnalysisJob::ProjectAssemblyRoute { workspace, request } => {
                if crate::material::route::revision(workspace, request)? != self.revision {
                    return Err(Error::Format(
                        "Assembly route source/selection context changed".into(),
                    ));
                }
            }
            AnalysisJob::InspectPhysicalRecombinationGeometry { inputs, exchange } => {
                if crate::cloning::recombination::physical::geometry_revision(inputs, exchange)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Physical exchange geometry context changed".into(),
                    ));
                }
            }
            AnalysisJob::CompileCombinatorialRecombination {
                workspace,
                design,
                construct,
            } => {
                if crate::planning::combinatorial::inspect_multisite_revision(
                    design, construct, workspace,
                )? != self.revision
                {
                    return Err(Error::Format(
                        "Physical exchange compile context changed".into(),
                    ));
                }
            }
            AnalysisJob::BeginLibraryPrimerProposals { workspace, request }
            | AnalysisJob::ApplyLibraryPrimerProposals {
                workspace, request, ..
            } => {
                if crate::planning::combinatorial::primer_proposals::revision(workspace, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Library primer proposal source or request changed.".into(),
                    ));
                }
                if let AnalysisJob::ApplyLibraryPrimerProposals {
                    context_revision,
                    decisions,
                    ..
                } = &self.job
                {
                    if context_revision != &self.revision
                        || decisions.len() != request.matrix.rows.len()
                    {
                        return Err(Error::Format(
                            "Library primer proposal decisions or context changed.".into(),
                        ));
                    }
                }
            }
            AnalysisJob::AdvanceLibraryPrimerProposals {
                context_revision,
                index,
            }
            | AnalysisJob::InspectLibraryPrimerProposal {
                context_revision,
                index,
            } => {
                if context_revision != &self.revision
                    || *index >= crate::planning::combinatorial::MAX_SELECTED
                {
                    return Err(Error::Format(
                        "Library primer proposal row or context changed.".into(),
                    ));
                }
            }
            AnalysisJob::PreviewAnnotationMerge { molecule, request }
            | AnalysisJob::ApplyAnnotationMerge { molecule, request } => {
                if crate::sequence::annotations::merge::revision(molecule, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "annotation merge source/settings context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessDesignConsensus { workspace, request } => {
                if crate::alignment::design_consensus::revision(workspace, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Design/consensus source or settings context changed".into(),
                    ));
                }
            }
            AnalysisJob::Align {
                molecule,
                query,
                options,
            } => {
                let expected = crate::alignment::review::revision(
                    molecule,
                    query,
                    &crate::alignment::review::Options::Stored(*options),
                )?;
                if expected != self.revision {
                    return Err(Error::Format(
                        "Pairwise alignment sources/settings context changed".into(),
                    ));
                }
            }
            AnalysisJob::CompareSequences {
                reference,
                query,
                options,
            } => {
                if crate::alignment::review::revision(reference, query, options)? != self.revision {
                    return Err(Error::Format(
                        "Pairwise comparison sources/settings context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessScreeningStrategy { request } => {
                if crate::cloning::screening::revision(request)? != self.revision {
                    return Err(Error::Format(
                        "Screening source/settings context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessConstructCausalQc { workspace, request } => {
                if crate::construct_qc::causal::revision(workspace, request)? != self.revision {
                    return Err(Error::Format(
                        "Causal construct-QC workspace/request context changed".into(),
                    ));
                }
            }
            AnalysisJob::ListVectorClassProfiles => {
                if crate::construct_qc::vector_class::catalogue_revision()? != self.revision {
                    return Err(Error::Format(
                        "Vector-class catalogue context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessVectorClass { molecule, request } => {
                if crate::construct_qc::vector_class::revision(molecule, request)? != self.revision
                {
                    return Err(Error::Format(
                        "Vector-class source/declaration context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessIvtLinearization { molecule, request } => {
                if crate::cloning::restriction::ivt_linearization::revision(molecule, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "IVT linearization source/declaration context changed".into(),
                    ));
                }
            }
            AnalysisJob::AnalyzeBaseEditing { molecule, request } => {
                if crate::sequence::crispr::base_editing::revision(molecule, request)?
                    != self.revision
                {
                    return Err(Error::Format(
                        "Base-editing source/declaration context changed".into(),
                    ));
                }
            }
            AnalysisJob::ListIvtProfiles => {
                if crate::rna_chemistry::ivt::catalogue_revision()
                    .map_err(|error| Error::Format(error.to_string()))?
                    != self.revision
                {
                    return Err(Error::Format(
                        "IVT profile catalogue context changed".into(),
                    ));
                }
            }
            AnalysisJob::AssessIvtTemplate { molecule, request } => {
                if crate::rna_chemistry::ivt::revision(molecule, request)
                    .map_err(|error| Error::Format(error.to_string()))?
                    != self.revision
                {
                    return Err(Error::Format(
                        "IVT source/declaration context changed".into(),
                    ));
                }
            }
            AnalysisJob::AnalyzeConstructQc { molecule, options } => {
                if crate::construct_qc::revision(molecule, options)? != self.revision {
                    return Err(Error::Format("Construct QC source/options differ".into()));
                }
            }
            AnalysisJob::InspectAssemblyStandard { request } => {
                if crate::cloning::assembly::standards::revision(request)? != self.revision {
                    return Err(Error::Format("Assembly-standard request differs".into()));
                }
            }
            AnalysisJob::SearchOligoCollection { request } => {
                if crate::cloning::pcr::collection_binding::revision(request)? != self.revision {
                    return Err(Error::Format("Oligo collection request differs".into()));
                }
            }
            AnalysisJob::AssessRestrictionConditions { selection, options } => {
                let catalog = crate::cloning::restriction::catalog::builtin_catalog()?;
                if crate::cloning::restriction::conditions::revision(&catalog, selection, options)?
                    != self.revision
                {
                    return Err(Error::Format("Restriction reaction context differs".into()));
                }
            }
            AnalysisJob::InversePcr {
                molecule,
                target,
                origin,
                options,
            } => {
                crate::cloning::pcr::mutagenesis::inverse_pcr_revision(
                    molecule,
                    target,
                    origin.as_ref(),
                    options,
                )?;
            }

            AnalysisJob::PreviewProtocolLayout { workspace, request }
            | AnalysisJob::CaptureProtocolLayout { workspace, request } => {
                crate::output::layout::preview_revision(workspace, request)?;
            }
            AnalysisJob::PreviewProtocolQuantities { workspace, request }
            | AnalysisJob::CaptureProtocolQuantities { workspace, request } => {
                crate::output::quantities::preview_revision(workspace, request)?;
            }
            AnalysisJob::ListTopoGraphs { workspace } => {
                crate::cloning::topo::graph_history::list_revision(workspace)?;
            }
            AnalysisJob::CaptureTopoGraph { workspace, request } => {
                crate::cloning::topo::graph_history::preflight(workspace, request)?;
            }
            AnalysisJob::InspectTopoGraph {
                workspace,
                selection,
            } => {
                crate::cloning::topo::graph_history::inspect_revision(workspace, selection)?;
            }
            AnalysisJob::ListProtocolQuantities { workspace } => {
                crate::output::quantities::list_revision(workspace)?;
            }
            AnalysisJob::OpenProtocolQuantities {
                workspace,
                quantity_hash,
            } => {
                crate::output::quantities::open_revision(workspace, quantity_hash)?;
            }
            AnalysisJob::ExportProtocolQuantities {
                workspace,
                quantity_hash,
                format,
            } => {
                crate::output::quantities::export_revision(workspace, quantity_hash, *format)?;
            }

            AnalysisJob::ExportProtocolLayout {
                workspace,
                layout_hash,
                format,
            } => {
                crate::output::layout::export_revision(workspace, layout_hash, *format)?;
            }

            AnalysisJob::InspectMaterialOrigin {
                workspace,
                event,
                selection,
            } => {
                crate::material::run::material_inspection_revision(workspace, event, selection)?;
            }
            AnalysisJob::MaterialPcrDocuments {
                molecule,
                origin,
                forward,
                reverse,
                template_strand,
            } => {
                crate::cloning::pcr::material::revision(
                    molecule,
                    origin,
                    forward,
                    reverse,
                    *template_strand,
                )?;
            }
            AnalysisJob::PrepareMaterialPcrOutputs { origin, request } => {
                crate::cloning::pcr::material::outputs_revision(origin, request)?;
            }
            AnalysisJob::ReviewSequenceExport { molecule, format }
            | AnalysisJob::PrepareSequenceExport {
                molecule, format, ..
            } => {
                crate::formats::sequence::export::revision(molecule, format)?;
            }
            AnalysisJob::ExportScfTrace { molecule, options } => {
                crate::formats::scf::document_revision(molecule, options)?;
            }
            AnalysisJob::InspectMaterialMismatchPcr {
                source,
                origin,
                forward,
                reverse,
                options,
            } => {
                crate::material::derivation::pcr::mismatch_pcr_preview_revision(
                    source, origin, forward, reverse, options,
                )?;
            }
            AnalysisJob::InspectMaterialRepair {
                source,
                origin,
                method,
            } => {
                crate::material::derivation::end_repair::repair_preview_revision(
                    source, origin, *method,
                )?;
            }
            AnalysisJob::InspectMaterialOverlapExtension {
                workspace,
                source,
                origin,
                preparation,
            } => {
                crate::material::derivation::overlap_extension::overlap_extension_preview_revision(
                    workspace,
                    source,
                    origin,
                    preparation,
                )?;
            }
            AnalysisJob::InspectMaterialTerminalProcessing {
                workspace,
                source,
                origin,
                action,
            } => {
                crate::material::derivation::terminal::terminal_processing_preview_revision(
                    workspace, source, origin, action,
                )?;
            }
            AnalysisJob::InspectMaterialAnnealedOligos {
                workspace,
                top,
                bottom,
                options,
            } => {
                crate::material::derivation::annealing::annealed_oligos_preview_revision(
                    workspace, top, bottom, options,
                )?;
            }
            AnalysisJob::AnalyzeAlignmentAntibody {
                alignment,
                source,
                options,
                limits,
                selection,
            } => {
                crate::protein::antibody_alignment::request_revision(
                    alignment, source, options, limits, selection,
                )?;
            }
            AnalysisJob::AnalyzeAntibody {
                molecule,
                options,
                limits,
                selection,
            } => {
                crate::antibody_numbering::domain_tracks::request_revision(
                    molecule, options, limits, selection,
                )
                .map_err(|e| Error::Format(e.to_string()))?;
            }
            AnalysisJob::ScreenProteinLiabilities { molecule, options } => {
                crate::protein_liabilities::request_revision(molecule, options)
                    .map_err(|e| Error::Format(e.to_string()))?;
            }
            AnalysisJob::AnalyzeRnaChemistry {
                molecule,
                declaration,
            } => {
                crate::rna_chemistry::declaration_revision(molecule, declaration)
                    .map_err(|e| Error::Format(e.to_string()))?;
            }
            AnalysisJob::PrepareStructure {
                bytes,
                format,
                selection,
            } => {
                crate::protein::structure::revision(bytes, *format, selection)?;
            }
            AnalysisJob::FindSimilarSequences {
                query,
                subjects,
                options,
            } => {
                crate::sequence::similarity::preflight(query, subjects, options)?;
            }
            AnalysisJob::InstallMaterialDerivation { workspace, request } => {
                crate::material::derivation::preflight(workspace, request)?;
            }
            AnalysisJob::InstallTopoGraphComponent {
                workspace,
                graph,
                selection,
                options,
                name,
            } => {
                crate::material::derivation::Derivation::topo_graph_install_revision(
                    workspace, graph, selection, options, name,
                )?;
            }
            AnalysisJob::PrepareSavedRunReview { workspace, run_id } => {
                crate::material::review::request_revision(workspace, run_id)?;
            }
            AnalysisJob::PrepareImageEvidence {
                name,
                association,
                original,
            } => {
                if original.is_empty()
                    || original.len() > crate::documents::image_evidence::MAX_SOURCE_BYTES
                {
                    return Err(Error::TooLarge);
                }
                let hash = blake3::hash(original).to_hex().to_string();
                if association.preparation_revision(name, &hash)? != self.revision {
                    return Err(Error::Format("Image preparation context differs".into()));
                }
            }
            AnalysisJob::ReopenImageEvidence { prepared } => {
                if prepared.summary()?.reopen_revision()? != self.revision {
                    return Err(Error::Format("Image reopening context differs".into()));
                }
            }
            AnalysisJob::RenderMap { request } => request.validate()?,
            AnalysisJob::RenderGelImage { request } => {
                if request.revision()? != self.revision {
                    return Err(Error::Format("Gel image request context differs".into()));
                }
            }
            AnalysisJob::MaterializeMaterialDigestFragment { source, request } => {
                request.revision(source)?;
            }
            AnalysisJob::InspectMaterialDigest {
                source_role,
                source,
                origin,
                selection,
                options,
            } => {
                crate::material::derivation::digest::digest_inspection_revision(
                    source_role,
                    source,
                    origin,
                    selection,
                    options,
                )?;
            }

            AnalysisJob::InspectTopoRun {
                inputs,
                template,
                task,
            } => {
                crate::cloning::topo::run_preparation::preflight(inputs, template.as_ref(), task)?;
            }
            AnalysisJob::PreviewAnnealingRecipe {
                inputs,
                target,
                recipe,
                policy,
            } => {
                if inputs.len() > crate::cloning::assembly::recipe::MAX_ROWS {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|input| (input.id.as_str(), &input.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::recipe::annealing_source_preflight(
                    &sources, target, recipe, policy,
                )?;
            }
            AnalysisJob::PreviewHomologyRecipe {
                inputs,
                target,
                recipe,
                policy,
            } => {
                if inputs.len() > crate::cloning::assembly::recipe::MAX_ROWS {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|input| (input.id.as_str(), &input.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::recipe::homology_source_preflight(
                    &sources, target, recipe, policy,
                )?;
            }
            AnalysisJob::DesignEditedOverlapPrimers {
                inputs,
                request,
                workspace,
            } => {
                if inputs.len() > 32 {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|input| (input.id.as_str(), &input.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::edited_primers::source_preflight(
                    &sources,
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::DesignOverlapExtensionPrimers {
                source,
                request,
                workspace,
            } => {
                crate::cloning::overlap::extension::primers::preflight(
                    source,
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::InspectOverlapExtensionDigest {
                source,
                origin,
                request,
                workspace,
            } => {
                crate::cloning::overlap::extension::digest::source_preflight(
                    source,
                    origin.as_ref(),
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::InspectMismatchPcrDigest {
                molecule,
                origin,
                request,
                workspace,
            } => {
                crate::cloning::pcr::mismatch_digest::source_preflight(
                    molecule,
                    origin.as_ref(),
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::BuildAssemblyIntent {
                inputs,
                request,
                workspace,
            } => {
                if inputs.len() > 32 {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|i| (i.id.as_str(), &i.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::intent::preflight(&sources, request, workspace.as_ref())?;
            }
            AnalysisJob::BuildEditedAssemblyIntent {
                inputs,
                base,
                edits,
                workspace,
            } => {
                if inputs.len() > 32 {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|i| (i.id.as_str(), &i.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::junction_edit::intent_preflight(
                    &sources,
                    base,
                    edits,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::BuildContributionEditIntent {
                inputs,
                request,
                workspace,
            } => {
                if inputs.len() > 32 {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|i| (i.id.as_str(), &i.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::edit_intent::source_preflight(
                    &sources,
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::BuildSubstitutedAssemblyIntent {
                inputs,
                request,
                workspace,
            } => {
                if inputs.len() > 32 {
                    return Err(Error::TooLarge);
                }
                let sources = inputs
                    .iter()
                    .map(|i| (i.id.as_str(), &i.molecule))
                    .collect::<Vec<_>>();
                crate::cloning::assembly::substitution_intent::source_preflight(
                    &sources,
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::InspectRunCatalogRestriction {
                source_role,
                molecule,
                origin,
                selection,
                options,
            } => {
                let catalog = crate::cloning::restriction::catalog::builtin_catalog()?;
                crate::cloning::restriction::run_digest::source_preflight(
                    &catalog,
                    selection,
                    source_role,
                    molecule,
                    origin,
                    options,
                )?;
            }
            AnalysisJob::InspectMaterialPcrDigest {
                molecule,
                origin,
                request,
                workspace,
            } => {
                crate::cloning::pcr::digest::preflight_from_material(
                    molecule, origin, request, workspace,
                )?;
            }
            AnalysisJob::InspectRunMaterial {
                workspace,
                event,
                selection,
            } => {
                crate::material::run::inspection_revision(workspace, event, selection)?;
            }
            AnalysisJob::InspectPcrDigest { molecule, request } => {
                crate::cloning::pcr::digest::source_preflight(molecule, request)?;
            }
            AnalysisJob::PreviewTailingRecipe {
                inputs,
                target,
                recipe,
            } => {
                crate::cloning::ligation::tailing_recipe::preflight(inputs, target, recipe)?;
            }
            AnalysisJob::InspectCombinatorialMultiSite {
                workspace,
                design,
                construct,
            } => {
                crate::planning::combinatorial::inspect_multisite_revision(
                    design, construct, workspace,
                )?;
            }
            AnalysisJob::SimulateMultiSiteRecombination { inputs, request } => {
                crate::cloning::recombination::multisite::preflight(inputs, request)?;
            }
            AnalysisJob::ProjectMultiSiteRecombination {
                inputs,
                request,
                selection,
            } => {
                crate::cloning::recombination::multisite::product_revision(
                    inputs, request, selection,
                )?;
            }
            AnalysisJob::CheckMultiSiteRecombination {
                inputs,
                request,
                selection,
                target,
            } => {
                crate::cloning::recombination::multisite::check_revision(
                    inputs, request, selection, target,
                )?;
            }
            AnalysisJob::ProcessTopoActions { inputs, request } => {
                crate::cloning::topo::actions::preflight(inputs, request)?
            }

            AnalysisJob::ListLigationProfiles => {
                crate::cloning::ligation::profiles::catalog_revision()?;
            }
            AnalysisJob::ScorePublishedLigation {
                profile,
                ends,
                physical_competitors,
            } => {
                crate::cloning::ligation::profiles::score_revision_with_competitors(
                    profile,
                    ends,
                    physical_competitors,
                )?;
            }
            AnalysisJob::ScoreLigationCompetition {
                dataset,
                ends,
                physical_competitors,
            } => {
                crate::cloning::ligation::fidelity::competition_revision(
                    dataset,
                    ends,
                    physical_competitors,
                )?;
            }
            AnalysisJob::RankGoldenGateFusions { inputs, request } => {
                crate::cloning::golden_gate::fusion_rank::preflight(
                    &inputs
                        .iter()
                        .map(|i| (i.id.as_str(), &i.molecule))
                        .collect::<Vec<_>>(),
                    request,
                )?;
            }
            AnalysisJob::InspectDomestication { source, request }
            | AnalysisJob::ProposeDomestication { source, request }
            | AnalysisJob::CheckDomestication {
                source, request, ..
            } => {
                crate::cloning::golden_gate::domestication::preflight(source, request)?;
            }
            AnalysisJob::PrepareDomestication {
                input,
                request,
                workspace,
            } => {
                crate::cloning::golden_gate::domestication::preparation::preflight(
                    input,
                    request,
                    workspace.as_ref(),
                )?;
            }
            AnalysisJob::SearchGoldenGateFusions { inputs, request }
            | AnalysisJob::MaterializeGoldenGateFusions {
                inputs, request, ..
            } => {
                crate::cloning::golden_gate::fusion_design::preflight(
                    &inputs
                        .iter()
                        .map(|input| (input.id.as_str(), &input.molecule))
                        .collect::<Vec<_>>(),
                    request,
                )?;
            }
            AnalysisJob::ScoreLigationFidelity { dataset, ends } => {
                crate::cloning::ligation::fidelity::revision(dataset, ends)?;
            }
            AnalysisJob::BeginCombinatorialBatch { workspace, matrix } => {
                crate::planning::combinatorial::batch::begin_revision(workspace, matrix)?;
            }
            AnalysisJob::CaptureCombinatorialBatch {
                workspace,
                current_context,
            } => {
                crate::planning::combinatorial::batch::capture_revision(
                    workspace,
                    current_context,
                )?;
            }
            AnalysisJob::BeginCombinatorialRelease { workspace, request } => {
                crate::planning::combinatorial::release::preflight(workspace, request)?;
            }
            AnalysisJob::ExportCombinatorialOutputs {
                workspace,
                manifest_hash,
                options,
            } => {
                crate::planning::combinatorial::export::preflight(
                    workspace,
                    manifest_hash,
                    options,
                )?;
            }
            _ => {}
        }
        Ok(())
    }
    /// Frontend framing checks remain bounded and do not execute scientific code.
    pub fn encode(&self) -> Result<Vec<u8>, Error> {
        if self.revision.len() > 128 {
            return Err(Error::TooLarge);
        }
        let maximum = if matches!(
            self.job,
            AnalysisJob::ResolveCombinatorialPool { .. }
                | AnalysisJob::SaveCandidate { .. }
                | AnalysisJob::CaptureDocumentaryOrigins { .. }
                | AnalysisJob::SbolFile { .. }
                | AnalysisJob::CaptureDigestSetup { .. }
                | AnalysisJob::ImportPlanningFile { .. }
                | AnalysisJob::OligoFile { .. }
                | AnalysisJob::ImportSequenceFile { .. }
                | AnalysisJob::ExportSequenceFile { .. }
                | AnalysisJob::ExportWorkflowProtocol { .. }
                | AnalysisJob::WorkflowCatalogDigest { .. }
                | AnalysisJob::WorkflowMethodStage { .. }
                | AnalysisJob::WorkflowPrimers { .. }
                | AnalysisJob::WorkflowEnzymes { .. }
                | AnalysisJob::WorkflowAuthoring { .. }
                | AnalysisJob::WorkflowCapture { .. }
                | AnalysisJob::WorkflowProducts { .. }
                | AnalysisJob::ResolveWorkflow { .. }
                | AnalysisJob::LoadWorkflow { .. }
                | AnalysisJob::SaveWorkflow { .. }
                | AnalysisJob::ExportSbolLibraryDesign { .. }
                | AnalysisJob::ExportSbolSelectedLibrary { .. }
                | AnalysisJob::ExportSbolImplementation { .. }
                | AnalysisJob::PreviewAnnotationMerge { .. }
                | AnalysisJob::ApplyAnnotationMerge { .. }
                | AnalysisJob::AssessConstructCausalQc { .. }
                | AnalysisJob::SaveWorkspace { .. }
                | AnalysisJob::SimulateTopo { .. }
                | AnalysisJob::InspectTopoOrientations { .. }
                | AnalysisJob::ProjectTopoProduct { .. }
                | AnalysisJob::CheckTopoTarget { .. }
                | AnalysisJob::ProcessTopoActions { .. }
                | AnalysisJob::ListTopoGraphs { .. }
                | AnalysisJob::CaptureTopoGraph { .. }
                | AnalysisJob::InspectTopoGraph { .. }
                | AnalysisJob::BuildAssemblyIntent { .. }
                | AnalysisJob::BuildEditedAssemblyIntent { .. }
                | AnalysisJob::BuildSubstitutedAssemblyIntent { .. }
                | AnalysisJob::BuildContributionEditIntent { .. }
                | AnalysisJob::LoadWorkspace { .. }
                | AnalysisJob::RecordCloningRun { .. }
                | AnalysisJob::ReplayCloningRun { .. }
                | AnalysisJob::LoadRunEvidence { .. }
                | AnalysisJob::FinalizeCloningOutputs { .. }
                | AnalysisJob::CaptureReadCheck { .. }
                | AnalysisJob::ReplayReadCheck { .. }
                | AnalysisJob::PreviewReadReview { .. }
                | AnalysisJob::CommitReadReview { .. }
                | AnalysisJob::InstallDigestFragment { .. }
                | AnalysisJob::InstallCatalogDigestFragment { .. }
                | AnalysisJob::BeginCombinatorialBatch { .. }
                | AnalysisJob::BeginSequenceMigration { .. }
                | AnalysisJob::ApplySequenceMigration { .. }
                | AnalysisJob::BeginLibraryPrimerProposals { .. }
                | AnalysisJob::CompileCombinatorialRecombination { .. }
                | AnalysisJob::ProjectAssemblyRoute { .. }
                | AnalysisJob::AnalyzePrimerPool { .. }
                | AnalysisJob::InspectSnapGeneSource { .. }
                | AnalysisJob::CompileProteinDesign { .. }
                | AnalysisJob::ExportProteinDesign { .. }
                | AnalysisJob::ApplyLibraryPrimerProposals { .. }
                | AnalysisJob::CaptureCombinatorialBatch { .. }
                | AnalysisJob::BeginCombinatorialRelease { .. }
                | AnalysisJob::FinishCombinatorialRelease { .. }
                | AnalysisJob::ExportCombinatorialOutputs { .. }
                | AnalysisJob::InspectCombinatorialMultiSite { .. }
                | AnalysisJob::InspectRunMaterial { .. }
                | AnalysisJob::PreviewAnnealingRecipe { .. }
                | AnalysisJob::DesignEditedOverlapPrimers { .. }
                | AnalysisJob::DesignOverlapExtensionPrimers { .. }
                | AnalysisJob::InspectMaterialPcrDigest { .. }
                | AnalysisJob::InspectMismatchPcrDigest { .. }
                | AnalysisJob::InspectOverlapExtensionDigest { .. }
                | AnalysisJob::InspectTopoRun { .. }
                | AnalysisJob::PrepareDomestication { .. }
                | AnalysisJob::InspectMaterialOrigin { .. }
                | AnalysisJob::MaterialPcrDocuments { .. }
                | AnalysisJob::PrepareMaterialPcrOutputs { .. }
                | AnalysisJob::ReviewSequenceExport { .. }
                | AnalysisJob::PrepareSequenceExport { .. }
                | AnalysisJob::InspectMaterialMismatchPcr { .. }
                | AnalysisJob::InspectMaterialRepair { .. }
                | AnalysisJob::InstallMaterialDerivation { .. }
                | AnalysisJob::InstallTopoGraphComponent { .. }
                | AnalysisJob::InspectHierarchicalFusion { .. }
                | AnalysisJob::MaterializeHierarchicalFusion { .. }
                | AnalysisJob::InspectMaterialOverlapExtension { .. }
                | AnalysisJob::InspectMaterialTerminalProcessing { .. }
                | AnalysisJob::InspectMaterialAnnealedOligos { .. }
                | AnalysisJob::FindSimilarSequences { .. }
                | AnalysisJob::InspectMaterialDigest { .. }
                | AnalysisJob::PredictPinnedGel { .. }
                | AnalysisJob::MaterializeMaterialDigestFragment { .. }
                | AnalysisJob::PrepareSavedRunReview { .. }
                | AnalysisJob::PreviewProtocolLayout { .. }
                | AnalysisJob::CaptureProtocolLayout { .. }
                | AnalysisJob::ExportProtocolLayout { .. }
                | AnalysisJob::InspectLinkedTranslation { .. }
                | AnalysisJob::ExportLinkedTranslation { .. }
                | AnalysisJob::PreviewProtocolQuantities { .. }
                | AnalysisJob::CaptureProtocolQuantities { .. }
                | AnalysisJob::OpenProtocolQuantities { .. }
                | AnalysisJob::ExportProtocolQuantities { .. }
                | AnalysisJob::ListProtocolQuantities { .. }
                | AnalysisJob::ProposeControlConstructs { .. }
                | AnalysisJob::ExportControlConstructs { .. }
        ) {
            MAX_WORKSPACE_MESSAGE_BYTES
        } else {
            MAX_IMPORT_BYTES
        };
        let encoded = encode_with_limit(b"CGQ\0", self, maximum);
        match encoded {
            Err(Error::TooLarge)
                if matches!(
                    self.job,
                    AnalysisJob::PrepareTraceDisplay { .. } | AnalysisJob::ExportScfTrace { .. }
                ) =>
            {
                Err(Error::Unsupported(
                    "trace document and worker framing exceed the ordinary 32 MiB request limit"
                        .into(),
                ))
            }
            other => other,
        }
    }
}

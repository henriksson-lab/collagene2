//! Source-bound native file operations shared by upload, paste and export controls.
use crate::platform::analysis;
use collagene_core::{
    formats::sequence::{
        ImportReport,
        file_service::{ExportProfile, ExportRequest, ImportOutcome, ImportProfile, ImportRequest},
    },
    protocol::{
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::Molecule;
use leptos::prelude::*;
use std::cell::Cell;
use wasm_bindgen_futures::spawn_local;
thread_local! { static NEXT: Cell<u32> = const { Cell::new(1) }; }
fn next_id() -> u32 {
    NEXT.with(|next| {
        let id = next.get();
        next.set(id.wrapping_add(1));
        id
    })
}

pub async fn import(
    bytes: Vec<u8>,
    filename: String,
    profile: ImportProfile,
    alive: std::sync::Arc<std::sync::atomic::AtomicBool>,
) -> Result<ImportOutcome, String> {
    let request = ImportRequest {
        bytes,
        filename,
        profile,
    };
    let revision = request.revision().map_err(|e| e.to_string())?;
    let reply = analysis::analyze_cancellable(
        Request {
            id: next_id(),
            revision: revision.clone(),
            job: AnalysisJob::ImportSequenceFile { request },
        },
        alive,
    )
    .await?;
    match reply.result {
        AnalysisResult::SequenceFileImported(value) => {
            value
                .validate_binding(&revision)
                .map_err(|e| e.to_string())?;
            Ok(value.outcome)
        }
        AnalysisResult::Error(error) => Err(error),
        _ => Err("Unexpected sequence import response.".into()),
    }
}
pub async fn import_text(
    text: String,
    alive: std::sync::Arc<std::sync::atomic::AtomicBool>,
) -> Result<ImportReport, String> {
    match import(
        text.into_bytes(),
        "Pasted sequence".into(),
        ImportProfile::Text,
        alive,
    )
    .await?
    {
        ImportOutcome::Imported(report) => Ok(report),
        ImportOutcome::Review(_) => Err("Unexpected sequence import review.".into()),
    }
}
pub async fn import_fastq(
    bytes: Vec<u8>,
    encoding: collagene_core::formats::oligos::QualityEncoding,
    alive: std::sync::Arc<std::sync::atomic::AtomicBool>,
) -> Result<ImportReport, String> {
    match import(
        bytes,
        "FASTQ reads".into(),
        ImportProfile::Fastq { encoding },
        alive,
    )
    .await?
    {
        ImportOutcome::Imported(report) => Ok(report),
        ImportOutcome::Review(_) => Err("Unexpected FASTQ review.".into()),
    }
}
pub async fn oligo(
    request: collagene_core::formats::sequence::oligo_service::Request,
) -> Result<collagene_core::formats::sequence::oligo_service::Outcome, String> {
    let revision = request.revision().map_err(|e| e.to_string())?;
    let response = analysis::analyze(Request {
        id: next_id(),
        revision: revision.clone(),
        job: AnalysisJob::OligoFile { request },
    })
    .await?;
    match response.result {
        AnalysisResult::OligoFile(value) => {
            value
                .validate_receipt(&revision)
                .map_err(|e| e.to_string())?;
            Ok(value.outcome)
        }
        AnalysisResult::Error(error) => Err(error),
        _ => Err("Unexpected oligo file response.".into()),
    }
}
pub async fn export(
    molecule: Molecule,
    profile: ExportProfile,
    sources: collagene_core::formats::original::source::Files,
) -> Result<analysis::PreparedArtifact, String> {
    let source_revision = molecule.revision();
    let request = ExportRequest {
        molecule,
        profile,
        sources,
    };
    let revision = request.revision().map_err(|e| e.to_string())?;
    let artifact = analysis::prepare_artifact(Request {
        id: next_id(),
        revision: revision.clone(),
        job: AnalysisJob::ExportSequenceFile { request },
    })
    .await?;
    if artifact.metadata().context_revision.as_str() != revision
        || artifact.metadata().source_revision.as_str() != source_revision
    {
        return Err("Export source changed.".into());
    }
    Ok(artifact)
}
pub fn download(
    molecule: Molecule,
    profile: ExportProfile,
    sources: collagene_core::formats::original::source::Files,
    guard: Callback<(), Result<(), String>>,
    message: RwSignal<String>,
) {
    spawn_local(async move {
        let result = async {
            guard.run(())?;
            let artifact = export(molecule, profile, sources).await?;
            guard.run(())?;
            let warnings = artifact
                .metadata()
                .warnings
                .iter()
                .map(|s| s.as_str())
                .collect::<Vec<_>>()
                .join(" ");
            artifact.save(move || guard.run(())).await?;
            Ok::<_, String>(warnings)
        }
        .await;
        if message.try_get_untracked().is_some() {
            match result {
                Ok(notice) => message.set(notice),
                Err(error) => message.set(error),
            }
        }
    });
}

pub fn download_oligo(
    request: collagene_core::formats::sequence::oligo_service::Request,
    guard: Callback<(), Result<(), String>>,
    message: RwSignal<String>,
) {
    spawn_local(async move {
        let result = async {
            guard.run(())?;
            let revision = request.revision().map_err(|e| e.to_string())?;
            let artifact = analysis::prepare_artifact(Request {
                id: next_id(),
                revision: revision.clone(),
                job: AnalysisJob::OligoFile { request },
            })
            .await?;
            if artifact.metadata().context_revision.as_str() != revision {
                return Err("Oligo export source changed.".into());
            }
            let warnings = artifact
                .metadata()
                .warnings
                .iter()
                .map(|s| s.as_str())
                .collect::<Vec<_>>()
                .join(" ");
            artifact.save(move || guard.run(())).await?;
            Ok::<_, String>(warnings)
        }
        .await;
        if message.try_get_untracked().is_some() {
            match result {
                Ok(notice) => message.set(notice),
                Err(error) => message.set(error),
            }
        }
    });
}

pub async fn import_planning(
    bytes: Vec<u8>,
    alive: std::sync::Arc<std::sync::atomic::AtomicBool>,
) -> Result<collagene_core::formats::sequence::file_service::PlanningInput, String> {
    let revision = blake3::hash(&bytes).to_hex().to_string();
    let response = analysis::analyze_cancellable(
        Request {
            id: next_id(),
            revision: revision.clone(),
            job: AnalysisJob::ImportPlanningFile { bytes },
        },
        alive,
    )
    .await?;
    match response.result {
        AnalysisResult::PlanningFileImported(value) => {
            value
                .validate_receipt(&revision)
                .map_err(|e| e.to_string())?;
            Ok(value.input)
        }
        AnalysisResult::Error(error) => Err(error),
        _ => Err("Unexpected planning file response.".into()),
    }
}

pub async fn sbol(
    request: collagene_core::formats::sequence::sbol_service::Request,
) -> Result<collagene_core::formats::sequence::sbol_service::Outcome, String> {
    let revision = request.revision().map_err(|e| e.to_string())?;
    let response = analysis::analyze(Request {
        id: next_id(),
        revision: revision.clone(),
        job: AnalysisJob::SbolFile { request },
    })
    .await?;
    match response.result {
        AnalysisResult::SbolFile(value) => {
            value
                .validate_receipt(&revision)
                .map_err(|e| e.to_string())?;
            Ok(value.outcome)
        }
        AnalysisResult::Error(error) => Err(error),
        _ => Err("Unexpected SBOL response.".into()),
    }
}
pub async fn prepare_sbol(
    request: collagene_core::formats::sequence::sbol_service::Request,
) -> Result<analysis::PreparedArtifact, String> {
    let revision = request.revision().map_err(|e| e.to_string())?;
    let artifact = analysis::prepare_artifact(Request {
        id: next_id(),
        revision: revision.clone(),
        job: AnalysisJob::SbolFile { request },
    })
    .await?;
    if artifact.metadata().context_revision.as_str() != revision {
        return Err("SBOL export source changed.".into());
    }
    Ok(artifact)
}
pub fn download_sbol(
    request: collagene_core::formats::sequence::sbol_service::Request,
    guard: Callback<(), Result<(), String>>,
    message: RwSignal<String>,
) {
    spawn_local(async move {
        let result = async {
            guard.run(())?;
            let artifact = prepare_sbol(request).await?;
            artifact.save(move || guard.run(())).await
        }
        .await;
        if message.try_get_untracked().is_some() {
            if let Err(error) = result {
                message.set(error);
            }
        }
    });
}

pub fn download_candidate(
    candidate: collagene_core::documents::transfer::Candidate,
    guard: Callback<(), Result<(), String>>,
    message: RwSignal<String>,
) {
    spawn_local(async move {
        let result = async {
            guard.run(())?;
            candidate
                .validate_receipt()
                .map_err(|error| error.to_string())?;
            let revision = candidate.plan_revision.clone();
            let artifact = analysis::prepare_artifact(Request {
                id: next_id(),
                revision: revision.clone(),
                job: AnalysisJob::SaveCandidate { candidate },
            })
            .await?;
            if artifact.metadata().context_revision.as_str() != revision
                || artifact.metadata().source_revision.as_str() != revision
            {
                return Err("Candidate export source changed.".into());
            }
            artifact.save(move || guard.run(())).await
        }
        .await;
        if message.try_get_untracked().is_some() {
            if let Err(error) = result {
                message.set(error);
            }
        }
    });
}

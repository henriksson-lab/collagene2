//! Explicit, source-bound extraction of supported generated artifacts.
use collagene_analysis_transport::{ArtifactMetadata, ErrorCode, MAX_ARTIFACT_BYTES};
use collagene_core::protocol::{
    request::Request,
    response::Response,
    schema::{AnalysisJob, AnalysisResult},
};
use collagene_library_protocol::{Digest, Text};
pub struct Artifact {
    metadata: ArtifactMetadata,
    bytes: Vec<u8>,
}
pub(crate) struct Admission {
    id: u32,
    context: String,
    source: String,
    filename: String,
    kind: Kind,
}
enum Kind {
    Sequence,
    Oligo,
    Sbol,
    PlanOligos {
        plan: String,
    },
    Map,
    Pdf {
        plan: String,
    },
    Html,
    WorkflowProtocol {
        format: collagene_core::output::workflow_protocol::Format,
    },
}
pub(crate) enum Rejection {
    Code(ErrorCode),
    Message(String),
}
impl From<ErrorCode> for Rejection {
    fn from(value: ErrorCode) -> Self {
        Self::Code(value)
    }
}
impl Admission {
    pub(crate) fn decode(frame: &[u8]) -> Result<Self, ErrorCode> {
        let request = Request::decode(frame).map_err(|_| ErrorCode::Invalid)?;
        let (source, filename, kind) = match request.job {
            AnalysisJob::SaveCandidate { candidate } => {
                (candidate.plan_revision, String::new(), Kind::Sequence)
            }
            AnalysisJob::ExportSequenceFile { request } => {
                (request.molecule.revision(), String::new(), Kind::Sequence)
            }
            AnalysisJob::SaveWorkflow { workflow } => (
                workflow.fingerprint().map_err(|_| ErrorCode::Invalid)?,
                workflow.name,
                Kind::Sequence,
            ),
            AnalysisJob::OligoFile { request } => match request {
                collagene_core::formats::sequence::oligo_service::Request::Original { table }
                | collagene_core::formats::sequence::oligo_service::Request::Export {
                    table, ..
                } => (table.source_blake3, String::new(), Kind::Oligo),
                _ => return Err(ErrorCode::Invalid),
            },
            AnalysisJob::SbolFile { request } => match request {
                collagene_core::formats::sequence::sbol_service::Request::Export {
                    molecule,
                    ..
                } => (molecule.revision(), String::new(), Kind::Sbol),
                collagene_core::formats::sequence::sbol_service::Request::Retained {
                    bytes,
                    ..
                } => (
                    Digest::of(&bytes).as_str().to_string(),
                    String::new(),
                    Kind::Sbol,
                ),
                _ => return Err(ErrorCode::Invalid),
            },
            AnalysisJob::ExportPlanOligos {
                target,
                plan,
                delimiter,
                ..
            } => (
                target.revision(),
                match delimiter {
                    collagene_core::formats::oligos::Delimiter::Comma => "cloning-primers.csv",
                    collagene_core::formats::oligos::Delimiter::Tab => "cloning-primers.tsv",
                }
                .into(),
                Kind::PlanOligos {
                    plan: plan.revision(),
                },
            ),
            AnalysisJob::RenderMap { request } => {
                let filename = collagene_core::output::map_export::filename(
                    &request.source.name,
                    &request.source_revision,
                    request.format,
                );
                (request.source_revision, filename, Kind::Map)
            }
            AnalysisJob::ExportWorkflowProtocol { workflow, format } => (
                workflow.fingerprint().map_err(|_| ErrorCode::Invalid)?,
                workflow.name,
                Kind::WorkflowProtocol { format },
            ),
            AnalysisJob::ExportProtocolPdf { target, plan } => (
                target.revision(),
                target.name,
                Kind::Pdf {
                    plan: plan.revision(),
                },
            ),
            AnalysisJob::ExportProtocolHtml { target, .. } => {
                (target.revision(), target.name, Kind::Html)
            }
            _ => return Err(ErrorCode::Invalid),
        };
        Ok(Self {
            id: request.id,
            context: request.revision,
            source,
            filename,
            kind,
        })
    }
    pub(crate) fn extract(self, frame: &[u8]) -> Result<Artifact, Rejection> {
        let response = Response::decode(frame).map_err(|_| ErrorCode::Invalid)?;
        if response.id != self.id || response.revision != self.context {
            return Err(ErrorCode::Invalid.into());
        }
        if let AnalysisResult::Error(message) = &response.result {
            return Err(Rejection::Message(message.clone()));
        }
        let (filename, mime, bytes, warnings) = match (self.kind, response.result) {
            (Kind::WorkflowProtocol { format }, AnalysisResult::SequenceFileExported(value)) => {
                value
                    .validate_binding(&self.context)
                    .map_err(|_| ErrorCode::Invalid)?;
                let (mime, extension) = match format {
                    collagene_core::output::workflow_protocol::Format::Html => {
                        ("text/html", ".html")
                    }
                    collagene_core::output::workflow_protocol::Format::Pdf => {
                        ("application/pdf", ".pdf")
                    }
                };
                if value.source_revision != self.source
                    || value.mime != mime
                    || !value.filename.ends_with(extension)
                {
                    return Err(ErrorCode::Invalid.into());
                }
                (value.filename, value.mime, value.bytes, value.warnings)
            }
            (Kind::Sequence, AnalysisResult::SequenceFileExported(value)) => {
                value
                    .validate_binding(&self.context)
                    .map_err(|_| ErrorCode::Invalid)?;
                if value.source_revision != self.source {
                    return Err(ErrorCode::Invalid.into());
                }
                (value.filename, value.mime, value.bytes, value.warnings)
            }
            (Kind::Oligo, AnalysisResult::OligoFile(receipt)) => {
                receipt
                    .validate_receipt(&self.context)
                    .map_err(|_| ErrorCode::Invalid)?;
                let collagene_core::formats::sequence::oligo_service::Outcome::Artifact(value) =
                    receipt.outcome
                else {
                    return Err(ErrorCode::Invalid.into());
                };
                if value.source_revision != self.source {
                    return Err(ErrorCode::Invalid.into());
                }
                (value.filename, value.mime, value.bytes, value.warnings)
            }
            (Kind::Sbol, AnalysisResult::SbolFile(receipt)) => {
                receipt
                    .validate_receipt(&self.context)
                    .map_err(|_| ErrorCode::Invalid)?;
                let collagene_core::formats::sequence::sbol_service::Outcome::Artifact(value) =
                    receipt.outcome
                else {
                    return Err(ErrorCode::Invalid.into());
                };
                if value.source_revision != self.source {
                    return Err(ErrorCode::Invalid.into());
                }
                (value.filename, value.mime, value.bytes, value.warnings)
            }
            (Kind::PlanOligos { plan }, AnalysisResult::PlanOligosExported(value)) => {
                value
                    .validate_binding(&self.context)
                    .map_err(|_| ErrorCode::Invalid)?;
                if value.report.target_revision != self.source || value.report.plan_revision != plan
                {
                    return Err(ErrorCode::Invalid.into());
                }
                if !value.report.complete {
                    let reason = value
                        .report
                        .unavailable
                        .first()
                        .cloned()
                        .unwrap_or_else(|| "Cloning primers are incomplete".into());
                    return Err(Rejection::Message(reason));
                }
                let mut warnings = value.report.warnings;
                warnings.extend(value.export.warnings);
                let mime = if self.filename.ends_with(".tsv") {
                    "text/tab-separated-values"
                } else {
                    "text/csv"
                };
                (
                    self.filename,
                    mime.into(),
                    value.export.text.into_bytes(),
                    warnings,
                )
            }
            (Kind::Map, AnalysisResult::MapExported(value)) => {
                value
                    .validate_binding(&self.source)
                    .map_err(|_| ErrorCode::Invalid)?;
                let (bytes, mime) = match value.image {
                    collagene_core::output::raster::Image::Svg(svg) => {
                        (svg.into_bytes(), "image/svg+xml")
                    }
                    collagene_core::output::raster::Image::Png(image) => (image.bytes, "image/png"),
                };
                (self.filename, mime.into(), bytes, value.warnings)
            }
            (Kind::Pdf { plan }, AnalysisResult::ProtocolPdf(value)) => {
                if value.target_revision != self.source
                    || value.plan_revision != plan
                    || value.engine_version != collagene_core::verification::ENGINE_VERSION
                    || value.pages == 0
                    || !value.bytes.starts_with(b"%PDF-")
                {
                    return Err(ErrorCode::Invalid.into());
                }
                (
                    format!("{}-protocol.pdf", self.filename),
                    "application/pdf".into(),
                    value.bytes,
                    value.warnings,
                )
            }
            (Kind::Html, AnalysisResult::ProtocolHtml(html)) => (
                format!("{}-protocol.html", self.filename),
                "text/html".into(),
                html.into_bytes(),
                vec![],
            ),
            _ => return Err(ErrorCode::Invalid.into()),
        };
        Artifact::new(self.context, self.source, filename, mime, bytes, warnings)
            .map_err(Into::into)
    }
}
impl Artifact {
    fn new(
        context: String,
        source: String,
        filename: String,
        mime: String,
        bytes: Vec<u8>,
        warnings: Vec<String>,
    ) -> Result<Self, ErrorCode> {
        if bytes.len() > MAX_ARTIFACT_BYTES || warnings.len() > 4096 {
            return Err(ErrorCode::Limit);
        }
        let filename = portable_name(&filename);
        let content_hash = Digest::of(&bytes);
        let identity = postcard::to_allocvec(&(
            &context,
            &source,
            &filename,
            &mime,
            &content_hash,
            &warnings,
        ))
        .map_err(|_| ErrorCode::Invalid)?;
        let metadata = ArtifactMetadata {
            id: Digest::of(&identity),
            content_hash,
            context_revision: Text::new(context).map_err(|_| ErrorCode::Limit)?,
            source_revision: Text::new(source).map_err(|_| ErrorCode::Limit)?,
            filename: Text::new(filename).map_err(|_| ErrorCode::Limit)?,
            mime: Text::new(mime).map_err(|_| ErrorCode::Limit)?,
            bytes: bytes.len() as u64,
            warnings: warnings
                .into_iter()
                .map(|w| Text::new(w).map_err(|_| ErrorCode::Limit))
                .collect::<Result<_, _>>()?,
        };
        metadata.validate().map_err(|_| ErrorCode::Invalid)?;
        Ok(Self { metadata, bytes })
    }
    pub fn metadata(&self) -> &ArtifactMetadata {
        &self.metadata
    }
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }
}
fn portable_name(name: &str) -> String {
    let (stem, extension) = name
        .rsplit_once('.')
        .filter(|(_, extension)| extension.len() <= 16)
        .unwrap_or((name, ""));
    let mut result = String::new();
    for value in stem.chars().map(|c| {
        if c.is_control() || "/\\:*?\"<>|".contains(c) {
            '_'
        } else {
            c
        }
    }) {
        if result.len() + value.len_utf8() > 220 {
            break;
        }
        result.push(value);
    }
    let stem = result.trim_matches([' ', '.']);
    let mut result = if stem.is_empty() {
        "export".into()
    } else {
        stem.to_string()
    };
    if !extension.is_empty() {
        result.push('.');
        result.extend(
            extension
                .chars()
                .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }),
        );
    }
    result
}

#[cfg(test)]
mod workflow_protocol_tests {
    use super::*;
    use collagene_analysis_transport::{Command, Outcome, SessionId};
    use collagene_core::{
        cloning::overlap::profiles::OverlapMethod,
        formats::sequence::file_service,
        output::workflow_protocol::Format,
        planning::workflow::{self, Builder, BuilderMethod, Placement, Workflow, overlap},
    };
    use collagene_library_protocol::Blob;
    use collagene_model::{Molecule, Topology};

    fn prepare(
        host: &crate::Host,
        workflow: Workflow,
        format: Format,
        session: SessionId,
    ) -> Outcome {
        let frame = Request {
            id: 8,
            revision: workflow.fingerprint().unwrap(),
            job: AnalysisJob::ExportWorkflowProtocol { workflow, format },
        }
        .encode()
        .unwrap();
        host.execute(
            "lab/member",
            &collagene_analysis_transport::Request {
                request_id: 1,
                session,
                command: Command::PrepareArtifact {
                    frame: Blob::new(frame).unwrap(),
                },
            },
        )
        .outcome
    }

    #[test]
    fn gibson_protocol_html_and_pdf_prepare_and_fetch_through_the_native_host() {
        let mut workflow = Workflow::new("Gibson construct".into());
        for seed in [731u64, 879] {
            let mut state = seed;
            let bases = (0..180)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    b"ACGT"[(state & 3) as usize] as char
                })
                .collect::<String>();
            workflow
                .capture(
                    &Molecule::dna(format!("Part {seed}"), &bases, Topology::Linear).unwrap(),
                    format!("doc{seed}"),
                    "event1".into(),
                    Some((25, 135)),
                    false,
                )
                .unwrap();
        }
        workflow.builder = Some(Builder {
            enabled: true,
            method: Some(BuilderMethod::Overlap(overlap::Settings::new(
                OverlapMethod::Gibson,
                20,
            ))),
            arrangement: workflow
                .components
                .iter()
                .enumerate()
                .map(|(index, component)| Placement::Component {
                    component: component.id.clone(),
                    reverse: index == 1,
                })
                .collect(),
            circular: true,
        });
        // Equal-length fragments need an explicit backbone for kit DNA ratios.
        if let Some(BuilderMethod::Overlap(settings)) = workflow
            .builder
            .as_mut()
            .and_then(|builder| builder.method.as_mut())
        {
            settings.backbone = Some(workflow.components[0].id.clone());
        }
        let resolved = workflow::resolve(workflow).unwrap();
        assert_eq!(
            resolved.assessment.status,
            collagene_core::planning::workflow::AssessmentStatus::MatchesBuilder
        );
        let workflow = resolved.workflow;
        for (index, format) in [Format::Html, Format::Pdf].into_iter().enumerate() {
            let host = crate::Host::default();
            let session = SessionId::new([index as u8 + 1; 16]).unwrap();
            let outcome = prepare(&host, workflow.clone(), format, session);
            let Outcome::Prepared(metadata) = outcome else {
                panic!(
                    "Gibson protocol must prepare through native artifact validation: {outcome:?}"
                )
            };
            let (extension, mime) = if format == Format::Html {
                (".html", "text/html")
            } else {
                (".pdf", "application/pdf")
            };
            assert!(metadata.filename.as_str().ends_with(extension));
            assert_eq!(metadata.mime.as_str(), mime);
            assert_eq!(
                metadata.source_revision.as_str(),
                workflow.fingerprint().unwrap()
            );
            let fetched = host.execute(
                "lab/member",
                &collagene_analysis_transport::Request {
                    request_id: 2,
                    session,
                    command: Command::FetchArtifact {
                        artifact: metadata.id.clone(),
                    },
                },
            );
            let Outcome::ArtifactBytes { artifact, bytes } = fetched.outcome else {
                panic!("Prepared protocol must download")
            };
            assert_eq!(artifact, metadata.id);
            assert_eq!(Digest::of(bytes.as_slice()), metadata.content_hash);
            assert_eq!(bytes.len() as u64, metadata.bytes);
            if format == Format::Html {
                let html = std::str::from_utf8(bytes.as_slice()).unwrap();
                for required in [
                    "Gibson construct",
                    "Gibson assembly 2× master mix",
                    "10 µL",
                    "50 °C",
                    "NEB Q5",
                    "Cycles",
                    "Sequence 5′→3′",
                ] {
                    assert!(
                        html.contains(required),
                        "Missing laboratory instruction: {required}"
                    );
                }
                assert!(!html.contains("Sequence and step checks passed"));
                assert!(!html.contains("Source identities"));
                assert!(!html.contains("Ta —"));
                assert!(html.contains("PCR of Part 731 (26–135)"));
                assert!(html.contains("https://tmcalculator.neb.com/"));
                for section in html.split("<section>").skip(1) {
                    let section = section.split("</section>").next().unwrap();
                    if section.contains("PCR of ") {
                        assert_eq!(section.matches("<th scope=\"col\">Cycles</th>").count(), 1);
                    }
                }
            } else {
                assert!(bytes.as_slice().starts_with(b"%PDF-"));
            }
        }
    }

    #[test]
    fn unfinished_protocol_reports_the_missing_design_instead_of_an_invalid_request_code() {
        let host = crate::Host::default();
        let Outcome::Rejected { message, .. } = prepare(
            &host,
            Workflow::new("New workflow".into()),
            Format::Html,
            SessionId::new([9; 16]).unwrap(),
        ) else {
            panic!("An unfinished design must return its actionable export error")
        };
        assert!(message.as_str().contains("Complete the workflow"));
    }

    #[test]
    fn workflow_protocol_extraction_rejects_a_foreign_format_or_source() {
        let workflow = Workflow::new("Assembly".into());
        let revision = workflow.fingerprint().unwrap();
        let request = Request {
            id: 8,
            revision: revision.clone(),
            job: AnalysisJob::ExportWorkflowProtocol {
                workflow,
                format: Format::Pdf,
            },
        };
        let frame = request.encode().unwrap();
        let artifact = |source: &str, mime: &str, extension: &str| {
            file_service::Artifact::new(
                revision.clone(),
                source.into(),
                "Protocol",
                &format!(".{extension}"),
                mime,
                b"%PDF-test".to_vec(),
                Vec::new(),
            )
            .unwrap()
        };
        let response = |value| {
            Response {
                id: 8,
                revision: revision.clone(),
                result: AnalysisResult::SequenceFileExported(value),
            }
            .encode()
            .unwrap()
        };
        assert!(
            Admission::decode(&frame)
                .unwrap()
                .extract(&response(artifact(&revision, "text/html", "html")))
                .is_err()
        );
        assert!(
            Admission::decode(&frame)
                .unwrap()
                .extract(&response(artifact(
                    &"a".repeat(64),
                    "application/pdf",
                    "pdf"
                )))
                .is_err()
        );
        assert!(
            Admission::decode(&frame)
                .unwrap()
                .extract(&response(artifact(&revision, "application/pdf", "pdf")))
                .is_ok()
        );
    }
}

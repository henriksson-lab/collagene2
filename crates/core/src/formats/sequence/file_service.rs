//! Source-bound native sequence file parsing and artifact generation.
use super::{ImportReport, MAX_IMPORT_BYTES, TextFormat};
use crate::formats::{original, protein};
use collagene_model::{Alphabet, Error, Molecule};
use serde::{Deserialize, Serialize};

const ENGINE: &str = "native-sequence-files-3";
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ImportReview {
    Sbol,
    Gcg,
    Fasta(Option<Alphabet>),
    CollageneXml,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub enum ImportProfile {
    Auto,
    Text,
    Fastq {
        encoding: crate::formats::oligos::QualityEncoding,
    },
    Gcg {
        alphabet: Alphabet,
    },
    Fasta {
        alphabet: Option<Alphabet>,
    },
    CollageneXml {
        allow_lower_only: bool,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImportRequest {
    #[serde(
        serialize_with = "collagene_model::decode::serialize_bytes",
        deserialize_with = "collagene_model::decode::bounded_bytes::<_, MAX_IMPORT_BYTES>"
    )]
    pub bytes: Vec<u8>,
    pub filename: String,
    pub profile: ImportProfile,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum ImportOutcome {
    Imported(ImportReport),
    Review(ImportReview),
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Imported {
    pub context_revision: String,
    pub outcome: ImportOutcome,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum OriginalKind {
    Fastq,
    Protein,
    GenBank,
    SnapGene,
    Geneious,
    Benchling,
    Trace,
    Collagene,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum ExportProfile {
    Fastq {
        encoding: crate::formats::oligos::QualityEncoding,
    },
    NativeDocument,
    Text(TextFormat),
    Protein {
        profile: protein::Profile,
        options: protein::ExportOptions,
    },
    Original(OriginalKind),
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExportRequest {
    #[serde(deserialize_with = "original::source::deserialize")]
    pub sources: original::source::Files,
    pub molecule: Molecule,
    pub profile: ExportProfile,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Artifact {
    pub context_revision: String,
    pub source_revision: String,
    pub filename: String,
    pub mime: String,
    #[serde(
        serialize_with = "collagene_model::decode::serialize_bytes",
        deserialize_with = "collagene_model::decode::bounded_bytes::<_, MAX_IMPORT_BYTES>"
    )]
    pub bytes: Vec<u8>,
    pub content_blake3: String,
    pub warnings: Vec<String>,
}
fn bad(text: &str) -> Error {
    Error::Format(text.into())
}
impl ImportRequest {
    pub fn revision(&self) -> Result<String, Error> {
        if self.bytes.len() > MAX_IMPORT_BYTES || self.filename.len() > 512 {
            return Err(Error::TooLarge);
        }
        let metadata = postcard::to_allocvec(&(ENGINE, &self.filename, &self.profile))
            .map_err(|e| bad(&e.to_string()))?;
        let mut hash = blake3::Hasher::new();
        hash.update(&(metadata.len() as u64).to_le_bytes());
        hash.update(&metadata);
        hash.update(&(self.bytes.len() as u64).to_le_bytes());
        hash.update(&self.bytes);
        Ok(hash.finalize().to_hex().to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Imported, Error> {
        let context_revision = self.revision()?;
        let bytes = &self.bytes;
        let report = match self.profile {
            ImportProfile::Auto => {
                let review = if bytes
                    .iter()
                    .copied()
                    .find(|b| !b.is_ascii_whitespace())
                    .is_some_and(|b| matches!(b, b'{' | b'['))
                    && super::sbol_service::recognized(bytes)
                {
                    Some(ImportReview::Sbol)
                } else if super::gcg::is_gcg(bytes) {
                    Some(ImportReview::Gcg)
                } else if std::str::from_utf8(bytes).ok().is_some_and(|text| {
                    text.trim_start_matches('\u{feff}')
                        .trim_start()
                        .starts_with('>')
                }) {
                    let extension = self
                        .filename
                        .rsplit('.')
                        .next()
                        .unwrap_or_default()
                        .to_ascii_lowercase();
                    Some(ImportReview::Fasta(match extension.as_str() {
                        "faa" => Some(Alphabet::Protein),
                        "frn" => Some(Alphabet::Rna),
                        _ => None,
                    }))
                } else if original::is_collagene_xml(bytes)
                    && original::collagene_lower_strand::needs_lower_only_review(bytes)?
                {
                    Some(ImportReview::CollageneXml)
                } else {
                    None
                };
                if let Some(review) = review {
                    return Ok(Imported {
                        context_revision,
                        outcome: ImportOutcome::Review(review),
                    });
                }
                if original::is_xdna(bytes) {
                    original::import_xdna(bytes, &self.filename)?
                } else {
                    super::import_bytes(bytes)?
                }
            }
            ImportProfile::Fastq { encoding } => {
                crate::formats::oligos::import_fastq(bytes, encoding)?
            }
            ImportProfile::Text => super::import_text(
                std::str::from_utf8(bytes).map_err(|_| bad("Sequence text must be UTF-8."))?,
            )?,
            ImportProfile::Gcg { alphabet } => super::gcg::import_gcg(
                bytes,
                &super::gcg::ImportOptions {
                    alphabet,
                    fallback_name: self.filename.clone(),
                },
            )?,
            ImportProfile::Fasta { alphabet } => {
                let text = std::str::from_utf8(bytes)
                    .map_err(|_| bad("FASTA must be UTF-8 text."))?
                    .trim_start_matches('\u{feff}');
                match alphabet {
                    Some(alphabet) => super::import_fasta_with_alphabet(text, alphabet)?,
                    None => super::import_fasta(text)?,
                }
            }
            ImportProfile::CollageneXml { allow_lower_only } => {
                original::collagene_lower_strand::import_with_policy(
                    bytes,
                    if allow_lower_only {
                        original::collagene_lower_strand::ReferencePolicy::AllowLowerOnly
                    } else {
                        original::collagene_lower_strand::ReferencePolicy::UpperOnly
                    },
                )?
            }
        };
        report.validate_bounds()?;
        for molecule in &report.molecules {
            molecule.validate()?;
        }
        Ok(Imported {
            context_revision,
            outcome: ImportOutcome::Imported(report),
        })
    }
}
impl Imported {
    pub fn validate_binding(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision || revision.len() != 64 {
            return Err(bad("Sequence import source changed."));
        }
        if let ImportOutcome::Imported(report) = &self.outcome {
            report.validate_bounds()?;
            for molecule in &report.molecules {
                molecule.validate()?;
            }
        }
        Ok(())
    }
}
impl ExportRequest {
    pub fn revision(&self) -> Result<String, Error> {
        collagene_model::bounds::model_preflight(&[&self.molecule])?;
        self.molecule.validate()?;
        original::source::validate(&self.sources)?;
        if matches!(
            self.profile,
            ExportProfile::NativeDocument
                | ExportProfile::Original(
                    OriginalKind::Collagene | OriginalKind::Benchling | OriginalKind::Geneious
                )
        ) {
            if original::source::required(&self.molecule, &self.sources)?.len()
                != self.sources.len()
            {
                return Err(bad("Sequence export contains unrelated original files."));
            }
        } else if !self.sources.is_empty() {
            return Err(bad("This export does not require original source files."));
        }
        if let ExportProfile::Protein { options, .. } = &self.profile {
            if options
                .locus_date
                .as_ref()
                .is_some_and(|s| s.as_str().len() > 64)
                || options.entry_name.as_ref().is_some_and(|s| s.len() > 512)
                || options
                    .uniprot_accession
                    .as_ref()
                    .is_some_and(|s| s.len() > 512)
            {
                return Err(Error::TooLarge);
            }
        }
        let sources = self
            .sources
            .iter()
            .map(|(hash, file)| (hash, &file.kind, &file.name, &file.media_type))
            .collect::<Vec<_>>();
        crate::encoding::bounded_json::hash(&(
            ENGINE,
            self.molecule.revision(),
            &self.profile,
            sources,
        ))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Artifact, Error> {
        let context_revision = self.revision()?;
        let m = &self.molecule;
        let source_revision = m.revision();
        let mut warnings = vec![];
        let (bytes, extension, mime, base) = match &self.profile {
            ExportProfile::Fastq { encoding } => {
                let report = crate::formats::oligos::export_fastq(m, *encoding)?;
                warnings = report.warnings;
                (
                    report.text.into_bytes(),
                    ".fastq",
                    "text/plain",
                    m.name.clone(),
                )
            }
            ExportProfile::NativeDocument => (
                crate::protocol::document::NativeDocument::save(m, &self.sources)?,
                ".cg2",
                "application/octet-stream",
                m.name.clone(),
            ),
            ExportProfile::Text(format) => {
                let report = super::export_with_report(m, *format)?;
                warnings = report.warnings;
                let extension = match format {
                    TextFormat::GenBank => ".gb",
                    TextFormat::Embl => ".embl",
                    TextFormat::Fasta => ".fasta",
                    TextFormat::GenPept => ".gp",
                    TextFormat::UniProt => ".uniprot",
                };
                (
                    report.text.into_bytes(),
                    extension,
                    "text/plain",
                    m.name.clone(),
                )
            }
            ExportProfile::Protein { profile, options } => {
                let report =
                    protein::export_with_options(std::slice::from_ref(m), *profile, options)?;
                warnings = report.warnings;
                (
                    report.text.into_bytes(),
                    if *profile == protein::Profile::GenPept {
                        ".gp"
                    } else {
                        ".uniprot"
                    },
                    "text/plain",
                    options.entry_name.clone().unwrap_or_else(|| m.name.clone()),
                )
            }
            ExportProfile::Original(kind) => {
                let (bytes, extension, mime) = match kind {
                    OriginalKind::Fastq => (
                        crate::formats::oligos::original_fastq_bytes(m)?,
                        "-input.fastq",
                        "text/plain",
                    ),
                    OriginalKind::Protein => {
                        (protein::original_bytes(m)?, "-protein.txt", "text/plain")
                    }
                    OriginalKind::GenBank => (
                        m.original_genbank
                            .as_ref()
                            .ok_or_else(|| bad("Original GenBank input is unavailable."))?
                            .as_bytes()
                            .to_vec(),
                        "-input.gb",
                        "text/plain",
                    ),
                    OriginalKind::SnapGene => (
                        crate::formats::snapgene::original_snapgene_bytes(m)?,
                        ".dna",
                        "application/octet-stream",
                    ),
                    OriginalKind::Geneious => (
                        crate::formats::geneious::original_geneious_bytes(m, &self.sources)?,
                        ".geneious",
                        "application/octet-stream",
                    ),
                    OriginalKind::Benchling => (
                        crate::formats::benchling::original_bytes(m, &self.sources)?,
                        "-benchling.json",
                        "application/json",
                    ),
                    OriginalKind::Trace => {
                        let bytes = crate::review::reads::traces::original_trace_bytes(m)?;
                        let extension = if bytes.starts_with(b"ABIF") {
                            ".ab1"
                        } else {
                            ".scf"
                        };
                        (bytes, extension, "application/octet-stream")
                    }
                    OriginalKind::Collagene => {
                        let bytes = original::original_legacy_bytes(m, &self.sources)?;
                        let extension = if original::is_collagene_xml(&bytes) {
                            ".xml"
                        } else {
                            ".xdna"
                        };
                        (bytes, extension, "application/octet-stream")
                    }
                };
                (bytes, extension, mime, "original".into())
            }
        };
        let filename =
            super::export::safe_filename(&base, extension, &source_revision, &mut warnings);
        let content_blake3 = blake3::hash(&bytes).to_hex().to_string();
        let artifact = Artifact {
            context_revision,
            source_revision,
            filename,
            mime: mime.into(),
            bytes,
            content_blake3,
            warnings,
        };
        artifact.validate_binding(&artifact.context_revision)?;
        Ok(artifact)
    }
}
impl Artifact {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn from_candidate(
        candidate: &crate::documents::transfer::Candidate,
    ) -> Result<Self, Error> {
        let bytes = crate::documents::transfer::save_candidate(candidate)?;
        Self::new(
            candidate.plan_revision.clone(),
            candidate.plan_revision.clone(),
            &candidate.plan.name,
            ".cg2plan",
            "application/octet-stream",
            bytes,
            vec![],
        )
    }

    pub fn new(
        context_revision: String,
        source_revision: String,
        display_name: &str,
        extension: &str,
        mime: &str,
        bytes: Vec<u8>,
        mut warnings: Vec<String>,
    ) -> Result<Self, Error> {
        let filename =
            super::export::safe_filename(display_name, extension, &source_revision, &mut warnings);
        let content_blake3 = blake3::hash(&bytes).to_hex().to_string();
        let artifact = Self {
            context_revision,
            source_revision,
            filename,
            mime: mime.into(),
            bytes,
            content_blake3,
            warnings,
        };
        artifact.validate_binding(&artifact.context_revision)?;
        Ok(artifact)
    }
    pub fn validate_binding(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision
            || revision.len() != 64
            || self.source_revision.len() != 64
            || self.bytes.len() > MAX_IMPORT_BYTES
            || self.filename.is_empty()
            || self.filename.len() > 256
            || self
                .filename
                .chars()
                .any(|c| c.is_control() || matches!(c, '/' | '\\'))
            || self.mime.len() > 128
            || self.mime.chars().any(char::is_control)
            || self.warnings.len() > 4096
            || self.warnings.iter().any(|s| s.len() > 4096)
        {
            return Err(Error::TooLarge);
        }
        if blake3::hash(&self.bytes).to_hex().as_str() != self.content_blake3 {
            return Err(bad("Export bytes changed."));
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum PlanningInput {
    Candidate(crate::documents::transfer::Candidate),
    Workspace(crate::documents::transfer::PlanningWorkspace),
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PlanningImported {
    pub context_revision: String,
    pub input: PlanningInput,
}
impl PlanningImported {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn load(bytes: &[u8]) -> Result<Self, Error> {
        if bytes.len() > MAX_IMPORT_BYTES {
            return Err(Error::TooLarge);
        }
        let input = if bytes.starts_with(b"CGP\0") {
            PlanningInput::Candidate(crate::documents::transfer::load_candidate(bytes)?)
        } else if bytes.starts_with(b"CGD\0") {
            PlanningInput::Workspace(crate::documents::transfer::load_workspace(bytes)?)
        } else {
            return Err(bad("Unsupported planning file."));
        };
        Ok(Self {
            context_revision: blake3::hash(bytes).to_hex().to_string(),
            input,
        })
    }
    pub fn validate_receipt(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision || revision.len() != 64 {
            return Err(bad("Planning file source changed."));
        }
        match &self.input {
            PlanningInput::Candidate(candidate) => candidate.validate_receipt(),
            PlanningInput::Workspace(workspace) => workspace.validate_receipt(),
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self, revision: &str) -> Result<(), Error> {
        self.validate_receipt(revision)?;
        match &self.input {
            PlanningInput::Candidate(candidate) => candidate.validate(),
            PlanningInput::Workspace(workspace) => workspace.validate(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::Topology;
    #[test]
    fn fasta_review_retains_explicit_alphabet_and_source_binding() {
        let source = b">primer\nACGT\n".to_vec();
        let request = ImportRequest {
            bytes: source.clone(),
            filename: "primer.fasta".into(),
            profile: ImportProfile::Auto,
        };
        let receipt = request.execute().unwrap();
        assert!(matches!(
            receipt.outcome,
            ImportOutcome::Review(ImportReview::Fasta(None))
        ));
        receipt
            .validate_binding(&request.revision().unwrap())
            .unwrap();
        assert!(receipt.validate_binding(&"a".repeat(64)).is_err());
        let explicit = ImportRequest {
            bytes: source,
            filename: "primer.fasta".into(),
            profile: ImportProfile::Fasta {
                alphabet: Some(Alphabet::Dna),
            },
        };
        let ImportOutcome::Imported(report) = explicit.execute().unwrap().outcome else {
            panic!("expected imported records")
        };
        assert_eq!(report.molecules[0].sequence.as_str(), "ACGT");
    }
    #[test]
    fn original_bytes_are_exact_and_export_receipts_reject_tampering() {
        let mut molecule = Molecule::dna("unsafe/name", "ACGT", Topology::Linear).unwrap();
        molecule.original_genbank = Some("literal retained original\r\n".into());
        let request = ExportRequest {
            sources: Default::default(),
            molecule,
            profile: ExportProfile::Original(OriginalKind::GenBank),
        };
        let mut artifact = request.execute().unwrap();
        assert_eq!(artifact.bytes, b"literal retained original\r\n");
        assert!(!artifact.filename.contains('/'));
        artifact
            .validate_binding(&request.revision().unwrap())
            .unwrap();
        artifact.bytes.push(b'x');
        assert!(
            artifact
                .validate_binding(&request.revision().unwrap())
                .is_err()
        );
    }
}

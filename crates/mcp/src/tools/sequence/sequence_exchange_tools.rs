use crate::session::references::DocumentRef;
use base64::Engine as _;

use base64::engine::general_purpose::STANDARD;
use collagene_core::formats::{
    original::collagene_lower_strand as collagene_xml_compat, sequence::gcg as gcg_sequence,
};
use schemars::JsonSchema;
use serde::Deserialize;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum ImportProfile {
    Gcg(gcg_sequence::ImportOptions),
    Fasta {
        /// None retains per-record declarations and defaults unmarked records to DNA.
        /// Some explicitly sets all records, refusing contradictory declarations.
        alphabet: Option<collagene_model::Alphabet>,
    },
    CollageneXml {
        policy: collagene_xml_compat::ReferencePolicy,
    },
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImportQuery {
    pub text: String,
    pub profile: ImportProfile,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReferenceExportQuery {
    pub document: DocumentRef,
    /// Default false returns a review instead of dropping unrepresentable fields.
    #[serde(default)]
    pub accept_omissions: bool,
}

pub const MAX_FILE_BYTES: usize = 8 * 1024 * 1024;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum SequenceFileFormat {
    SnapGene,
    /// Measured Geneious 10.0.5 single-member DNA sequence-container profile.
    Geneious,
    /// Bounded supplied Benchling REST API-v2 DNA/RNA response reference profile.
    BenchlingApiV2,
    XdnaV0 {
        /// Fallback document name; the file's supported naming fields are retained.
        name: String,
    },
    Abif,
    Scf,
    NativeDocument,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FileImportQuery {
    /// Exact file bytes, at most 8 MiB decoded. No host path or URL.
    pub data_base64: String,
    pub format: SequenceFileFormat,
}
pub fn import_file(
    args: FileImportQuery,
) -> Result<collagene_core::formats::sequence::ImportReport, collagene_model::Error> {
    use collagene_core::{
        formats::{geneious, original as legacy_formats, sequence as formats, snapgene},
        protocol,
        review::reads::traces,
    };
    use collagene_model::Error;
    let maximum = match &args.format {
        SequenceFileFormat::BenchlingApiV2 => collagene_core::formats::benchling::MAX_SOURCE_BYTES,
        _ => MAX_FILE_BYTES,
    };
    if args.data_base64.len() > maximum.div_ceil(3) * 4 {
        return Err(Error::TooLarge);
    }
    let bytes = STANDARD
        .decode(args.data_base64)
        .map_err(|_| Error::Format("Sequence file data is not standard base64".into()))?;
    if bytes.len() > maximum {
        return Err(Error::TooLarge);
    }
    match args.format {
        SequenceFileFormat::SnapGene => snapgene::import_snapgene(&bytes),
        SequenceFileFormat::Geneious => geneious::try_import(&bytes)?.ok_or_else(|| {
            Error::Format(
                "Sequence file is not the selected Geneious sequence-container profile".into(),
            )
        }),
        SequenceFileFormat::BenchlingApiV2 => {
            collagene_core::formats::benchling::import_api_v2(&bytes)
        }
        SequenceFileFormat::XdnaV0 { name } => {
            if name.trim().is_empty() || name.len() > 256 || name.chars().any(char::is_control) {
                return Err(Error::Format("XDNA fallback name must be nonblank, at most 256 bytes and contain no controls".into()));
            }
            legacy_formats::import_xdna(&bytes, &name)
        }
        SequenceFileFormat::Abif | SequenceFileFormat::Scf => {
            let signature = match args.format {
                SequenceFileFormat::Abif => b"ABIF",
                _ => b".scf",
            };
            if !bytes.starts_with(signature) {
                return Err(Error::Format(
                    "Sequence file signature disagrees with the selected trace format".into(),
                ));
            }
            let trace = traces::import_trace(&bytes)?;
            Ok(formats::ImportReport {
                sources: Default::default(),
                molecules: vec![trace.attached_molecule()?],
                warnings: trace.warnings,
            })
        }
        SequenceFileFormat::NativeDocument => {
            let document = protocol::document::NativeDocument::load(&bytes)?;
            Ok(formats::ImportReport {
                molecules: vec![document.molecule],
                sources: document.sources,
                warnings: vec![],
            })
        }
    }
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScfExportQuery {
    pub document: DocumentRef,
    pub precision: collagene_core::formats::scf::SamplePrecision,
    /// Documentary losses require review; this never permits invented signals/qualities.
    #[serde(default)]
    pub accept_omissions: bool,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GcgExportQuery {
    pub document: DocumentRef,
    pub options: gcg_sequence::ExportOptions,
    /// Must explicitly acknowledge annotations/topology/history omitted by GCG.
    #[serde(default)]
    pub accept_omissions: bool,
}

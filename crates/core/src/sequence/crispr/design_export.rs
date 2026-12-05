//! Shared bounded RNA/DNA sequence-design export; no material authority.
use crate::{encoding::bounded_json, formats::oligos, output::pdf};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::io::Write;
const MAX_REPORT_BYTES: usize = 4 * 1024 * 1024;
fn bad(reason: &str) -> Error {
    Error::Unsupported(format!("editing design export: {reason}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
struct Bytes(Vec<u8>);
impl Write for Bytes {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > MAX_REPORT_BYTES.saturating_sub(self.0.len()) {
            return Err(std::io::Error::other("editing export byte limit"));
        }
        self.0
            .try_reserve(bytes.len())
            .map_err(|_| std::io::Error::other("editing export allocation"))?;
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
struct HtmlJson<'a>(&'a mut Bytes);
impl Write for HtmlJson<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        for byte in bytes {
            self.0.write_all(match byte {
                b'&' => b"&amp;",
                b'<' => b"&lt;",
                b'>' => b"&gt;",
                b'\"' => b"&quot;",
                b'\'' => b"&#39;",
                _ => std::slice::from_ref(byte),
            })?;
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum DesignKind {
    PrimeGuide,
    CrisprArray,
}
impl DesignKind {
    fn prefix(self) -> &'static str {
        match self {
            Self::PrimeGuide => "prime-guide",
            Self::CrisprArray => "crispr-array",
        }
    }
    fn title(self) -> &'static str {
        match self {
            Self::PrimeGuide => "Prime guide sequence design",
            Self::CrisprArray => "CRISPR array sequence design",
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum ExportFormat {
    Json,
    RnaFasta,
    DnaFasta,
    Csv,
    Tsv,
    Html,
    Pdf,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Exported {
    pub kind: DesignKind,
    pub context_revision: String,
    pub report_revision: String,
    pub format: ExportFormat,
    pub bytes: Vec<u8>,
    pub mime: String,
    pub filename: String,
    pub export_revision: String,
}
fn metadata(kind: DesignKind, format: ExportFormat) -> (&'static str, String) {
    let (mime, suffix) = match format {
        ExportFormat::Json => ("application/json", ".json"),
        ExportFormat::RnaFasta => ("text/plain", "-rna.fasta"),
        ExportFormat::DnaFasta => ("text/plain", "-dna-encoding.fasta"),
        ExportFormat::Csv => ("text/csv", "-dna-encoding.csv"),
        ExportFormat::Tsv => ("text/tab-separated-values", "-dna-encoding.tsv"),
        ExportFormat::Html => ("text/html", ".html"),
        ExportFormat::Pdf => ("application/pdf", ".pdf"),
    };
    (mime, format!("{}{suffix}", kind.prefix()))
}
fn escaped(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}
/// Borrowed printable view. The complete typed report remains the evidence;
/// this is not another persisted design/plan representation.
pub(crate) struct Document<'a, T> {
    pub kind: DesignKind,
    pub evidence: &'a T,
    pub report_revision: &'a str,
    pub context_revision: &'a str,
    pub source_revision: &'a str,
    pub rna: &'a str,
    pub dna_encoding: &'a str,
    pub lines: Vec<String>,
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn render<T: Serialize>(
    report: Document<'_, T>,
    format: ExportFormat,
    context: String,
) -> Result<Exported, Error> {
    let bytes = match format {
        ExportFormat::Json => {
            let mut bytes = Bytes(vec![]);
            serde_json::to_writer_pretty(&mut bytes, report.evidence)
                .map_err(|_| Error::TooLarge)?;
            bytes.0
        }
        ExportFormat::RnaFasta | ExportFormat::DnaFasta => {
            let (sequence, label) = if format == ExportFormat::RnaFasta {
                (report.rna, "RNA")
            } else {
                (report.dna_encoding, "DNA_encoding_sequence_design")
            };
            format!(
                ">{} {label} source={} context={} no_physical_or_editing_authority\n{sequence}\n",
                report.kind.prefix(),
                report.source_revision,
                report.context_revision
            )
            .into_bytes()
        }
        ExportFormat::Csv | ExportFormat::Tsv => {
            let mut writer = csv::Writer::from_writer(Vec::new());
            writer
                .write_record([
                    "Name",
                    "Ordered sequence",
                    "Scope",
                    "Source revision",
                    "Context revision",
                ])
                .map_err(|_| Error::TooLarge)?;
            writer.write_record([report.kind.prefix(), report.dna_encoding, "DNA encoding only; RNA transcription, primer annealing and physical material unassessed", report.source_revision, report.context_revision]).map_err(|_| Error::TooLarge)?;
            let generated = writer.into_inner().map_err(|_| Error::TooLarge)?;
            let generated =
                std::str::from_utf8(&generated).map_err(|_| bad("invalid generated UTF8 table"))?;
            let table = oligos::import_oligos(
                generated,
                &oligos::OligoImportOptions {
                    purpose: oligos::OligoPurpose::SequenceDesign,
                    ..Default::default()
                },
            )?;
            oligos::export_oligos(
                &table,
                if format == ExportFormat::Csv {
                    oligos::Delimiter::Comma
                } else {
                    oligos::Delimiter::Tab
                },
                oligos::TableExportMode::SpreadsheetSafe,
            )?
            .text
            .into_bytes()
        }
        ExportFormat::Html => {
            let mut html = Bytes(vec![]);
            write!(&mut html, "<!doctype html><html><head><meta charset=\"utf-8\"><title>{0}</title></head><body><h1>{0}</h1>", report.kind.title()).map_err(|_| Error::TooLarge)?;
            for line in &report.lines {
                write!(&mut html, "<p>{}</p>", escaped(line)).map_err(|_| Error::TooLarge)?;
            }
            html.write_all(b"<details><summary>Full exact design evidence JSON</summary><pre>")
                .map_err(|_| Error::TooLarge)?;
            serde_json::to_writer(HtmlJson(&mut html), report.evidence)
                .map_err(|_| Error::TooLarge)?;
            html.write_all(b"</pre></details></body></html>")
                .map_err(|_| Error::TooLarge)?;
            html.0
        }
        ExportFormat::Pdf => {
            let blocks = report
                .lines
                .into_iter()
                .map(pdf::ReviewBlock::Paragraph)
                .collect::<Vec<_>>();
            pdf::export_documentary_pdf(
                pdf::DocumentaryKind::EditingSequence,
                report.kind.title(),
                "SEQUENCE DESIGN / NO EDITING AUTHORITY",
                report.source_revision,
                report.context_revision,
                &blocks,
            )?
            .0
        }
    };
    if bytes.len() > MAX_REPORT_BYTES {
        return Err(Error::TooLarge);
    }
    let (mime, filename) = metadata(report.kind, format);
    let mut result = Exported {
        kind: report.kind,
        context_revision: context,
        report_revision: report.report_revision.to_string(),
        format,
        bytes,
        mime: mime.into(),
        filename,
        export_revision: String::new(),
    };
    bounded_json::preflight(&result, MAX_REPORT_BYTES)?;
    result.export_revision = bounded_json::hash(&result)?;
    bounded_json::preflight(&result, MAX_REPORT_BYTES)?;
    Ok(result)
}
impl Exported {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        let (mime, filename) = metadata(self.kind, self.format);
        if !digest(expected)
            || self.context_revision != expected
            || !digest(&self.report_revision)
            || self.bytes.is_empty()
            || self.bytes.len() > MAX_REPORT_BYTES
            || self.mime != mime
            || self.filename != filename
            || match self.format {
                ExportFormat::Pdf => !self.bytes.starts_with(b"%PDF-"),
                ExportFormat::Html => !self.bytes.starts_with(b"<!doctype html>"),
                ExportFormat::RnaFasta | ExportFormat::DnaFasta => !self
                    .bytes
                    .starts_with(format!(">{} ", self.kind.prefix()).as_bytes()),
                _ => false,
            }
        {
            return Err(bad("export context, format or bounds changed"));
        }
        if self.format != ExportFormat::Pdf && std::str::from_utf8(&self.bytes).is_err() {
            return Err(bad("text export is not UTF8"));
        }
        let mut copy = self.clone();
        copy.export_revision.clear();
        if bounded_json::hash(&copy)? != self.export_revision {
            return Err(bad("export revision changed"));
        }
        Ok(())
    }
}

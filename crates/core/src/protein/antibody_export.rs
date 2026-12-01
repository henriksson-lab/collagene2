//! Read-only projections of retained conditional tracks, not new numbering proof.
//! Export validates the actual source and coordinates without rerunning alignment.
use crate::{
    antibody_numbering::{self as n, domain_tracks as t},
    encoding::bounded_json,
    formats::alignment::AlignmentDocument,
    material::lineage::EventBinding,
    protein::antibody_alignment,
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::fmt::Write;

const MAX_BYTES: usize = 8 << 20;
const STATEMENT: &str = "Conditional reference-derived assignments; unresolved numbering is retained. The supported interval is not proof of a complete biological domain. Export does not independently validate biological numbering or infer nucleotide coordinates.";

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Scope {
    SupportedInterval,
    Cdr1,
    Cdr2,
    Cdr3,
}
impl Scope {
    pub fn label(self) -> &'static str {
        match self {
            Self::SupportedInterval => "supported interval",
            Self::Cdr1 => "CDR1",
            Self::Cdr2 => "CDR2",
            Self::Cdr3 => "CDR3",
        }
    }
    fn rows(self, track: &t::Track) -> Result<&[t::Residue], Error> {
        let kind = match self {
            Self::SupportedInterval => return Ok(&track.residues),
            Self::Cdr1 => t::Region::Cdr1,
            Self::Cdr2 => t::Region::Cdr2,
            Self::Cdr3 => t::Region::Cdr3,
        };
        let selected = track.cdrs.iter().find(|cdr| cdr.kind == kind);
        let Some(t::CdrStatus::Mapped { start, end }) = selected.map(|cdr| &cdr.status) else {
            return Err(bad(
                "The selected CDR boundaries are unresolved; no complete region can be exported",
            ));
        };
        let start = start
            .checked_sub(track.first_supported_source_index)
            .ok_or_else(|| bad("CDR precedes its retained track"))?;
        let end = end
            .checked_sub(track.first_supported_source_index)
            .ok_or_else(|| bad("CDR precedes its retained track"))?;
        track
            .residues
            .get(start..end)
            .ok_or_else(|| bad("CDR exceeds its retained track"))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Format {
    ResiduesTsv,
    RegionFasta,
    Html,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub candidate_index: usize,
    pub scope: Scope,
    pub format: Format,
}
pub struct Exported {
    pub bytes: Vec<u8>,
    pub filename: &'static str,
    pub mime: &'static str,
}

fn bad(message: &str) -> Error {
    Error::Format(message.into())
}

/// Local or freshly computed reports only. Imported scientific reports require
/// native validate_for first; this checks source identity/letters, not DP scores.
pub fn document_receipt(
    source: &Molecule,
    event: &EventBinding,
    report: &t::Report,
    request: Request,
) -> Result<Exported, Error> {
    validate_document_source(source, event, report)?;
    render(
        report,
        request,
        serde_json::to_string(event).map_err(|_| Error::TooLarge)?,
        &source.name,
        None,
        false,
    )
}

fn validate_document_source(
    source: &Molecule,
    event: &EventBinding,
    report: &t::Report,
) -> Result<(), Error> {
    bounded_json::preflight(report, MAX_BYTES)?;
    if event.document_id.is_empty()
        || event.document_id.len() > 1024
        || event.event_id.is_empty()
        || event.event_id.len() > 1024
        || event.revision != n::source_revision(source).map_err(|e| bad(&e.to_string()))?
    {
        return Err(bad("Antibody export source event differs"));
    }
    let context = t::request_revision(
        source,
        &report.evidence.options,
        &report.evidence.limits,
        &report.selection,
    )
    .map_err(|e| bad(&e.to_string()))?;
    report
        .validate_receipt(&context)
        .map_err(|e| bad(&e.to_string()))?;
    for track in &report.tracks {
        for row in &track.residues {
            if source
                .sequence
                .as_str()
                .as_bytes()
                .get(row.source_index)
                .copied()
                != Some(row.residue as u8)
            {
                return Err(bad(
                    "Antibody export residues differ from the actual source",
                ));
            }
        }
    }
    Ok(())
}

/// Select exact existing protein rows; fresh nucleotide inspection separately verifies
/// retained translation ancestry and reproduces the current protein.
pub fn linked_request(
    source: &Molecule,
    event: &EventBinding,
    report: &t::Report,
    candidate_index: usize,
    scope: Scope,
    limits: crate::sequence::translation_reference::linked::Limits,
) -> Result<crate::sequence::translation_reference::linked::Request, Error> {
    validate_document_source(source, event, report)?;
    limits.validate()?;
    let track = report
        .tracks
        .get(candidate_index)
        .ok_or_else(|| bad("Choose a retained antibody candidate"))?;
    let rows = scope.rows(track)?;
    let first = rows
        .first()
        .ok_or_else(|| bad("The selected protein interval is empty"))?;
    if rows
        .iter()
        .enumerate()
        .any(|(offset, row)| first.source_index.checked_add(offset) != Some(row.source_index))
    {
        return Err(bad(
            "The selected protein rows are not a complete contiguous interval",
        ));
    }
    let end = first
        .source_index
        .checked_add(rows.len())
        .ok_or(Error::TooLarge)?;
    if rows.len() > limits.max_mapped_residues {
        return Err(Error::TooLarge);
    }
    Ok(crate::sequence::translation_reference::linked::Request {
        protein: event.clone(),
        intervals: vec![
            crate::sequence::translation_reference::linked::ProteinInterval {
                start: first.source_index,
                end,
            },
        ],
        limits,
    })
}

/// Preserve exact row identity and the actual gap map. Gaps receive no labels.
pub fn alignment_receipt(
    source: &AlignmentDocument,
    report: &antibody_alignment::Report,
    request: Request,
) -> Result<Exported, Error> {
    alignment_render_receipt(source, report, request, false)
}

fn alignment_render_receipt(
    source: &AlignmentDocument,
    report: &antibody_alignment::Report,
    request: Request,
    fragment: bool,
) -> Result<Exported, Error> {
    bounded_json::preflight(report, MAX_BYTES)?;
    report.validate_receipt_source(
        source,
        &report.source,
        &report.analysis.evidence.options,
        &report.analysis.evidence.limits,
        &report.analysis.selection,
    )?;
    let row = source
        .rows
        .iter()
        .find(|row| row.id == report.source.row_id)
        .ok_or_else(|| bad("Antibody export row is absent"))?;
    for track in &report.analysis.tracks {
        for residue in &track.residues {
            let column = report
                .residue_columns
                .get(residue.source_index)
                .ok_or_else(|| bad("Missing antibody residue column"))?;
            if row.aligned.as_bytes().get(*column).copied() != Some(residue.residue as u8) {
                return Err(bad(
                    "Antibody export residues differ from the actual alignment row",
                ));
            }
        }
    }
    render(
        &report.analysis,
        request,
        serde_json::to_string(&report.source).map_err(|_| Error::TooLarge)?,
        &row.identifier,
        Some(&report.residue_columns),
        fragment,
    )
}

/// Atomic read-only export of distinct, locally analyzed rows in caller order.
/// Every row retains its own selected candidate and scientific options. No failed
/// row is silently skipped and no alignment/numbering computation is repeated.
pub fn alignment_rows_receipt(
    source: &AlignmentDocument,
    rows: &[(&antibody_alignment::Report, usize)],
    scope: Scope,
    format: Format,
) -> Result<Exported, Error> {
    if rows.is_empty() || rows.len() > 32 {
        return Err(bad("Choose between one and 32 retained row analyses"));
    }
    let mut seen = std::collections::BTreeSet::new();
    let mut bytes = TableBytes(Vec::new());
    use std::io::Write as _;
    if format == Format::Html {
        bytes
            .write_all(HTML_OPEN.as_bytes())
            .map_err(|_| Error::TooLarge)?;
    }
    for (index, (report, candidate)) in rows.iter().enumerate() {
        if !seen.insert(&report.source.row_id) {
            return Err(bad("A row may occur only once in an antibody track export"));
        }
        let output = alignment_render_receipt(
            source,
            report,
            Request {
                candidate_index: *candidate,
                scope,
                format,
            },
            true,
        )?;
        let content = if format == Format::ResiduesTsv && index != 0 {
            // The header is fixed literal text, so its first newline is a record
            // boundary even when subsequent escaped metadata spans physical lines.
            let start = output
                .bytes
                .iter()
                .position(|b| *b == b'\n')
                .ok_or_else(|| bad("Missing residue table header"))?
                + 1;
            &output.bytes[start..]
        } else {
            &output.bytes[..]
        };
        bytes.write_all(content).map_err(|_| Error::TooLarge)?;
    }
    let (filename, mime) = match format {
        Format::ResiduesTsv => (
            "alignment-antibody-residues.tsv",
            "text/tab-separated-values",
        ),
        Format::RegionFasta => ("alignment-antibody-regions.fasta", "text/plain"),
        Format::Html => {
            bytes
                .write_all(b"</body></html>")
                .map_err(|_| Error::TooLarge)?;
            ("alignment-antibody-tracks.html", "text/html")
        }
    };
    Ok(Exported {
        bytes: bytes.0,
        filename,
        mime,
    })
}

const HTML_OPEN: &str = "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>Conditional antibody tracks</title><style>body{font:14px system-ui;margin:2rem}table{border-collapse:collapse}th,td{border:1px solid #bbb;padding:.3rem;text-align:left}dd{overflow-wrap:anywhere}.cdr1{background:#d2e7f1}.cdr2{background:#f0e4c3}.cdr3{background:#e4d9ee}</style><body><h1>Conditional antibody tracks</h1>";

fn render(
    report: &t::Report,
    request: Request,
    binding: String,
    label: &str,
    columns: Option<&[usize]>,
    fragment: bool,
) -> Result<Exported, Error> {
    let track = report
        .tracks
        .get(request.candidate_index)
        .ok_or_else(|| bad("Choose a retained antibody candidate"))?;
    if track.candidate_id.len() > 128 || binding.len() > 16 * 1024 || label.len() > 1024 {
        return Err(Error::TooLarge);
    }
    let rows = request.scope.rows(track)?;
    if rows.is_empty() && request.format != Format::Html {
        return Err(bad(
            "The selected region is empty; use HTML or the full analysis to retain its source context",
        ));
    }
    let selection = serde_json::to_string(&report.selection).map_err(|_| Error::TooLarge)?;
    let references =
        serde_json::to_string(&report.evidence.options.references).map_err(|_| Error::TooLarge)?;
    let interval = rows
        .first()
        .zip(rows.last())
        .map(|(first, last)| format!("{}–{}", first.source_index + 1, last.source_index + 1))
        .unwrap_or_else(|| "empty".into());
    let record_identity = blake3::hash(binding.as_bytes()).to_hex().to_string();
    let metadata = [
        ("Source label", label.into()),
        ("Source binding", binding),
        ("Protein source revision", report.source_revision.clone()),
        ("Analysis context", report.context_revision.clone()),
        ("Candidate", track.candidate_id.clone()),
        ("Locus", format!("{:?}", track.locus)),
        ("Selection", selection),
        ("Reference scope", references),
        (
            "Reference diagnostics",
            serde_json::to_string(&report.evidence.reference_diagnostics)
                .map_err(|_| Error::TooLarge)?,
        ),
        (
            "Corpus revision",
            report.evidence.v_evidence.corpus_revision.clone(),
        ),
        ("Rule revision", report.rule_revision.clone()),
        ("Region", request.scope.label().into()),
        ("Source residues (1-based inclusive)", interval),
    ];
    let cells = |row: &t::Residue| -> Result<[String; 6], Error> {
        let column = columns
            .map(|columns| {
                columns
                    .get(row.source_index)
                    .map(|column| (column + 1).to_string())
                    .ok_or_else(|| bad("Missing antibody alignment column"))
            })
            .transpose()?
            .unwrap_or_default();
        Ok([
            (row.source_index + 1).to_string(),
            column,
            row.residue.to_string(),
            row.assignment
                .as_ref()
                .map(|a| a.position.to_string())
                .unwrap_or_default(),
            row.region
                .as_ref()
                .map(|region| format!("{region:?}"))
                .unwrap_or_else(|| "unresolved".into()),
            row.assignment
                .as_ref()
                .map(|a| format!("{:?}", a.evidence))
                .unwrap_or_else(|| "unresolved".into()),
        ])
    };
    let headers = [
        "Source residue (1-based)",
        "Alignment column (1-based; blank for sequence)",
        "AA",
        "Conditional position (blank if unresolved)",
        "Region",
        "Assignment origin",
    ];
    let (bytes, filename, mime) = match request.format {
        Format::RegionFasta => {
            // Opaque ID and metadata are encoded on one header line. This keeps
            // tabs/newlines/markup in arbitrary IDs from creating extra records.
            let details =
                serde_json::to_string(&(metadata, STATEMENT)).map_err(|_| Error::TooLarge)?;
            let mut text = format!(
                ">conditional-antibody-{}-candidate-{} {details}\n",
                record_identity,
                request.candidate_index + 1
            );
            for chunk in rows.chunks(80) {
                for row in chunk {
                    text.push(row.residue);
                }
                text.push('\n');
            }
            (text.into_bytes(), "antibody-region.fasta", "text/plain")
        }
        Format::ResiduesTsv => {
            let mut writer = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_writer(TableBytes(Vec::new()));
            writer
                .write_record(
                    metadata
                        .iter()
                        .map(|(key, _)| *key)
                        .chain(["Scope statement"])
                        .chain(headers),
                )
                .map_err(|_| Error::TooLarge)?;
            for row in rows {
                let mut values = metadata
                    .iter()
                    .map(|(_, value)| spreadsheet(value))
                    .collect::<Vec<_>>();
                values.push(STATEMENT.into());
                values.extend(cells(row)?);
                writer.write_record(values).map_err(|_| Error::TooLarge)?;
            }
            let bytes = writer.into_inner().map_err(|_| Error::TooLarge)?.0;
            (bytes, "antibody-residues.tsv", "text/tab-separated-values")
        }
        Format::Html => {
            let mut text = HtmlText(if fragment {
                String::from("<section>")
            } else {
                HTML_OPEN.into()
            });
            write!(&mut text, "<p>{STATEMENT}</p><dl>").map_err(|_| Error::TooLarge)?;
            for (key, value) in &metadata {
                write!(&mut text, "<dt>{}</dt><dd>{}</dd>", html(key), html(value))
                    .map_err(|_| Error::TooLarge)?;
            }
            text.write_str("</dl><table><thead><tr>")
                .map_err(|_| Error::TooLarge)?;
            for header in headers {
                write!(&mut text, "<th>{}</th>", html(header)).map_err(|_| Error::TooLarge)?;
            }
            text.write_str("</tr></thead><tbody>")
                .map_err(|_| Error::TooLarge)?;
            for row in rows {
                let class = match row.region {
                    Some(t::Region::Cdr1) => "cdr1",
                    Some(t::Region::Cdr2) => "cdr2",
                    Some(t::Region::Cdr3) => "cdr3",
                    _ => "",
                };
                write!(&mut text, "<tr class=\"{class}\">").map_err(|_| Error::TooLarge)?;
                for cell in cells(row)? {
                    write!(&mut text, "<td>{}</td>", html(&cell)).map_err(|_| Error::TooLarge)?;
                }
                text.write_str("</tr>").map_err(|_| Error::TooLarge)?;
            }
            text.write_str(if fragment {
                "</tbody></table></section>"
            } else {
                "</tbody></table></body></html>"
            })
            .map_err(|_| Error::TooLarge)?;
            (text.0.into_bytes(), "antibody-tracks.html", "text/html")
        }
    };
    if bytes.len() > MAX_BYTES {
        return Err(Error::TooLarge);
    }
    Ok(Exported {
        bytes,
        filename,
        mime,
    })
}
fn spreadsheet(value: &str) -> String {
    if value.trim_start().starts_with(['=', '+', '-', '@']) || value.starts_with(['\t', '\r', '\n'])
    {
        format!("'{value}")
    } else {
        value.into()
    }
}
/// TSV repeats source metadata on every row. Enforce its byte ceiling while
/// writing, before those repeated cells can amplify into an oversized buffer.
struct TableBytes(Vec<u8>);
impl std::io::Write for TableBytes {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0
            .len()
            .checked_add(bytes.len())
            .filter(|size| *size <= MAX_BYTES)
            .ok_or_else(|| std::io::Error::other("antibody export byte limit"))?;
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
struct HtmlText(String);
impl std::fmt::Write for HtmlText {
    fn write_str(&mut self, text: &str) -> std::fmt::Result {
        self.0
            .len()
            .checked_add(text.len())
            .filter(|size| *size <= MAX_BYTES)
            .ok_or(std::fmt::Error)?;
        self.0.push_str(text);
        Ok(())
    }
}
fn html(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}

#[cfg(test)]
mod tests;

/// Native export admission additionally checks the full installed biological corpus.
#[cfg(not(target_arch = "wasm32"))]
pub fn document(
    source: &Molecule,
    event: &EventBinding,
    report: &t::Report,
    request: Request,
) -> Result<Exported, Error> {
    report
        .validate_binding(&report.context_revision)
        .map_err(|error| bad(&error.to_string()))?;
    document_receipt(source, event, report, request)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn alignment(
    source: &AlignmentDocument,
    report: &antibody_alignment::Report,
    request: Request,
) -> Result<Exported, Error> {
    report.validate_source(
        source,
        &report.source,
        &report.analysis.evidence.options,
        &report.analysis.evidence.limits,
        &report.analysis.selection,
    )?;
    alignment_receipt(source, report, request)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn alignment_rows(
    source: &AlignmentDocument,
    rows: &[(&antibody_alignment::Report, usize)],
    scope: Scope,
    format: Format,
) -> Result<Exported, Error> {
    for (report, _) in rows {
        report.validate_source(
            source,
            &report.source,
            &report.analysis.evidence.options,
            &report.analysis.evidence.limits,
            &report.analysis.selection,
        )?;
    }
    alignment_rows_receipt(source, rows, scope, format)
}

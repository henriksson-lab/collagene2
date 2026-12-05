//! Source-bound control reference exports after fresh native proposal generation.
use super::*;
use crate::{formats::sequence, output::pdf};
use std::io::Write;

dto! {
    #[derive(Copy)]
    pub enum ReviewFormat { Json, Tsv, Html, Pdf }
}
dto! {
    #[derive(Copy)]
    pub enum SequenceFormat { Fasta, Genbank }
}
dto! {
    pub enum Selection {
        Review { format: ReviewFormat },
        ControlSequence { control_id: String, format: SequenceFormat },
    }
}
dto! {
    pub struct Request {
        pub expected_report_revision: String,
        pub selection: Selection,
    }
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        if !digest(&self.expected_report_revision)
            || matches!(&self.selection, Selection::ControlSequence { control_id, .. } if !digest(control_id))
        {
            return Err(bad("export requires the exact report/control identity"));
        }
        Ok(())
    }
    pub fn revision(
        &self,
        candidate: &Candidate,
        target: &Molecule,
        proposal: &super::Request,
    ) -> Result<String, Error> {
        self.validate()?;
        bounded_json::hash(&(
            ENGINE,
            "export",
            proposal.revision(candidate, target)?,
            self,
        ))
    }
}
dto! {
    pub struct Exported {
        pub context_revision: String,
        pub report_revision: String,
        pub selection: Selection,
        pub filename: String,
        pub mime: String,
        pub content_revision: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, u8, MAX_REPORT_BYTES>")]
        pub bytes: Vec<u8>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub warnings: Vec<String>,
    }
}
impl Exported {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if self.context_revision != expected
            || !digest(expected)
            || !digest(&self.report_revision)
            || self.bytes.is_empty()
            || self.bytes.len() > MAX_REPORT_BYTES
            || self.content_revision != blake3::hash(&self.bytes).to_hex().as_str()
            || self.warnings.len() > 128
            || self.warnings.iter().any(|w| w.len() > 8192)
        {
            return Err(bad("export binding/content differs"));
        }
        let (filename, mime) = names(&self.selection);
        if self.filename != filename || self.mime != mime {
            return Err(bad("export format differs"));
        }
        match &self.selection {
            Selection::Review {
                format: ReviewFormat::Pdf,
            } if !self.bytes.starts_with(b"%PDF-") => return Err(bad("invalid control PDF")),
            Selection::ControlSequence { control_id, .. } if !digest(control_id) => {
                return Err(bad("invalid selected control"));
            }
            _ => (),
        }
        if !matches!(
            &self.selection,
            Selection::Review {
                format: ReviewFormat::Pdf
            }
        ) && std::str::from_utf8(&self.bytes).is_err()
        {
            return Err(bad("control text export is not UTF-8"));
        }
        Ok(())
    }
}
fn names(selection: &Selection) -> (&'static str, &'static str) {
    match selection {
        Selection::Review { format } => match format {
            ReviewFormat::Json => ("control-proposals.json", "application/json"),
            ReviewFormat::Tsv => ("control-proposals.tsv", "text/tab-separated-values"),
            ReviewFormat::Html => ("control-proposals.html", "text/html"),
            ReviewFormat::Pdf => ("control-proposals.pdf", "application/pdf"),
        },
        Selection::ControlSequence {
            format: SequenceFormat::Fasta,
            ..
        } => ("control-reference.fasta", "text/plain"),
        Selection::ControlSequence {
            format: SequenceFormat::Genbank,
            ..
        } => ("control-reference.gb", "text/plain"),
    }
}
impl Selection {
    pub fn mime(&self) -> &'static str {
        names(self).1
    }
    pub fn filename(&self) -> &'static str {
        names(self).0
    }
}

struct Bytes(Vec<u8>);
impl Write for Bytes {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > MAX_REPORT_BYTES.saturating_sub(self.0.len()) {
            return Err(std::io::Error::other("control export size limit"));
        }
        self.0
            .try_reserve(bytes.len())
            .map_err(|_| std::io::Error::other("control export allocation"))?;
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn source_label(source: &Source) -> String {
    match source {
        Source::Input(id) => format!("Input {id}"),
        Source::Step(index) => format!("Reconstructed step {}", index + 1),
    }
}
fn description(outcome: &Outcome) -> String {
    match outcome {
        Outcome::Proposed { control_id } => format!("Proposed control {control_id}"),
        Outcome::EquivalentReference { source } => format!(
            "{} has an equivalent reference sequence/topology; no distinct control proposed",
            source_label(source)
        ),
        Outcome::Unavailable { reason } => format!("Unavailable: {reason}"),
    }
}
fn review_lines(report: &Report) -> Vec<String> {
    let mut lines = vec![
        STATEMENT.into(),
        format!(
            "Plan {}; target {}; control review {}.",
            report.plan_revision, report.target_revision, report.report_revision
        ),
        format!(
            "Intended route: {:?}; {} failed and {} blocked native checks.",
            report.intended_status, report.intended_failed_checks, report.intended_blocked_checks
        ),
    ];
    for row in &report.outcomes {
        lines.push(format!("{}: {}", row.id, description(&row.outcome)));
    }
    for control in &report.controls {
        lines.push(format!(
            "{} · {} · {} bases · {:?} · revision {} · purposes {}",
            control.molecule.name,
            source_label(&control.source),
            control.molecule.sequence.len(),
            control.molecule.topology,
            control.source_revision,
            control.comparison_ids.join(", ")
        ));
    }
    lines.extend(
        report
            .assumptions
            .iter()
            .map(|s| format!("Native route assumption: {s}")),
    );
    lines
}
fn spreadsheet(value: &str) -> String {
    if value.trim_start().starts_with(['=', '+', '-', '@']) || value.starts_with(['\t', '\r', '\n'])
    {
        format!("'{value}")
    } else {
        value.into()
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn render_review(report: &Report, format: ReviewFormat) -> Result<(Vec<u8>, Vec<String>), Error> {
    let mut bytes = Bytes(Vec::new());
    match format {
        ReviewFormat::Json => {
            serde_json::to_writer_pretty(&mut bytes, report).map_err(|_| Error::TooLarge)?
        }
        ReviewFormat::Tsv => {
            let mut table = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_writer(&mut bytes);
            table
                .write_record([
                    "Plan revision",
                    "Target revision",
                    "Report revision",
                    "Comparison",
                    "Outcome",
                    "Scope statement",
                ])
                .map_err(|_| Error::TooLarge)?;
            for outcome in &report.outcomes {
                table
                    .write_record([
                        report.plan_revision.clone(),
                        report.target_revision.clone(),
                        report.report_revision.clone(),
                        spreadsheet(&outcome.id),
                        spreadsheet(&description(&outcome.outcome)),
                        STATEMENT.into(),
                    ])
                    .map_err(|_| Error::TooLarge)?;
            }
            table.flush().map_err(|_| Error::TooLarge)?;
        }
        ReviewFormat::Html => {
            bytes.write_all(b"<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>Requested control references</title><body><h1>Requested control references</h1>").map_err(|_| Error::TooLarge)?;
            for line in review_lines(report) {
                write!(
                    &mut bytes,
                    "<p>{}</p>",
                    verification::output::escape_html(&line)
                )
                .map_err(|_| Error::TooLarge)?;
            }
            bytes
                .write_all(b"</body></html>")
                .map_err(|_| Error::TooLarge)?;
        }
        ReviewFormat::Pdf => {
            let blocks = review_lines(report)
                .into_iter()
                .map(pdf::ReviewBlock::Paragraph)
                .collect::<Vec<_>>();
            let (bytes, _, warnings) = pdf::export_documentary_pdf(
                pdf::DocumentaryKind::ControlConstructs,
                "Requested control references",
                "CONTROL PROPOSALS / REFERENCE SEQUENCES",
                &report.plan_revision,
                &report.report_revision,
                &blocks,
            )?;
            if bytes.len() > MAX_REPORT_BYTES {
                return Err(Error::TooLarge);
            }
            return Ok((bytes, warnings));
        }
    }
    Ok((bytes.0, Vec::new()))
}
/// Export accepts a plan/request and freshly reconstructs the proposals. It never
/// accepts an imported report as a substitute for source or native computation.
#[cfg(not(target_arch = "wasm32"))]
pub fn prepare(
    candidate: &Candidate,
    target: &Molecule,
    proposal: &super::Request,
    request: &Request,
    cancel: &mut impl FnMut() -> bool,
) -> Result<Exported, Error> {
    let context_revision = request.revision(candidate, target, proposal)?;
    let report = super::inspect(candidate, target, proposal, cancel)?;
    if report.report_revision != request.expected_report_revision {
        return Err(bad("control report changed; request export again"));
    }
    let (bytes, mut warnings) = match &request.selection {
        Selection::Review { format } => render_review(&report, *format)?,
        Selection::ControlSequence { control_id, format } => {
            let control = report
                .controls
                .iter()
                .find(|c| &c.id == control_id)
                .ok_or_else(|| bad("selected control is absent"))?;
            let result = sequence::export_with_report(
                &control.molecule,
                match format {
                    SequenceFormat::Fasta => sequence::TextFormat::Fasta,
                    SequenceFormat::Genbank => sequence::TextFormat::GenBank,
                },
            )?;
            (result.text.into_bytes(), result.warnings)
        }
    };
    warnings.push(STATEMENT.into());
    let (filename, mime) = names(&request.selection);
    let exported = Exported {
        context_revision,
        report_revision: report.report_revision,
        selection: request.selection.clone(),
        filename: filename.into(),
        mime: mime.into(),
        content_revision: blake3::hash(&bytes).to_hex().to_string(),
        bytes,
        warnings,
    };
    exported.validate_binding(&exported.context_revision)?;
    Ok(exported)
}

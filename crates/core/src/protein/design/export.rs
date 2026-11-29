//! Read-only native sequence/mapping exports; no coding search is repeated.
use super::*;
use crate::{documents::workspace::Workspace, encoding::bounded_json};
use serde::{Deserialize, Serialize};
use std::fmt::Write;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum ExportFormat {
    ReportJson,
    MappingTsv,
    Html,
    TargetFasta,
    CodingVariantFasta { variant_id: String },
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Exported {
    pub engine_version: String,
    pub context_revision: String,
    pub report_revision: String,
    pub format: ExportFormat,
    pub text: String,
    pub filename: String,
    pub mime: String,
    pub export_revision: String,
}
impl ExportFormat {
    fn validate(&self) -> Result<(), Error> {
        if let Self::CodingVariantFasta { variant_id } = self {
            if !text(variant_id, 128) {
                return Err(bad("invalid coding variant export ID"));
            }
        }
        Ok(())
    }
    fn descriptor(&self) -> (&'static str, &'static str) {
        match self {
            Self::ReportJson => ("protein-design.json", "application/json"),
            Self::MappingTsv => ("protein-design-mapping.tsv", "text/tab-separated-values"),
            Self::Html => ("protein-design.html", "text/html"),
            Self::TargetFasta => ("protein-design-target.faa", "text/plain"),
            Self::CodingVariantFasta { .. } => ("protein-design-coding.fna", "text/plain"),
        }
    }
}
pub fn export_revision(
    workspace: &Workspace,
    report: &Report,
    format: &ExportFormat,
) -> Result<String, Error> {
    report.validate_request(workspace, &report.request)?;
    format.validate()?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        "export",
        &report.context_revision,
        &report.report_revision,
        format,
    ))
}
struct Text(String);
impl Write for Text {
    fn write_str(&mut self, value: &str) -> std::fmt::Result {
        if value.len() > MAX_REPORT_BYTES.saturating_sub(self.0.len()) {
            return Err(std::fmt::Error);
        }
        self.0.push_str(value);
        Ok(())
    }
}
impl Text {
    fn escaped(&mut self, value: &str) -> std::fmt::Result {
        for c in value.chars() {
            match c {
                '&' => self.write_str("&amp;")?,
                '<' => self.write_str("&lt;")?,
                '>' => self.write_str("&gt;")?,
                '"' => self.write_str("&quot;")?,
                '\'' => self.write_str("&#39;")?,
                _ => self.write_char(c)?,
            }
        }
        Ok(())
    }
}
impl Report {
    pub fn export(&self, workspace: &Workspace, format: ExportFormat) -> Result<Exported, Error> {
        let context_revision = export_revision(workspace, self, &format)?;
        let mut out = Text(String::new());
        let render = (|| -> std::fmt::Result {
            match &format {
                ExportFormat::ReportJson => {
                    // Full report admission happened before allocation.
                    out.0 = serde_json::to_string(self).map_err(|_| std::fmt::Error)?;
                }
                ExportFormat::MappingTsv => {
                    writeln!(
                        out,
                        "segment_id\ttarget_start_0\ttarget_end_exclusive\torigin\tsource_id\tsource_start_0\tsource_end_exclusive\tliteral_linker"
                    )?;
                    for mapping in &self.segments {
                        write!(
                            out,
                            "{}\t{}\t{}\t",
                            mapping.segment_id, mapping.target_start, mapping.target_end
                        )?;
                        match &mapping.kind {
                            SegmentKind::Source {
                                source_id,
                                start,
                                end,
                            } => writeln!(out, "source\t{source_id}\t{start}\t{end}\t")?,
                            SegmentKind::Linker { sequence } => {
                                writeln!(out, "literal linker\t\t\t\t{sequence}")?
                            }
                        }
                    }
                    if self.request.terminal_stop {
                        writeln!(
                            out,
                            "declared terminal stop\t{}\t{}\tdeclared terminal stop\t\t\t\t*",
                            self.target.sequence.len() - 1,
                            self.target.sequence.len()
                        )?;
                    }
                }
                ExportFormat::TargetFasta | ExportFormat::CodingVariantFasta { .. } => {
                    let (name, sequence) = match &format {
                        ExportFormat::TargetFasta => {
                            (self.target.name.as_str(), self.target.sequence.as_str())
                        }
                        ExportFormat::CodingVariantFasta { variant_id } => {
                            let variant = self
                                .variants
                                .iter()
                                .find(|row| &row.id == variant_id)
                                .ok_or(std::fmt::Error)?;
                            let candidate =
                                variant.design.candidate.as_ref().ok_or(std::fmt::Error)?;
                            (variant.id.as_str(), candidate.sequence.as_str())
                        }
                        _ => unreachable!(),
                    };
                    writeln!(
                        out,
                        ">{} declared_sequence_intent_only",
                        name.replace(' ', "_")
                    )?;
                    for chunk in sequence.as_bytes().chunks(80) {
                        writeln!(
                            out,
                            "{}",
                            std::str::from_utf8(chunk).map_err(|_| std::fmt::Error)?
                        )?;
                    }
                }
                ExportFormat::Html => {
                    write!(
                        out,
                        r#"<!doctype html><html><head><meta charset="utf-8"><title>Protein design handoff</title></head><body><h1>"#
                    )?;
                    out.escaped(&self.target.name)?;
                    write!(out, "</h1><p>")?;
                    out.escaped(STATEMENT)?;
                    write!(out, "</p><p>Context: ")?;
                    out.escaped(&self.context_revision)?;
                    write!(out, "</p><h2>Declared target protein</h2><pre>")?;
                    out.escaped(self.target.sequence.as_str())?;
                    write!(
                        out,
                        "</pre><h2>Exact retained sources</h2><table><tr><th>Role</th><th>Document</th><th>Event</th><th>Revision</th></tr>"
                    )?;
                    for source in &self.sources {
                        write!(out, "<tr><td>")?;
                        out.escaped(&source.id)?;
                        write!(out, "</td><td>")?;
                        out.escaped(&source.event.document_id)?;
                        write!(out, "</td><td>")?;
                        out.escaped(&source.event.event_id)?;
                        write!(out, "</td><td>")?;
                        out.escaped(&source.event.revision)?;
                        write!(out, "</td></tr>")?;
                    }
                    write!(
                        out,
                        "</table><h2>Source-bound intervals and linkers</h2><table><tr><th>Occurrence</th><th>Target AA interval (zero-based, end exclusive)</th><th>Origin</th></tr>"
                    )?;
                    for mapping in &self.segments {
                        write!(out, "<tr><td>")?;
                        out.escaped(&mapping.segment_id)?;
                        write!(
                            out,
                            "</td><td>{}..{}</td><td>",
                            mapping.target_start, mapping.target_end
                        )?;
                        match &mapping.kind {
                            SegmentKind::Source {
                                source_id,
                                start,
                                end,
                            } => {
                                out.escaped(source_id)?;
                                write!(out, " AA {start}..{end}")?;
                            }
                            SegmentKind::Linker { sequence } => {
                                write!(out, "Literal AA: ")?;
                                out.escaped(sequence)?;
                            }
                        }
                        write!(out, "</td></tr>")?;
                    }
                    write!(out, "</table><h2>Coding variants</h2>")?;
                    for variant in &self.variants {
                        write!(out, "<h3>")?;
                        out.escaped(&variant.id)?;
                        write!(
                            out,
                            "</h3><p>Status {:?}; search complete {}; preference optimum proved {}. These flags concern the bounded coding model, not biological performance.</p>",
                            variant.design.status,
                            variant.design.search_complete,
                            variant.design.optimality_proven
                        )?;
                        if let Some(candidate) = &variant.design.candidate {
                            write!(out, "<pre>")?;
                            out.escaped(candidate.sequence.as_str())?;
                            write!(out, "</pre>")?;
                        }
                    }
                    write!(
                        out,
                        "<p>Exact source event/revision pins, annotation ordinals, constraints, host evidence and checker details are retained in the complete JSON report.</p></body></html>"
                    )?;
                }
            }
            Ok(())
        })();
        render.map_err(|_| {
            bad("export exceeds its bound or the selected coding variant has no checked candidate")
        })?;
        let (filename, mime) = format.descriptor();
        let mut export = Exported {
            engine_version: ENGINE_VERSION.into(),
            context_revision,
            report_revision: self.report_revision.clone(),
            format,
            text: out.0,
            filename: filename.into(),
            mime: mime.into(),
            export_revision: String::new(),
        };
        export.export_revision = export.identity()?;
        export.validate_binding(&export.context_revision)?;
        Ok(export)
    }
}
impl Exported {
    fn identity(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.report_revision,
            &self.format,
            &self.text,
            &self.filename,
            &self.mime,
        ))
    }
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.format.validate()?;
        let (filename, mime) = self.format.descriptor();
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || !digest(&self.report_revision)
            || self.text.len() > MAX_REPORT_BYTES
            || self.filename != filename
            || self.mime != mime
            || self.export_revision != self.identity()?
        {
            return Err(bad("export binding differs"));
        }
        Ok(())
    }
}

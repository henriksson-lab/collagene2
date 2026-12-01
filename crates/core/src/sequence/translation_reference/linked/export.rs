//! Bounded source-bound codon and nucleotide exports; no report import is accepted.
use super::*;
use std::fmt::Write;
dto! {
    pub enum Format {
        CodonsTsv,
        NucleotideFasta,
    }
}
dto! { pub struct Exported {
    pub context_revision: String,
    pub request_revision: String,
    pub format: Format,
    pub filename: String,
    pub mime: String,
    pub bytes: Vec<u8>,
} }
impl Format {
    pub fn filename(&self) -> &'static str {
        match self {
            Self::CodonsTsv => "linked-codons.tsv",
            Self::NucleotideFasta => "linked-nucleotide-regions.fasta",
        }
    }
    pub fn mime(&self) -> &'static str {
        match self {
            Self::CodonsTsv => "text/tab-separated-values;charset=utf-8",
            Self::NucleotideFasta => "text/plain;charset=utf-8",
        }
    }
}
pub fn export_revision(
    workspace: &Workspace,
    request: &Request,
    format: Format,
) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE, "export", revision(workspace, request)?, format))
}
struct Text {
    value: String,
    maximum: usize,
}
impl Write for Text {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        if s.len() > self.maximum.saturating_sub(self.value.len()) {
            return Err(std::fmt::Error);
        }
        self.value.push_str(s);
        Ok(())
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub fn export(workspace: &Workspace, request: &Request, format: Format) -> Result<Exported, Error> {
    let report = inspect(workspace, request)?;
    let context_revision =
        bounded_json::hash(&(ENGINE, "export", &report.context_revision, &format))?;
    let mut text = Text {
        value: String::new(),
        maximum: request.limits.max_report_bytes,
    };
    let write_result = (|| -> std::fmt::Result {
        if format == Format::CodonsTsv {
            writeln!(text, "# {STATEMENT}")?;
            writeln!(
                text,
                "# protein_document={} protein_event={} protein_revision={}",
                report.protein.document_id, report.protein.event_id, report.protein.revision
            )?;
            writeln!(
                text,
                "# nucleotide_document={} nucleotide_event={} nucleotide_revision={} alphabet={:?}",
                report.source.document_id,
                report.source.event_id,
                report.source.revision,
                report.source_alphabet
            )?;
            writeln!(
                text,
                "# genetic_code={} code_revision={} frame_skip={} initiation={:?} terminal_stop_omitted={} trailing_bases={}",
                report.code.descriptor.id,
                report.code.revision,
                report.options.frame,
                report.options.initiation,
                report.terminal_stop_omitted,
                report.trailing_bases
            )?;
            writeln!(
                text,
                "interval\tprotein_index_zero_based\tamino_acid\tcodon\tsource_indices_zero_based\tsource_strands\tbiological_ordinals\tinitiator_recoded"
            )?;
            for (interval, mapped) in report.intervals.iter().enumerate() {
                for row in &mapped.codons {
                    let [a, b, c] = &row.calls;
                    writeln!(
                        text,
                        "{}\t{}\t{}\t{}\t{},{},{}\t{},{},{}\t{},{},{}\t{}",
                        interval,
                        row.protein_index,
                        row.amino_acid,
                        row.codon,
                        a.source_index,
                        b.source_index,
                        c.source_index,
                        if a.reverse { "-" } else { "+" },
                        if b.reverse { "-" } else { "+" },
                        if c.reverse { "-" } else { "+" },
                        a.biological_ordinal,
                        b.biological_ordinal,
                        c.biological_ordinal,
                        row.initiator_recoded
                    )?;
                }
            }
        } else {
            for (i, mapped) in report.intervals.iter().enumerate() {
                writeln!(
                    text,
                    ">linked-region-{} protein_interval={}..{} protein_event={} protein_revision={} source_event={} source_revision={} alphabet={:?} genetic_code={} code_revision={} frame_skip={} initiation={:?} terminal_stop_omitted={} trailing_bases={} translation_context={} reference_translation_only=true",
                    i + 1,
                    mapped.interval.start,
                    mapped.interval.end,
                    report.protein.event_id,
                    report.protein.revision,
                    report.source.event_id,
                    report.source.revision,
                    report.source_alphabet,
                    report.code.descriptor.id,
                    report.code.revision,
                    report.options.frame,
                    report.options.initiation,
                    report.terminal_stop_omitted,
                    report.trailing_bases,
                    report.translation_context_revision
                )?;
                let mut column = 0;
                for row in &mapped.codons {
                    for base in row.codon.bytes() {
                        text.write_char(base as char)?;
                        column += 1;
                        if column == 60 {
                            text.write_char('\n')?;
                            column = 0;
                        }
                    }
                }
                if column != 0 {
                    text.write_char('\n')?;
                }
            }
        }
        Ok(())
    })();
    write_result.map_err(|_| Error::TooLarge)?;
    let (filename, mime) = (format.filename(), format.mime());
    let exported = Exported {
        context_revision,
        request_revision: report.context_revision,
        format,
        filename: filename.into(),
        mime: mime.into(),
        bytes: text.value.into_bytes(),
    };
    exported.validate_binding(&exported.context_revision)?;
    Ok(exported)
}
impl Exported {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        let (filename, mime) = (self.format.filename(), self.format.mime());
        if !digest(expected)
            || self.context_revision != expected
            || !digest(&self.request_revision)
            || bounded_json::hash(&(ENGINE, "export", &self.request_revision, &self.format))?
                != expected
            || self.filename != filename
            || self.mime != mime
            || self.bytes.is_empty()
            || self.bytes.len() > MAX_REPORT_BYTES
            || std::str::from_utf8(&self.bytes).is_err()
        {
            return Err(bad("Linked export context, format or byte bounds differ"));
        }
        Ok(())
    }
    pub fn validate_request(
        &self,
        workspace: &Workspace,
        request: &Request,
        format: Format,
    ) -> Result<(), Error> {
        let expected = export_revision(workspace, request, format.clone())?;
        self.validate_binding(&expected)?;
        if self.format != format || self.bytes.len() > request.limits.max_report_bytes {
            return Err(bad("Linked export request differs"));
        }
        Ok(())
    }
}

use super::*;
use crate::{encoding::bounded_json, formats::oligos};
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum ExportFormat {
    Csv,
    Tsv,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Exported {
    pub context_revision: String,
    pub report_revision: String,
    pub format: ExportFormat,
    pub text: String,
    pub mime: String,
    pub filename: String,
    pub oligo_count: usize,
    pub statement: String,
    pub export_revision: String,
}
pub fn export_revision(
    source: &Molecule,
    request: &Request,
    format: ExportFormat,
) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE_VERSION, "export", revision(source, request)?, format))
}
pub(super) fn from_report(
    report: &Report,
    format: ExportFormat,
    context: String,
) -> Result<Exported, Error> {
    let OligoOutput::Available { oligos: rows } = &report.output else {
        return Err(Error::TooLarge);
    };
    // Generated table bytes are actual authored records, not a provider claim.
    // The current table owner supplies canonical parsing and formula-safe export.
    let mut writer = csv::Writer::from_writer(Vec::new());
    writer
        .write_record([
            "Name",
            "Ordered sequence",
            "Source revision",
            "Code revision",
            "Context revision",
            "Distinct DNA variants",
            "Target residue signatures",
            "Pool memberships (zero-based)",
            "Scope",
        ])
        .map_err(|error| bad(&error.to_string()))?;
    for row in rows {
        let indices = serde_json::to_string(&row.pools).map_err(|error| bad(&error.to_string()))?;
        writer
            .write_record([
                row.name.as_str(),
                row.ordered_sequence.as_str(),
                report.request.source_revision.as_str(),
                report.code.revision.as_str(),
                report.context_revision.as_str(),
                &report.totals.distinct_dna.to_string(),
                &report.totals.requested_residue_signatures.to_string(),
                indices.as_str(),
                STATEMENT,
            ])
            .map_err(|error| bad(&error.to_string()))?;
    }
    let bytes = writer
        .into_inner()
        .map_err(|error| bad(&error.to_string()))?;
    if bytes.len() > oligos::MAX_TABLE_BYTES {
        return Err(Error::TooLarge);
    }
    let generated = std::str::from_utf8(&bytes).map_err(|_| bad("generated table is not UTF8"))?;
    let table = oligos::import_oligos(
        generated,
        &oligos::OligoImportOptions {
            purpose: oligos::OligoPurpose::SequenceDesign,
            ..Default::default()
        },
    )?;
    let delimiter = match format {
        ExportFormat::Csv => oligos::Delimiter::Comma,
        ExportFormat::Tsv => oligos::Delimiter::Tab,
    };
    let output =
        oligos::export_oligos(&table, delimiter, oligos::TableExportMode::SpreadsheetSafe)?;
    let mut result = Exported {
        context_revision: context,
        report_revision: report.report_revision.clone(),
        format,
        text: output.text,
        mime: match format {
            ExportFormat::Csv => "text/csv",
            ExportFormat::Tsv => "text/tab-separated-values",
        }
        .into(),
        filename: match format {
            ExportFormat::Csv => "codon-library-oligos.csv",
            ExportFormat::Tsv => "codon-library-oligos.tsv",
        }
        .into(),
        oligo_count: rows.len(),
        statement: STATEMENT.into(),
        export_revision: String::new(),
    };
    bounded_json::preflight(&result, MAX_REPORT_BYTES)?;
    result.export_revision = bounded_json::hash(&result)?;
    Ok(result)
}
pub fn export(
    source: &Molecule,
    request: &Request,
    format: ExportFormat,
) -> Result<Exported, Error> {
    let report = assess(source, request)?;
    from_report(&report, format, export_revision(source, request, format)?)
}
impl Exported {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        let (mime, filename) = match self.format {
            ExportFormat::Csv => ("text/csv", "codon-library-oligos.csv"),
            ExportFormat::Tsv => ("text/tab-separated-values", "codon-library-oligos.tsv"),
        };
        if expected.len() != 64
            || !expected
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            || self.report_revision.len() != 64
            || !self
                .report_revision
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            || self.mime != mime
            || self.filename != filename
            || self.context_revision != expected
            || self.oligo_count == 0
            || self.oligo_count > MAX_OLIGOS
            || self.statement != STATEMENT
        {
            return Err(bad("export binding/count changed"));
        }
        let mut copy = self.clone();
        copy.export_revision.clear();
        if bounded_json::hash(&copy)? != self.export_revision {
            return Err(bad("export revision changed"));
        }
        Ok(())
    }
}

impl Report {
    /// Export the actual source-bound design without repeating alternative search.
    pub fn export(
        &self,
        source: &Molecule,
        request: &Request,
        format: ExportFormat,
    ) -> Result<Exported, Error> {
        self.validate_request(source, request)?;
        from_report(self, format, export_revision(source, request, format)?)
    }
}

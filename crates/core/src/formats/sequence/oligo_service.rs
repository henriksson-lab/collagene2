//! Native oligo-table parsing, row projection and artifact generation.
use super::{ImportReport, file_service::Artifact};
use crate::formats::oligos::{
    self, Delimiter, OligoImportOptions, OligoTable, TableExportMode, TablePreview,
};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Request {
    Inspect {
        text: String,
        delimiter: Delimiter,
        has_header: bool,
    },
    Import {
        text: String,
        options: OligoImportOptions,
    },
    Original {
        table: OligoTable,
    },
    Export {
        table: OligoTable,
        delimiter: Delimiter,
        mode: TableExportMode,
    },
    OpenRows {
        table: OligoTable,
        rows: Vec<usize>,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Outcome {
    Inspected(TablePreview),
    Imported(OligoTable),
    Artifact(Artifact),
    Opened {
        table: OligoTable,
        report: ImportReport,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Receipt {
    pub context_revision: String,
    pub outcome: Outcome,
}
impl Request {
    pub fn revision(&self) -> Result<String, Error> {
        match self {
            Self::Inspect { text, .. } | Self::Import { text, .. }
                if text.len() > oligos::MAX_TABLE_BYTES =>
            {
                return Err(Error::TooLarge);
            }
            Self::Original { table }
            | Self::Export { table, .. }
            | Self::OpenRows { table, .. } => table.validate_receipt()?,
            _ => (),
        }
        if matches!(self,Self::OpenRows {rows,..} if rows.len()>oligos::MAX_TABLE_ROWS) {
            return Err(Error::TooLarge);
        }
        crate::encoding::bounded_json::hash(&("native-oligo-files-1", self))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(self) -> Result<Receipt, Error> {
        let context_revision = self.revision()?;
        let outcome = match self {
            Self::Inspect {
                text,
                delimiter,
                has_header,
            } => Outcome::Inspected(oligos::inspect_table(&text, delimiter, has_header)?),
            Self::Import { text, options } => {
                Outcome::Imported(oligos::import_oligos(&text, &options)?)
            }
            Self::Original { table } => {
                let bytes = table.original_bytes()?;
                Outcome::Artifact(Artifact::new(
                    context_revision.clone(),
                    table.source_blake3,
                    "original-oligos",
                    ".txt",
                    "text/plain",
                    bytes,
                    vec![],
                )?)
            }
            Self::Export {
                table,
                delimiter,
                mode,
            } => {
                let report = oligos::export_oligos(&table, delimiter, mode)?;
                let (extension, mime) = match delimiter {
                    Delimiter::Comma => (".csv", "text/csv"),
                    Delimiter::Tab => (".tsv", "text/tab-separated-values"),
                };
                Outcome::Artifact(Artifact::new(
                    context_revision.clone(),
                    table.source_blake3,
                    "oligo-order-sheet",
                    extension,
                    mime,
                    report.text.into_bytes(),
                    report.warnings,
                )?)
            }
            Self::OpenRows { table, rows } => {
                let report = table.selected_molecules(&rows)?;
                Outcome::Opened { table, report }
            }
        };
        let receipt = Receipt {
            context_revision,
            outcome,
        };
        receipt.validate_native()?;
        Ok(receipt)
    }
}
impl Receipt {
    pub fn validate_receipt(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision || revision.len() != 64 {
            return Err(Error::Format("Oligo file context changed".into()));
        }
        match &self.outcome {
            Outcome::Inspected(preview) => {
                if preview.headers.len() > oligos::MAX_TABLE_COLUMNS
                    || preview.rows.len() > oligos::MAX_TABLE_ROWS
                    || preview.rows.iter().any(|row| {
                        row.len() > oligos::MAX_TABLE_COLUMNS || row.iter().any(|s| s.len() > 8192)
                    })
                {
                    return Err(Error::TooLarge);
                }
                crate::encoding::bounded_json::preflight(preview, super::MAX_IMPORT_BYTES)?;
            }
            Outcome::Imported(table) => table.validate_receipt()?,
            Outcome::Opened { table, report } => {
                table.validate_receipt()?;
                report.validate_bounds()?;
            }
            Outcome::Artifact(value) => value.validate_binding(revision)?,
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self) -> Result<(), Error> {
        self.validate_receipt(&self.context_revision)?;
        match &self.outcome {
            Outcome::Imported(table) | Outcome::Opened { table, .. } => table.validate()?,
            _ => (),
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn native_row_projection_preserves_source_and_rejects_edited_row_claims() {
        let receipt = Request::Import {
            text: "name,sequence\nprimer,ACGTACGTACGTACGTACGT\n".into(),
            options: OligoImportOptions::default(),
        }
        .execute()
        .unwrap();
        let Outcome::Imported(table) = receipt.outcome else {
            panic!("expected oligos")
        };
        let source = table.source_blake3.clone();
        let receipt = Request::OpenRows {
            table,
            rows: vec![0],
        }
        .execute()
        .unwrap();
        let Outcome::Opened { mut table, report } = receipt.outcome else {
            panic!("expected rows")
        };
        assert_eq!(table.source_blake3, source);
        assert_eq!(report.molecules.len(), 1);
        assert_eq!(
            report.molecules[0].sequence.as_str(),
            "ACGTACGTACGTACGTACGT"
        );
        table.records[0].name = "changed".into();
        assert!(table.validate().is_err());
    }
}

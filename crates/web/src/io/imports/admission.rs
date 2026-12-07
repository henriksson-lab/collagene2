//! Incremental accounting for one multi-file sequence upload.
use collagene_core::formats::original::source::{self, Files};

/// One upload's retained results. Admission precedes mutation, so a failed file
/// cannot grow this owner beyond the existing import-report contract.
pub(crate) struct ImportBatch {
    report: collagene_core::formats::sequence::ImportReport,
    bytes: usize,
}
impl ImportBatch {
    pub(crate) fn new() -> Self {
        Self {
            report: collagene_core::formats::sequence::ImportReport {
                molecules: vec![],
                warnings: vec![],
                sources: Files::new(),
            },
            // JSON representation of the empty (molecules, warnings) tuple.
            bytes: 7,
        }
    }
    pub(crate) fn append(
        &mut self,
        incoming: collagene_core::formats::sequence::ImportReport,
    ) -> Result<(), String> {
        use collagene_core::{encoding::bounded_json, formats::sequence::MAX_IMPORT_BYTES};
        use collagene_model::Error;
        incoming
            .validate_bounds()
            .map_err(|error| error.to_string())?;
        if self
            .report
            .molecules
            .len()
            .checked_add(incoming.molecules.len())
            .is_none_or(|n| n > 1000)
        {
            return Err(Error::TooLarge.to_string());
        }
        collagene_model::bounds::native_frame_preflight(
            self.report.molecules.iter().chain(&incoming.molecules),
            MAX_IMPORT_BYTES,
        )
        .map_err(|error| error.to_string())?;
        let mut bytes = self.bytes;
        let mut charge = |size: usize| -> Result<(), String> {
            bytes = bytes
                .checked_add(size)
                .filter(|n| *n <= MAX_IMPORT_BYTES)
                .ok_or_else(|| Error::TooLarge.to_string())?;
            Ok(())
        };
        for (index, molecule) in incoming.molecules.iter().enumerate() {
            charge(
                bounded_json::size(molecule, MAX_IMPORT_BYTES)
                    .map_err(|error| error.to_string())?,
            )?;
            charge(usize::from(index > 0 || !self.report.molecules.is_empty()))?;
        }
        for (index, warning) in incoming.warnings.iter().enumerate() {
            charge(
                bounded_json::size(warning, MAX_IMPORT_BYTES).map_err(|error| error.to_string())?,
            )?;
            charge(usize::from(index > 0 || !self.report.warnings.is_empty()))?;
        }
        for (hash, file) in &incoming.sources {
            if !self.report.sources.contains_key(hash) {
                charge(
                    source::retained_file_bytes(hash, file, MAX_IMPORT_BYTES)
                        .map_err(|error| error.to_string())?,
                )?;
            }
        }
        source::merge(&mut self.report.sources, incoming.sources)
            .map_err(|error| error.to_string())?;
        self.report.molecules.extend(incoming.molecules);
        self.report.warnings.extend(incoming.warnings);
        self.bytes = bytes;
        Ok(())
    }
    pub(crate) fn finish(self) -> Result<collagene_core::formats::sequence::ImportReport, String> {
        self.report
            .validate_bounds()
            .map_err(|error| error.to_string())?;
        Ok(self.report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::documents::workspace::WorkspaceAttachment;
    use collagene_model::{Molecule, Topology};

    fn original(name: &str, padding: usize) -> collagene_core::formats::sequence::ImportReport {
        let xml = format!(
            "<oneseq><!--{}--><sequence name='{name}' su='ACGT' sl='TGCA' circular='false'/></oneseq>",
            "x".repeat(padding)
        );
        collagene_core::formats::original::import_collagene_xml(xml.as_bytes()).unwrap()
    }

    #[test]
    fn multi_file_admission_deduplicates_before_retention_and_overflow_is_atomic() {
        let first = original("First", 16 << 20);
        let mut batch = ImportBatch::new();
        batch.append(first.clone()).unwrap();
        batch.append(first).unwrap();
        let old_bytes = batch.bytes;
        assert_eq!(batch.report.sources.len(), 1);
        assert_eq!(batch.report.molecules.len(), 2);
        assert_eq!(batch.bytes, batch.report.retained_bytes().unwrap());
        let second = original("Second", 16 << 20);
        assert!(batch.append(second).is_err());
        assert_eq!(batch.bytes, old_bytes);
        let report = batch.finish().unwrap();
        assert_eq!(report.sources.len(), 1);
        assert_eq!(report.molecules.len(), 2);
    }
}

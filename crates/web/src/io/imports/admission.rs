//! Admit one staged sequence addition against the complete existing workspace.
use collagene_core::{
    documents::{history::DocumentHistory, workspace::Workspace},
    formats::original::source::{self, Files},
};

pub(crate) fn stage(
    mut workspace: Workspace,
    additions: &[DocumentHistory],
    sources: Files,
) -> Result<Files, String> {
    source::merge(&mut workspace.attachments, sources).map_err(|error| error.to_string())?;
    for document in additions {
        document
            .contribute(&mut workspace)
            .map_err(|error| error.to_string())?;
    }
    if let Some(first) = additions.first() {
        workspace.active_document = first.id.clone();
    }
    workspace
        .validate_receipt()
        .map_err(|error| error.to_string())?;
    source::validate_references(workspace.revisions.values(), &workspace.attachments)
        .map_err(|error| error.to_string())?;
    Ok(workspace.attachments)
}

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

    #[test]
    fn full_workspace_admission_charges_models_history_and_sources_together() {
        let molecules = (0..3)
            .map(|index| {
                Molecule::dna(
                    format!("Existing {index}"),
                    &"A".repeat(9 << 20),
                    Topology::Linear,
                )
                .unwrap()
            })
            .collect();
        let mut current = Workspace::from_documents("Near full", molecules, 0).unwrap();
        for byte in [b'b', b'c', b'd'] {
            let bytes = vec![byte; 31 << 20];
            current.attachments.insert(
                blake3::hash(&bytes).to_hex().to_string(),
                WorkspaceAttachment {
                    kind: "retained-note".into(),
                    name: "Retained source".into(),
                    media_type: "application/octet-stream".into(),
                    bytes,
                },
            );
        }
        current.validate_receipt().unwrap();
        let before = current.receipt_expanded_bytes().unwrap();
        for with_sources in [false, true] {
            let (molecule, sources) = if with_sources {
                let mut report = original("New with original", 10 << 20);
                (report.molecules.remove(0), report.sources)
            } else {
                (
                    Molecule::dna("New plain sequence", &"C".repeat(9 << 20), Topology::Linear)
                        .unwrap(),
                    Files::new(),
                )
            };
            let addition = DocumentHistory::new("added", molecule).unwrap();
            assert!(stage(current.clone(), &[addition], sources).is_err());
            assert_eq!(current.documents.len(), 3);
            assert_eq!(current.attachments.len(), 3);
            assert_eq!(current.receipt_expanded_bytes().unwrap(), before);
        }
    }

    #[test]
    fn staged_import_reuses_existing_original_without_charging_its_bytes_twice() {
        let mut report = original("Imported", 1024);
        let addition = DocumentHistory::new("added", report.molecules.remove(0)).unwrap();
        let existing = Molecule::dna("Existing", "GCTA", Topology::Linear).unwrap();
        let mut current = Workspace::from_documents("Current", vec![existing], 0).unwrap();
        current.attachments = report.sources.clone();
        let files = stage(current, &[addition], report.sources).unwrap();
        assert_eq!(files.len(), 1);
    }
}

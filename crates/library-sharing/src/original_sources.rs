//! Publication bounds for indivisible original foreign source containers.
//! Exact originals remain private until every imported source record is in the
//! actual publication batch. Source metadata counts never authorize disclosure.
use crate::Error;
use collagene_core::formats::{benchling, geneious};
use collagene_model::Molecule;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Format {
    Geneious,
    Benchling,
}
impl Format {
    fn original_key(self) -> &'static str {
        match self {
            Self::Geneious => geneious::ORIGINAL_BASE64_KEY,
            Self::Benchling => benchling::ORIGINAL_BASE64_KEY,
        }
    }
    fn hash_key(self) -> &'static str {
        match self {
            Self::Geneious => "source:geneious:original_blake3",
            Self::Benchling => "source:benchling:original_blake3",
        }
    }
    fn read(self, molecule: &Molecule) -> Result<Vec<u8>, Error> {
        Ok(match self {
            Self::Geneious => geneious::original_geneious_bytes(molecule)?,
            Self::Benchling => benchling::original_bytes(molecule)?,
        })
    }
    fn import(self, bytes: &[u8]) -> Result<Vec<Molecule>, Error> {
        let report = match self {
            Self::Geneious => geneious::try_import(bytes)?,
            Self::Benchling => benchling::try_import(bytes)?,
        }
        .ok_or(Error::OriginalSource("unsupported original source profile"))?;
        Ok(report.molecules)
    }
}

/// Derived from actual decoded native payloads, never a request-supplied record
/// count or a foreign source identity. This value has no serialized form.
pub struct PublicationSources {
    revisions: BTreeSet<String>,
    originals: BTreeMap<(Format, String), blake3::Hash>,
}
impl PublicationSources {
    pub fn from_molecules<'a>(
        molecules: impl IntoIterator<Item = &'a Molecule>,
    ) -> Result<Self, Error> {
        Self::from_selected(molecules, false)
    }
    /// A complete file import is explicitly reviewed as an indivisible original
    /// source. Source-only foreign objects may accompany all admitted records.
    /// Ordinary selected-document Save must use `from_molecules` instead.
    pub fn from_reviewed_source_batch<'a>(
        molecules: impl IntoIterator<Item = &'a Molecule>,
    ) -> Result<Self, Error> {
        Self::from_selected(molecules, true)
    }
    fn from_selected<'a>(
        molecules: impl IntoIterator<Item = &'a Molecule>,
        reviewed_whole_source: bool,
    ) -> Result<Self, Error> {
        let mut collected = Vec::new();
        for molecule in molecules {
            if collected.len() >= crate::MAX_REFERENCE_EDGES {
                return Err(Error::TooLarge);
            }
            collected.push(molecule);
        }
        let mut scope = Self {
            revisions: collected
                .iter()
                .map(|molecule| molecule.revision())
                .collect(),
            originals: BTreeMap::new(),
        };
        let molecules = collected;
        let mut originals = BTreeMap::<(Format, &str), &Molecule>::new();
        for molecule in molecules {
            for format in [Format::Geneious, Format::Benchling] {
                let Some(encoded) = molecule.metadata.get(format.original_key()) else {
                    continue;
                };
                let hash = molecule
                    .metadata
                    .get(format.hash_key())
                    .ok_or(Error::OriginalSource("original source checksum is missing"))?;
                if let Some(previous) = originals.insert((format, hash), molecule) {
                    if previous.metadata.get(format.original_key()) != Some(encoded) {
                        return Err(Error::OriginalSource("conflicting original source bytes"));
                    }
                }
            }
        }
        for ((format, _), molecule) in originals {
            let records = format.import(&format.read(molecule)?)?;
            if records.is_empty() {
                return Err(Error::OriginalSource(
                    "original source has no admitted records",
                ));
            }
            // An edited singleton still owns its one immutable original. A
            // multi-record source needs every original occurrence retained;
            // matching provider IDs or mutable record counts are insufficient.
            let multiple_records = records.len() > 1;
            for record in records {
                let unmapped_key = match format {
                    Format::Geneious => "source:geneious:unsupported_document_records",
                    Format::Benchling => "source:benchling:unmapped_field_count",
                };
                if !reviewed_whole_source
                    && record
                        .metadata
                        .get(unmapped_key)
                        .is_none_or(|count| count != "0")
                {
                    return Err(Error::OriginalSource(
                        "the original source includes unmapped foreign objects; publish the complete reviewed source",
                    ));
                }
                if multiple_records && !scope.revisions.contains(&record.revision()) {
                    return Err(Error::OriginalSource(
                        "the original source includes records outside this publication; publish the complete reviewed source together",
                    ));
                }
            }
            let encoded = molecule
                .metadata
                .get(format.original_key())
                .ok_or(Error::OriginalSource("original source disappeared"))?;
            let hash = molecule
                .metadata
                .get(format.hash_key())
                .ok_or(Error::OriginalSource(
                    "original source checksum disappeared",
                ))?;
            scope
                .originals
                .insert((format, hash.clone()), blake3::hash(encoded.as_bytes()));
        }
        Ok(scope)
    }
    /// Check another actual selected payload against this already validated batch.
    /// Cached byte fingerprints avoid repeatedly decoding the same large source.
    pub fn validate<'a>(
        &self,
        molecules: impl IntoIterator<Item = &'a Molecule>,
    ) -> Result<(), Error> {
        for molecule in molecules {
            if !self.revisions.contains(&molecule.revision()) {
                return Err(Error::OriginalSource(
                    "native record is outside the publication batch",
                ));
            }
            for format in [Format::Geneious, Format::Benchling] {
                let Some(encoded) = molecule.metadata.get(format.original_key()) else {
                    continue;
                };
                let hash = molecule
                    .metadata
                    .get(format.hash_key())
                    .ok_or(Error::OriginalSource("original source checksum is missing"))?;
                if self.originals.get(&(format, hash.clone()))
                    != Some(&blake3::hash(encoded.as_bytes()))
                {
                    return Err(Error::OriginalSource(
                        "original source is outside the reviewed publication batch",
                    ));
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Selection, project_document_closure, project_document_closures,
        project_private_document_closure,
    };
    use collagene_core::documents::workspace::Workspace;
    use serde_json::json;

    fn fixture() -> (Vec<u8>, Workspace, Vec<Selection>) {
        let record = |id, name, bases| json!({"apiURL":format!("https://example.benchling.com/api/v2/dna-sequences/{id}"),"id":id,"name":name,"bases":bases,"length":8,"isCircular":false,"annotations":[]});
        let bytes=serde_json::to_vec(&json!({"dnaSequences":[record("seq_one","Chosen","ACGTACGT"),record("seq_two","PRIVATE-UNSELECTED","TTTTAAAA")]})).unwrap();
        let molecules = benchling::import_api_v2(&bytes).unwrap().molecules;
        let workspace = Workspace::from_documents("Imported response", molecules, 0).unwrap();
        let selections = workspace
            .documents
            .iter()
            .map(|document| Selection {
                document_id: document.id.clone(),
                revision: document.head.clone(),
                head_event: document.head_event.clone(),
            })
            .collect();
        (bytes, workspace, selections)
    }
    #[test]
    fn selected_publication_refuses_unselected_foreign_records_without_mutating_private_original() {
        let (bytes, workspace, selections) = fixture();
        let before = workspace.revisions.clone();
        assert!(matches!(
            project_document_closure(&workspace, &selections[0]),
            Err(Error::OriginalSource(_))
        ));
        let private = project_private_document_closure(&workspace, &selections[0]).unwrap();
        let selected = &private.workspace.revisions[&selections[0].revision];
        assert_eq!(benchling::original_bytes(selected).unwrap(), bytes);
        assert_eq!(workspace.revisions, before);
        assert!(project_document_closures(&workspace, &selections[..1]).is_err());
    }
    #[test]
    fn complete_reviewed_source_batch_preserves_separate_native_documents_and_exact_originals() {
        let (bytes, workspace, selections) = fixture();
        let projected = project_document_closures(&workspace, &selections).unwrap();
        assert_eq!(projected.len(), 2);
        for (projection, selection) in projected.iter().zip(&selections) {
            assert_eq!(projection.workspace.documents.len(), 1);
            let molecule = &projection.workspace.revisions[&selection.revision];
            assert_eq!(benchling::original_bytes(molecule).unwrap(), bytes);
            assert!(project_document_closure(&projection.workspace, selection).is_err());
            crate::project_document_closure_for_read(&projection.workspace, selection).unwrap();
        }
        let scope = PublicationSources::from_reviewed_source_batch(
            projected
                .iter()
                .flat_map(|projection| projection.workspace.revisions.values()),
        )
        .unwrap();
        for (projection, selection) in projected.iter().zip(&selections) {
            crate::inspect_document_closure_in_batch(&projection.workspace, selection, &scope)
                .unwrap();
        }
    }
    #[test]
    fn geneious_occurrence_scope_ignores_forged_counts_and_keeps_source_only_objects_reviewed() {
        let bytes = include_bytes!("../../../fixtures/geneious-publication-scope.geneious");
        let molecules = geneious::try_import(bytes).unwrap().unwrap().molecules;
        assert_eq!(molecules.len(), 2);
        assert_ne!(
            molecules[0].revision(),
            molecules[1].revision(),
            "Separate foreign occurrences must not collapse because sequence/name agree."
        );
        assert!(
            PublicationSources::from_molecules(molecules.iter()).is_err(),
            "Unsupported source-only records require whole-source review."
        );
        assert!(PublicationSources::from_reviewed_source_batch(molecules[..1].iter()).is_err());
        let scope = PublicationSources::from_reviewed_source_batch(molecules.iter()).unwrap();
        scope.validate(molecules.iter()).unwrap();
        let mut forged = molecules;
        for molecule in &mut forged {
            molecule
                .metadata
                .insert("source:geneious:sequence_record_count".into(), "1".into());
        }
        assert!(PublicationSources::from_reviewed_source_batch(forged.iter()).is_err());
    }
    #[test]
    fn singleton_edits_keep_original_but_unmapped_foreign_objects_need_whole_source_review() {
        let (bytes, _, _) = fixture();
        let mut source: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        source["dnaSequences"].as_array_mut().unwrap().truncate(1);
        let original = serde_json::to_vec(&source).unwrap();
        let molecule = benchling::import_api_v2(&original)
            .unwrap()
            .molecules
            .remove(0);
        let edited = molecule.replace(0, 1, "T").unwrap();
        PublicationSources::from_molecules([&edited]).unwrap();
        assert_eq!(benchling::original_bytes(&edited).unwrap(), original);
        source["foreignProject"] = json!({"privateDocument":"UNSELECTED"});
        let molecules = benchling::import_api_v2(&serde_json::to_vec(&source).unwrap())
            .unwrap()
            .molecules;
        assert!(PublicationSources::from_molecules(molecules.iter()).is_err());
        PublicationSources::from_reviewed_source_batch(molecules.iter()).unwrap();
    }
}

//! Publication bounds for indivisible original source containers.
//! Exact originals remain private until their actual record roster is admitted.
use crate::Error;
use collagene_core::formats::original::source::{self, Format};
use collagene_model::Molecule;
use std::collections::{BTreeMap, BTreeSet};

/// Derived from actual selected payloads and retained files, never metadata counts.
/// This owner is ephemeral and carries no serialized verification authority.
pub struct PublicationSources {
    revisions: BTreeSet<String>,
    originals: BTreeSet<(Format, String)>,
}
impl PublicationSources {
    pub fn from_records<'a>(
        records: impl IntoIterator<Item = (&'a Molecule, &'a source::Files)>,
    ) -> Result<Self, Error> {
        Self::from_selected(records, false)
    }
    pub fn from_reviewed_source_batch<'a>(
        records: impl IntoIterator<Item = (&'a Molecule, &'a source::Files)>,
    ) -> Result<Self, Error> {
        Self::from_selected(records, true)
    }
    fn from_selected<'a>(
        records: impl IntoIterator<Item = (&'a Molecule, &'a source::Files)>,
        reviewed_whole_source: bool,
    ) -> Result<Self, Error> {
        let mut collected = Vec::new();
        for record in records {
            if collected.len() >= crate::MAX_REFERENCE_EDGES {
                return Err(Error::TooLarge);
            }
            collected.push(record);
        }
        let mut scope = Self {
            revisions: collected
                .iter()
                .map(|(molecule, _)| molecule.revision())
                .collect(),
            originals: BTreeSet::new(),
        };
        let mut packages = BTreeMap::new();
        for (molecule, files) in &collected {
            if let Some(binding) = source::binding(molecule)? {
                // A reference without bytes grants scientific access, not raw-file access.
                if files.contains_key(binding.hash) {
                    packages.insert(
                        (binding.format, binding.hash),
                        source::original(molecule, files)?,
                    );
                }
            }
        }
        for ((format, hash), bytes) in packages {
            let (records, unmapped) = source::publication_records(format, bytes)?;
            if records.is_empty() {
                return Err(Error::OriginalSource(
                    "original source has no admitted records",
                ));
            }
            if unmapped && !reviewed_whole_source {
                return Err(Error::OriginalSource(
                    "the original source includes unmapped foreign objects; publish the complete reviewed source",
                ));
            }
            if records.len() > 1
                && records
                    .iter()
                    .any(|record| !scope.revisions.contains(&record.revision()))
            {
                return Err(Error::OriginalSource(
                    "the original source includes records outside this publication; publish the complete reviewed source together",
                ));
            }
            for (molecule, _) in &collected {
                if source::binding(molecule)?.is_some_and(|binding| {
                    binding.hash == hash
                        && binding.format == format
                        && binding.record_index >= records.len()
                }) {
                    return Err(Error::OriginalSource(
                        "original source record is unavailable",
                    ));
                }
            }
            scope.originals.insert((format, hash.to_owned()));
        }
        Ok(scope)
    }
    pub fn validate<'a>(
        &self,
        records: impl IntoIterator<Item = (&'a Molecule, &'a source::Files)>,
    ) -> Result<(), Error> {
        for (molecule, files) in records {
            if !self.revisions.contains(&molecule.revision()) {
                return Err(Error::OriginalSource(
                    "native record is outside the publication batch",
                ));
            }
            if let Some(binding) = source::binding(molecule)? {
                if files.contains_key(binding.hash) {
                    source::original(molecule, files)?;
                    if !self
                        .originals
                        .contains(&(binding.format, binding.hash.to_owned()))
                    {
                        return Err(Error::OriginalSource(
                            "original source is outside the reviewed publication batch",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}
pub(crate) fn required_assets(
    workspace: &collagene_core::documents::workspace::Workspace,
    revisions: &BTreeSet<String>,
) -> Result<BTreeSet<String>, Error> {
    let mut required = BTreeSet::new();
    for revision in revisions {
        let molecule = workspace
            .revisions
            .get(revision)
            .ok_or(Error::Unresolved("original source revision"))?;
        if let Some(binding) = source::binding(molecule)? {
            if required.insert(binding.hash.to_owned()) {
                source::original(molecule, &workspace.attachments)?;
            }
        }
    }
    Ok(required)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Selection, project_document_closure, project_document_closures,
        project_private_document_closure,
    };
    use collagene_core::{
        documents::workspace::Workspace,
        formats::{benchling, geneious, original},
    };
    use serde_json::json;

    static NO_SOURCES: original::source::Files = BTreeMap::new();
    fn source_records<'a>(
        molecules: impl IntoIterator<Item = &'a Molecule>,
        files: &'a original::source::Files,
    ) -> impl Iterator<Item = (&'a Molecule, &'a original::source::Files)> {
        molecules.into_iter().map(move |molecule| (molecule, files))
    }

    fn fixture() -> (Vec<u8>, Workspace, Vec<Selection>) {
        let record = |id, name, bases| json!({"apiURL":format!("https://example.benchling.com/api/v2/dna-sequences/{id}"),"id":id,"name":name,"bases":bases,"length":8,"isCircular":false,"annotations":[]});
        let bytes=serde_json::to_vec(&json!({"dnaSequences":[record("seq_one","Chosen","ACGTACGT"),record("seq_two","PRIVATE-UNSELECTED","TTTTAAAA")]})).unwrap();
        let report = benchling::import_api_v2(&bytes).unwrap();
        assert_eq!(report.sources.len(), 1);
        let mut workspace =
            Workspace::from_documents("Imported response", report.molecules, 0).unwrap();
        workspace.attachments = report.sources;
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
        assert_eq!(
            benchling::original_bytes(selected, &private.workspace.attachments).unwrap(),
            bytes
        );
        assert_eq!(workspace.revisions, before);
        assert!(project_document_closures(&workspace, &selections[..1]).is_err());
        PublicationSources::from_records([(selected, &NO_SOURCES)]).unwrap();
        assert!(benchling::original_bytes(selected, &NO_SOURCES).is_err());
    }
    #[test]
    fn complete_reviewed_source_batch_preserves_separate_native_documents_and_exact_originals() {
        let (bytes, workspace, selections) = fixture();
        let projected = project_document_closures(&workspace, &selections).unwrap();
        assert_eq!(projected.len(), 2);
        for (projection, selection) in projected.iter().zip(&selections) {
            assert_eq!(projection.workspace.documents.len(), 1);
            let molecule = &projection.workspace.revisions[&selection.revision];
            assert_eq!(
                benchling::original_bytes(molecule, &projection.workspace.attachments).unwrap(),
                bytes
            );
            assert!(project_document_closure(&projection.workspace, selection).is_err());
            crate::project_document_closure_for_read(&projection.workspace, selection).unwrap();
        }
        let scope = PublicationSources::from_reviewed_source_batch(projected.iter().flat_map(
            |projection| {
                projection
                    .workspace
                    .revisions
                    .values()
                    .map(|molecule| (molecule, &projection.workspace.attachments))
            },
        ))
        .unwrap();
        for (projection, selection) in projected.iter().zip(&selections) {
            crate::inspect_document_closure_in_batch(&projection.workspace, selection, &scope)
                .unwrap();
        }
    }
    #[test]
    fn geneious_occurrence_scope_ignores_forged_counts_and_keeps_source_only_objects_reviewed() {
        let bytes = include_bytes!("../../../fixtures/geneious-publication-scope.geneious");
        let report = geneious::try_import(bytes).unwrap().unwrap();
        assert_eq!(report.sources.len(), 1);
        let molecules = report.molecules;
        let files = report.sources;
        for molecule in &molecules {
            assert_eq!(
                geneious::original_geneious_bytes(molecule, &files)
                    .unwrap()
                    .as_slice(),
                bytes.as_slice()
            );
        }
        assert_eq!(molecules.len(), 2);
        assert_ne!(
            molecules[0].revision(),
            molecules[1].revision(),
            "Separate foreign occurrences must not collapse because sequence/name agree."
        );
        assert!(
            PublicationSources::from_records(source_records(molecules.iter(), &files)).is_err(),
            "Unsupported source-only records require whole-source review."
        );
        assert!(
            PublicationSources::from_reviewed_source_batch(source_records(
                molecules[..1].iter(),
                &files
            ))
            .is_err()
        );
        let scope = PublicationSources::from_reviewed_source_batch(source_records(
            molecules.iter(),
            &files,
        ))
        .unwrap();
        scope
            .validate(source_records(molecules.iter(), &files))
            .unwrap();
        let mut forged = molecules;
        for molecule in &mut forged {
            molecule
                .metadata
                .insert("source:geneious:sequence_record_count".into(), "1".into());
        }
        assert!(
            PublicationSources::from_reviewed_source_batch(source_records(forged.iter(), &files))
                .is_err()
        );
    }
    #[test]
    fn singleton_edits_keep_original_but_unmapped_foreign_objects_need_whole_source_review() {
        let (bytes, _, _) = fixture();
        let mut source: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        source["dnaSequences"].as_array_mut().unwrap().truncate(1);
        let original = serde_json::to_vec(&source).unwrap();
        let mut report = benchling::import_api_v2(&original).unwrap();
        let molecule = report.molecules.remove(0);
        let files = report.sources;
        let edited = molecule.replace(0, 1, "T").unwrap();
        PublicationSources::from_records(source_records([&edited], &files)).unwrap();
        assert_eq!(
            benchling::original_bytes(&edited, &files).unwrap(),
            original
        );
        source["foreignProject"] = json!({"privateDocument":"UNSELECTED"});
        let report = benchling::import_api_v2(&serde_json::to_vec(&source).unwrap()).unwrap();
        let molecules = report.molecules;
        let files = report.sources;
        assert!(
            PublicationSources::from_records(source_records(molecules.iter(), &files)).is_err()
        );
        PublicationSources::from_reviewed_source_batch(source_records(molecules.iter(), &files))
            .unwrap();
    }
    fn collagene_fixture() -> (Vec<u8>, Workspace, Vec<Selection>) {
        let bytes = br#"<madgene><oneseq><sequence name="Chosen" su="ACGTACGT" sl="TGCATGCA" circular="false"/></oneseq><oneseq><sequence name="PRIVATE-UNSELECTED" su="TTTTAAAA" sl="AAAATTTT" circular="false"/></oneseq></madgene>"#.to_vec();
        let report = original::import_collagene_xml(&bytes).unwrap();
        let mut workspace =
            Workspace::from_documents("Original project", report.molecules, 0).unwrap();
        workspace.attachments = report.sources;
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
    fn collagene_project_is_private_until_the_complete_selected_batch_is_published() {
        let (bytes, mut workspace, selections) = collagene_fixture();
        let unrelated = original::import_collagene_xml(br#"<oneseq><sequence name="OTHER-PROJECT" su="GGGG" sl="CCCC" circular="false"/></oneseq>"#).unwrap();
        let unrelated_hash = unrelated.sources.keys().next().unwrap().clone();
        original::source::merge(&mut workspace.attachments, unrelated.sources).unwrap();
        assert!(matches!(
            project_document_closure(&workspace, &selections[0]),
            Err(Error::OriginalSource(_))
        ));
        assert!(project_document_closures(&workspace, &selections[..1]).is_err());

        let private = project_private_document_closure(&workspace, &selections[0]).unwrap();
        assert_eq!(private.workspace.documents.len(), 1);
        assert_eq!(private.workspace.attachments.len(), 1);
        assert!(!private.workspace.attachments.contains_key(&unrelated_hash));
        let selected = &private.workspace.revisions[&selections[0].revision];
        assert_eq!(
            original::source::original(selected, &private.workspace.attachments).unwrap(),
            bytes
        );
        let archive =
            collagene_core::documents::workspace::save_workspace(&private.workspace).unwrap();
        let reopened = collagene_core::documents::workspace::load_workspace(&archive).unwrap();
        assert_eq!(
            original::source::original(
                &reopened.revisions[&selections[0].revision],
                &reopened.attachments
            )
            .unwrap(),
            bytes
        );

        let projections = project_document_closures(&workspace, &selections).unwrap();
        let admitted = PublicationSources::from_reviewed_source_batch(projections.iter().flat_map(
            |projection| {
                projection
                    .workspace
                    .revisions
                    .values()
                    .map(|molecule| (molecule, &projection.workspace.attachments))
            },
        ))
        .unwrap();
        for (projection, selection) in projections.iter().zip(&selections) {
            assert_eq!(projection.workspace.attachments.len(), 1);
            crate::inspect_document_closure_in_batch(&projection.workspace, selection, &admitted)
                .unwrap();
            assert!(project_document_closure(&projection.workspace, selection).is_err());
            crate::project_document_closure_for_read(&projection.workspace, selection).unwrap();
        }
    }

    #[test]
    fn collagene_unmapped_source_objects_require_review_and_unretained_scientific_refs_disclose_no_blob()
     {
        let report = original::import_collagene_xml(br#"<oneseq><!--PRIVATE NOTE--><sequence name="Only" su="ACGT" sl="TGCA" circular="false"/></oneseq>"#).unwrap();
        let molecule = &report.molecules[0];
        assert!(PublicationSources::from_records([(molecule, &report.sources)]).is_err());
        PublicationSources::from_reviewed_source_batch([(molecule, &report.sources)]).unwrap();
        PublicationSources::from_records([(molecule, &NO_SOURCES)]).unwrap();
        let mut edited = molecule.clone();
        edited.sequence = collagene_model::Sequence::dna("TTTT").unwrap();
        // Editing cannot turn an original source-only note into mapped content.
        assert!(PublicationSources::from_records([(&edited, &report.sources)]).is_err());
    }
}

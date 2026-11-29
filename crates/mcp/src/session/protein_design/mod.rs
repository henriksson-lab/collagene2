//! Atomic documentary report and optional sequence-intent document publication.
use super::*;
use collagene_core::protein::design as native;

impl Session {
    pub(crate) fn protein_design_outputs(
        &self,
        report: &native::Report,
        install: bool,
    ) -> Result<(String, Vec<Value>), ErrorData> {
        report
            .validate_binding(&report.context_revision)
            .map_err(bad)?;
        let text = bounded_json_limit(report, native::MAX_REPORT_BYTES)?;
        let id = blake3::hash(text.as_bytes()).to_hex().to_string();
        let mut pending = BTreeMap::new();
        let mut rows = Vec::new();
        if install {
            for molecule in std::iter::once(&report.target).chain(
                report
                    .variants
                    .iter()
                    .filter_map(|v| v.design.candidate.as_ref()),
            ) {
                let revision = molecule.revision();
                let bytes = bounded_json_limit(molecule, native::MAX_REPORT_BYTES)?.len();
                rows.push(summary(&revision, molecule));
                pending.entry(revision).or_insert((molecule, bytes));
            }
        }
        let mut store = self.store.lock().unwrap();
        let new_artifact = match store.artifacts.get(&id) {
            Some(existing) => {
                if existing.filename != "protein-design.json"
                    || existing.mime_type != "application/json"
                    || !matches!(existing.data, ArtifactData::Text(_))
                {
                    return Err(bad("Report artifact has a different representation"));
                }
                false
            }
            None => true,
        };
        if new_artifact && store.artifacts.len() >= MAX_ITEMS {
            return Err(bad("Artifact capacity exceeded"));
        }
        let count = pending
            .keys()
            .filter(|id| !store.documents.contains_key(*id))
            .count();
        if store.documents.len().saturating_add(count) > MAX_DOCUMENT_REVISIONS {
            return Err(bad("Document capacity exceeded"));
        }
        let bytes = pending
            .iter()
            .filter(|(id, _)| !store.documents.contains_key(*id))
            .try_fold(
                if new_artifact { text.len() } else { 0 },
                |total, (_, (_, size))| {
                    total
                        .checked_add(*size)
                        .ok_or_else(|| bad("Session capacity overflow"))
                },
            )?;
        // Complete capacity admission before cloning/installing any candidate.
        store.reserve(bytes)?;
        if new_artifact {
            store.artifacts.insert(
                id.clone(),
                Artifact {
                    data: ArtifactData::Text(text),
                    mime_type: "application/json",
                    encoding: "utf-8",
                    filename: "protein-design.json",
                },
            );
        }
        for (revision, (molecule, _)) in pending {
            store
                .documents
                .entry(revision)
                .or_insert_with(|| molecule.clone());
        }
        Ok((id, rows))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn protein_design_report_and_outputs_are_atomic_on_capacity_refusal() {
        use collagene_core::{documents::workspace::Workspace, material::lineage::EventBinding};
        use collagene_model::{Alphabet, Sequence, Topology};
        let source = Molecule {
            name: "source".into(),
            sequence: Sequence::new(Alphabet::Protein, "MK").unwrap(),
            topology: Topology::Linear,
            features: vec![],
            metadata: Default::default(),
            original_genbank: None,
        };
        let workspace = Workspace::from_documents("source", vec![source], 0).unwrap();
        let doc = &workspace.documents[0];
        let request = native::Request {
            name: "declared MK".into(),
            sources: vec![native::Source {
                id: "source".into(),
                event: EventBinding {
                    document_id: doc.id.clone(),
                    event_id: doc.head_event.clone().unwrap(),
                    revision: doc.head.clone(),
                },
            }],
            segments: vec![native::Segment {
                id: "actual interval".into(),
                kind: native::SegmentKind::Source {
                    source_id: "source".into(),
                    start: 0,
                    end: 2,
                },
            }],
            terminal_stop: false,
            variants: vec![],
            limits: Default::default(),
        };
        let report = native::compile(&workspace, &request).unwrap();
        let session = Session::default();
        session.store.lock().unwrap().used = MAX_STORE_BYTES;
        assert!(session.protein_design_outputs(&report, true).is_err());
        let store = session.store.lock().unwrap();
        assert!(store.documents.is_empty());
        assert!(store.artifacts.is_empty());
        assert_eq!(store.used, MAX_STORE_BYTES);
    }
}

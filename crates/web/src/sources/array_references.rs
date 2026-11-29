//! Exact retained-event capture for ordered array guide occurrences.
use collagene_core::material::lineage::EventBinding;
use collagene_core::{
    documents::history::DocumentHistory,
    sequence::crispr::{ReferenceBorrow, ReferenceInput, arrays},
};
use collagene_model::Molecule;
use std::collections::BTreeSet;
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SourceBinding {
    pub id: String,
    pub event: EventBinding,
}
#[derive(Clone)]
pub struct ReferenceCapture {
    pub sources: Vec<SourceBinding>,
    pub request: arrays::Request,
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}
pub fn source_id(binding: &EventBinding) -> Result<String, String> {
    if binding.document_id.is_empty()
        || binding.document_id.len() > 128
        || binding.document_id.chars().any(char::is_control)
        || !binding.event_id.strip_prefix("event-").is_some_and(digest)
        || !digest(&binding.revision)
    {
        return Err("Invalid retained source binding.".into());
    }
    let bytes = serde_json::to_vec(&(
        "crispr-array-source-1",
        &binding.document_id,
        &binding.event_id,
        &binding.revision,
    ))
    .map_err(|error| error.to_string())?;
    Ok(blake3::hash(&bytes).to_hex().to_string())
}
fn resolve<'a>(
    documents: &'a [DocumentHistory],
    sources: &[SourceBinding],
) -> Result<Vec<&'a Molecule>, String> {
    if documents.len() > 1000 || sources.is_empty() || sources.len() > arrays::MAX_GUIDES {
        return Err("Array source roster exceeds its bound.".into());
    }
    let mut ids = BTreeSet::new();
    let mut events = BTreeSet::new();
    // Admit the whole scalar roster before document lookup or molecule work.
    for source in sources {
        if source.id != source_id(&source.event)?
            || !ids.insert(&source.id)
            || !events.insert((
                &source.event.document_id,
                &source.event.event_id,
                &source.event.revision,
            ))
        {
            return Err("Array sources require unique exact retained bindings.".into());
        }
    }
    sources
        .iter()
        .map(|source| {
            let document = documents
                .iter()
                .find(|document| document.id == source.event.document_id)
                .ok_or("A source document is no longer retained.")?;
            let molecule = document
                .revision_molecule_ref(&source.event.event_id)
                .map_err(|error| error.to_string())?;
            if molecule.revision() != source.event.revision {
                return Err("A retained source revision changed.".into());
            }
            Ok(molecule)
        })
        .collect()
}
pub fn validate_sources(
    documents: &[DocumentHistory],
    sources: &[SourceBinding],
) -> Result<(), String> {
    resolve(documents, sources).map(|_| ())
}
pub fn capture(
    documents: &[DocumentHistory],
    capture: ReferenceCapture,
) -> Result<(Vec<ReferenceInput>, arrays::Request), String> {
    capture
        .request
        .validate_shape()
        .map_err(|error| error.to_string())?;
    let models = resolve(documents, &capture.sources)?;
    let borrowed = capture
        .sources
        .iter()
        .zip(&models)
        .map(|(source, molecule)| ReferenceBorrow {
            id: &source.id,
            molecule,
            build: None,
            accession: None,
        })
        .collect::<Vec<_>>();
    arrays::preflight(&borrowed, &capture.request).map_err(|error| error.to_string())?;
    // Native aggregate model/byte admission has completed for every source.
    let owned = capture
        .sources
        .iter()
        .zip(models)
        .map(|(source, molecule)| ReferenceInput {
            id: source.id.clone(),
            molecule: molecule.clone(),
            build: None,
            accession: None,
        })
        .collect();
    Ok((owned, capture.request))
}
#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{documents::reference_edit::Operation, formats};
    #[test]
    fn array_source_capture_preserves_historical_events_and_rejects_aliases() {
        let molecule = formats::sequence::import_text(">source\nTTTAACGTACGTACGTACGTACGTACG\n")
            .unwrap()
            .molecules
            .remove(0);
        let mut document = DocumentHistory::new("source", molecule.clone()).unwrap();
        let binding = EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event().into(),
            revision: document.molecule.revision(),
        };
        let source = SourceBinding {
            id: source_id(&binding).unwrap(),
            event: binding,
        };
        document
            .commit(
                vec![Operation::Rename {
                    name: "renamed".into(),
                }],
                "rename",
            )
            .unwrap();
        validate_sources(&[document.clone()], &[source.clone()]).unwrap();
        let other = DocumentHistory::new("other", molecule).unwrap();
        assert!(validate_sources(&[other], &[source.clone()]).is_err());
        assert!(validate_sources(&[document], &vec![source; 65]).is_err());
    }
    #[test]
    fn opaque_event_identity_is_not_plaintext_delimiter_concatenation() {
        let a = EventBinding {
            document_id: "a@b".into(),
            event_id: format!("event-{}", "1".repeat(64)),
            revision: "2".repeat(64),
        };
        let mut b = a.clone();
        b.document_id = "a".into();
        assert_ne!(source_id(&a).unwrap(), source_id(&b).unwrap());
    }
    #[test]
    fn array_capture_admits_aggregate_source_bytes_before_any_owned_source_frame() {
        use collagene_core::sequence::{
            crispr::{self, ReferenceBorrow, arrays},
            template::GuideBinding,
        };
        use collagene_model::{Molecule, Topology};
        let sequence = format!(
            "TTTA{}{}",
            "ACGTACGTACGTACGTACGTACG",
            "A".repeat(1_000_000 - 27)
        );
        let options = crispr::GuideOptions {
            profile: crispr::cas12a(),
            max_candidates: 1,
            ..Default::default()
        };
        let molecule = Molecule::dna("shared literal model", &sequence, Topology::Linear).unwrap();
        let candidate = crispr::design_guides(&molecule, &options)
            .unwrap()
            .candidates
            .remove(0);
        let mut documents = Vec::new();
        let mut sources = Vec::new();
        let mut guides = Vec::new();
        for index in 0..17 {
            // Same explicit model, distinct retained document/event occurrences.
            let molecule = molecule.clone();
            let candidate = candidate.clone();
            let document = DocumentHistory::new(format!("document-{index}"), molecule).unwrap();
            let event = EventBinding {
                document_id: document.id.clone(),
                event_id: document.head_event().into(),
                revision: document.molecule.revision(),
            };
            let id = source_id(&event).unwrap();
            guides.push(arrays::BoundGuide {
                occurrence_id: format!("occurrence-{index}"),
                source_id: id.clone(),
                source_revision: event.revision.clone(),
                guide: GuideBinding {
                    options: options.clone(),
                    candidate,
                },
            });
            sources.push(SourceBinding { id, event });
            documents.push(document);
        }
        let request = arrays::Request {
            profile: arrays::profiles().unwrap().remove(0).pin,
            guides,
            limits: arrays::Limits::default(),
        };
        validate_sources(&documents, &sources).unwrap();
        let borrowed = sources
            .iter()
            .zip(&documents)
            .map(|(source, document)| ReferenceBorrow {
                id: &source.id,
                molecule: &document.molecule,
                build: None,
                accession: None,
            })
            .collect::<Vec<_>>();
        assert!(17_000_000 < arrays::MAX_SOURCE_BASES);
        assert!(matches!(
            arrays::preflight(&borrowed, &request),
            Err(collagene_model::Error::TooLarge)
        ));
        assert!(capture(&documents, ReferenceCapture { sources, request }).is_err());
        assert_eq!(documents.len(), 17);
    }
}

//! Exact retained event/metadata association; no sequence equality joins ancestry.
use super::*;
use crate::documents::history::transition::{AnalysisProducer, Transition};
use std::collections::{BTreeMap, BTreeSet};

pub(super) const KEYS: [&str; 12] = [
    "translation:engine",
    "translation:source_document",
    "translation:source_event",
    "translation:source_revision",
    "translation:source_location",
    "translation:selection",
    "translation:options",
    "translation:output_name",
    "translation:warnings",
    "translation:context_revision",
    "translation:output_revision",
    "translation:policy",
];
fn binding_valid(binding: &EventBinding) -> bool {
    !binding.document_id.trim().is_empty()
        && binding.document_id.len() <= 1024
        && !binding.document_id.chars().any(char::is_control)
        && event_id(&binding.event_id)
        && digest(&binding.revision)
}
pub(super) fn declared_source(protein: &Molecule) -> Result<EventBinding, Error> {
    let field = |key: &str, maximum: usize| {
        let value = protein.metadata.get(key).ok_or_else(|| {
            unsupported("No retained translation source is declared for this protein")
        })?;
        if value.len() > maximum {
            return Err(Error::TooLarge);
        }
        Ok(value.clone())
    };
    let binding = EventBinding {
        document_id: field("translation:source_document", 1024)?,
        event_id: field("translation:source_event", 70)?,
        revision: field("translation:source_revision", 64)?,
    };
    if !binding_valid(&binding) {
        return Err(bad("Malformed translation source binding"));
    }
    Ok(binding)
}
pub(super) struct Resolved<'a> {
    pub protein: &'a Molecule,
    pub source: &'a Molecule,
    pub source_binding: EventBinding,
    pub translation_binding: EventBinding,
}
fn model<'a>(workspace: &'a Workspace, binding: &EventBinding) -> Result<&'a Molecule, Error> {
    if !binding_valid(binding) {
        return Err(bad("Malformed retained event binding"));
    }
    let event = workspace
        .history
        .iter()
        .find(|e| e.id == binding.event_id)
        .ok_or_else(|| unsupported("The exact retained event is unavailable"))?;
    if event.document_id != binding.document_id || event.revision != binding.revision {
        return Err(bad("The exact event ownership or revision changed"));
    }
    workspace
        .revisions
        .get(&binding.revision)
        .ok_or_else(|| unsupported("The retained revision is unavailable"))
}
fn matching_metadata(a: &Molecule, b: &Molecule) -> bool {
    KEYS.iter()
        .all(|key| a.metadata.get(*key).is_some() && a.metadata.get(*key) == b.metadata.get(*key))
}
pub(super) fn resolve_validated<'a>(
    workspace: &'a Workspace,
    protein_binding: &EventBinding,
) -> Result<Resolved<'a>, Error> {
    let protein = model(workspace, protein_binding)?;
    if protein.sequence.alphabet() != Alphabet::Protein {
        return Err(unsupported("Choose an actual protein document"));
    }
    let source_binding = declared_source(protein)?;
    let source = model(workspace, &source_binding)?;
    if source.sequence.alphabet() == Alphabet::Protein {
        return Err(unsupported(
            "The retained translation source is not nucleotide sequence",
        ));
    }
    let events = workspace
        .history
        .iter()
        .map(|e| (e.id.as_str(), e))
        .collect::<BTreeMap<_, _>>();
    let mut pending = vec![protein_binding.event_id.as_str()];
    let mut visited = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if !visited.insert(id) {
            continue;
        }
        let event = events
            .get(id)
            .ok_or_else(|| unsupported("A retained translation ancestor is unavailable"))?;
        if matches!(&event.transition, Transition::Analysis {origin} if origin.producer == AnalysisProducer::Translation)
            && event
                .parents
                .iter()
                .any(|parent| parent == &source_binding.event_id)
        {
            let original = workspace
                .revisions
                .get(&event.revision)
                .ok_or_else(|| unsupported("The retained translation product is unavailable"))?;
            if original.sequence == protein.sequence && matching_metadata(original, protein) {
                return Ok(Resolved {
                    protein,
                    source,
                    source_binding,
                    translation_binding: EventBinding {
                        document_id: event.document_id.clone(),
                        event_id: event.id.clone(),
                        revision: event.revision.clone(),
                    },
                });
            }
        }
        if pending
            .len()
            .checked_add(event.parents.len())
            .is_none_or(|n| n > crate::documents::workspace::MAX_HISTORY_EVENTS)
        {
            return Err(Error::TooLarge);
        }
        pending.extend(event.parents.iter().map(String::as_str));
    }
    Err(unsupported(
        "No retained native Translation ancestor supports this exact protein and declared source policy",
    ))
}
/// Historical navigation intentionally does not assert that later protein edits translate.
pub(super) fn historical<'a>(
    workspace: &'a Workspace,
    protein_binding: &EventBinding,
    requested: &EventBinding,
) -> Result<&'a Molecule, Error> {
    workspace.validate_receipt()?;
    let protein = model(workspace, protein_binding)?;
    if protein.sequence.alphabet() != Alphabet::Protein || declared_source(protein)? != *requested {
        return Err(bad("No matching declared translation source"));
    }
    let source = model(workspace, requested)?;
    if source.sequence.alphabet() == Alphabet::Protein {
        return Err(unsupported("Translation origin is not nucleotide sequence"));
    }
    let events = workspace
        .history
        .iter()
        .map(|e| (e.id.as_str(), e))
        .collect::<BTreeMap<_, _>>();
    let mut pending = vec![protein_binding.event_id.as_str()];
    let mut visited = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if !visited.insert(id) {
            continue;
        }
        if id == requested.event_id {
            return Ok(source);
        }
        let event = events
            .get(id)
            .ok_or_else(|| unsupported("A historical source ancestor is unavailable"))?;
        if pending
            .len()
            .checked_add(event.parents.len())
            .is_none_or(|n| n > crate::documents::workspace::MAX_HISTORY_EVENTS)
        {
            return Err(Error::TooLarge);
        }
        pending.extend(event.parents.iter().map(String::as_str));
    }
    Err(unsupported(
        "The declared source is not retained in this protein's ancestry",
    ))
}
pub(super) struct Policy {
    pub selection: super::super::Selection,
    pub effective_location: Location,
    pub options: TranslationOptions,
    pub name: String,
    pub translation_context: String,
    pub output_context: String,
}
pub(super) fn policy(resolved: &Resolved<'_>) -> Result<Policy, Error> {
    let field = |key: &str, maximum: usize| -> Result<&str, Error> {
        let value = resolved
            .protein
            .metadata
            .get(key)
            .ok_or_else(|| unsupported("Exact retained translation policy is unavailable"))?;
        if value.len() > maximum {
            return Err(Error::TooLarge);
        }
        Ok(value)
    };
    let selection: super::super::Selection =
        serde_json::from_str(field("translation:selection", 512 * 1024)?)
            .map_err(|_| bad("Invalid retained translation selection"))?;
    let effective_location: Location =
        serde_json::from_str(field("translation:source_location", 512 * 1024)?)
            .map_err(|_| bad("Invalid retained effective location"))?;
    let options: TranslationOptions = serde_json::from_str(field("translation:options", 4096)?)
        .map_err(|_| bad("Invalid retained translation options"))?;
    super::super::options_valid(&options)?;
    super::super::location_length(&effective_location, resolved.source.sequence.len())?;
    match &selection {
        super::super::Selection::Region {
            location,
            options: original,
        } => {
            super::super::options_valid(original)?;
            super::super::location_length(location, resolved.source.sequence.len())?;
            if *original != options
                || super::super::effective(location, original.reverse) != effective_location
            {
                return Err(bad("Retained region orientation/policy differs"));
            }
        }
        super::super::Selection::Cds { feature_index } => {
            let feature = resolved
                .source
                .features
                .get(*feature_index)
                .ok_or_else(|| unsupported("The retained CDS feature is unavailable"))?;
            if feature.location != effective_location {
                return Err(bad("Retained CDS location differs"));
            }
        }
    }
    let name = field("translation:output_name", 1024)?.to_string();
    if !super::super::name_valid(&name) {
        return Err(bad("Invalid retained output name"));
    }
    let translation_context = bounded_json::hash(&(
        super::super::ENGINE_VERSION,
        &resolved.source_binding.revision,
        &selection,
    ))?;
    let output_context = bounded_json::hash(&(
        super::super::ENGINE_VERSION,
        "outputs",
        &translation_context,
        &name,
    ))?;
    if field("translation:engine", 128)? != super::super::ENGINE_VERSION
        || field("translation:context_revision", 64)? != translation_context
        || field("translation:output_revision", 64)? != output_context
    {
        return Err(bad("Retained translation context or engine changed"));
    }
    Ok(Policy {
        selection,
        effective_location,
        options,
        name,
        translation_context,
        output_context,
    })
}

use super::*;
use crate::{
    encoding::bounded_json,
    sequence::crispr::{self, ReferenceBorrow, ReferenceRecord},
};
use collagene_model::{Alphabet, bounds::ModelBudget};
use std::collections::{BTreeMap, BTreeSet};
fn label(value: &str, maximum: usize) -> bool {
    !value.trim().is_empty() && value.len() <= maximum && !value.chars().any(char::is_control)
}
impl Request {
    pub fn validate_shape(&self) -> Result<(), Error> {
        self.limits.validate()?;
        if self.guides.is_empty() || self.guides.len() > MAX_GUIDES {
            return Err(Error::TooLarge);
        }
        let mut ids = BTreeSet::new();
        for guide in &self.guides {
            if !label(&guide.occurrence_id, 128)
                || !ids.insert(&guide.occurrence_id)
                || !label(&guide.source_id, 256)
                || !digest(&guide.source_revision)
            {
                return Err(bad(
                    "ordered occurrences require unique bounded IDs and exact source pins",
                ));
            }
            guide.guide.options.validate()?;
            guide.guide.options.profile.current()?;
        }
        bounded_json::preflight(self, MAX_REQUEST_BYTES)?;
        self.profile.resolve()?;
        Ok(())
    }
}
/// Borrowed aggregate admission precedes model copies and source hashes.
pub fn preflight(sources: &[ReferenceBorrow<'_>], request: &Request) -> Result<(), Error> {
    request.validate_shape()?;
    if sources.is_empty() || sources.len() > MAX_GUIDES {
        return Err(Error::TooLarge);
    }
    let mut budget = ModelBudget::default();
    let mut ids = BTreeSet::new();
    let mut bases = 0usize;
    for source in sources {
        if !label(source.id, 256)
            || !ids.insert(source.id)
            || source.build.is_some_and(|v| !label(v, 4096))
            || source.accession.is_some_and(|v| !label(v, 4096))
        {
            return Err(bad(
                "source roles must be unique with bounded explicit provenance labels",
            ));
        }
        budget.molecule(source.molecule)?;
        if source.molecule.sequence.len() > 1_000_000 {
            return Err(Error::TooLarge);
        }
        bases = bases
            .checked_add(source.molecule.sequence.len())
            .filter(|bases| *bases <= MAX_SOURCE_BASES)
            .ok_or(Error::TooLarge)?;
        if source.molecule.sequence.is_empty()
            || source.molecule.sequence.alphabet() != Alphabet::Dna
        {
            return Err(bad("array guide references must be nonempty DNA"));
        }
    }
    for source in sources {
        source.molecule.validate()?;
    }
    let borrowed = sources
        .iter()
        .map(|source| (source.id, source.molecule, source.build, source.accession))
        .collect::<Vec<_>>();
    bounded_json::preflight(&borrowed, MAX_SOURCE_BYTES)?;
    let used = request
        .guides
        .iter()
        .map(|guide| guide.source_id.as_str())
        .collect::<BTreeSet<_>>();
    if used != ids {
        return Err(bad(
            "source roster must exactly match the selected guide occurrences",
        ));
    }
    Ok(())
}
pub(super) struct Bound {
    pub profile: Profile,
    pub records: Vec<ReferenceRecord>,
    pub collection_revision: String,
    pub rows: Vec<Row>,
}
pub(super) fn bind(
    sources: &[ReferenceBorrow<'_>],
    request: &Request,
    work: &mut Work,
) -> Result<Bound, Error> {
    preflight(sources, request)?;
    let profile = request.profile.resolve()?;
    // Exact source models are pinned once; repeated occurrences retain distinct
    // rows/intervals without copying a whole source per occurrence.
    let records = sources
        .iter()
        .map(|source| ReferenceRecord {
            id: source.id.into(),
            revision: source.molecule.revision(),
            name: source.molecule.name.clone(),
            length: source.molecule.sequence.len(),
            circular: source.molecule.topology == collagene_model::Topology::Circular,
            build: source.build.map(str::to_string),
            accession: source.accession.map(str::to_string),
        })
        .collect::<Vec<_>>();
    let by_id = sources
        .iter()
        .zip(&records)
        .map(|(source, record)| (source.id, (source.molecule, record)))
        .collect::<BTreeMap<_, _>>();
    let collection_revision = bounded_json::hash(&(ENGINE_VERSION, "sources", &records))?;
    let mut rows = Vec::with_capacity(request.guides.len());
    for (index, occurrence) in request.guides.iter().enumerate() {
        work.take()?;
        let (molecule, record) = by_id
            .get(occurrence.source_id.as_str())
            .ok_or_else(|| bad("missing exact source role"))?;
        if occurrence.source_revision != record.revision {
            return Err(bad("source revision changed"));
        }
        let options = &occurrence.guide.options;
        options.validate()?;
        options.profile.current()?;
        let candidate = &occurrence.guide.candidate;
        let start = crispr::start_for_positions(
            molecule,
            &options.profile,
            &candidate.guide_positions,
            candidate.reverse,
        )?;
        // Same bounded native window generator as ordinary CRISPR. Keep genuine
        // uncertain returned candidates instead of the eligible-only guard.
        if crispr::make_candidate(
            molecule,
            options,
            start,
            candidate.reverse,
            &record.revision,
        )?
        .as_ref()
            != Some(candidate)
        {
            return Err(bad(
                "guide candidate differs from exact source/profile reconstruction",
            ));
        }
        let (state, message) = if options.profile != crispr::cas12a() {
            (State::Unsupported, Some("This array profile admits only the exact 23nt/TTTV guide geometry for its explicit AsCpf1 processing hypothesis; other nuclease geometry is unsupported".into()))
        } else if !candidate.concrete || !candidate.pam_certain || !candidate.passes_filters {
            (State::Unresolved, Some("Uncertain source/guide/PAM calls or rejected explicit filters cannot certify a concrete spacer occurrence".into()))
        } else {
            (State::Ready, None)
        };
        rows.push(Row {
            index,
            occurrence_id: occurrence.occurrence_id.clone(),
            source_id: occurrence.source_id.clone(),
            source_revision: occurrence.source_revision.clone(),
            candidate_id: candidate.id.clone(),
            state,
            message,
        });
    }
    Ok(Bound {
        profile,
        records,
        collection_revision,
        rows,
    })
}

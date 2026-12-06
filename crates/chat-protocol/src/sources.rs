//! Explicitly attached donor snapshots. The current plasmid is always separate.
use super::{Error, MAX_SEQUENCE_BASES};
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const MAX_SOURCES: usize = 8;
pub const CURRENT_SOURCE_ALIAS: &str = "current";
const MAX_SOURCE_ALIAS_BYTES: usize = 32;
const MAX_FEATURES: usize = 4096;

// No Debug: source snapshots can contain private sequences and original files.
#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Source {
    #[serde(deserialize_with = "alias_text")]
    pub alias: String,
    pub molecule: Molecule,
}

pub fn valid_source_alias(alias: &str) -> bool {
    !alias.is_empty()
        && alias.len() <= MAX_SOURCE_ALIAS_BYTES
        && alias.as_bytes()[0].is_ascii_lowercase()
        && alias.bytes().all(|byte| {
            byte.is_ascii_lowercase() || byte.is_ascii_digit() || matches!(byte, b'_' | b'-')
        })
}

pub fn validate_sources(current: &Molecule, sources: &[Source]) -> Result<(), Error> {
    if sources.len() >= MAX_SOURCES {
        return Err(Error::TooLarge);
    }
    let mut aliases = BTreeSet::from([CURRENT_SOURCE_ALIAS]);
    let mut bases = 0usize;
    let mut features = 0usize;
    for source in sources {
        if !valid_source_alias(&source.alias) || !aliases.insert(&source.alias) {
            return Err(Error::Invalid);
        }
    }
    for molecule in std::iter::once(current).chain(sources.iter().map(|source| &source.molecule)) {
        molecule.validate().map_err(|_| Error::Invalid)?;
        bases = bases
            .checked_add(molecule.sequence.len())
            .ok_or(Error::TooLarge)?;
        features = features
            .checked_add(molecule.features.len())
            .ok_or(Error::TooLarge)?;
        if bases > MAX_SEQUENCE_BASES || features > MAX_FEATURES {
            return Err(Error::TooLarge);
        }
    }
    Ok(())
}

fn alias_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    super::bounded_text::<D, MAX_SOURCE_ALIAS_BYTES>(d)
}
pub(super) fn source_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<Source>, D::Error> {
    super::bounded_rows::<D, Source, { MAX_SOURCES - 1 }>(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn molecule() -> Molecule {
        Molecule::dna("Source", "ACGT", collagene_model::Topology::Circular).unwrap()
    }
    fn source(alias: &str) -> Source {
        Source {
            alias: alias.into(),
            molecule: molecule(),
        }
    }
    #[test]
    fn current_is_implicit_and_donor_aliases_are_unique_and_bounded() {
        assert!(validate_sources(&molecule(), &[]).is_ok());
        let sources = (1..MAX_SOURCES)
            .map(|index| source(&format!("donor_{index}")))
            .collect::<Vec<_>>();
        assert!(validate_sources(&molecule(), &sources).is_ok());
        let mut too_many = sources.clone();
        too_many.push(source("last"));
        assert!(matches!(
            validate_sources(&molecule(), &too_many),
            Err(Error::TooLarge)
        ));
        for invalid in [
            vec![source("current")],
            vec![source("same"), source("same")],
            vec![source("bad alias")],
            vec![source("A")],
        ] {
            assert!(matches!(
                validate_sources(&molecule(), &invalid),
                Err(Error::Invalid)
            ));
        }
        assert!(!valid_source_alias(&"a".repeat(MAX_SOURCE_ALIAS_BYTES + 1)));
    }
    #[test]
    fn sequence_and_annotation_bounds_apply_to_the_combined_roster() {
        let current = Molecule::dna(
            "Current",
            &"A".repeat(MAX_SEQUENCE_BASES),
            collagene_model::Topology::Linear,
        )
        .unwrap();
        assert!(validate_sources(&current, &[]).is_ok());
        assert!(matches!(
            validate_sources(&current, &[source("donor")]),
            Err(Error::TooLarge)
        ));
        let mut annotated = molecule();
        annotated.features = vec![
            collagene_model::Feature {
                kind: "misc_feature".into(),
                location: collagene_model::Location::range(0, 1),
                qualifiers: vec![],
                needs_review: false
            };
            MAX_FEATURES
        ];
        assert!(validate_sources(&annotated, &[]).is_ok());
        let mut donor = source("donor");
        donor.molecule.features.push(annotated.features[0].clone());
        assert!(matches!(
            validate_sources(&annotated, &[donor]),
            Err(Error::TooLarge)
        ));
    }
}

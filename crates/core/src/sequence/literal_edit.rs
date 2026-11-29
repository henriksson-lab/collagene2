//! One explicit reference-sequence replacement, with original-call coordinates.
//! Reference edits do not establish repair chemistry or physical material.
use collagene_model::annotations::MappingSegment;
use collagene_model::{Alphabet, Error, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};
#[cfg(test)]
mod tests;
pub const MAX_SOURCE_BASES: usize = 1_000_000;
pub const MAX_REPLACEMENT_BASES: usize = 100_000;
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Edit {
    /// Original stored-reference boundary, zero-based.
    pub start: usize,
    pub delete_length: usize,
    pub replacement: String,
}
impl Edit {
    pub fn validate(&self) -> Result<(), Error> {
        if self.start > MAX_SOURCE_BASES
            || self.delete_length > MAX_SOURCE_BASES
            || self.replacement.len() > 2 * MAX_REPLACEMENT_BASES
        {
            return Err(Error::TooLarge);
        }
        if self.replacement_sequence()?.is_empty() && self.delete_length == 0 {
            return Err(bad("an explicit nonempty reference edit is required"));
        }
        Ok(())
    }
    pub fn replacement_sequence(&self) -> Result<String, Error> {
        if self.replacement.len() > 2 * MAX_REPLACEMENT_BASES {
            return Err(Error::TooLarge);
        }
        if self.replacement.is_empty() {
            return Ok(String::new());
        }
        let sequence = Sequence::dna(&self.replacement)?;
        if sequence.len() > MAX_REPLACEMENT_BASES {
            return Err(Error::TooLarge);
        }
        if !sequence.as_str().bytes().all(|b| b"ACGT".contains(&b)) {
            return Err(bad("replacement requires concrete DNA"));
        }
        Ok(sequence.as_str().into())
    }
    pub fn resolve<'a>(&self, source: &'a Molecule) -> Result<Resolved<'a>, Error> {
        self.validate()?;
        collagene_model::bounds::model_preflight(&[source])?;
        source.validate()?;
        let n = source.sequence.len();
        if n > MAX_SOURCE_BASES {
            return Err(Error::TooLarge);
        }
        if source.sequence.alphabet() != Alphabet::Dna
            || n == 0
            || !source
                .sequence
                .as_str()
                .bytes()
                .all(|b| b"ACGT".contains(&b))
        {
            return Err(bad("a nonempty concrete DNA reference is required"));
        }
        let end = self
            .start
            .checked_add(self.delete_length)
            .ok_or(Error::TooLarge)?;
        if self.delete_length >= n
            || match source.topology {
                Topology::Linear => self.start > n || end > n,
                Topology::Circular => self.start >= n,
            }
        {
            return Err(bad(
                "edit must retain a source call and traverse at most once",
            ));
        }
        let replacement = self.replacement_sequence()?;
        let length = (n - self.delete_length)
            .checked_add(replacement.len())
            .ok_or(Error::TooLarge)?;
        let wraps = source.topology == Topology::Circular && end > n;
        let replacement_start = if wraps { 0 } else { self.start };
        let mut mappings = Vec::with_capacity(2);
        if wraps {
            mappings.push(MappingSegment {
                source_start: end % n,
                source_end: self.start,
                destination_start: replacement.len(),
                reverse: false,
            });
        } else {
            if self.start > 0 {
                mappings.push(MappingSegment {
                    source_start: 0,
                    source_end: self.start,
                    destination_start: 0,
                    reverse: false,
                });
            }
            if end < n {
                mappings.push(MappingSegment {
                    source_start: end,
                    source_end: n,
                    destination_start: self.start + replacement.len(),
                    reverse: false,
                });
            }
        }
        Ok(Resolved {
            source,
            replacement,
            replacement_start,
            mappings,
            length,
            wraps,
        })
    }
}
/// Bounded borrowed projection; no complete source-sequence copy.
pub struct Resolved<'a> {
    source: &'a Molecule,
    replacement: String,
    replacement_start: usize,
    mappings: Vec<MappingSegment>,
    length: usize,
    wraps: bool,
}
impl Resolved<'_> {
    pub fn len(&self) -> usize {
        self.length
    }
    pub fn is_empty(&self) -> bool {
        self.length == 0
    }
    pub fn wraps_origin(&self) -> bool {
        self.wraps
    }
    pub fn replacement_start(&self) -> usize {
        self.replacement_start
    }
    pub fn replacement(&self) -> &str {
        &self.replacement
    }
    pub fn mappings(&self) -> &[MappingSegment] {
        &self.mappings
    }
    pub fn destination_position(&self, source: usize) -> Option<usize> {
        self.mappings.iter().find_map(|map| {
            (map.source_start..map.source_end)
                .contains(&source)
                .then(|| map.destination_start + source - map.source_start)
        })
    }
    pub fn source_position(&self, destination: usize) -> Result<Option<usize>, Error> {
        if destination >= self.length {
            return Err(bad("edited-reference position outside sequence"));
        }
        Ok(self.mappings.iter().find_map(|map| {
            let offset = destination.checked_sub(map.destination_start)?;
            (offset < map.source_end - map.source_start).then_some(map.source_start + offset)
        }))
    }
    pub fn call(&self, destination: usize) -> Result<u8, Error> {
        if let Some(position) = self.source_position(destination)? {
            return Ok(self.source.sequence.as_str().as_bytes()[position]);
        }
        self.replacement
            .as_bytes()
            .get(
                destination
                    .checked_sub(self.replacement_start)
                    .ok_or_else(|| bad("missing replacement coordinate"))?,
            )
            .copied()
            .ok_or_else(|| bad("missing edited-reference call"))
    }
    pub fn sequence(&self) -> Result<String, Error> {
        let mut sequence = Vec::with_capacity(self.length);
        for position in 0..self.length {
            sequence.push(self.call(position)?);
        }
        String::from_utf8(sequence).map_err(|_| bad("edited reference lost ASCII DNA"))
    }
}
fn bad(reason: &str) -> Error {
    Error::Unsupported(format!("literal reference edit: {reason}"))
}

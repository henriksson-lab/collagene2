//! Bounded persistent primer-to-reference display alignments. M/X describe
//! sequence identity, not duplex stability; inserted and omitted reference DNA
//! remain explicit. Scientific preparation stays in the existing PCR owners.
use super::mutagenesis::InversePcrDesign;
use crate::sequence::analysis::Primer;
use collagene_model::{Alphabet, Error, Feature, Location, Molecule, Sequence, Topology};

pub const ALIGNMENT_QUALIFIER: &str = "collagene_primer_alignment";
pub const SEQUENCE_QUALIFIER: &str = "primer_sequence";
const MAX_RUNS: usize = 256;
const MAX_PRIMER: usize = super::primers::MAX_OLIGO;
const PREFIX: &str = "1";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Match,
    Substitution,
    Insertion,
    Deletion,
}
impl Kind {
    fn code(self) -> char {
        match self {
            Self::Match => 'M',
            Self::Substitution => 'X',
            Self::Insertion => 'I',
            Self::Deletion => 'D',
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Run {
    pub kind: Kind,
    pub length: usize,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    pub sequence: String,
    /// Interbase boundary before the first source-consuming operation in primer
    /// 5′→3′ order. A reverse alignment walks backwards from this boundary.
    pub start: usize,
    pub reverse: bool,
    pub runs: Vec<Run>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Event {
    Base {
        position: usize,
        base: u8,
        substitution: bool,
    },
    Inserted {
        boundary: usize,
        bases: String,
    },
    Deleted {
        boundary: usize,
        length: usize,
    },
}
fn bad(text: &str) -> Error {
    Error::Format(format!("Primer alignment: {text}"))
}
fn one<'a>(feature: &'a Feature, key: &str) -> Result<Option<&'a str>, Error> {
    let mut found = feature.qualifiers.iter().filter(|(k, _)| k == key);
    let Some((_, value)) = found.next() else {
        return Ok(None);
    };
    if found.next().is_some() {
        return Err(bad("duplicate alignment qualifier"));
    }
    Ok(Some(value.as_deref().ok_or_else(|| {
        bad("alignment qualifier value is missing")
    })?))
}
fn push(runs: &mut Vec<Run>, kind: Kind, length: usize) {
    if length == 0 {
        return;
    }
    if let Some(last) = runs.last_mut().filter(|run| run.kind == kind) {
        last.length += length;
    } else {
        runs.push(Run { kind, length });
    }
}
impl Alignment {
    pub fn from_feature(feature: &Feature, source: &Molecule) -> Result<Option<Self>, Error> {
        let Some(raw) = one(feature, ALIGNMENT_QUALIFIER)? else {
            return Ok(None);
        };
        if !feature.kind.eq_ignore_ascii_case("primer_bind") || raw.len() > 4096 {
            return Err(bad("invalid primer feature or alignment size"));
        }
        let sequence = one(feature, SEQUENCE_QUALIFIER)?
            .ok_or_else(|| bad("full primer sequence is missing"))?;
        if sequence.len() > MAX_PRIMER || sequence.is_empty() {
            return Err(bad("full primer exceeds its size limit"));
        }
        let normalized = Sequence::dna(sequence)?;
        if normalized.as_str() != sequence {
            return Err(bad("primer sequence is not normalized DNA"));
        }
        let mut fields = raw.split(':');
        if fields.next() != Some(PREFIX) {
            return Err(bad("unsupported alignment version"));
        }
        let start = fields
            .next()
            .ok_or_else(|| bad("alignment start is missing"))?
            .parse::<usize>()
            .map_err(|_| bad("invalid alignment start"))?;
        let reverse = match fields.next() {
            Some("+") => false,
            Some("-") => true,
            _ => return Err(bad("invalid alignment strand")),
        };
        let cigar = fields
            .next()
            .ok_or_else(|| bad("alignment operations are missing"))?;
        if fields.next().is_some() {
            return Err(bad("unexpected alignment fields"));
        }
        let mut runs = Vec::new();
        let mut length = 0usize;
        let mut digits = 0;
        for byte in cigar.bytes() {
            if byte.is_ascii_digit() {
                length = length
                    .checked_mul(10)
                    .and_then(|n| n.checked_add(usize::from(byte - b'0')))
                    .ok_or(Error::TooLarge)?;
                digits += 1;
                if digits > 10 {
                    return Err(Error::TooLarge);
                }
                continue;
            }
            let kind = match byte {
                b'M' => Kind::Match,
                b'X' => Kind::Substitution,
                b'I' => Kind::Insertion,
                b'D' => Kind::Deletion,
                _ => return Err(bad("unknown alignment operation")),
            };
            if length == 0 || digits == 0 || runs.len() >= MAX_RUNS {
                return Err(bad("invalid alignment run"));
            }
            if runs.last().is_some_and(|run: &Run| run.kind == kind) {
                return Err(bad("noncanonical adjacent alignment runs"));
            }
            runs.push(Run { kind, length });
            length = 0;
            digits = 0;
        }
        if digits != 0 || runs.is_empty() {
            return Err(bad("incomplete alignment run"));
        }
        let alignment = Self {
            sequence: sequence.into(),
            start,
            reverse,
            runs,
        };
        let events = alignment.events(source)?;
        if alignment.location(&events)? != feature.location {
            return Err(bad("feature location differs from its primer mapping"));
        }
        Ok(Some(alignment))
    }
    fn encoded(&self) -> String {
        let operations = self
            .runs
            .iter()
            .map(|run| format!("{}{}", run.length, run.kind.code()))
            .collect::<String>();
        format!(
            "{PREFIX}:{}:{}:{operations}",
            self.start,
            if self.reverse { "-" } else { "+" }
        )
    }
    fn advance(cursor: i64, count: usize, reverse: bool) -> Result<i64, Error> {
        let count = i64::try_from(count).map_err(|_| Error::TooLarge)?;
        if reverse {
            cursor.checked_sub(count)
        } else {
            cursor.checked_add(count)
        }
        .ok_or(Error::TooLarge)
    }
    fn boundary(cursor: i64, n: usize, circular: bool) -> Result<usize, Error> {
        if circular {
            Ok(cursor.rem_euclid(n as i64) as usize)
        } else if (0..=n as i64).contains(&cursor) {
            Ok(cursor as usize)
        } else {
            Err(bad("alignment extends outside its template"))
        }
    }
    /// Expand only primer bases (at most200), never a possibly large deleted
    /// reference interval. Every matching/substituted base is checked against
    /// the current source, so stale positions cannot masquerade as exact fits.
    pub fn events(&self, source: &Molecule) -> Result<Vec<Event>, Error> {
        let n = source.sequence.len();
        if source.sequence.alphabet() != Alphabet::Dna
            || n == 0
            || self.start > n
            || self.sequence.is_empty()
            || self.sequence.len() > MAX_PRIMER
            || self.runs.len() > MAX_RUNS
        {
            return Err(bad("invalid bounded DNA mapping"));
        }
        let normalized = Sequence::dna(&self.sequence)?;
        if normalized.as_str() != self.sequence {
            return Err(bad("primer sequence is not normalized DNA"));
        }
        let primer_consumed = self
            .runs
            .iter()
            .filter(|run| run.kind != Kind::Deletion)
            .try_fold(0usize, |sum, run| {
                sum.checked_add(run.length).ok_or(Error::TooLarge)
            })?;
        let source_consumed = self
            .runs
            .iter()
            .filter(|run| run.kind != Kind::Insertion)
            .try_fold(0usize, |sum, run| {
                sum.checked_add(run.length).ok_or(Error::TooLarge)
            })?;
        if primer_consumed != self.sequence.len()
            || source_consumed == 0
            || source_consumed > n
            || self.runs.iter().any(|run| run.length == 0)
        {
            return Err(bad("alignment lengths do not match primer/template"));
        }
        let circular = source.topology == Topology::Circular;
        let bytes = source.sequence.as_str().as_bytes();
        let ordered = self.sequence.as_bytes();
        let mut cursor = self.start as i64;
        let mut primer = 0;
        let mut events = Vec::new();
        for run in &self.runs {
            match run.kind {
                Kind::Insertion => {
                    let end = primer + run.length;
                    events.push(Event::Inserted {
                        boundary: Self::boundary(cursor, n, circular)?,
                        bases: self.sequence[primer..end].into(),
                    });
                    primer = end;
                }
                Kind::Deletion => {
                    cursor = Self::advance(cursor, run.length, self.reverse)?;
                    events.push(Event::Deleted {
                        boundary: Self::boundary(cursor, n, circular)?,
                        length: run.length,
                    });
                }
                Kind::Match | Kind::Substitution => {
                    for _ in 0..run.length {
                        let position = if self.reverse { cursor - 1 } else { cursor };
                        let position = if circular {
                            position.rem_euclid(n as i64) as usize
                        } else if (0..n as i64).contains(&position) {
                            position as usize
                        } else {
                            return Err(bad("paired base is outside its template"));
                        };
                        let reference = if self.reverse {
                            collagene_model::complement(bytes[position], Alphabet::Dna)
                        } else {
                            bytes[position]
                        };
                        let matches = ordered[primer] == reference;
                        if matches != (run.kind == Kind::Match) {
                            return Err(bad("source bases no longer match their alignment"));
                        }
                        events.push(Event::Base {
                            position,
                            base: ordered[primer],
                            substitution: !matches,
                        });
                        primer += 1;
                        cursor = Self::advance(cursor, 1, self.reverse)?;
                    }
                }
            }
        }
        Self::boundary(cursor, n, circular)?;
        Ok(events)
    }
    fn location(&self, events: &[Event]) -> Result<Location, Error> {
        let mut segments: Vec<(usize, usize)> = Vec::new();
        let mut previous = None;
        for event in events {
            match event {
                Event::Base { position, .. } => {
                    let adjacent = previous.is_some_and(|old: usize| {
                        if self.reverse {
                            old.checked_sub(1) == Some(*position)
                        } else {
                            old.checked_add(1) == Some(*position)
                        }
                    });
                    if adjacent {
                        let range = segments
                            .last_mut()
                            .ok_or_else(|| bad("missing location segment"))?;
                        range.0 = range.0.min(*position);
                        range.1 = range.1.max(*position + 1);
                    } else {
                        segments.push((*position, *position + 1));
                    }
                    previous = Some(*position);
                }
                Event::Deleted { .. } => previous = None,
                Event::Inserted { .. } => (),
            }
        }
        let mut parts = segments
            .into_iter()
            .map(|(start, end)| {
                let range = Location::range(start, end);
                if self.reverse {
                    Location::Complement(Box::new(range))
                } else {
                    range
                }
            })
            .collect::<Vec<_>>();
        match parts.len() {
            0 => Err(bad("a primer requires a mapped binding segment")),
            1 => Ok(parts.remove(0)),
            _ => Ok(Location::Join(parts)),
        }
    }
    fn feature(&self, source: &Molecule, primer: &Primer) -> Result<Feature, Error> {
        if self.sequence != primer.ordered_sequence() {
            return Err(bad("ordered primer changed"));
        }
        let events = self.events(source)?;
        let feature = Feature {
            kind: "primer_bind".into(),
            location: self.location(&events)?,
            qualifiers: vec![
                ("label".into(), Some(primer.name.clone())),
                (SEQUENCE_QUALIFIER.into(), Some(self.sequence.clone())),
                (ALIGNMENT_QUALIFIER.into(), Some(self.encoded())),
            ],
            needs_review: false,
        };
        Self::from_feature(&feature, source)?;
        Ok(feature)
    }
}
fn substitutions(source: &Molecule, start: usize, bases: &str) -> Vec<Run> {
    let mut runs = Vec::new();
    for (offset, base) in bases.bytes().enumerate() {
        let expected =
            source.sequence.as_str().as_bytes()[(start + offset) % source.sequence.len()];
        push(
            &mut runs,
            if base == expected {
                Kind::Match
            } else {
                Kind::Substitution
            },
            1,
        );
    }
    runs
}
/// Attach only the actual designed oligos. Substitutions map to their original
/// reference bases; unequal replacement lengths remain explicit insertions and
/// deletions instead of inventing a gap-aware physical PCR model.
pub fn inverse_features(
    source: &Molecule,
    report: &InversePcrDesign,
) -> Result<Vec<Feature>, Error> {
    if source.revision() != report.source_revision {
        return Err(bad("the source changed after primer design"));
    }
    report.validate_binding(&report.context_revision)?;
    let options = &report.options;
    let n = source.sequence.len();
    let deleted = options
        .edit_end
        .checked_sub(options.edit_start)
        .ok_or_else(|| bad("reversed mutation interval"))?;
    if n == 0
        || deleted >= n
        || options.inserted.len() > 2 * MAX_PRIMER
        || options.reverse_tail_bases > options.inserted.len()
        || report.forward.ordered_sequence().len() > MAX_PRIMER
        || report.reverse.ordered_sequence().len() > MAX_PRIMER
    {
        return Err(bad("mutation or primer exceeds its bounded mapping"));
    }
    if report.forward_location.extract(&source.sequence)? != report.forward.annealing.as_str()
        || report.reverse_location.extract(&source.sequence)? != report.reverse.annealing.as_str()
    {
        return Err(bad("the primer binding domain changed"));
    }
    let split = options.reverse_tail_bases;
    let mut forward_runs = Vec::new();
    let mut reverse_runs = Vec::new();
    let (forward_start, reverse_start) = if deleted == options.inserted.len() {
        forward_runs = substitutions(
            source,
            options.edit_start + split,
            &options.inserted[split..],
        );
        reverse_runs = substitutions(source, options.edit_start, &options.inserted[..split]);
        reverse_runs.reverse();
        (
            (options.edit_start + split) % n,
            (options.edit_start + split) % n,
        )
    } else {
        push(&mut forward_runs, Kind::Deletion, deleted);
        push(
            &mut forward_runs,
            Kind::Insertion,
            report.forward.tail.len(),
        );
        push(
            &mut reverse_runs,
            Kind::Insertion,
            report.reverse.tail.len(),
        );
        (options.edit_start % n, options.edit_start % n)
    };
    push(
        &mut forward_runs,
        Kind::Match,
        report.forward.annealing.len(),
    );
    push(
        &mut reverse_runs,
        Kind::Match,
        report.reverse.annealing.len(),
    );
    let forward = Alignment {
        sequence: report.forward.ordered_sequence(),
        start: forward_start,
        reverse: false,
        runs: forward_runs,
    };
    let reverse = Alignment {
        sequence: report.reverse.ordered_sequence(),
        start: reverse_start,
        reverse: true,
        runs: reverse_runs,
    };
    Ok(vec![
        forward.feature(source, &report.forward)?,
        reverse.feature(source, &report.reverse)?,
    ])
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::cloning::pcr::{
        mutagenesis::{self, InversePcrOptions},
        mutation_intent,
    };
    fn source() -> Molecule {
        let mut state = 391u64;
        let dna = (0..120)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect::<String>();
        Molecule::dna("Plasmid", &dna, Topology::Circular).unwrap()
    }
    fn features(
        source: &Molecule,
        start: usize,
        end: usize,
        inserted: &str,
        split: usize,
    ) -> Vec<Feature> {
        let options = InversePcrOptions {
            edit_start: start,
            edit_end: end,
            inserted: inserted.into(),
            reverse_tail_bases: split,
            ..Default::default()
        };
        let target = mutation_intent::build(
            source,
            &mutation_intent::Request {
                name: "Mutant".into(),
                edit_start: start,
                edit_end: end,
                inserted: inserted.into(),
            },
        )
        .unwrap()
        .target;
        let design = mutagenesis::design_inverse_pcr(source, &target, None, &options).unwrap();
        inverse_features(source, &design).unwrap()
    }
    #[test]
    fn substitutions_and_both_primer_orientations_keep_literal_nonmatching_bases() {
        let source = source();
        let original = &source.sequence.as_str()[28..32];
        let inserted = original
            .bytes()
            .map(|base| if base == b'A' { 'C' } else { 'A' })
            .collect::<String>();
        let features = features(&source, 28, 32, &inserted, 2);
        assert_eq!(features.len(), 2);
        for (index, feature) in features.iter().enumerate() {
            let alignment = Alignment::from_feature(feature, &source).unwrap().unwrap();
            assert_eq!(alignment.reverse, index == 1);
            let events = alignment.events(&source).unwrap();
            assert_eq!(
                events
                    .iter()
                    .filter(|event| matches!(
                        event,
                        Event::Base {
                            substitution: true,
                            ..
                        }
                    ))
                    .count(),
                2
            );
            assert_eq!(
                events
                    .iter()
                    .filter(|event| matches!(
                        event,
                        Event::Base {
                            substitution: false,
                            ..
                        }
                    ))
                    .count(),
                20
            );
            assert_eq!(alignment.sequence.len(), 22);
        }
    }
    #[test]
    fn insertions_deletions_and_unequal_replacements_are_explicit_without_fake_pairs() {
        let source = source();
        for (start, end, inserted, expected_deleted, expected_inserted) in [
            (25, 25, "GACT", 0, 4),
            (25, 32, "", 7, 0),
            (25, 32, "AG", 7, 2),
        ] {
            let features = features(&source, start, end, inserted, 0);
            let alignment = Alignment::from_feature(&features[0], &source)
                .unwrap()
                .unwrap();
            let events = alignment.events(&source).unwrap();
            assert_eq!(
                events
                    .iter()
                    .filter_map(|event| match event {
                        Event::Deleted { length, .. } => Some(*length),
                        _ => None,
                    })
                    .sum::<usize>(),
                expected_deleted
            );
            assert_eq!(
                events
                    .iter()
                    .filter_map(|event| match event {
                        Event::Inserted { bases, .. } => Some(bases.len()),
                        _ => None,
                    })
                    .sum::<usize>(),
                expected_inserted
            );
            assert_eq!(
                events
                    .iter()
                    .filter(|event| matches!(event, Event::Base { .. }))
                    .count(),
                20
            );
        }
    }
    #[test]
    fn origin_wrapping_and_stale_or_malformed_mappings_are_checked() {
        let source = source();
        let features = features(&source, 117, 123, "CATCAT", 2);
        for feature in &features {
            Alignment::from_feature(feature, &source).unwrap().unwrap();
        }
        let mut changed = source.clone();
        changed.sequence = Sequence::dna(&"A".repeat(source.sequence.len())).unwrap();
        assert!(Alignment::from_feature(&features[0], &changed).is_err());
        let mut malformed = features[0].clone();
        malformed
            .qualifiers
            .iter_mut()
            .find(|(key, _)| key == ALIGNMENT_QUALIFIER)
            .unwrap()
            .1 = Some("0:117:+:6X20M".into());
        assert!(Alignment::from_feature(&malformed, &source).is_err());
        malformed
            .qualifiers
            .iter_mut()
            .find(|(key, _)| key == ALIGNMENT_QUALIFIER)
            .unwrap()
            .1 = Some("1:0:+:99999999999D20M".into());
        assert!(Alignment::from_feature(&malformed, &source).is_err());
    }
}

use super::*;
use crate::sequence::analysis::base_mask;
use std::collections::{BTreeMap, BTreeSet};
const RESIDUES: &[u8] = b"*ACDEFGHIKLMNPQRSTVWY";
const SYMBOLS: &[u8] = b"ACGTRYSWKMBDHVN";
pub(super) fn targets(text: &str) -> Result<BTreeSet<u8>, Error> {
    if text.is_empty() || text.len() > 21 || !text.bytes().all(|symbol| RESIDUES.contains(&symbol))
    {
        return Err(bad(
            "targets must be1..21 distinct canonical amino-acid/explicit stop symbols",
        ));
    }
    let set = text.bytes().collect::<BTreeSet<_>>();
    if set.len() != text.len() {
        return Err(bad("target residues cannot repeat"));
    }
    Ok(set)
}
pub(super) fn pattern_mask(pattern: &str) -> Result<[u8; 3], Error> {
    if pattern.len() != 3 || !pattern.bytes().all(|byte| SYMBOLS.contains(&byte)) {
        return Err(bad(
            "pool patterns require exactly3 uppercase IUPAC DNA symbols",
        ));
    }
    let bytes = pattern.as_bytes();
    Ok([
        base_mask(bytes[0]),
        base_mask(bytes[1]),
        base_mask(bytes[2]),
    ])
}
pub(super) fn codon(index: usize) -> String {
    let alphabet = b"TCAG";
    [
        alphabet[index / 16],
        alphabet[index / 4 % 4],
        alphabet[index % 4],
    ]
    .into_iter()
    .map(char::from)
    .collect()
}
pub(super) fn index(codon: &str) -> Result<usize, Error> {
    if codon.len() != 3 {
        return Err(bad("concrete codon length changed"));
    }
    codon.bytes().try_fold(0, |index, base| {
        let digit = b"TCAG"
            .iter()
            .position(|candidate| *candidate == base)
            .ok_or_else(|| bad("concrete codon required"))?;
        Ok(index * 4 + digit)
    })
}
pub(super) struct Work {
    pub used: usize,
    maximum: usize,
}
impl Work {
    pub fn new(maximum: usize) -> Self {
        Self { used: 0, maximum }
    }
    pub fn take(&mut self, amount: usize) -> bool {
        if amount > self.maximum.saturating_sub(self.used) {
            self.used = self.maximum;
            false
        } else {
            self.used += amount;
            true
        }
    }
}
pub(super) fn mask(pattern: &str, work: &mut Work) -> Result<u64, Error> {
    let masks = pattern_mask(pattern)?;
    let mut result = 0u64;
    for index in 0..64 {
        if !work.take(1) {
            return Err(Error::TooLarge);
        }
        let digits = [index / 16, index / 4 % 4, index % 4];
        if (0..3).all(|position| masks[position] & base_mask(b"TCAG"[digits[position]]) != 0) {
            result |= 1u64 << index;
        }
    }
    Ok(result)
}
pub(super) fn coverage(
    patterns: &[String],
    wanted: &str,
    code: &str,
    work: &mut Work,
) -> Result<Coverage, Error> {
    let target = targets(wanted)?;
    if code.len() != 64 {
        return Err(bad("ordinary code table must retain64 entries"));
    }
    let mut union = 0u64;
    let mut summed = 0usize;
    for pattern in patterns {
        let mask = mask(pattern, work)?;
        union |= mask;
        summed += mask.count_ones() as usize;
    }
    let mut residues = BTreeMap::<u8, usize>::new();
    let mut codons = Vec::new();
    for (index, residue) in code.bytes().enumerate() {
        if union & (1u64 << index) != 0 {
            *residues.entry(residue).or_default() += 1;
            codons.push(codon(index));
        }
    }
    let encoded = residues.keys().copied().collect::<BTreeSet<_>>();
    Ok(Coverage {
        requested_codons: residues
            .iter()
            .filter(|entry| target.contains(entry.0))
            .map(|entry| *entry.1)
            .sum(),
        covered_targets: target
            .intersection(&encoded)
            .map(|residue| char::from(*residue))
            .collect(),
        missing_targets: target
            .difference(&encoded)
            .map(|residue| char::from(*residue))
            .collect(),
        extra_residues: encoded
            .difference(&target)
            .map(|residue| char::from(*residue))
            .collect(),
        stop_codons: *residues.get(&b'*').unwrap_or(&0),
        summed_pool_memberships: summed,
        duplicate_pool_memberships: summed - codons.len(),
        codons,
        residues: residues
            .into_iter()
            .map(|(residue, concrete_codons)| ResidueCount {
                residue: char::from(residue).to_string(),
                concrete_codons,
            })
            .collect(),
    })
}
pub(super) fn key(alternative: &Alternative) -> (usize, usize, usize, &str) {
    (
        alternative.coverage.missing_targets.len(),
        alternative.coverage.extra_residues.len(),
        alternative.coverage.codons.len(),
        &alternative.pattern,
    )
}
pub(super) fn alternatives(
    targets: &str,
    code: &str,
    work: &mut Work,
) -> Result<(Vec<Alternative>, usize, bool), Error> {
    let mut best: Vec<Alternative> = Vec::new();
    let mut examined = 0;
    for first in SYMBOLS {
        for second in SYMBOLS {
            for third in SYMBOLS {
                let pattern: String = [*first, *second, *third]
                    .into_iter()
                    .map(char::from)
                    .collect();
                let coverage = match coverage(&[pattern.clone()], targets, code, work) {
                    Ok(value) => value,
                    Err(Error::TooLarge) => return Ok((best, examined, false)),
                    Err(error) => return Err(error),
                };
                let candidate = Alternative { pattern, coverage };
                examined += 1;
                let mut insertion = best.len();
                for (index, retained) in best.iter().enumerate() {
                    if !work.take(1) {
                        return Ok((best, examined, false));
                    }
                    if key(&candidate) < key(retained) {
                        insertion = index;
                        break;
                    }
                }
                if insertion < 16 {
                    best.insert(insertion, candidate);
                    if best.len() > 16 {
                        best.pop();
                    }
                } else if best.len() < 16 {
                    best.push(candidate);
                }
            }
        }
    }
    Ok((best, examined, true))
}
pub(super) fn product(values: impl IntoIterator<Item = usize>) -> Result<Count, Error> {
    values
        .into_iter()
        .try_fold(1u128, |product, value| {
            product.checked_mul(value as u128).ok_or(Error::TooLarge)
        })
        .map(Count)
}
pub(super) fn totals(rows: &[PositionReport]) -> Result<Totals, Error> {
    let distinct_dna = product(rows.iter().map(|row| row.coverage.codons.len()))?;
    let non_stop = product(
        rows.iter()
            .map(|row| row.coverage.codons.len() - row.coverage.stop_codons),
    )?;
    let selected_target_dna = product(rows.iter().map(|row| row.coverage.requested_codons))?;
    let summed = product(rows.iter().map(|row| row.coverage.summed_pool_memberships))?;
    let requested_template_occurrences = product(rows.iter().map(|row| row.patterns.len()))?;
    let distinct_oligo_templates = product(
        rows.iter()
            .map(|row| row.patterns.iter().collect::<BTreeSet<_>>().len()),
    )?;
    Ok(Totals {
        distinct_dna,
        selected_target_dna,
        selected_off_target_dna: Count(distinct_dna.0 - selected_target_dna.0),
        selected_stop_containing_dna: Count(distinct_dna.0 - non_stop.0),
        selected_residue_signatures: product(rows.iter().map(|row| row.coverage.residues.len()))?,
        requested_residue_signatures: product(
            rows.iter().map(|row| row.intent.target_residues.len()),
        )?,
        covered_target_signatures: product(
            rows.iter().map(|row| row.coverage.covered_targets.len()),
        )?,
        requested_expansion_memberships: summed,
        duplicate_requested_expansion_memberships: Count(summed.0 - distinct_dna.0),
        requested_template_occurrences,
        distinct_oligo_templates,
        duplicate_template_occurrences: Count(
            requested_template_occurrences.0 - distinct_oligo_templates.0,
        ),
    })
}

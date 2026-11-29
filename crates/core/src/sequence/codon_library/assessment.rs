use super::*;
use crate::{construct_qc::CodePin, encoding::bounded_json};
use collagene_model::{Molecule, Sequence};
use std::collections::BTreeSet;

pub fn revision(source: &Molecule, request: &Request) -> Result<String, Error> {
    source::bind(source, request)?;
    bounded_json::hash(&(ENGINE_VERSION, source.revision(), request))
}
fn position(
    bound: &source::Bound<'_>,
    request: &Request,
    intent: &Position,
    work: &mut coverage::Work,
) -> Result<PositionReport, Error> {
    let start = usize::from(request.frame) + intent.codon_index * 3;
    let original_codon = (start..start + 3)
        .map(|ordinal| bound.base(ordinal).map(char::from))
        .collect::<Result<String, _>>()?;
    let original_residue =
        char::from(bound.code.ordinary_amino_acids.as_bytes()[coverage::index(&original_codon)?])
            .to_string();
    let patterns = intent.scheme.patterns()?;
    let coverage = coverage::coverage(
        &patterns,
        &intent.target_residues,
        &bound.code.ordinary_amino_acids,
        work,
    )?;
    Ok(PositionReport {
        intent: intent.clone(),
        original_codon,
        original_residue,
        source_calls: (start..start + 3)
            .map(|ordinal| bound.call(ordinal))
            .collect::<Result<_, _>>()?,
        patterns,
        coverage,
        alternatives: vec![],
        alternatives_examined: 0,
        alternatives_complete: false,
    })
}
pub(super) fn output(
    bound: &source::Bound<'_>,
    request: &Request,
    rows: &[PositionReport],
    totals: &Totals,
) -> Result<OligoOutput, Error> {
    if totals.distinct_oligo_templates.0 > request.limits.max_oligos as u128 {
        return Ok(OligoOutput::Refused {
            required: totals.distinct_oligo_templates,
            limit: request.limits.max_oligos,
        });
    }
    // Bound the full Cartesian TEMPLATE roster before allocating it. Concrete
    // molecule diversity is never enumerated, and overlaps are not summed.
    let count = usize::try_from(totals.distinct_oligo_templates.0).map_err(|_| Error::TooLarge)?;
    let choices = rows
        .iter()
        .map(|row| {
            let mut groups = Vec::<Vec<usize>>::new();
            for (index, pattern) in row.patterns.iter().enumerate() {
                if let Some(group) = groups
                    .iter_mut()
                    .find(|group| row.patterns[group[0]] == *pattern)
                {
                    group.push(index);
                } else {
                    groups.push(vec![index]);
                }
            }
            groups
        })
        .collect::<Vec<_>>();
    let base = bound.window(request)?;
    let mut oligos = Vec::with_capacity(count);
    for ordinal in 0..count {
        let mut sequence = base.as_bytes().to_vec();
        let mut code = ordinal;
        let mut indices = vec![0; rows.len()];
        for index in (0..rows.len()).rev() {
            indices[index] = code % choices[index].len();
            code /= choices[index].len();
        }
        for (position, (row, selected)) in rows.iter().zip(&indices).enumerate() {
            let offset = usize::from(request.frame) + row.intent.codon_index * 3
                - request.oligo_window.start;
            sequence[offset..offset + 3]
                .copy_from_slice(row.patterns[choices[position][*selected][0]].as_bytes());
        }
        let sequence =
            String::from_utf8(sequence).map_err(|_| bad("source window lost ASCII DNA"))?;
        let ordered_sequence = if request.oligo_window.reverse {
            Sequence::dna(&sequence)?
                .reverse_complement()?
                .as_str()
                .to_string()
        } else {
            sequence
        };
        oligos.push(Oligo {
            name: format!("codon-library-{}", ordinal + 1),
            ordered_sequence,
            pools: indices
                .iter()
                .enumerate()
                .map(|(position, index)| PoolMembership {
                    position_index: position,
                    pattern_indices: choices[position][*index].clone(),
                })
                .collect(),
        });
    }
    Ok(OligoOutput::Available { oligos })
}
fn output_calls(bound: &source::Bound<'_>, request: &Request) -> Result<Vec<Call>, Error> {
    let mut calls = (request.oligo_window.start..request.oligo_window.end)
        .map(|ordinal| bound.call(ordinal))
        .collect::<Result<Vec<_>, _>>()?;
    if request.oligo_window.reverse {
        calls.reverse();
        for call in &mut calls {
            call.reverse = !call.reverse;
        }
    }
    Ok(calls)
}
pub fn assess(source: &Molecule, request: &Request) -> Result<Report, Error> {
    let bound = source::bind(source, request)?;
    let context_revision = bounded_json::hash(&(ENGINE_VERSION, source.revision(), request))?;
    let mut work = coverage::Work::new(request.limits.max_work);
    // Selected-set facts are complete first. Optional alternative search cannot
    // prevent later selected positions from receiving their exact coverage.
    let mut positions = request
        .positions
        .iter()
        .map(|intent| position(&bound, request, intent, &mut work))
        .collect::<Result<Vec<_>, _>>()?;
    let totals = coverage::totals(&positions)?;
    let output = output(&bound, request, &positions, &totals)?;
    for row in &mut positions {
        let (alternatives, examined, complete) = coverage::alternatives(
            &row.intent.target_residues,
            &bound.code.ordinary_amino_acids,
            &mut work,
        )?;
        row.alternatives = alternatives;
        row.alternatives_examined = examined;
        row.alternatives_complete = complete;
    }
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        request: request.clone(),
        code: bound.code.clone(),
        sources: citations(),
        output_calls: output_calls(&bound, request)?,
        alternatives_complete: positions.iter().all(|row| row.alternatives_complete),
        positions,
        totals,
        output,
        work_used: work.used,
        statement: STATEMENT.into(),
        report_revision: String::new(),
    };
    bounded_json::preflight(&report, request.limits.max_report_bytes)?;
    report.report_revision = bounded_json::hash(&report)?;
    bounded_json::preflight(&report, request.limits.max_report_bytes)?;
    Ok(report)
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate_shape()?;
        collagene_model::bounds::ModelBudget::default().location(&self.request.coding)?;
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || self.statement != STATEMENT
            || !digest(expected)
            || self.positions.is_empty()
            || self.positions.len() > MAX_POSITIONS
            || self.positions.len() != self.request.positions.len()
            || self.request.frame > 2
            || self.request.oligo_window.start >= self.request.oligo_window.end
            || self.request.oligo_window.end - self.request.oligo_window.start > 512
            || self.output_calls.len()
                != self.request.oligo_window.end - self.request.oligo_window.start
            || self.work_used > self.request.limits.max_work
            || self.sources != citations()
            || self.code != CodePin::for_id(self.request.genetic_code)?
            || !self
                .code
                .descriptor
                .context_dependent_stop_codons
                .is_empty()
        {
            return Err(bad("current report/context/code/bounds changed"));
        }
        let mut facts = coverage::Work::new(20_000_000);
        let mut previous = None;
        if self
            .output_calls
            .iter()
            .any(|call| call.position >= collagene_model::MAX_SEQUENCE_LEN)
        {
            return Err(bad("output call is outside native source bounds"));
        }
        for (row, intent) in self.positions.iter().zip(&self.request.positions) {
            if &row.intent != intent
                || previous.is_some_and(|old| old >= intent.codon_index)
                || row.patterns != intent.scheme.patterns()?
                || row.source_calls.len() != 3
                || row
                    .source_calls
                    .iter()
                    .any(|call| call.position >= collagene_model::MAX_SEQUENCE_LEN)
                || row.original_codon.len() != 3
                || row.original_residue
                    != char::from(
                        self.code.ordinary_amino_acids.as_bytes()
                            [coverage::index(&row.original_codon)?],
                    )
                    .to_string()
                || row.coverage
                    != coverage::coverage(
                        &row.patterns,
                        &intent.target_residues,
                        &self.code.ordinary_amino_acids,
                        &mut facts,
                    )?
                || row.alternatives.len() > 16
                || row.alternatives_examined > 3375
                || (row.alternatives_complete && row.alternatives_examined != 3375)
            {
                return Err(bad("position coverage/source facts changed"));
            }
            let mut patterns = BTreeSet::new();
            for alternative in &row.alternatives {
                if !patterns.insert(&alternative.pattern)
                    || alternative.coverage
                        != coverage::coverage(
                            &[alternative.pattern.clone()],
                            &intent.target_residues,
                            &self.code.ordinary_amino_acids,
                            &mut facts,
                        )?
                {
                    return Err(bad("alternative facts changed"));
                }
            }
            if row
                .alternatives
                .windows(2)
                .any(|pair| coverage::key(&pair[0]) > coverage::key(&pair[1]))
            {
                return Err(bad("alternative ordering changed"));
            }
            previous = Some(intent.codon_index);
        }
        let minimum_work = self.positions.iter().try_fold(0usize, |sum, row| {
            row.patterns
                .len()
                .checked_add(row.alternatives_examined)
                .and_then(|count| count.checked_mul(64))
                .and_then(|count| sum.checked_add(count))
                .ok_or(Error::TooLarge)
        })?;
        if self.work_used < minimum_work {
            return Err(bad(
                "reported work cannot cover the retained selected and examined codon facts",
            ));
        }
        if self.totals != coverage::totals(&self.positions)?
            || self.alternatives_complete
                != self.positions.iter().all(|row| row.alternatives_complete)
        {
            return Err(bad("factored counts/completeness changed"));
        }
        match &self.output {
            OligoOutput::Available { oligos }
                if oligos.len() <= self.request.limits.max_oligos
                    && oligos.len() as u128 == self.totals.distinct_oligo_templates.0 =>
            {
                for row in oligos {
                    if row.name.len() > 128
                        || row.ordered_sequence.len() != self.output_calls.len()
                        || row.pools.len() != self.positions.len()
                        || row.pools.iter().enumerate().any(|(index, pool)| {
                            pool.position_index != index
                                || pool.pattern_indices.is_empty()
                                || pool.pattern_indices.len() > 4
                                || pool
                                    .pattern_indices
                                    .iter()
                                    .any(|pattern| *pattern >= self.positions[index].patterns.len())
                        })
                    {
                        return Err(bad("oligo shape changed"));
                    }
                    Sequence::dna(&row.ordered_sequence)?;
                }
            }
            OligoOutput::Refused { required, limit }
                if *required == self.totals.distinct_oligo_templates
                    && *limit == self.request.limits.max_oligos
                    && required.0 > *limit as u128 => {}
            _ => return Err(bad("oligo roster bound changed")),
        }
        let mut copy = self.clone();
        copy.report_revision.clear();
        if bounded_json::hash(&copy)? != self.report_revision {
            return Err(bad("report revision changed"));
        }
        Ok(())
    }
    pub fn validate_request(&self, source: &Molecule, request: &Request) -> Result<(), Error> {
        let bound = source::bind(source, request)?;
        let context = bounded_json::hash(&(ENGINE_VERSION, source.revision(), request))?;
        self.validate_binding(&context)?;
        if &self.request != request || self.output_calls != output_calls(&bound, request)? {
            return Err(bad("source/request path binding changed"));
        }
        let mut work = coverage::Work::new(20_000_000);
        for row in &self.positions {
            let expected = position(&bound, request, &row.intent, &mut work)?;
            if row.source_calls != expected.source_calls
                || row.original_codon != expected.original_codon
                || row.original_residue != expected.original_residue
            {
                return Err(bad("original source codon/call changed"));
            }
        }
        if self.output != output(&bound, request, &self.positions, &self.totals)? {
            return Err(bad("actual source-window oligos changed"));
        }
        Ok(())
    }
    pub fn validate_for(&self, source: &Molecule, request: &Request) -> Result<(), Error> {
        if self != &assess(source, request)? {
            return Err(bad("fresh native assessment differs"));
        }
        Ok(())
    }
}
fn digest(text: &str) -> bool {
    text.len() == 64
        && text
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn citations() -> Vec<Citation> {
    vec![
        Citation {id:"kille-2013-22c".into(),url:"https://doi.org/10.1021/sb300037w".into(),locator:"Results and Discussion, Reducing Codon Redundancy: NDT/VHG/TGG scheme".into(),rights:"Independently encoded factual scheme; no article prose, figures, assets or code copied.".into()},
        Citation {id:"jacobs-2015-dc-domain".into(),url:"https://pmc.ncbi.nlm.nih.gov/articles/PMC4357694/".into(),locator:"Introduction and Materials and Methods:3375 single-degenerate-codon domain".into(),rights:"Article CC BY4.0; independently written finite enumerator, not copied software or a reproduction of the whole-library optimizer.".into()},
    ]
}

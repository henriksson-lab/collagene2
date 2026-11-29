use super::*;
use crate::{
    encoding::bounded_json,
    sequence::crispr::{self, ReferenceBorrow},
};
use std::collections::{BTreeMap, BTreeSet};
pub fn revision(sources: &[ReferenceBorrow<'_>], request: &Request) -> Result<String, Error> {
    let mut work = Work::new(request.limits.max_work);
    let bound = source::bind(sources, request, &mut work)?;
    bounded_json::hash(&(ENGINE_VERSION, bound.collection_revision, request))
}
fn output(
    request: &Request,
    profile: &Profile,
    rows: &[Row],
    work: &mut Work,
) -> Result<Option<Output>, Error> {
    if rows.iter().any(|row| row.state != State::Ready) {
        return Ok(None);
    }
    let length = request
        .guides
        .len()
        .checked_mul(profile.repeat_rna.len() + profile.spacer_length)
        .ok_or(Error::TooLarge)?;
    if length > 8192 {
        return Err(Error::TooLarge);
    }
    let mut rna = String::with_capacity(length);
    let mut components = Vec::with_capacity(request.guides.len() * 2);
    for (index, occurrence) in request.guides.iter().enumerate() {
        let start = rna.len();
        for byte in profile.repeat_rna.bytes() {
            work.take()?;
            rna.push(char::from(byte));
        }
        components.push(Component {
            occurrence_index: index,
            kind: ComponentKind::Repeat,
            start,
            end: rna.len(),
            source_calls: vec![],
        });
        let start = rna.len();
        let candidate = &occurrence.guide.candidate;
        let mut calls = Vec::with_capacity(profile.spacer_length);
        for (position, byte) in candidate
            .guide_positions
            .iter()
            .zip(candidate.guide_sequence.bytes())
        {
            work.take()?;
            rna.push(if byte == b'T' { 'U' } else { char::from(byte) });
            calls.push(Call {
                position: *position,
                reverse: candidate.reverse,
            });
        }
        components.push(Component {
            occurrence_index: index,
            kind: ComponentKind::Spacer,
            start,
            end: rna.len(),
            source_calls: calls,
        });
    }
    Ok(Some(Output {
        dna_encoding: rna.replace('U', "T"),
        rna,
        components,
    }))
}
pub fn assess(sources: &[ReferenceBorrow<'_>], request: &Request) -> Result<Report, Error> {
    let mut work = Work::new(request.limits.max_work);
    let bound = source::bind(sources, request, &mut work)?;
    let context_revision =
        bounded_json::hash(&(ENGINE_VERSION, &bound.collection_revision, request))?;
    let output = output(request, &bound.profile, &bound.rows, &mut work)?;
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        request: request.clone(),
        profile: bound.profile,
        sources: bound.records,
        source_collection_revision: bound.collection_revision,
        rows: bound.rows,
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
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || self.statement != STATEMENT
            || self.profile != self.request.profile.resolve()?
            || self.sources.is_empty()
            || self.sources.len() > MAX_GUIDES
            || self.rows.len() != self.request.guides.len()
            || self.work_used > self.request.limits.max_work
        {
            return Err(bad("report/context/profile/roster changed"));
        }
        let mut records = BTreeMap::new();
        let mut bases = 0usize;
        for record in &self.sources {
            if record.id.is_empty()
                || record.id.len() > 256
                || records.insert(record.id.as_str(), record).is_some()
                || !digest(&record.revision)
                || record.length == 0
                || record.length > 1_000_000
                || record.name.len() > 1024
                || record.build.as_ref().is_some_and(|s| s.len() > 4096)
                || record.accession.as_ref().is_some_and(|s| s.len() > 4096)
            {
                return Err(bad("invalid source pin roster"));
            }
            bases = bases
                .checked_add(record.length)
                .filter(|bases| *bases <= MAX_SOURCE_BASES)
                .ok_or(Error::TooLarge)?;
        }
        let expected_collection = bounded_json::hash(&(ENGINE_VERSION, "sources", &self.sources))?;
        let used = self
            .request
            .guides
            .iter()
            .map(|guide| guide.source_id.as_str())
            .collect::<BTreeSet<_>>();
        if used != records.keys().copied().collect::<BTreeSet<_>>() {
            return Err(bad("source roster contains missing or unused roles"));
        }
        if self.source_collection_revision != expected_collection
            || self.context_revision
                != bounded_json::hash(&(ENGINE_VERSION, &expected_collection, &self.request))?
        {
            return Err(bad("source collection/request association changed"));
        }
        for (index, (row, intent)) in self.rows.iter().zip(&self.request.guides).enumerate() {
            let source = records
                .get(intent.source_id.as_str())
                .ok_or_else(|| bad("unknown occurrence source"))?;
            let candidate = &intent.guide.candidate;
            let expected_state = if intent.guide.options.profile != crispr::cas12a() {
                State::Unsupported
            } else if !candidate.concrete || !candidate.pam_certain || !candidate.passes_filters {
                State::Unresolved
            } else {
                State::Ready
            };
            if row.index != index
                || row.occurrence_id != intent.occurrence_id
                || row.source_id != intent.source_id
                || row.source_revision != source.revision
                || row.source_revision != intent.source_revision
                || row.candidate_id != candidate.id
                || row.state != expected_state
                || row.message.is_none() != (row.state == State::Ready)
                || row.message.as_ref().is_some_and(|message| {
                    message.trim().is_empty()
                        || message.len() > 1024
                        || message.chars().any(char::is_control)
                })
                || candidate.guide_positions.len() != intent.guide.options.profile.guide_length
                || candidate.guide_sequence.len() != candidate.guide_positions.len()
                || candidate
                    .guide_positions
                    .iter()
                    .chain(&candidate.pam_positions)
                    .any(|position| *position >= source.length)
            {
                return Err(bad("ordered guide occurrence/status/source changed"));
            }
        }
        let mut work = Work::new(self.request.limits.max_work);
        for _ in &self.rows {
            work.take()?;
        }
        let expected_output = output(&self.request, &self.profile, &self.rows, &mut work)?;
        if self.output != expected_output || self.work_used != work.used {
            return Err(bad("ordered array/output/comparison counts changed"));
        }
        if self.output.as_ref().is_some_and(|output| {
            !output.rna.bytes().all(|b| b"ACGU".contains(&b)) || output.rna.len() > 8192
        }) {
            return Err(bad("constructable array requires concrete bounded RNA"));
        }
        let mut copy = self.clone();
        copy.report_revision.clear();
        if bounded_json::hash(&copy)? != self.report_revision {
            return Err(bad("report revision changed"));
        }
        Ok(())
    }
    /// Documentary source binding; no whole-source scan or processing simulation.
    pub fn validate_request(
        &self,
        sources: &[ReferenceBorrow<'_>],
        request: &Request,
    ) -> Result<(), Error> {
        let mut work = Work::new(request.limits.max_work);
        let bound = source::bind(sources, request, &mut work)?;
        let context = bounded_json::hash(&(ENGINE_VERSION, &bound.collection_revision, request))?;
        self.validate_binding(&context)?;
        if &self.request != request || self.sources != bound.records || self.rows != bound.rows {
            return Err(bad("actual source/guide request binding differs"));
        }
        Ok(())
    }
    pub fn validate_for(
        &self,
        sources: &[ReferenceBorrow<'_>],
        request: &Request,
    ) -> Result<(), Error> {
        if self != &assess(sources, request)? {
            return Err(bad("fresh array design differs"));
        }
        Ok(())
    }
}

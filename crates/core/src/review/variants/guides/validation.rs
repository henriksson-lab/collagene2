use super::*;
use collagene_model::{Molecule, Topology};
use std::collections::{BTreeMap, BTreeSet};

impl Report {
    pub(super) fn seal(&mut self) -> Result<(), Error> {
        self.report_revision.clear();
        bounded(self, self.request.limits.max_report_bytes)?;
        self.report_revision = hash(&(ENGINE_VERSION, &self))?;
        bounded(self, self.request.limits.max_report_bytes)
    }
    /// Documentary consistency only; never replays variants or restores authority.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate()?;
        bounded(self, self.request.limits.max_report_bytes)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !hex(expected)
            || !hex(&self.report_revision)
            || self.sources.len() != self.request.mappings.len()
            || self.context_counts.len() != self.request.contexts.len()
            || self.context_counts.iter().any(|n| *n == 0 || *n > 8)
            || self.expected_context_occurrences != self.context_counts.iter().sum::<usize>()
            || self.expected_context_occurrences
                != self
                    .contexts
                    .len()
                    .saturating_add(self.omitted_context_occurrences)
            || self.requested_contexts != self.request.contexts.len()
            || self.contexts.len() > self.request.limits.max_contexts
            || self.emitted_contexts != self.contexts.len()
            || self.screenings.len() > 2304
            || self.notices.len() > 16
            || self.limits.len() > 16
            || self
                .notices
                .iter()
                .chain(&self.limits)
                .any(|s| s.len() > 2048 || s.chars().any(char::is_control))
        {
            return Err(bad("invalid bounded report identity or roster"));
        }
        if hash(&(ENGINE_VERSION, &self.sources, &self.request))? != self.context_revision {
            return Err(bad("source/request context changed"));
        }
        let mut copy = self.clone();
        copy.report_revision.clear();
        if hash(&(ENGINE_VERSION, &copy))? != self.report_revision {
            return Err(bad("report content seal changed"));
        }
        self.sources.iter().try_fold(0usize, |n, s| {
            n.checked_add(s.length)
                .filter(|n| *n <= 20_000_000)
                .ok_or(Error::TooLarge)
        })?;
        let mut source_ids = BTreeSet::new();
        for source in &self.sources {
            let mapping = self
                .request
                .mappings
                .iter()
                .find(|m| m.id == source.id)
                .ok_or_else(|| bad("unknown source role"))?;
            if !source_ids.insert(source.id.as_str())
                || source.revision != mapping.expected_reference_revision
                || source.name.len() > 4096
                || source.build.as_ref().is_some_and(|s| !text(s))
                || source.accession.as_ref().is_some_and(|s| !text(s))
            {
                return Err(bad("invalid retained source record"));
            }
            mapping
                .source_start
                .checked_add(source.length as u64)
                .ok_or(Error::TooLarge)?;
        }
        let mut ids = BTreeMap::new();
        let mut seen_requests = BTreeSet::new();
        let mut context_revisions = BTreeMap::new();
        let mut group_phase = BTreeMap::new();
        let mut haplotype_occurrences = BTreeSet::new();
        let mut assessed = 0;
        let mut unsupported = 0;
        let mut limited = 0;
        let mut retained_comparisons = 0usize;
        let mut retained_context_bases = 0usize;
        let mut retained_allele_bases = 0usize;
        let mut retained_screening_bases = 0usize;
        for context in &self.contexts {
            if context.request_index >= self.request.contexts.len()
                || !text(&context.id)
                || ids.insert(context.id.as_str(), context).is_some()
                || context.mapping_id != self.request.contexts[context.request_index].mapping_id()
            {
                return Err(bad("context request association changed"));
            }
            seen_requests.insert(context.request_index);
            retained_context_bases = retained_context_bases
                .checked_add(context.sequence.len())
                .ok_or(Error::TooLarge)?;
            for edit in &context.edits {
                retained_allele_bases = retained_allele_bases
                    .checked_add(edit.reference.len())
                    .and_then(|n| n.checked_add(edit.alternative.len()))
                    .ok_or(Error::TooLarge)?;
            }
            if !haplotype_occurrences.insert((context.request_index, context.haplotype_index)) {
                return Err(bad("repeated context haplotype occurrence"));
            }
            if matches!(
                self.request.contexts[context.request_index],
                ContextRequest::Allele { .. }
            ) && self.context_counts[context.request_index] != 1
            {
                return Err(bad(
                    "independent ALT request has multiple inferred occurrences",
                ));
            }
            if let Some(phase) = &context.phase {
                if group_phase
                    .insert(context.request_index, phase)
                    .is_some_and(|prior| prior != phase)
                {
                    return Err(bad(
                        "one phase request claims incompatible phase identities",
                    ));
                }
            }
            match &context.state {
                ContextState::Assessed => {
                    assessed += 1;
                    if context.guides.is_none() {
                        return Err(bad("assessed context has no guide evidence"));
                    }
                }
                ContextState::Unsupported { reason } => {
                    unsupported += 1;
                    if !text(reason) || context.guides.is_some() || !context.sequence.is_empty() {
                        return Err(bad("invalid unsupported context"));
                    }
                }
                ContextState::Limited { reason } => {
                    limited += 1;
                    if !text(reason) {
                        return Err(bad("invalid limited context"));
                    }
                }
            }
            if context
                .haplotype_index
                .is_some_and(|h| h >= self.context_counts[context.request_index])
                || context.calls.len() > 64
                || context.edits.len() > 64
                || context.segments.len() > 193
                || context.replaced_reference.len() > 64
                || context.sequence.len() > self.request.limits.max_context_bases
            {
                return Err(Error::TooLarge);
            }
            let mut position = 0;
            for segment in &context.segments {
                if segment.start != position
                    || segment.end <= segment.start
                    || segment.end > context.sequence.len()
                {
                    return Err(bad("context projection has gaps or overlaps"));
                }
                let length = segment.end - segment.start;
                match segment.origin {
                    Origin::Reference { start } => {
                        let mapping = self
                            .request
                            .mappings
                            .iter()
                            .find(|m| m.id == context.mapping_id)
                            .ok_or_else(|| bad("missing context mapping"))?;
                        let source = self
                            .sources
                            .iter()
                            .find(|s| s.id == context.mapping_id)
                            .ok_or_else(|| bad("missing retained source"))?;
                        if start < mapping.source_start
                            || start
                                .checked_add(length as u64)
                                .is_none_or(|n| n > mapping.source_start + source.length as u64)
                        {
                            return Err(bad("reference segment outside bound source"));
                        }
                    }
                    Origin::Replacement {
                        record_index,
                        allele_index,
                        allele_offset,
                    } => {
                        let edit = context
                            .edits
                            .iter()
                            .find(|e| {
                                e.record_index == record_index && e.allele_index == allele_index
                            })
                            .ok_or_else(|| bad("replacement has no explicit allele"))?;
                        if edit.alternative.get(
                            allele_offset
                                ..allele_offset.checked_add(length).ok_or(Error::TooLarge)?,
                        ) != context.sequence.get(segment.start..segment.end)
                        {
                            return Err(bad("replacement calls changed"));
                        }
                    }
                }
                position = segment.end;
            }
            if position != context.sequence.len() {
                return Err(bad("context projection is incomplete"));
            }
            if context.sequence.is_empty() {
                if context.reference_start.is_some()
                    || context.reference_end.is_some()
                    || !context.edits.is_empty()
                    || !context.calls.is_empty()
                    || context.phase.is_some()
                    || context.guides.is_some()
                {
                    return Err(bad("unavailable context contains manufactured evidence"));
                }
            } else {
                let (Some(start), Some(end)) = (context.reference_start, context.reference_end)
                else {
                    return Err(bad("context has no source interval"));
                };
                if end <= start
                    || end - start > self.request.limits.max_context_bases as u64
                    || context.edits.is_empty()
                    || context
                        .edits
                        .windows(2)
                        .any(|e| e[0].reference_end > e[1].reference_start)
                {
                    return Err(bad("invalid source span or overlapping selected edits"));
                }
                let mapping = self
                    .request
                    .mappings
                    .iter()
                    .find(|m| m.id == context.mapping_id)
                    .ok_or_else(|| bad("missing context mapping"))?;
                let source = self
                    .sources
                    .iter()
                    .find(|r| r.id == context.mapping_id)
                    .ok_or_else(|| bad("missing context source"))?;
                let source_end = mapping
                    .source_start
                    .checked_add(source.length as u64)
                    .ok_or(Error::TooLarge)?;
                let first = context
                    .edits
                    .first()
                    .ok_or_else(|| bad("empty context edits"))?;
                let last = context
                    .edits
                    .last()
                    .ok_or_else(|| bad("empty context edits"))?;
                let expected_start = first
                    .reference_start
                    .saturating_sub(self.request.flank_bases as u64)
                    .max(mapping.source_start);
                let expected_end = last
                    .reference_end
                    .checked_add(self.request.flank_bases as u64)
                    .ok_or(Error::TooLarge)?
                    .min(source_end);
                if start < mapping.source_start
                    || end > source_end
                    || start != expected_start
                    || end != expected_end
                {
                    return Err(bad(
                        "context window differs from the exact requested reference span",
                    ));
                }
                for edit in &context.edits {
                    if edit.record_index >= 100_000
                        || edit.allele_index > 64
                        || edit.reference.len() > 65_536
                        || edit.alternative.len() > 65_536
                        || edit.reference.is_empty()
                        || edit.alternative.is_empty()
                        || edit.reference_start < start
                        || edit.reference_end > end
                        || edit.reference_end.checked_sub(edit.reference_start)
                            != Some(edit.reference.len() as u64)
                        || !edit
                            .reference
                            .bytes()
                            .chain(edit.alternative.bytes())
                            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
                    {
                        return Err(bad("invalid literal edit"));
                    }
                }
                let (length, segments, replaced) = projection::shape(start, end, &context.edits)?;
                if length != context.sequence.len()
                    || segments != context.segments
                    || replaced != context.replaced_reference
                {
                    return Err(bad("literal projection shape changed"));
                }
                validate_calls(&self.request.contexts[context.request_index], context)?;
                let mapping = self
                    .request
                    .mappings
                    .iter()
                    .find(|m| m.id == context.mapping_id)
                    .ok_or_else(|| bad("missing retained mapping"))?;
                if context.phase.as_ref().is_some_and(|phase| match phase {
                    PhaseIdentity::Explicit { contig, .. }
                    | PhaseIdentity::Implicit { contig, .. } => contig != &mapping.reference_name,
                }) {
                    return Err(bad("phase identity differs from mapped contig"));
                }
            }
            let molecule = if context.sequence.is_empty() {
                None
            } else {
                let molecule = Molecule::dna(&context.id, &context.sequence, Topology::Linear)?;
                if molecule.sequence.as_str() != context.sequence {
                    return Err(bad("context sequence is not canonical DNA"));
                }
                context_revisions.insert(context.id.as_str(), molecule.revision());
                Some(molecule)
            };
            if let Some(guides) = &context.guides {
                let molecule = molecule
                    .as_ref()
                    .ok_or_else(|| bad("guide report has no constructed context"))?;
                let mut options = self.request.guide.clone();
                options.max_comparisons = guides.options.max_comparisons;
                if options.max_comparisons > self.request.guide.max_comparisons
                    || options.max_comparisons > self.request.limits.max_comparisons
                {
                    return Err(bad("guide comparison allowance was enlarged"));
                }
                guides.validate_bindings_for(molecule, &options)?;
                retained_comparisons = retained_comparisons
                    .checked_add(guides.comparisons)
                    .ok_or(Error::TooLarge)?;
            }
        }
        if (assessed, unsupported, limited)
            != (
                self.assessed_contexts,
                self.unsupported_contexts,
                self.limited_contexts,
            )
            || self.omitted_context_occurrences > 1024
            || seen_requests
                .len()
                .saturating_add(self.omitted_context_occurrences)
                < self.requested_contexts
        {
            return Err(bad("context outcome counters are inconsistent"));
        }
        let mut screening_roster = BTreeSet::new();
        for screening in &self.screenings {
            let key = (
                screening.context_id.as_str(),
                screening.guide_id.as_str(),
                match screening.domain {
                    ScreeningDomain::SelectedAlleleContexts => 0,
                    ScreeningDomain::SuppliedReferenceRecords => 1,
                },
                screening
                    .report
                    .references
                    .iter()
                    .map(|r| r.id.as_str())
                    .collect::<Vec<_>>(),
            );
            if !screening_roster.insert(key) {
                return Err(bad("repeated screening receipt"));
            }
            let context = ids
                .get(screening.context_id.as_str())
                .ok_or_else(|| bad("screening context is unavailable"))?;
            let guide = context
                .guides
                .as_ref()
                .and_then(|g| g.candidates.iter().find(|g| g.id == screening.guide_id))
                .ok_or_else(|| bad("screened guide is unavailable"))?;
            if !guide.passes_filters || !guide.concrete {
                return Err(bad("screened guide is not admitted"));
            }
            let native = &screening.report;
            let mut options = self.request.screening.clone();
            options.max_comparisons = native.options.max_comparisons;
            options.reference_scope = screening.domain.scope().into();
            if options.max_comparisons > self.request.screening.max_comparisons
                || options.max_comparisons > self.request.limits.max_comparisons
                || options != native.options
                || native.query.id != format!("{}/{}", context.id, guide.id)
                || native.query.sequence != guide.guide_sequence
            {
                return Err(bad("screening settings/query changed"));
            }
            native.validate()?;
            for reference in &native.references {
                retained_screening_bases = retained_screening_bases
                    .checked_add(reference.length)
                    .ok_or(Error::TooLarge)?;
            }
            match screening.domain {
                ScreeningDomain::SelectedAlleleContexts => {
                    for reference in &native.references {
                        let target = ids.get(reference.id.as_str()).ok_or_else(|| {
                            bad("selected-context screening contains another domain")
                        })?;
                        let revision = context_revisions
                            .get(target.id.as_str())
                            .ok_or_else(|| bad("screened context has no DNA"))?;
                        if reference.revision != *revision
                            || reference.name != target.id
                            || reference.length != target.sequence.len()
                            || reference.circular
                            || reference.build.is_some()
                            || reference.accession.is_some()
                        {
                            return Err(bad("screening context reference changed"));
                        }
                    }
                }
                ScreeningDomain::SuppliedReferenceRecords => {
                    if native.references != self.sources {
                        return Err(bad("supplied-record screening roster changed"));
                    }
                }
            }
            retained_comparisons = retained_comparisons
                .checked_add(native.comparisons)
                .ok_or(Error::TooLarge)?;
        }
        if retained_comparisons > self.work.actual_comparisons
            || retained_context_bases > self.work.constructed_bases
            || retained_allele_bases > self.work.allele_base_admission
            || retained_screening_bases > self.work.screening_reference_bases
            || self
                .work
                .actual_comparisons
                .checked_add(self.work.error_reserved_comparisons)
                .is_none_or(|n| n > self.request.limits.max_comparisons)
            || self
                .work
                .constructed_bases
                .checked_add(self.work.allele_base_admission)
                .and_then(|n| n.checked_add(self.work.screening_reference_bases))
                .is_none_or(|n| n > self.request.limits.max_total_bases)
            || self.work.record_admission_bytes > self.request.limits.max_record_admission_bytes
            || self.work.queries_attempted > self.request.limits.max_queries
        {
            return Err(bad("work evidence exceeds its admitted budget"));
        }
        if self.complete {
            for (index, expected) in self.context_counts.iter().enumerate() {
                let contexts = self
                    .contexts
                    .iter()
                    .filter(|c| c.request_index == index)
                    .collect::<Vec<_>>();
                if contexts.len() != *expected {
                    return Err(bad("complete report omits context occurrences"));
                }
                if matches!(self.request.contexts[index], ContextRequest::Phased { .. }) {
                    let actual: BTreeSet<_> =
                        contexts.iter().filter_map(|c| c.haplotype_index).collect();
                    if actual != (0..*expected).collect() {
                        return Err(bad(
                            "complete phase set omits or repeats a called haplotype",
                        ));
                    }
                }
            }
            let queries = self
                .contexts
                .iter()
                .flat_map(|c| {
                    c.guides.iter().flat_map(move |g| {
                        g.candidates
                            .iter()
                            .filter(|g| g.passes_filters && g.concrete)
                            .map(move |g| (c.id.as_str(), g.id.as_str()))
                    })
                })
                .collect::<Vec<_>>();
            if queries.len() > self.request.limits.max_queries
                || queries.len() != self.work.queries_attempted
            {
                return Err(bad("complete report omits guide query attempts"));
            }
            for (context, guide) in queries {
                for chunk in self.contexts.chunks(64) {
                    let expected = chunk
                        .iter()
                        .filter(|c| !c.sequence.is_empty())
                        .map(|c| c.id.as_str())
                        .collect::<Vec<_>>();
                    if !expected.is_empty()
                        && !screening_roster.contains(&(context, guide, 0, expected))
                    {
                        return Err(bad(
                            "complete report omits selected-context screening scope",
                        ));
                    }
                }
                let expected = self
                    .sources
                    .iter()
                    .map(|s| s.id.as_str())
                    .collect::<Vec<_>>();
                if !screening_roster.contains(&(context, guide, 1, expected)) {
                    return Err(bad(
                        "complete report omits supplied-reference screening scope",
                    ));
                }
            }
        }
        if self.complete
            && (!self.limits.is_empty()
                || unsupported != 0
                || limited != 0
                || self.omitted_context_occurrences != 0
                || self
                    .contexts
                    .iter()
                    .any(|c| c.guides.as_ref().is_none_or(|g| !g.complete))
                || self.screenings.iter().any(|s| !s.report.complete))
        {
            return Err(bad("incomplete evidence claims complete assessment"));
        }
        Ok(())
    }
    pub fn validate_request(
        &self,
        references: &[crispr::ReferenceInput],
        request: &Request,
    ) -> Result<(), Error> {
        self.validate_binding(&revision(references, request)?)?;
        if self.request != *request || self.sources != super::source_records(references) {
            return Err(bad("current source/request association changed"));
        }
        for context in &self.contexts {
            let source = references
                .iter()
                .find(|s| s.id == context.mapping_id)
                .ok_or_else(|| bad("missing current source"))?;
            let mapping = request
                .mappings
                .iter()
                .find(|s| s.id == context.mapping_id)
                .ok_or_else(|| bad("missing current mapping"))?;
            for edit in &context.edits {
                let at = usize::try_from(
                    edit.reference_start
                        .checked_sub(mapping.source_start)
                        .ok_or(Error::TooLarge)?,
                )
                .map_err(|_| Error::TooLarge)?;
                if source.molecule.sequence.as_str().get(
                    at..at
                        .checked_add(edit.reference.len())
                        .ok_or(Error::TooLarge)?,
                ) != Some(edit.reference.as_str())
                {
                    return Err(bad("current source REF interval changed"));
                }
            }
            for segment in &context.segments {
                if let Origin::Reference { start } = segment.origin {
                    let at = usize::try_from(
                        start
                            .checked_sub(mapping.source_start)
                            .ok_or(Error::TooLarge)?,
                    )
                    .map_err(|_| Error::TooLarge)?;
                    if source.molecule.sequence.as_str().get(
                        at..at
                            .checked_add(segment.end - segment.start)
                            .ok_or(Error::TooLarge)?,
                    ) != context.sequence.get(segment.start..segment.end)
                    {
                        return Err(bad("current reference segment changed"));
                    }
                }
            }
        }
        Ok(())
    }
}
fn validate_calls(request: &ContextRequest, context: &Context) -> Result<(), Error> {
    match request {
        ContextRequest::Allele {
            record_index,
            alternative_index,
            ..
        } => {
            if context.haplotype_index.is_some()
                || context.phase.is_some()
                || context.calls
                    != [CalledAllele {
                        record_index: *record_index,
                        allele_index: *alternative_index,
                    }]
            {
                return Err(bad("independent ALT context claims sample phase"));
            }
        }
        ContextRequest::Phased {
            sample,
            record_indices,
            policy,
            ..
        } => {
            if context.haplotype_index.is_none()
                || context
                    .calls
                    .iter()
                    .map(|c| c.record_index)
                    .collect::<Vec<_>>()
                    != *record_indices
            {
                return Err(bad("phased context record roster changed"));
            }
            match &context.phase {
                Some(PhaseIdentity::Explicit { sample: s, ps, .. }) if s == sample && *ps >= 0 => {}
                Some(PhaseIdentity::Implicit { sample: s, .. })
                    if s == sample && *policy == PhasePolicy::AllowImplicitContigPhaseSet => {}
                _ => return Err(bad("phase identity does not match explicit sample/policy")),
            }
        }
    }
    for call in &context.calls {
        if !context
            .edits
            .iter()
            .any(|e| e.record_index == call.record_index && e.allele_index == call.allele_index)
        {
            return Err(bad("called allele has no admitted literal edit"));
        }
    }
    Ok(())
}
impl Exported {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if self.bytes.len() > MAX_REPORT_BYTES * 2
            || !hex(&self.context_revision)
            || !hex(&self.report_revision)
            || self.revision != expected
            || !hex(expected)
            || blake3::hash(&self.bytes).to_hex().as_str() != self.content_blake3
            || hash(&(
                ENGINE_VERSION,
                "json-export",
                &self.context_revision,
                &self.report_revision,
            ))? != expected
        {
            return Err(bad("export identity, content or byte admission changed"));
        }
        Ok(())
    }
}

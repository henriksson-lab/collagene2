use super::*;
use crate::{documents::workspace::Workspace, encoding::bounded_json, material::lineage};
use collagene_model::{Alphabet, Molecule, Topology, bounds::ModelBudget};
use std::collections::{BTreeMap, BTreeSet};

impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.limits.validate()?;
        if !text(&self.name, 256)
            || self.sources.is_empty()
            || self.sources.len() > 32
            || self.segments.is_empty()
            || self.segments.len() > 128
            || self.variants.len() > 4
        {
            return Err(bad(
                "select1..32 source roles and1..128 ordered segments; at most4 coding variants",
            ));
        }
        let mut ids = BTreeSet::new();
        for source in &self.sources {
            if !text(&source.id, 128)
                || !ids.insert(source.id.as_str())
                || !text(&source.event.document_id, 1024)
                || !text(&source.event.event_id, 1024)
                || !digest(&source.event.revision)
            {
                return Err(bad("invalid or duplicate exact source event role"));
            }
        }
        let mut used = BTreeSet::new();
        let mut segments = BTreeSet::new();
        for segment in &self.segments {
            if !text(&segment.id, 128) || !segments.insert(segment.id.as_str()) {
                return Err(bad("ordered occurrences require distinct IDs"));
            }
            match &segment.kind {
                SegmentKind::Source {
                    source_id,
                    start,
                    end,
                } => {
                    if !ids.contains(source_id.as_str()) || start >= end {
                        return Err(bad(
                            "source interval requires an exact role and nonempty half-open coordinates",
                        ));
                    }
                    used.insert(source_id.as_str());
                }
                SegmentKind::Linker { sequence } => {
                    if sequence.len() > self.limits.max_residues || !amino_acids(sequence) {
                        return Err(bad("linker requires explicit canonical amino acids"));
                    }
                }
            }
        }
        if used != ids {
            return Err(bad("source roster must exactly match used interval roles"));
        }
        let mut variants = BTreeSet::new();
        let mut reserve = 0u64;
        for variant in &self.variants {
            if !text(&variant.id, 128) || !variants.insert(variant.id.as_str()) {
                return Err(bad("coding variant IDs must be distinct"));
            }
            variant.options.validate()?;
            reserve = reserve
                .checked_add(
                    variant
                        .options
                        .max_work
                        .checked_mul(2)
                        .ok_or(Error::TooLarge)?,
                )
                .filter(|v| *v <= self.limits.max_reserved_coding_work)
                .ok_or(Error::TooLarge)?;
        }
        bounded_json::preflight(self, MAX_REQUEST_BYTES)
    }
}
pub(super) struct Bound<'a> {
    pub sources: BTreeMap<&'a str, (&'a Source, &'a Molecule)>,
    pub length: usize,
    pub reserved_work: u64,
}
pub(super) fn bind<'a>(workspace: &'a Workspace, request: &'a Request) -> Result<Bound<'a>, Error> {
    request.validate()?;
    // Canonical workspace admission checks recursive models before JSON identity.
    workspace.validate_receipt()?;
    let mut budget = ModelBudget::default();
    let mut sources = BTreeMap::new();
    for source in &request.sources {
        let event = workspace
            .history
            .iter()
            .find(|event| event.id == source.event.event_id)
            .ok_or_else(|| bad("source event is unavailable"))?;
        if event.document_id != source.event.document_id || event.revision != source.event.revision
        {
            return Err(bad("source event/document/revision mismatch"));
        }
        let molecule = workspace
            .revisions
            .get(&source.event.revision)
            .ok_or_else(|| bad("source revision is unavailable"))?;
        budget.molecule(molecule)?;
        if molecule.sequence.alphabet() != Alphabet::Protein
            || molecule.topology != Topology::Linear
        {
            return Err(bad(
                "source intervals require actual linear protein documents",
            ));
        }
        sources.insert(source.id.as_str(), (source, molecule));
    }
    let borrowed = sources.values().map(|(_, m)| *m).collect::<Vec<_>>();
    bounded_json::preflight(&borrowed, 16 << 20)?;
    let mut length = usize::from(request.terminal_stop);
    let mut annotation_bytes = 0usize;
    for segment in &request.segments {
        let n = match &segment.kind {
            SegmentKind::Source {
                source_id,
                start,
                end,
            } => {
                let molecule = sources
                    .get(source_id.as_str())
                    .ok_or_else(|| bad("missing source role"))?
                    .1;
                let selected = molecule
                    .sequence
                    .as_str()
                    .get(*start..*end)
                    .ok_or_else(|| bad("source interval is out of range"))?;
                if !amino_acids(selected) {
                    return Err(bad(
                        "selected protein interval contains ambiguity, a gap or a stop; choose explicit canonical residues",
                    ));
                }
                // Admission is per occurrence: repeat copies cannot amplify annotation
                // payload beyond the same bound. Projection can retain original and
                // clipped annotations transiently; reserve both plus bounded framing.
                let bytes =
                    bounded_json::size(&molecule.features, request.limits.max_annotation_bytes)?;
                let conservative = bytes
                    .checked_mul(4)
                    .and_then(|n| {
                        molecule
                            .features
                            .len()
                            .checked_mul(1024)
                            .and_then(|f| n.checked_add(f))
                    })
                    .ok_or(Error::TooLarge)?;
                annotation_bytes = annotation_bytes
                    .checked_add(conservative)
                    .filter(|n| *n <= request.limits.max_annotation_bytes)
                    .ok_or(Error::TooLarge)?;
                end - start
            }
            SegmentKind::Linker { sequence } => sequence.len(),
        };
        length = length
            .checked_add(n)
            .filter(|n| *n <= request.limits.max_residues)
            .ok_or(Error::TooLarge)?;
    }
    let reserved_work = request.variants.iter().try_fold(0u64, |total, variant| {
        total
            .checked_add(
                variant
                    .options
                    .max_work
                    .checked_mul(2)
                    .ok_or(Error::TooLarge)?,
            )
            .ok_or(Error::TooLarge)
    })?;
    Ok(Bound {
        sources,
        length,
        reserved_work,
    })
}
pub(super) fn context(
    workspace: &Workspace,
    request: &Request,
    _bound: &Bound<'_>,
) -> Result<String, Error> {
    bounded_json::hash(&(
        ENGINE_VERSION,
        lineage::workspace_receipt_fingerprint(workspace)?,
        request,
    ))
}
pub(super) fn coding_source(target: &Molecule) -> Result<Molecule, Error> {
    Ok(Molecule {
        name: target.name.clone(),
        sequence: target.sequence.clone(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    })
}
impl Report {
    pub(super) fn identity(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            (
                &self.engine_version,
                &self.context_revision,
                &self.workspace_fingerprint,
                &self.request,
                &self.sources,
            ),
            (
                &self.target,
                &self.coding_source_revision,
                &self.segments,
                &self.annotations,
                &self.variants,
                &self.work,
                &self.statement,
            ),
        ))
    }
    /// Documentary validation. Does not repeat codon search or grant material authority.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate()?;
        let mut budget = ModelBudget::default();
        budget.molecule(&self.target)?;
        for variant in &self.variants {
            if let Some(candidate) = &variant.design.candidate {
                budget.molecule(candidate)?;
            }
        }
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || !digest(&self.workspace_fingerprint)
            || self.statement != STATEMENT
            || self.report_revision != self.identity()?
            || self.sources.len() != self.request.sources.len()
            || self.segments.len() != self.request.segments.len()
            || self.variants.len() != self.request.variants.len()
            || self.target.name != self.request.name
            || self.target.topology != Topology::Linear
            || self.target.sequence.alphabet() != Alphabet::Protein
            || self.target.original_genbank.is_some()
            || !self.target.metadata.is_empty()
            || self.target.sequence.len() > self.request.limits.max_residues
        {
            return Err(bad("report identity/shape differs"));
        }
        self.target.validate()?;
        for (actual, declared) in self.sources.iter().zip(&self.request.sources) {
            if actual.id != declared.id
                || actual.event != declared.event
                || !text(&actual.name, 1024)
                || actual.length == 0
                || actual.length > collagene_model::MAX_SEQUENCE_LEN
                || actual.feature_count > 100_000
            {
                return Err(bad("report source roster differs"));
            }
        }
        let mut at = 0usize;
        let mut annotation_rows = 0usize;
        for (mapping, segment) in self.segments.iter().zip(&self.request.segments) {
            let length = match &segment.kind {
                SegmentKind::Source {
                    source_id,
                    start,
                    end,
                } => {
                    let source = self
                        .sources
                        .iter()
                        .find(|s| &s.id == source_id)
                        .ok_or_else(|| bad("source role absent"))?;
                    if end > &source.length {
                        return Err(bad("retained source interval exceeds source"));
                    }
                    annotation_rows += 1;
                    end - start
                }
                SegmentKind::Linker { sequence } => sequence.len(),
            };
            let end = at.checked_add(length).ok_or(Error::TooLarge)?;
            if mapping.segment_id != segment.id
                || mapping.kind != segment.kind
                || mapping.target_start != at
                || mapping.target_end != end
            {
                return Err(bad("report occurrence mapping differs"));
            }
            let selected = self
                .target
                .sequence
                .as_str()
                .get(at..end)
                .ok_or_else(|| bad("target interval absent"))?;
            if !amino_acids(selected)
                || matches!(&segment.kind,SegmentKind::Linker{sequence} if selected != sequence)
            {
                return Err(bad(
                    "target contains unsupported residues or changed literal linker",
                ));
            }
            at = end;
        }
        if self.target.sequence.len() != at + usize::from(self.request.terminal_stop)
            || self.request.terminal_stop && !self.target.sequence.as_str().ends_with('*')
            || self.annotations.len() != annotation_rows
        {
            return Err(bad("target stop/annotation roster differs"));
        }
        let mut target_features = BTreeSet::new();
        for (annotation, segment) in self.annotations.iter().zip(
            self.request
                .segments
                .iter()
                .filter(|s| matches!(s.kind, SegmentKind::Source { .. })),
        ) {
            let SegmentKind::Source { source_id, .. } = &segment.kind else {
                unreachable!()
            };
            let source = self
                .sources
                .iter()
                .find(|s| &s.id == source_id)
                .ok_or_else(|| bad("annotation source absent"))?;
            if annotation.segment_id != segment.id || annotation.warnings.len() > 257 {
                return Err(bad("annotation occurrence roster differs"));
            }
            let mut original_features = BTreeSet::new();
            for binding in &annotation.mapped {
                if binding.source_feature_index >= source.feature_count
                    || binding.target_feature_index >= self.target.features.len()
                    || !original_features.insert(binding.source_feature_index)
                    || !target_features.insert(binding.target_feature_index)
                {
                    return Err(bad("annotation ordinal binding differs"));
                }
            }
            for index in annotation.unmapped.iter().chain(&annotation.dropped) {
                if *index >= source.feature_count || !original_features.insert(*index) {
                    return Err(bad("unmapped/dropped annotation ordinal differs"));
                }
            }
            if original_features.len() != source.feature_count {
                return Err(bad("annotation source feature accounting is incomplete"));
            }
        }
        if target_features.len() != self.target.features.len() {
            return Err(bad("target annotation has no source occurrence"));
        }
        let source = coding_source(&self.target)?;
        if self.coding_source_revision != source.revision() {
            return Err(bad("coding input differs"));
        }
        let mut reserved = 0u64;
        let mut search = 0u64;
        let mut checks = 0u64;
        for (actual, declared) in self.variants.iter().zip(&self.request.variants) {
            if actual.id != declared.id {
                return Err(bad("coding variant roster differs"));
            }
            actual
                .design
                .validate_bindings_for_source(&source, &declared.options)?;
            reserved = reserved
                .checked_add(
                    declared
                        .options
                        .max_work
                        .checked_mul(2)
                        .ok_or(Error::TooLarge)?,
                )
                .ok_or(Error::TooLarge)?;
            search = search
                .checked_add(actual.design.work_used)
                .ok_or(Error::TooLarge)?;
            checks = checks
                .checked_add(
                    actual
                        .design
                        .candidate_check
                        .as_ref()
                        .map_or(0, |c| c.work_used),
                )
                .ok_or(Error::TooLarge)?;
        }
        if self.work
            != (WorkSummary {
                reserved_coding_work: reserved,
                search_work: search,
                retained_check_work: checks,
            })
        {
            return Err(bad("coding work summary differs"));
        }
        Ok(())
    }
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        let bound = bind(workspace, request)?;
        let expected = context(workspace, request, &bound)?;
        self.validate_binding(&expected)?;
        let (target, segments, annotations, sources) = super::assessment::target(request, &bound)?;
        if self.request != *request
            || self.workspace_fingerprint != lineage::workspace_receipt_fingerprint(workspace)?
            || self.target != target
            || self.segments != segments
            || self.annotations != annotations
            || self.sources != sources
        {
            return Err(bad("declared source/target/annotation binding differs"));
        }
        Ok(())
    }
    pub fn coding_source(&self) -> Result<Molecule, Error> {
        self.validate_binding(&self.context_revision)?;
        coding_source(&self.target)
    }
}

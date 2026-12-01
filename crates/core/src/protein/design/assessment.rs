use super::*;
use crate::{
    documents::workspace::Workspace, encoding::bounded_json, material::lineage,
    sequence::codon_design,
};
use collagene_model::{
    Alphabet, Molecule, Sequence, Topology,
    annotations::{MappingSegment, project_features},
};

pub(super) fn target(
    request: &Request,
    bound: &contract::Bound<'_>,
) -> Result<
    (
        Molecule,
        Vec<SegmentMapping>,
        Vec<AnnotationMapping>,
        Vec<BoundSource>,
    ),
    Error,
> {
    let mut sequence = String::with_capacity(bound.length);
    let mut mappings = Vec::with_capacity(request.segments.len());
    for segment in &request.segments {
        let start = sequence.len();
        match &segment.kind {
            SegmentKind::Source {
                source_id,
                start,
                end,
            } => {
                let molecule = bound
                    .sources
                    .get(source_id.as_str())
                    .ok_or_else(|| bad("source role unavailable"))?
                    .1;
                sequence.push_str(
                    molecule
                        .sequence
                        .as_str()
                        .get(*start..*end)
                        .ok_or_else(|| bad("source interval unavailable"))?,
                );
            }
            SegmentKind::Linker { sequence: linker } => sequence.push_str(linker),
        }
        mappings.push(SegmentMapping {
            segment_id: segment.id.clone(),
            target_start: start,
            target_end: sequence.len(),
            kind: segment.kind.clone(),
        });
    }
    if request.terminal_stop {
        sequence.push('*');
    }
    if sequence.len() != bound.length {
        return Err(bad("target length differs from admitted intervals"));
    }
    let mut product = Molecule {
        name: request.name.clone(),
        sequence: Sequence::new(Alphabet::Protein, &sequence)?,
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let mut annotations = Vec::new();
    for (segment, mapping) in request.segments.iter().zip(&mappings) {
        if let SegmentKind::Source {
            source_id,
            start,
            end,
        } = &segment.kind
        {
            let molecule = bound
                .sources
                .get(source_id.as_str())
                .ok_or_else(|| bad("source role unavailable"))?
                .1;
            // One projection per occurrence: repeated copies must remain separate
            // even when source/event/letters are identical. This is the canonical
            // shared annotation kernel, not an independent feature clipping rule.
            let projection = project_features(
                molecule,
                &[MappingSegment {
                    source_start: *start,
                    source_end: *end,
                    destination_start: mapping.target_start,
                    reverse: false,
                }],
                bound.length,
            )?;
            let first = product.features.len();
            let mapped = projection
                .source_feature_indices
                .iter()
                .enumerate()
                .map(|(index, source_index)| AnnotationBinding {
                    source_feature_index: *source_index,
                    target_feature_index: first + index,
                })
                .collect();
            product.features.extend(projection.features.into_iter().map(|mut feature| {
                // Coordinate retention is not proof that the new fusion folds,
                // functions or carries the source's physical modifications.
                feature.needs_review = true;
                feature.qualifiers.push(("note".into(), Some(
                    "Documentary source-annotation projection onto declared protein sequence intent; function, folding and physical modifications are not established.".into(),
                )));
                feature
            }));
            annotations.push(AnnotationMapping {
                segment_id: segment.id.clone(),
                mapped,
                unmapped: projection.unmapped_source_feature_indices,
                dropped: projection.dropped_source_feature_indices,
                warnings: projection.warnings,
            });
        }
    }
    collagene_model::bounds::model_preflight(&[&product])?;
    product.validate()?;
    let sources = request
        .sources
        .iter()
        .map(|source| {
            let molecule = bound.sources[source.id.as_str()].1;
            BoundSource {
                id: source.id.clone(),
                event: source.event.clone(),
                name: molecule.name.clone(),
                length: molecule.sequence.len(),
                feature_count: molecule.features.len(),
            }
        })
        .collect();
    Ok((product, mappings, annotations, sources))
}
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn compile(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    workspace.validate()?;
    let bound = contract::bind(workspace, request)?;
    let context = contract::context(workspace, request, &bound)?;
    let fingerprint = lineage::workspace_receipt_fingerprint(workspace)?;
    let (target, segments, annotations, sources) = target(request, &bound)?;
    let coding = contract::coding_source(&target)?;
    let mut variants = Vec::with_capacity(request.variants.len());
    let mut work = WorkSummary {
        reserved_coding_work: bound.reserved_work,
        search_work: 0,
        retained_check_work: 0,
    };
    for variant in &request.variants {
        // Each existing native search already uses an independent translation /
        // constraint checker before retaining a candidate. The aggregate reserve
        // admitted both budgets before any variant execution.
        let design = codon_design::design(&coding, &variant.options)?;
        design.validate_bindings_for_source(&coding, &variant.options)?;
        work.search_work = work
            .search_work
            .checked_add(design.work_used)
            .ok_or(Error::TooLarge)?;
        work.retained_check_work = work
            .retained_check_work
            .checked_add(
                design
                    .candidate_check
                    .as_ref()
                    .map_or(0, |check| check.work_used),
            )
            .ok_or(Error::TooLarge)?;
        variants.push(VariantReport {
            id: variant.id.clone(),
            design,
        });
        // No partial output is published on report refusal. Inspect borrowed
        // children before retaining another potentially large profile/candidate.
        bounded_json::preflight(
            &(&target, &segments, &annotations, &sources, &variants),
            request.limits.max_report_bytes,
        )?;
    }
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision: context,
        workspace_fingerprint: fingerprint,
        request: request.clone(),
        sources,
        target,
        coding_source_revision: coding.revision(),
        segments,
        annotations,
        variants,
        work,
        statement: STATEMENT.into(),
        report_revision: String::new(),
    };
    bounded_json::preflight(&report, request.limits.max_report_bytes)?;
    report.report_revision = report.identity()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}

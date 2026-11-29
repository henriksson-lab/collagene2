//! Literal file-allele coordinate projection, not molecular ancestry.
use super::{
    Context, ContextState, Edit, Mapping, Origin, ReplacedReferenceSpan, Request, Segment, bad,
    records::Plan,
};
use collagene_model::{Error, Molecule};

/// Same coordinate owner for construction and retained documentary consistency.
pub(super) fn shape(
    start: u64,
    end: u64,
    edits: &[Edit],
) -> Result<(usize, Vec<Segment>, Vec<ReplacedReferenceSpan>), Error> {
    if start >= end || edits.is_empty() || edits.len() > 64 {
        return Err(bad("invalid context interval/edit roster"));
    }
    let mut segments = Vec::new();
    let mut replaced_reference = Vec::new();
    let mut cursor = start;
    let mut position = 0usize;
    for edit in edits {
        if edit.reference_start < cursor
            || edit.reference_end > end
            || edit.reference_end <= edit.reference_start
            || edit.reference_end - edit.reference_start != edit.reference.len() as u64
        {
            return Err(bad(
                "selected edits overlap or leave the admitted source interval",
            ));
        }
        reference_segment(cursor, edit.reference_start, &mut position, &mut segments)?;
        if edit.allele_index == 0 {
            reference_segment(
                edit.reference_start,
                edit.reference_end,
                &mut position,
                &mut segments,
            )?;
        } else {
            let at = position;
            position = position
                .checked_add(edit.alternative.len())
                .ok_or(Error::TooLarge)?;
            segments.push(Segment {
                start: at,
                end: position,
                origin: Origin::Replacement {
                    record_index: edit.record_index,
                    allele_index: edit.allele_index,
                    allele_offset: 0,
                },
            });
            replaced_reference.push(ReplacedReferenceSpan {
                record_index: edit.record_index,
                start: edit.reference_start,
                end: edit.reference_end,
                alternative_length: edit.alternative.len(),
            });
        }
        cursor = edit.reference_end;
    }
    reference_segment(cursor, end, &mut position, &mut segments)?;
    Ok((position, segments, replaced_reference))
}
fn reference_segment(
    start: u64,
    end: u64,
    position: &mut usize,
    segments: &mut Vec<Segment>,
) -> Result<(), Error> {
    if start == end {
        return Ok(());
    }
    let length = usize::try_from(end.checked_sub(start).ok_or(Error::TooLarge)?)
        .map_err(|_| Error::TooLarge)?;
    let at = *position;
    *position = position.checked_add(length).ok_or(Error::TooLarge)?;
    segments.push(Segment {
        start: at,
        end: *position,
        origin: Origin::Reference { start },
    });
    Ok(())
}
pub(super) fn build(
    source: &Molecule,
    mapping: &Mapping,
    request: &Request,
    index: usize,
    plan: Plan,
    constructed: &mut usize,
    maximum_constructed: usize,
) -> Result<Context, Error> {
    let first = plan.edits.first().ok_or_else(|| bad("empty edit roster"))?;
    let last = plan.edits.last().ok_or_else(|| bad("empty edit roster"))?;
    let source_end = mapping
        .source_start
        .checked_add(source.sequence.len() as u64)
        .ok_or(Error::TooLarge)?;
    let start = first
        .reference_start
        .saturating_sub(request.flank_bases as u64)
        .max(mapping.source_start);
    let end = last
        .reference_end
        .checked_add(request.flank_bases as u64)
        .ok_or(Error::TooLarge)?
        .min(source_end);
    let span = usize::try_from(end.checked_sub(start).ok_or(Error::TooLarge)?)
        .map_err(|_| Error::TooLarge)?;
    if span > request.limits.max_context_bases {
        return Err(Error::TooLarge);
    }
    let (length, segments, replaced_reference) = shape(start, end, &plan.edits)?;
    if length == 0 || length > request.limits.max_context_bases {
        return Err(Error::TooLarge);
    }
    *constructed = constructed
        .checked_add(length)
        .filter(|n| *n <= maximum_constructed)
        .ok_or(Error::TooLarge)?;
    let mut sequence = String::with_capacity(length);
    for segment in &segments {
        match segment.origin {
            Origin::Reference { start } => {
                let a = usize::try_from(
                    start
                        .checked_sub(mapping.source_start)
                        .ok_or(Error::TooLarge)?,
                )
                .map_err(|_| Error::TooLarge)?;
                let b = a
                    .checked_add(segment.end - segment.start)
                    .ok_or(Error::TooLarge)?;
                sequence.push_str(
                    source
                        .sequence
                        .as_str()
                        .get(a..b)
                        .ok_or_else(|| bad("context lies outside supplied source"))?,
                );
            }
            Origin::Replacement {
                record_index,
                allele_index,
                ..
            } => {
                let edit = plan
                    .edits
                    .iter()
                    .find(|e| e.record_index == record_index && e.allele_index == allele_index)
                    .ok_or_else(|| bad("missing literal replacement"))?;
                sequence.push_str(&edit.alternative);
            }
        }
    }
    if sequence.len() != length {
        return Err(bad("constructed context length changed"));
    }
    Ok(Context {
        id: format!(
            "context-{index}-{}",
            plan.haplotype
                .map_or_else(|| "allele".into(), |h| h.to_string())
        ),
        request_index: index,
        mapping_id: mapping.id.clone(),
        haplotype_index: plan.haplotype,
        phase: plan.phase,
        calls: plan.calls,
        state: ContextState::Assessed,
        reference_start: Some(start),
        reference_end: Some(end),
        sequence,
        edits: plan.edits,
        segments,
        replaced_reference,
        guides: None,
    })
}

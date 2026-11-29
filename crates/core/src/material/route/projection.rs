//! Reachability and bounded presentation of the admitted compact native index.
use super::*;
use std::collections::{BTreeMap, VecDeque};
fn display(value: &str, remaining: usize) -> DisplayText {
    let mut end = value.len().min(256).min(remaining);
    while !value.is_char_boundary(end) {
        end -= 1;
    }
    DisplayText {
        value: value[..end].into(),
        complete: end == value.len(),
    }
}
fn node(value: &index::IndexedNode, id: usize, remaining: usize) -> (Node, usize, bool) {
    let title = display(&value.title, remaining);
    let mut used = title.value.len();
    let mut clipped = !title.complete;
    let operation = value.operation.as_ref().map(|text| {
        let value = display(text, remaining - used);
        used += value.value.len();
        clipped |= !value.complete;
        value
    });
    (
        Node {
            id,
            identity: value.identity.clone(),
            title,
            operation,
            recorded: value.recorded.clone(),
        },
        used,
        clipped,
    )
}
fn limit(report: &mut Report, kind: LimitKind) {
    if !report.limits_hit.contains(&kind) {
        report.limits_hit.push(kind);
    }
    report.complete = false;
}
fn boundary(
    report: &mut Report,
    used: &mut usize,
    child: usize,
    kind: LimitKind,
) -> Result<(), Error> {
    limit(report, kind);
    if let Some(boundary) = report
        .boundaries
        .iter_mut()
        .find(|b| b.child == child && b.reason == kind)
    {
        boundary.omitted_direct_occurrences = boundary
            .omitted_direct_occurrences
            .checked_add(1)
            .ok_or(Error::TooLarge)?;
        return Ok(());
    }
    let next = Boundary {
        child,
        reason: kind,
        omitted_direct_occurrences: 1,
    };
    let bytes = serialized_size(&next, MAX_REPORT_BYTES)? + 24;
    if report.boundaries.len() == 8192
        || used
            .checked_add(bytes)
            .is_none_or(|n| n > report.request.limits.max_report_bytes)
    {
        limit(report, LimitKind::ReportBytes);
        return Ok(());
    }
    *used += bytes;
    report.boundaries.push(next);
    Ok(())
}
pub(super) fn project(
    index: index::Index<'_>,
    request: &Request,
    context: String,
    workspace: String,
) -> Result<Report, Error> {
    let root = Identity::SelectedMaterial {
        selection: request.root.clone(),
    }
    .key()?;
    let initial = index
        .nodes
        .get(&root)
        .ok_or_else(|| bad("selected native route root unavailable"))?;
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision: context,
        workspace_fingerprint: workspace,
        request: request.clone(),
        root_node: 0,
        nodes: vec![],
        edges: vec![],
        boundaries: vec![],
        complete: true,
        fresh_assessment_performed: false,
        limits_hit: vec![],
        statement: STATEMENT.into(),
        report_revision: "0".repeat(64),
    };
    // Reserve the actual fixed envelope plus five possible limit enum labels.
    // Each retained body item is charged before construction is committed.
    let mut used = serialized_size(&report, request.limits.max_report_bytes)?
        .checked_add(128)
        .ok_or(Error::TooLarge)?;
    let (first, mut text, clipped) = node(initial, 0, request.limits.max_display_bytes);
    used = used
        .checked_add(serialized_size(&first, MAX_REPORT_BYTES)? + 8)
        .filter(|n| *n <= request.limits.max_report_bytes)
        .ok_or(Error::TooLarge)?;
    report.nodes.push(first);
    if clipped {
        limit(&mut report, LimitKind::DisplayText);
    }
    let mut ids = BTreeMap::from([(root.clone(), 0usize)]);
    let mut queue = VecDeque::from([(root, 0usize)]);
    while let Some((key, depth)) = queue.pop_front() {
        let child = ids[&key];
        for edge in index.edges.get(&key).into_iter().flatten() {
            if depth >= request.limits.max_depth {
                boundary(&mut report, &mut used, child, LimitKind::Depth)?;
                continue;
            }
            if report.edges.len() == request.limits.max_edges {
                boundary(&mut report, &mut used, child, LimitKind::Edges)?;
                continue;
            }
            let existing = ids.get(&edge.parent).copied();
            if existing.is_none() && report.nodes.len() == request.limits.max_nodes {
                boundary(&mut report, &mut used, child, LimitKind::Nodes)?;
                continue;
            }
            let parent = existing.unwrap_or(report.nodes.len());
            let projected = Edge {
                occurrence: report.edges.len(),
                child,
                parent,
                relation: edge.relation.clone(),
            };
            let mut added = serialized_size(&projected, MAX_REPORT_BYTES)? + 8;
            let pending = if existing.is_none() {
                let indexed = index
                    .nodes
                    .get(&edge.parent)
                    .ok_or_else(|| bad("native route dependency descriptor missing"))?;
                let next = node(indexed, parent, request.limits.max_display_bytes - text);
                added = added
                    .checked_add(serialized_size(&next.0, MAX_REPORT_BYTES)? + 8)
                    .ok_or(Error::TooLarge)?;
                Some(next)
            } else {
                None
            };
            if used
                .checked_add(added)
                .is_none_or(|n| n > request.limits.max_report_bytes)
            {
                boundary(&mut report, &mut used, child, LimitKind::ReportBytes)?;
                continue;
            }
            used += added;
            if let Some((node, copied, clipped)) = pending {
                text += copied;
                report.nodes.push(node);
                ids.insert(edge.parent.clone(), parent);
                queue.push_back((edge.parent.clone(), depth + 1));
                if clipped {
                    limit(&mut report, LimitKind::DisplayText);
                }
            }
            report.edges.push(projected);
        }
    }
    report.report_revision = report.contents_revision()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}

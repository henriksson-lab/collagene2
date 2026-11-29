//! Actual receipt proof for quarantined candidate declaration rebindings.
//! A successful native format assessment alone is not this proof. Equal state
//! or equal DNA alone never permits an old locator to name a different source.
use super::{ReboundBinding, Request, search::Work};
use crate::{
    cloning::assembly::standards::declaration::{PartAxis, PartInterval},
    planning::plan::{DesignPlan, Operation, Source},
    verification::{
        ancestry::{LookupEvidence, LookupSession, LookupStop, ReconstructionTrace, SourceHandle},
        engine::Evaluation,
    },
};
use collagene_model::{Error, Topology};

fn bad(reason: &str) -> Error {
    Error::Unsupported(format!("DeclarationRebindRequired: {reason}"))
}
fn trace(evaluation: &Evaluation) -> Result<&ReconstructionTrace, Error> {
    evaluation
        .trace
        .as_ref()
        .and_then(|value| value.as_ref().ok())
        .ok_or_else(|| bad("same-invocation native body receipts were not retained"))
}
fn length(evaluation: &Evaluation, source: &Source, axis: PartAxis) -> Result<usize, Error> {
    let Source::Step(step) = source else {
        return Err(bad("prepared input is not a native producer"));
    };
    let material = evaluation
        .tracked
        .get(*step)
        .and_then(Option::as_ref)
        .ok_or_else(|| bad("actual prepared material is unavailable"))?;
    Ok(match axis {
        PartAxis::PreparedTop => material.duplex.top.len(),
        PartAxis::PreparedBottom => material.duplex.bottom.len(),
        _ => {
            return Err(bad(
                "original-reference views have no prepared locator proof",
            ));
        }
    })
}
fn reference_position(
    evaluation: &Evaluation,
    step: usize,
    axis: PartAxis,
    position: usize,
) -> Result<usize, Error> {
    let material = evaluation
        .tracked
        .get(step)
        .and_then(Option::as_ref)
        .ok_or_else(|| bad("actual prepared strand is absent"))?;
    let duplex = &material.duplex;
    if axis == PartAxis::PreparedTop {
        return (position < duplex.top.len())
            .then_some(position)
            .ok_or_else(|| bad("Top interval is outside the native axis"));
    }
    let offset = duplex
        .bottom
        .len()
        .checked_sub(position.checked_add(1).ok_or(Error::TooLarge)?)
        .ok_or_else(|| bad("Bottom interval is outside the native axis"))?;
    let reference = duplex
        .bottom_start
        .checked_add(i64::try_from(offset).map_err(|_| Error::TooLarge)?)
        .ok_or(Error::TooLarge)?;
    if duplex.topology == Topology::Circular {
        if duplex.top.is_empty() {
            return Err(bad("empty circular axis"));
        }
        Ok(reference.rem_euclid(duplex.top.len() as i64) as usize)
    } else {
        usize::try_from(reference)
            .ok()
            .filter(|value| *value < duplex.top.len())
            .ok_or_else(|| bad("unpaired Bottom body has no proven Top reference correspondence"))
    }
}
fn anchors(
    trace: &ReconstructionTrace,
    plan: &DesignPlan,
) -> Vec<crate::verification::ancestry::SnapshotToken> {
    trace
        .sources()
        .filter(|(_, identity)| identity.scope.is_empty())
        .filter_map(|(token, identity)| match &identity.source {
            SourceHandle::Plan(Source::Input(_)) => Some(token),
            SourceHandle::Plan(Source::Step(step))
                if matches!(
                    plan.steps.get(*step),
                    Some(
                        Operation::ReconstructRunProduct { .. }
                            | Operation::ReconstructMaterial { .. }
                    )
                ) =>
            {
                Some(token)
            }
            _ => None,
        })
        .collect()
}
fn matching_origins(before: &LookupEvidence<'_>, after: &LookupEvidence<'_>) -> bool {
    if !before.complete
        || !after.complete
        || before.origins.is_empty()
        || before.origins.len() != after.origins.len()
        || !before.introductions.is_empty()
        || !after.introductions.is_empty()
        || before
            .origins
            .iter()
            .chain(&after.origins)
            .any(|origin| !origin.source.scope.is_empty() || !origin.changes.is_empty())
    {
        return false;
    }
    // No equality on opaque tokens across invocations. Stable anchors are exact
    // bound original events or exact unchanged saved reconstruction operations.
    let mut used = vec![false; after.origins.len()];
    before.origins.iter().all(|old| {
        let found = after.origins.iter().enumerate().find(|(index, new)| {
            !used[*index]
                && old.source.source == new.source.source
                && old.position == new.position
                && old.reverse == new.reverse
                && match &old.source.source {
                    SourceHandle::Plan(Source::Input(_)) => {
                        old.source.revision == new.source.revision
                    }
                    SourceHandle::Plan(Source::Step(_)) => true,
                    _ => false,
                }
        });
        if let Some((index, _)) = found {
            used[index] = true;
            true
        } else {
            false
        }
    })
}
fn lookup<'a>(
    session: &mut LookupSession<'a>,
    step: usize,
    position: usize,
    targets: &crate::verification::ancestry::LookupTargets,
    work: &mut Work,
) -> Result<LookupEvidence<'a>, Error> {
    session.restrict_remaining(work.geometry_remaining());
    let before = session.remaining();
    let evidence = session.at(step, position, Some(LookupStop::Targets(targets)))?;
    if !work.geometry(before - session.remaining()) {
        return Err(Error::TooLarge);
    }
    Ok(evidence)
}
/// The candidate is quarantined: its original declaration is only accepted if
/// every invalidated view's authored intervals retain actual source calls. It
/// must subsequently retain fresh phase outcomes; no old witness is imported.
pub(crate) fn prove(
    request: &Request,
    edited_safeguarded: &DesignPlan,
    baseline: &Evaluation,
    candidate: &Evaluation,
    work: &mut Work,
) -> Result<Vec<ReboundBinding>, Error> {
    let Some(declaration) = &request.plan.standard else {
        return Ok(Vec::new());
    };
    let cleared = edited_safeguarded
        .standard
        .as_ref()
        .ok_or_else(|| bad("canonical edit lost the declaration body"))?;
    let old_trace = trace(baseline)?;
    let new_trace = trace(candidate)?;
    let old_anchors = anchors(old_trace, &request.plan);
    let new_anchors = anchors(new_trace, &request.plan);
    let mut old_session = old_trace.lookup_session();
    let mut new_session = new_trace.lookup_session();
    let mut result = Vec::new();
    for review in &declaration.reviews {
        let current = cleared
            .reviews
            .iter()
            .find(|row| row.id == review.id)
            .ok_or_else(|| bad("review identity changed"))?;
        for view in &review.views {
            let safeguarded = current
                .views
                .iter()
                .find(|row| row.id == view.id)
                .ok_or_else(|| bad("view identity changed"))?;
            if safeguarded.prepared_source == view.prepared_source {
                continue;
            }
            let source = view
                .prepared_source
                .as_ref()
                .ok_or_else(|| bad("unresolved original view cannot be rebound"))?;
            let Source::Step(step) = source else {
                return Err(bad("a changed original input cannot be rebound"));
            };
            let old_length = length(baseline, source, view.axis)?;
            if length(candidate, source, view.axis)? != old_length {
                return Err(bad("authored axis extent changed"));
            }
            let old_material = baseline.tracked[*step]
                .as_ref()
                .ok_or_else(|| bad("old strand state missing"))?;
            let new_material = candidate.tracked[*step]
                .as_ref()
                .ok_or_else(|| bad("new strand state missing"))?;
            let old_reference = baseline
                .report
                .product(*step)
                .ok_or_else(|| bad("old prepared reference missing"))?;
            let new_reference = candidate
                .report
                .product(*step)
                .ok_or_else(|| bad("new prepared reference missing"))?;
            // Relation guard for BOTH stored axes, never a source-selection rule.
            if old_material.duplex.top != old_reference.sequence
                || new_material.duplex.top != new_reference.sequence
                || old_material.duplex.topology != old_reference.topology
                || new_material.duplex.topology != new_reference.topology
            {
                return Err(bad(
                    "native stored Top/reference correspondence is unavailable",
                ));
            }
            if old_material.duplex.top.len() != new_material.duplex.top.len()
                || old_material.duplex.bottom.len() != new_material.duplex.bottom.len()
                || old_material.duplex.bottom_start != new_material.duplex.bottom_start
                || old_material.duplex.topology != new_material.duplex.topology
                || old_material.duplex.nicks != new_material.duplex.nicks
                || old_material.duplex.left != new_material.duplex.left
                || old_material.duplex.right != new_material.duplex.right
            {
                return Err(bad("actual declared strand geometry or termini changed"));
            }
            let mut intervals: Vec<_> = review
                .items
                .iter()
                .filter(|item| item.view_id == view.id)
                .map(|item| item.interval)
                .chain(
                    review
                        .contexts
                        .iter()
                        .filter(|context| context.view_id == view.id)
                        .map(|context| context.interval),
                )
                .collect();
            // Retained locators and otherwise unconsumed source views assert an
            // entire native source identity, not an arbitrary shorter subregion.
            if intervals.is_empty() || review.prior_bindings.iter().any(|prior| matches!(&prior.producer, crate::cloning::assembly::standards::declaration::ProducerBinding::Retained { view_id, .. } if view_id == &view.id)) { intervals.push(PartInterval::Full); }
            if !work.geometry(
                old_trace
                    .snapshot_count()
                    .checked_add(new_trace.snapshot_count())
                    .ok_or(Error::TooLarge)?,
            ) {
                return Err(Error::TooLarge);
            }
            let old_token = old_trace
                .step(*step)
                .ok_or_else(|| bad("old actual producer receipt missing"))?
                .final_snapshot();
            let new_token = new_trace
                .step(*step)
                .ok_or_else(|| bad("new actual producer receipt missing"))?
                .final_snapshot();
            let old_prior: Vec<_> = old_anchors
                .iter()
                .copied()
                .filter(|token| {
                    old_trace
                        .snapshot_step(*token)
                        .is_none_or(|index| index < *step)
                })
                .collect();
            let new_prior: Vec<_> = new_anchors
                .iter()
                .copied()
                .filter(|token| {
                    new_trace
                        .snapshot_step(*token)
                        .is_none_or(|index| index < *step)
                })
                .collect();
            let old_targets = old_trace.lookup_targets(old_token, &old_prior)?;
            let new_targets = new_trace.lookup_targets(new_token, &new_prior)?;
            let mut checked = 0usize;
            for interval in intervals {
                let (start, count) = match interval {
                    PartInterval::Full => (0, old_length),
                    PartInterval::Range { start, length } => (start, length),
                };
                if old_length == 0
                    || count == 0
                    || count > old_length
                    || start >= old_length
                    || (old_material.duplex.topology == Topology::Linear
                        && start.checked_add(count).is_none_or(|end| end > old_length))
                {
                    return Err(bad("authored interval is outside its actual axis"));
                }
                for offset in 0..count {
                    if !work.geometry(1) {
                        return Err(Error::TooLarge);
                    }
                    let position = (start + offset) % old_length;
                    let old_position = reference_position(baseline, *step, view.axis, position)?;
                    let new_position = reference_position(candidate, *step, view.axis, position)?;
                    let old = lookup(&mut old_session, *step, old_position, &old_targets, work)?;
                    let new = lookup(&mut new_session, *step, new_position, &new_targets, work)?;
                    if !matching_origins(&old, &new) {
                        return Err(bad(
                            "changed introduced, edited, foreign or unresolved body calls",
                        ));
                    }
                    checked += 1;
                }
            }
            result.push(ReboundBinding {
                review_id: review.id.clone(),
                view_id: view.id.clone(),
                source: source.clone(),
                source_positions_checked: checked,
            });
        }
    }
    Ok(result)
}

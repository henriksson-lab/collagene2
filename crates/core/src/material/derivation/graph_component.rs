//! Exact saved graph components enter the ONE target-free derivation lifecycle.
//! The graph capsule owns its arbitrary role roster; no Template is invented.
use super::*;
use crate::cloning::topo::{self, graph_history};
use topo::physical::projection;

pub(super) fn preflight(
    request: &Request,
    origin: &graph_history::Capsule,
    selection: &projection::Selection,
    options: &projection::Options,
) -> Result<(), Error> {
    if !request.sources.is_empty() || request.save_primers {
        return Err(bad(
            "graph components own their source roster and create no new primer order",
        ));
    }
    // The graph payload will be base64 inside a derived record. Admit that
    // unavoidable expansion BEFORE any serializer or record/request clone.
    let expanded = origin
        .record_bytes
        .len()
        .checked_add(2)
        .and_then(|n| n.checked_div(3))
        .and_then(|n| n.checked_mul(4))
        .ok_or(Error::TooLarge)?;
    if expanded > MAX_RECORD_BYTES - HEADER - 8192 {
        return Err(Error::TooLarge);
    }
    selection_preflight(selection, options)?;
    origin.validate_shallow()?;
    crate::encoding::bounded_json::preflight(request, MAX_RECORD_BYTES - HEADER - 8192)?;
    Ok(())
}

/// Actual external graph operands supply document parents. Nested graph bindings
/// retain their own exact role occurrences; only parent event edges are deduped.
pub(super) fn input_events(origin: &graph_history::Capsule) -> Result<Vec<EventBinding>, Error> {
    crate::material::capsule::native_origins_preflight([
        crate::material::capsule::NativeOriginRef::TopoGraph(origin),
    ])?;
    let mut pending = vec![(0usize, origin.validate_shallow()?)];
    let mut events = BTreeMap::new();
    let mut nodes = 0usize;
    while let Some((depth, record)) = pending.pop() {
        nodes += 1;
        if depth >= crate::material::capsule::MAX_NESTING || nodes > 128 {
            return Err(Error::TooLarge);
        }
        for binding in &record.request.bindings {
            run_material::event_shape(&binding.event)?;
            if events
                .values()
                .any(|event: &EventBinding| event == &binding.event)
            {
                continue;
            }
            if events.len() >= 128 {
                return Err(Error::TooLarge);
            }
            events.insert(
                (
                    binding.event.document_id.clone(),
                    binding.event.event_id.clone(),
                    binding.event.revision.clone(),
                ),
                binding.event.clone(),
            );
        }
        // Follow ONLY directly declared saved-graph materials. A Saved Run or
        // Derived operand contributes its own exact bound event above; traversing
        // its entire producer plan here could add unrelated graph branches as
        // false direct parents. The common mixed owner still validates/replays
        // that complete closed producer under the existing global ledger.
        for material in record.request.request.recipe.materials {
            if let topo::MaterialRecipe::SavedGraph { origin, .. } = material {
                pending.push((depth + 1, origin.validate_shallow()?));
            }
        }
    }
    let events = events.into_values().collect::<Vec<_>>();
    if events.is_empty() {
        return Err(bad(
            "a reusable graph must retain actual external source events",
        ));
    }
    Ok(events)
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn fresh(
    request: &Request,
    origin: &graph_history::Capsule,
    selection: &projection::Selection,
    options: &projection::Options,
    revision: &str,
    capture: &mut Option<ancestry::Capture>,
    replay: &mut verification::replay_budget::ReplayBudget<'_>,
) -> Result<FreshMaterial, Error> {
    preflight(request, origin, selection, options)?;
    let budget = capture.as_ref().map(ancestry::Capture::budget);
    let native = replay.with_shared_job(|replay| {
        graph_history::replay_component(origin, selection, options, budget, replay)
    })?;
    let mut report = native.report;
    let (Some(mut reference), Some(tracked)) = (report.product.take(), report.tracked.take())
    else {
        return Err(bad(&format!(
            "selected graph cannot supply an ordinary paired duplex: {}",
            report.bridge_notes.join("; ")
        )));
    };
    if let Some(capture) = capture {
        capture.graph(native.projections);
    }
    let reaction_conditions = native.reaction_conditions;
    let incomplete = native.incomplete
        || reaction_conditions
            .iter()
            .any(|report| !report.satisfies_request());
    let mut findings = report.bridge_notes;
    findings.push("The selected component was freshly reconstructed from its exact saved graph and source Call. Its ordinary-duplex geometry is represented without processing; selecting it establishes neither isolation nor reaction success.".into());
    findings.push("Inherited reaction-condition records describe the exact source graph's retained inputs, not compatibility of every source with this selected product. Internal modification calls remain the conservative Unknown values represented by the native graph bridge.".into());
    reference.name = request.name.clone();
    reference
        .metadata
        .insert(CONTEXT_KEY.into(), revision.into());
    reference.metadata.insert("source:material_derivation:scope".into(), "Exact saved graph component. Retain and replay the native graph derivation; the detached reference is not physical authority. No target or isolation was assessed.".into());
    reference.validate()?;
    tracked.validate()?;
    let total = findings.len();
    let (findings, findings_total, findings_truncated) = limitations(findings, total, false);
    Ok(FreshMaterial {
        reference,
        tracked,
        incomplete,
        findings,
        findings_total,
        findings_truncated,
        reaction_conditions,
    })
}

pub(super) fn selection_preflight(
    selection: &projection::Selection,
    options: &projection::Options,
) -> Result<(), Error> {
    if !hex(&selection.source_batch_revision)
        || selection.component >= 64
        || selection.reference_seed.strand >= 32
        || selection.reference_seed.index >= 100_000
    {
        return Err(bad(
            "declare a bounded exact graph component and source Call",
        ));
    }
    options.limits.validate().map_err(topo::projection_error)?;
    Ok(())
}

pub(super) fn context(
    fingerprint: &str,
    graph: &graph_history::Selection,
    selection: &projection::Selection,
    options: &projection::Options,
    name: &str,
    science: &str,
) -> Result<String, Error> {
    if !hex(&graph.record_hash) || !hex(&graph.state_revision) {
        return Err(bad("declare an exact saved graph record/state pin"));
    }
    selection_preflight(selection, options)?;
    super::name(name)?;
    crate::encoding::bounded_json::hash(&(
        ENGINE_VERSION,
        "saved-topo-component",
        science,
        fingerprint,
        graph,
        selection,
        options,
        name,
    ))
}

#[cfg(test)]
#[path = "graph_component/native_tests.rs"]
mod native_tests;

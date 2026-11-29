//! Admission of the exact active enzyme roster and explicit removal hypotheses.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

pub(crate) struct Prepared {
    pub carried: Vec<String>,
    pub added: Vec<String>,
    pub actions: Vec<ActionEvidence>,
}
fn formulation<'a>(stage: &'a Stage, enzyme: &str) -> Option<&'a str> {
    stage
        .conditions
        .as_ref()?
        .formulations
        .iter()
        .find(|f| f.enzyme_id == enzyme)?
        .formulation_id
        .as_deref()
}
pub(crate) fn prepare(
    catalogue: &catalog::catalog::Catalog,
    request: &Request,
) -> Result<Vec<Prepared>, Error> {
    // Request/source admission is owned by the caller. No recursive validate_for.
    let mut active = BTreeMap::<String, (catalog::SelectedEnzyme, Option<String>)>::new();
    let mut buffer: Option<String> = None;
    let mut output = Vec::new();
    for (stage_index, stage) in request.stages.iter().enumerate() {
        let selected = stage
            .selection
            .enzymes
            .iter()
            .map(|e| (e.id.as_str(), e))
            .collect::<BTreeMap<_, _>>();
        let mut carried = Vec::new();
        for (id, (previous, product)) in &active {
            let current = selected.get(id.as_str()).ok_or_else(||bad("a prior active enzyme was omitted; include it or declare supported heat/cleanup before this stage"))?;
            if **current != *previous || product.as_deref() != formulation(stage, id) {
                return Err(bad(
                    "a carried enzyme identity/formulation changed; explicitly remove it before adding a different product",
                ));
            }
            carried.push(id.clone());
        }
        if stage_index > 0 {
            if let Some(conditions) = &stage.conditions {
                if buffer.as_deref() != Some(conditions.buffer.as_str()) {
                    return Err(bad(
                        "the stage changes or newly asserts buffer without a prior cleanup/rebuffer declaration",
                    ));
                }
            }
        }
        if let Some(conditions) = &stage.conditions {
            buffer = Some(conditions.buffer.clone());
        }
        let added = stage
            .selection
            .enzymes
            .iter()
            .filter(|e| !active.contains_key(&e.id))
            .map(|e| e.id.clone())
            .collect();
        for enzyme in &stage.selection.enzymes {
            active.insert(
                enzyme.id.clone(),
                (
                    enzyme.clone(),
                    formulation(stage, &enzyme.id).map(str::to_owned),
                ),
            );
        }
        let mut actions = Vec::new();
        let mut heated = BTreeSet::new();
        let mut cleaned = false;
        for action in &stage.after {
            match action {
                Action::HeatInactivate {
                    enzyme_id,
                    instruction_index,
                    temperature_milli_c,
                    minutes,
                } => {
                    if !heated.insert(enzyme_id.as_str()) || !active.contains_key(enzyme_id) {
                        return Err(bad(
                            "heat instruction names an absent/already removed enzyme",
                        ));
                    }
                    let product_id = formulation(stage, enzyme_id).ok_or_else(|| {
                        bad("heat inactivation requires the exact chosen product formulation")
                    })?;
                    let product = catalogue
                        .edition()
                        .formulations
                        .iter()
                        .find(|f| f.id == product_id)
                        .ok_or_else(|| bad("heat product absent from pinned catalogue"))?;
                    let instruction = product.setup.as_ref().and_then(|s|s.heat_inactivation.get(*instruction_index)).ok_or_else(||bad("this product has no selected heat instruction; use supported cleanup instead"))?;
                    if instruction.temperature_milli_c != *temperature_milli_c
                        || instruction.minutes != *minutes
                    {
                        return Err(bad(
                            "heat temperature/time differs from the exact selected-product instruction",
                        ));
                    }
                    bytes(
                        &(action, instruction, product_id),
                        request.limits.max_report_bytes,
                    )?;
                    actions.push(ActionEvidence {
                        action: action.clone(),
                        formulation_id: Some(product_id.into()),
                        heat_instruction: Some(instruction.clone()),
                        cleanup_guidance: None,
                    });
                    active.remove(enzyme_id);
                }
                Action::CleanupAndRebuffer {
                    guidance_index,
                    buffer: destination,
                    ..
                } => {
                    if cleaned {
                        return Err(bad("duplicate cleanup/rebuffer action"));
                    }
                    cleaned = true;
                    let guidance = catalogue
                        .edition()
                        .sequential_guidance
                        .get(*guidance_index)
                        .ok_or_else(|| {
                            bad("cleanup guidance index absent from the pinned catalogue")
                        })?;
                    if guidance.action
                        != catalog::catalog::setup::SequentialAction::CleanupAndRebuffer
                    {
                        return Err(bad("unsupported cleanup instruction"));
                    }
                    bytes(&(action, guidance), request.limits.max_report_bytes)?;
                    actions.push(ActionEvidence {
                        action: action.clone(),
                        formulation_id: None,
                        heat_instruction: None,
                        cleanup_guidance: Some(guidance.clone()),
                    });
                    active.clear();
                    buffer = Some(destination.clone());
                }
            }
        }
        output.push(Prepared {
            carried,
            added,
            actions,
        });
    }
    Ok(output)
}

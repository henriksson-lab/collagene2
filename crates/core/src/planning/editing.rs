//! Atomic edits of a typed plan's dependency graph. Original step identities are
//! remapped explicitly; molecule content, targets and science are never evaluated.
use crate::planning::plan::{DesignPlan, Operation, Source};
use collagene_model::Error;
use std::collections::{BTreeMap, BTreeSet};
pub const MAX_INPUTS: usize = 1000;
pub const MAX_STEPS: usize = 1000;
pub const MAX_SOURCES_PER_STEP: usize = 1000;
fn bad(s: &str) -> Error {
    Error::Format(format!("Plan editing: {s}"))
}
fn identifiers(ids: &[String]) -> Result<BTreeSet<&str>, Error> {
    if ids.len() > MAX_INPUTS {
        return Err(Error::TooLarge);
    }
    let mut found = BTreeSet::new();
    for id in ids {
        if id.trim().is_empty() || id.len() > 128 || !found.insert(id.as_str()) {
            return Err(bad("input IDs must be nonempty, bounded and unique"));
        }
    }
    Ok(found)
}
// Bound the variable-size reference vectors before the shared visitor allocates
// its borrowed references. Other operation settings remain editable declarations.
pub(crate) fn reference_count(op: &Operation) -> usize {
    match op {
        Operation::Topo { sources, .. }
        | Operation::CheckedTopo { sources, .. }
        | Operation::TopoActions { sources, .. }
        | Operation::PhysicalRecombine { sources, .. }
        | Operation::MultiSiteRecombineReference { sources, .. } => sources.len(),
        Operation::Overlap { fragments, .. }
        | Operation::GoldenGate {
            templates: fragments,
            ..
        }
        | Operation::SelectedGoldenGate {
            templates: fragments,
            ..
        } => fragments.len(),
        Operation::Ligate { fragments, .. }
        | Operation::ProfiledOverlap { fragments, .. }
        | Operation::HomologyAssembly { fragments, .. }
        | Operation::HomologyAnnealing { fragments, .. } => fragments.len(),
        Operation::RecombineReference { .. }
        | Operation::AnnealOligos { .. }
        | Operation::OverlapExtension { .. } => 2,
        Operation::ResectThreePrime { .. }
        | Operation::ReconstructRunProduct { .. }
        | Operation::ReconstructMaterial { .. }
        | Operation::Pcr { .. }
        | Operation::PcrWithMismatches { .. }
        | Operation::Digest { .. }
        | Operation::CatalogDigest { .. }
        | Operation::CheckedDigest { .. }
        | Operation::StagedDigest { .. }
        | Operation::DeclareSourceModifications { .. }
        | Operation::DeclareSourceTermini { .. }
        | Operation::TreatEnds { .. }
        | Operation::RepairEnds { .. }
        | Operation::Tail3Prime { .. } => 1,
    }
}
fn references<'a>(op: &'a Operation) -> Result<Vec<&'a Source>, Error> {
    if reference_count(op) > MAX_SOURCES_PER_STEP {
        return Err(Error::TooLarge);
    }
    Ok(op.sources())
}
fn validate_operation(
    ids: &BTreeSet<&str>,
    operation: &Operation,
    index: usize,
) -> Result<(), Error> {
    operation.validate_backbone()?;
    if let Operation::Pcr {
        binding: Some(binding),
        ..
    } = operation
    {
        binding.validate()?;
    }
    for source in references(operation)? {
        match source {
            Source::Input(id) => {
                if id.trim().is_empty() || id.len() > 128 || !ids.contains(id.as_str()) {
                    return Err(bad("step references an unavailable original input ID"));
                }
            }
            Source::Step(prior) => {
                if *prior >= index {
                    return Err(bad(
                        "step dependencies must refer strictly to earlier steps",
                    ));
                }
            }
        }
    }
    Ok(())
}
/// Graph validation only. Empty editable plans are valid here; the scientific
/// verifier separately requires a complete, meaningful cloning plan.
pub fn validate_steps(input_ids: &[String], steps: &[Operation]) -> Result<(), Error> {
    if steps.len() > MAX_STEPS {
        return Err(Error::TooLarge);
    }
    let ids = identifiers(input_ids)?;
    for (index, operation) in steps.iter().enumerate() {
        validate_operation(&ids, operation, index)?;
    }
    Ok(())
}
/// `to` is the moved step's final zero-based index. Dependencies retain their
/// original producing-step identity; moving a consumer before its producer fails.
fn moved_steps(
    input_ids: &[String],
    steps: &[Operation],
    from: usize,
    to: usize,
) -> Result<EditedGraph, Error> {
    validate_steps(input_ids, steps)?;
    if from >= steps.len() || to >= steps.len() {
        return Err(bad("move index is outside the step list"));
    }
    let mut order = (0..steps.len()).collect::<Vec<_>>();
    let old = order.remove(from);
    order.insert(to, old);
    let mut mapping = vec![0; steps.len()];
    for (new, old) in order.iter().copied().enumerate() {
        mapping[old] = new;
    }
    // Refuse before cloning any operation when the proposed order breaks a DAG edge.
    for (new, old) in order.iter().copied().enumerate() {
        for source in references(&steps[old])? {
            if let Source::Step(prior) = source {
                if mapping[*prior] >= new {
                    return Err(bad("proposed order places a step before its dependency"));
                }
            }
        }
    }
    let mut result = Vec::with_capacity(steps.len());
    for old in order {
        let mut operation = steps[old].clone();
        for source in &mut operation.sources_mut() {
            if let Source::Step(prior) = source {
                *prior = mapping[*prior];
            }
        }
        result.push(operation);
    }
    Ok(EditedGraph {
        steps: result,
        mapping: mapping.into_iter().map(Some).collect(),
    })
}
/// Refuses removal of a referenced producer. Remaining dependency identities are
/// retained with shifted indexes; dependent subgraphs are never silently deleted.
fn removed_steps(
    input_ids: &[String],
    steps: &[Operation],
    index: usize,
) -> Result<EditedGraph, Error> {
    validate_steps(input_ids, steps)?;
    if index >= steps.len() {
        return Err(bad("remove index is outside the step list"));
    }
    for operation in steps {
        if references(operation)?
            .into_iter()
            .any(|s| matches!(s,Source::Step(i) if *i==index))
        {
            return Err(bad("step is still referenced by a later operation"));
        }
    }
    let mut result = Vec::with_capacity(steps.len() - 1);
    for (old, operation) in steps.iter().enumerate() {
        if old == index {
            continue;
        }
        let mut operation = operation.clone();
        for source in &mut operation.sources_mut() {
            if let Source::Step(prior) = source {
                if *prior > index {
                    *prior -= 1;
                }
            }
        }
        result.push(operation);
    }
    Ok(EditedGraph {
        steps: result,
        mapping: (0..steps.len())
            .map(|old| (old != index).then(|| if old > index { old - 1 } else { old }))
            .collect(),
    })
}
/// Existing steps use their old indexes. A new operation's Step references also
/// use PRE-insertion indexes and must already precede the insertion position.
fn inserted_steps(
    input_ids: &[String],
    steps: &[Operation],
    index: usize,
    operation: Operation,
) -> Result<EditedGraph, Error> {
    validate_steps(input_ids, steps)?;
    if index > steps.len() || steps.len() >= MAX_STEPS {
        return Err(bad("insert position or step capacity is invalid"));
    }
    validate_operation(&identifiers(input_ids)?, &operation, index)?;
    let mut result = Vec::with_capacity(steps.len() + 1);
    let mut new = Some(operation);
    for position in 0..=steps.len() {
        if position == index {
            result.push(new.take().expect("one validated insertion position"));
        }
        if let Some(old) = steps.get(position) {
            let mut old = old.clone();
            for source in &mut old.sources_mut() {
                if let Source::Step(prior) = source {
                    if *prior >= index {
                        *prior += 1;
                    }
                }
            }
            result.push(old);
        }
    }
    Ok(EditedGraph {
        steps: result,
        mapping: (0..steps.len())
            .map(|old| Some(if old >= index { old + 1 } else { old }))
            .collect(),
    })
}
/// Replacement retains this step's identity for later consumers. It does not
/// claim that changed preparation settings still produce a suitable molecule.
fn replaced_steps(
    input_ids: &[String],
    steps: &[Operation],
    mut replacements: BTreeMap<usize, Operation>,
) -> Result<EditedGraph, Error> {
    if steps.len() > MAX_STEPS || replacements.keys().any(|index| *index >= steps.len()) {
        return Err(bad("replace index or step capacity is invalid"));
    }
    let ids = identifiers(input_ids)?;
    for (index, existing) in steps.iter().enumerate() {
        validate_operation(&ids, replacements.get(&index).unwrap_or(existing), index)?;
    }
    let mut changed = vec![false; steps.len()];
    for index in 0..steps.len() {
        // A replaced producer always loses its old identity, even if it removes
        // a dependency. Every unreplaced operation has identical old/resulting
        // references, so this one walk propagates the union of both obligations.
        changed[index] = replacements.contains_key(&index)
            || references(&steps[index])?.iter().any(
                |source| matches!(source, Source::Step(prior) if *prior < index && changed[*prior]),
            );
    }
    let result = steps
        .iter()
        .enumerate()
        .map(|(index, operation)| {
            replacements
                .remove(&index)
                .unwrap_or_else(|| operation.clone())
        })
        .collect();
    Ok(EditedGraph {
        steps: result,
        mapping: changed
            .into_iter()
            .enumerate()
            .map(|(old, changed)| (!changed).then_some(old))
            .collect(),
    })
}
/// Borrowed serialization of the ONE current plan with proposed operation
/// references. Exhaustive destructuring below forces every plan field to stay in
/// this resource-only guard; it is neither another plan format nor deserializable.
struct ReplacementView<'a> {
    plan: &'a DesignPlan,
    operations: &'a [&'a Operation],
}
impl serde::Serialize for ReplacementView<'_> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let DesignPlan {
            standard,
            name,
            target_revision,
            inputs,
            steps: _,
        } = self.plan;
        let mut state = serializer.serialize_struct("DesignPlan", 5)?;
        state.serialize_field("standard", standard)?;
        state.serialize_field("name", name)?;
        state.serialize_field("target_revision", target_revision)?;
        state.serialize_field("inputs", inputs)?;
        state.serialize_field("steps", self.operations)?;
        state.end()
    }
}

/// Native graph identity changes, shared by operation edges and advice locators.
/// This is an in-process edit result, never a serialized plan representation.
struct EditedGraph {
    steps: Vec<Operation>,
    mapping: Vec<Option<usize>>,
}
impl EditedGraph {
    fn install(self, mut plan: DesignPlan) -> Result<DesignPlan, Error> {
        if let Some(standard) = &mut plan.standard {
            standard.remap_sources(&self.mapping);
        }
        plan.steps = self.steps;
        crate::material::capsule::plan_resource_preflight(&plan)?;
        Ok(plan)
    }
}
impl DesignPlan {
    /// Bind a declared whole-product context only after canonical compilation.
    /// Source roots come from this plan, never from UI step arithmetic.
    pub(crate) fn bind_standard_contexts<'a>(
        &mut self,
        rows: impl IntoIterator<
            Item = crate::cloning::assembly::standards::declaration::CompiledRole<'a>,
        >,
    ) -> Result<(), Error> {
        let Some(mut declaration) = self.standard.take() else {
            return Ok(());
        };
        let result = declaration
            .bind_prepared_rows(self, rows)
            .and_then(|()| declaration.bind_compiled_product(self));
        self.standard = Some(declaration);
        result
    }
    fn edit_input_ids(&self) -> Result<Vec<String>, Error> {
        // Source models and opaque saved-origin scopes are admitted before any
        // operation cloning. Scientific settings remain editable declarations.
        crate::material::capsule::plan_resource_preflight(self)?;
        let ids = self
            .inputs
            .iter()
            .map(|input| input.id.clone())
            .collect::<Vec<_>>();
        identifiers(&ids)?;
        Ok(ids)
    }
    /// Move a producer and all references to its exact identity together.
    pub fn moved(self, from: usize, to: usize) -> Result<Self, Error> {
        let ids = self.edit_input_ids()?;
        moved_steps(&ids, &self.steps, from, to)?.install(self)
    }
    /// Remove an unreferenced operation. Optional advice referring to the deleted
    /// producer becomes explicitly unbound instead of selecting the shifted slot.
    pub fn removed(self, index: usize) -> Result<Self, Error> {
        let ids = self.edit_input_ids()?;
        removed_steps(&ids, &self.steps, index)?.install(self)
    }
    /// Insert one operation; references use the pre-insertion step identities.
    pub fn inserted(self, index: usize, operation: Operation) -> Result<Self, Error> {
        let ids = self.edit_input_ids()?;
        crate::material::capsule::operation_resource_preflight(&operation)?;
        inserted_steps(&ids, &self.steps, index, operation)?.install(self)
    }
    /// Replacing a preparation invalidates its and its descendants' optional
    /// prepared-coordinate bindings. Body intent remains available for rebinding.
    pub fn replaced(self, index: usize, operation: Operation) -> Result<Self, Error> {
        self.replaced_many([(index, operation)])
    }
    /// Atomic replacements over exact current producer identities. One guarded
    /// resulting DAG and one clone of retained operations, never N whole plans.
    pub fn replaced_many(
        self,
        replacements: impl IntoIterator<Item = (usize, Operation)>,
    ) -> Result<Self, Error> {
        let ids = self.edit_input_ids()?;
        let mut changes = BTreeMap::new();
        for (index, operation) in replacements {
            if index >= self.steps.len() || changes.len() >= MAX_STEPS {
                return Err(bad("replace index or step capacity is invalid"));
            }
            if changes.insert(index, operation).is_some() {
                return Err(bad("duplicate replacement index"));
            }
        }
        if changes.is_empty() {
            return Ok(self);
        }
        let operations: Vec<_> = changes.values().collect();
        crate::material::capsule::operations_resource_preflight(&operations)?;
        let proposed: Vec<_> = self
            .steps
            .iter()
            .enumerate()
            .map(|(index, operation)| changes.get(&index).unwrap_or(operation))
            .collect();
        crate::encoding::bounded_json::preflight(
            &ReplacementView {
                plan: &self,
                operations: &proposed,
            },
            32 << 20,
        )?;
        replaced_steps(&ids, &self.steps, changes)?.install(self)
    }
}

#[cfg(test)]
mod batch_tests;

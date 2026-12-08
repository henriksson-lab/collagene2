//! Bounded existing typed-plan packages preserve an origin's reconstruction scope.
//! Embedded bytes are recipes, never serialized material or verifier authority.
use crate::{
    chemistry::tracked_duplex::TrackedDuplex,
    documents::{
        transfer::{self, Candidate},
        workspace::Workspace,
    },
    material::{
        lineage::{self as run_lineage, EventBinding, InputEventBinding, ProductBinding},
        outputs as cloning_outputs,
        run::{self as run_material, Selection},
    },
    planning::plan::{DesignPlan, Operation, Source},
    verification::{
        self,
        evidence::{Status, VerificationReport},
    },
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
};

pub const MAX_NESTING: usize = 8;
pub const MAX_CAPSULE_BYTES: usize = 8 * 1024 * 1024;
/// Worker91 policy: one ledger for all root/descendant native origin wrappers.
pub const MAX_AGGREGATE_ORIGIN_BYTES: usize = 32 * 1024 * 1024;
/// One library may declare distinct saved sources for all bounded alternatives.
/// Operation-specific input limits and the shared ancestry/byte ledger still apply.
pub const MAX_DOCUMENTARY_ORIGINS: usize = 256;
pub const MAX_REPORT_BYTES: usize = 32 * 1024 * 1024;
const MAX_STEPS: usize = 1000;
const MAX_INPUT_BASES: usize = 8 * 1024 * 1024;

// Human-readable archives/MCP use base64 instead of JSON integer arrays. The
// worker/candidate binary representation remains a compact length + raw bytes.
// This keeps repeated cloning generations from multiplying byte-array text.
mod compact_bytes {
    use base64::{Engine as _, engine::general_purpose::STANDARD};
    use serde::{
        Deserializer, Serializer,
        de::{self, Visitor},
    };
    use std::fmt;

    pub fn serialize<S: Serializer>(
        bytes: &[u8],
        serializer: S,
        limit: usize,
    ) -> Result<S::Ok, S::Error> {
        if bytes.len() > limit {
            return Err(serde::ser::Error::custom("bounded origin package"));
        }
        if serializer.is_human_readable() {
            serializer.serialize_str(&STANDARD.encode(bytes))
        } else {
            serializer.serialize_bytes(bytes)
        }
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
        limit: usize,
    ) -> Result<Vec<u8>, D::Error> {
        struct Bytes {
            limit: usize,
            human: bool,
        }
        impl<'de> Visitor<'de> for Bytes {
            type Value = Vec<u8>;
            fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                formatter.write_str("a bounded base64 string or binary byte package")
            }
            fn visit_str<E: de::Error>(self, s: &str) -> Result<Vec<u8>, E> {
                if !self.human || s.len() > self.limit.div_ceil(3) * 4 {
                    return Err(E::custom("oversized origin package"));
                }
                let bytes = STANDARD.decode(s).map_err(E::custom)?;
                if bytes.len() > self.limit {
                    return Err(E::custom("oversized origin package"));
                }
                Ok(bytes)
            }
            fn visit_bytes<E: de::Error>(self, bytes: &[u8]) -> Result<Vec<u8>, E> {
                if self.human || bytes.len() > self.limit {
                    return Err(E::custom("oversized origin package"));
                }
                Ok(bytes.to_vec())
            }
            fn visit_borrowed_bytes<E: de::Error>(self, bytes: &'de [u8]) -> Result<Vec<u8>, E> {
                self.visit_bytes(bytes)
            }
            fn visit_byte_buf<E: de::Error>(self, bytes: Vec<u8>) -> Result<Vec<u8>, E> {
                if self.human || bytes.len() > self.limit {
                    return Err(E::custom("oversized origin package"));
                }
                Ok(bytes)
            }
        }
        let human = deserializer.is_human_readable();
        let visitor = Bytes { limit, human };
        if human {
            deserializer.deserialize_str(visitor)
        } else {
            deserializer.deserialize_bytes(visitor)
        }
    }
}
macro_rules! bounded_bytes {
    ($name:ident,$limit:expr) => {
        mod $name {
            pub fn serialize<S: serde::Serializer>(
                bytes: &[u8],
                serializer: S,
            ) -> Result<S::Ok, S::Error> {
                super::compact_bytes::serialize(bytes, serializer, $limit)
            }
            pub fn deserialize<'de, D: serde::Deserializer<'de>>(
                deserializer: D,
            ) -> Result<Vec<u8>, D::Error> {
                super::compact_bytes::deserialize(deserializer, $limit)
            }
        }
    };
}
bounded_bytes!(candidate_bytes, super::MAX_CAPSULE_BYTES);
bounded_bytes!(report_bytes, super::MAX_REPORT_BYTES);

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Capsule {
    pub schema_version: u16,
    pub selection: Selection,
    /// Existing CGP candidate envelope, including its schema, checksum and plan.
    #[serde(with = "candidate_bytes")]
    #[cfg_attr(feature = "json-schema", schemars(with = "String"))]
    pub candidate: Vec<u8>,
    pub target: Molecule,
    pub target_event: EventBinding,
    pub inputs: Vec<InputEventBinding>,
    pub products: Vec<ProductBinding>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ReplayEvidence {
    pub origin: Capsule,
    /// Complete typed VerificationReport encoded as bounded JSON. Child evidence
    /// also uses byte packages, avoiding an unbounded recursive report DTO.
    #[serde(with = "report_bytes")]
    #[cfg_attr(feature = "json-schema", schemars(with = "String"))]
    pub current_report: Vec<u8>,
    pub material_revision: String,
}

fn bad(message: &str) -> Error {
    Error::Unsupported(format!("saved material recipe: {message}"))
}
fn add(total: &mut usize, count: usize, cap: usize) -> Result<(), Error> {
    *total = total
        .checked_add(count)
        .filter(|n| *n <= cap)
        .ok_or(Error::TooLarge)?;
    Ok(())
}
fn digest(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
#[derive(Default)]
struct Budget {
    resource_only: bool,
    /// Preliminary use of the SAME typed-origin traversal. Admit all currently
    /// owned model trees before recursive serialization of their enclosing DTOs.
    borrowed_models_only: bool,
    bytes: usize,
    steps: usize,
    bases: usize,
    inputs: usize,
    models: collagene_model::bounds::ModelBudget,
}
impl Budget {
    fn plan_resources(&mut self, plan: &DesignPlan) -> Result<(), Error> {
        plan.parental_template_preflight()?;
        if let Some(declaration) = &plan.standard {
            declaration.validate()?;
        }
        add(&mut self.steps, plan.steps.len(), MAX_STEPS)?;
        add(&mut self.inputs, plan.inputs.len(), 1000)?;
        for input in &plan.inputs {
            add(
                &mut self.bases,
                input.molecule.sequence.len(),
                MAX_INPUT_BASES,
            )?;
            self.models.molecule(&input.molecule)?;
        }
        for operation in &plan.steps {
            self.operation_resources(operation)?;
        }
        Ok(())
    }
    fn operation_resources(&self, operation: &Operation) -> Result<(), Error> {
        if let Operation::Pcr {
            binding: Some(binding),
            ..
        } = operation
        {
            binding.validate()?;
        }
        if let Operation::Pcr {
            parental_template_treatment: Some(treatment),
            ..
        } = operation
        {
            treatment.validate()?;
        }
        if crate::planning::editing::reference_count(operation)
            > crate::planning::editing::MAX_SOURCES_PER_STEP
        {
            return Err(Error::TooLarge);
        }
        // Only fixed container bounds needed before expanding typed origins.
        // Incomplete scientific settings remain editable declarations; their
        // native method owners keep the existing resource/semantic checks.
        match operation {
            Operation::StagedDigest { request, .. } => request.validate()?,
            Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                graph_resources(request)?
            }
            Operation::TopoActions { request, .. } => graph_resources(&request.preparation)?,
            _ => {}
        }
        Ok(())
    }
    fn model(&mut self, molecule: &Molecule) -> Result<(), Error> {
        add(&mut self.bases, molecule.sequence.len(), MAX_INPUT_BASES)?;
        self.models.molecule(molecule)?;
        if self.resource_only {
            Ok(())
        } else {
            molecule.validate()
        }
    }
    fn plan(&mut self, plan: &DesignPlan) -> Result<(), Error> {
        if let Some(declaration) = &plan.standard {
            declaration.validate()?;
        }
        add(&mut self.steps, plan.steps.len(), MAX_STEPS)?;
        add(&mut self.inputs, plan.inputs.len(), 1000)?;
        if plan.steps.is_empty()
            || plan.name.trim().is_empty()
            || plan.name.len() > 1024
            || !digest(&plan.target_revision)
        {
            return Err(bad("invalid bounded origin plan"));
        }
        let mut ids = BTreeSet::new();
        for input in &plan.inputs {
            if input.id.trim().is_empty() || input.id.len() > 128 || !ids.insert(input.id.as_str())
            {
                return Err(bad("invalid or duplicate origin input role"));
            }
            self.model(&input.molecule)?;
            if input.revision != input.molecule.revision() {
                return Err(bad("origin input revision mismatch"));
            }
        }
        for (index, op) in plan.steps.iter().enumerate() {
            self.operation_resources(op)?;
            if matches!(
                op,
                Operation::ReconstructRunProduct {
                    template: Source::Step(_),
                    ..
                } | Operation::ReconstructMaterial {
                    template: Source::Step(_),
                    ..
                }
            ) {
                return Err(bad(
                    "saved material reconstruction requires a named saved Input event",
                ));
            }
            for source in crate::planning::plan::Operation::sources(op) {
                match source {
                    Source::Input(id) if ids.contains(id.as_str()) => (),
                    Source::Step(prior) if *prior < index => (),
                    _ => return Err(bad("origin has an unavailable or forward step dependency")),
                }
            }
        }
        Ok(())
    }
}
enum Pending<'a> {
    Run(std::borrow::Cow<'a, Capsule>),
    Derived(std::borrow::Cow<'a, crate::material::derivation::Capsule>),
    DerivedRecord(std::borrow::Cow<'a, crate::material::derivation::Record>),
    TopoGraph(std::borrow::Cow<'a, crate::cloning::topo::graph_history::Capsule>),
    TopoGraphRecord(std::borrow::Cow<'a, crate::cloning::topo::graph_history::Record>),
}
impl Pending<'_> {
    fn borrowed(&self) -> Pending<'_> {
        match self {
            Self::Run(origin) => Pending::Run(std::borrow::Cow::Borrowed(origin.as_ref())),
            Self::Derived(origin) => Pending::Derived(std::borrow::Cow::Borrowed(origin.as_ref())),
            Self::DerivedRecord(record) => {
                Pending::DerivedRecord(std::borrow::Cow::Borrowed(record.as_ref()))
            }
            Self::TopoGraph(origin) => {
                Pending::TopoGraph(std::borrow::Cow::Borrowed(origin.as_ref()))
            }
            Self::TopoGraphRecord(record) => {
                Pending::TopoGraphRecord(std::borrow::Cow::Borrowed(record.as_ref()))
            }
        }
    }
}
fn graph_resources(request: &crate::cloning::topo::Request) -> Result<(), Error> {
    if request.recipe.materials.len() > 64 || request.steps.len() > 64 {
        return Err(Error::TooLarge);
    }
    Ok(())
}
fn material_node(origin: &run_material::MaterialOrigin) -> Pending<'_> {
    match origin {
        run_material::MaterialOrigin::Run(o) => Pending::Run(std::borrow::Cow::Borrowed(o)),

        run_material::MaterialOrigin::Derived(o) => Pending::Derived(std::borrow::Cow::Borrowed(o)),
    }
}
fn material_owned(origin: run_material::MaterialOrigin) -> Pending<'static> {
    match origin {
        run_material::MaterialOrigin::Run(o) => Pending::Run(std::borrow::Cow::Owned(o)),

        run_material::MaterialOrigin::Derived(o) => Pending::Derived(std::borrow::Cow::Owned(o)),
    }
}
fn graph_nodes(request: &crate::cloning::topo::Request) -> impl Iterator<Item = Pending<'_>> {
    request.recipe.materials.iter().filter_map(|m| match m {
        crate::cloning::topo::MaterialRecipe::SavedGraph { origin, .. } => {
            Some(Pending::TopoGraph(std::borrow::Cow::Borrowed(origin)))
        }
        _ => None,
    })
}
fn owned_graph_nodes(
    request: crate::cloning::topo::Request,
) -> impl Iterator<Item = Pending<'static>> {
    request
        .recipe
        .materials
        .into_iter()
        .filter_map(|m| match m {
            crate::cloning::topo::MaterialRecipe::SavedGraph { origin, .. } => {
                Some(Pending::TopoGraph(std::borrow::Cow::Owned(origin)))
            }
            _ => None,
        })
}
fn operation_origins(operation: &Operation) -> Result<Vec<(usize, Pending<'_>)>, Error> {
    // Fixed expansion bounds precede collection even for callers whose current
    // plan has no semantic/native replay admission yet.
    Budget::default().operation_resources(operation)?;
    Ok(match operation {
        Operation::ReconstructRunProduct { origin, .. } => {
            vec![(1, Pending::Run(std::borrow::Cow::Borrowed(origin)))]
        }
        Operation::ReconstructMaterial { origin, .. } => {
            vec![(1, Pending::Derived(std::borrow::Cow::Borrowed(origin)))]
        }
        Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
            graph_nodes(request).map(|node| (1, node)).collect()
        }
        Operation::TopoActions { request, .. } => graph_nodes(&request.preparation)
            .map(|node| (1, node))
            .collect(),
        _ => vec![],
    })
}
fn origins(operations: &[Operation]) -> Result<Vec<(usize, Pending<'_>)>, Error> {
    if operations.len() > MAX_STEPS {
        return Err(Error::TooLarge);
    }
    let mut result = vec![];
    for operation in operations {
        result.extend(operation_origins(operation)?);
    }
    Ok(result)
}
// Count bounded serialized structure without allocating a duplicate capsule. In
// particular an opaque derived record is charged before its bytes are decoded.
fn charge_serialized(budget: &mut Budget, value: &impl Serialize) -> Result<(), Error> {
    charge_serialized_bounded(budget, value, MAX_CAPSULE_BYTES)
}
fn charge_serialized_bounded(
    budget: &mut Budget,
    value: &impl Serialize,
    limit: usize,
) -> Result<(), Error> {
    struct Count {
        bytes: usize,
        limit: usize,
    }
    impl Write for Count {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.bytes = self
                .bytes
                .checked_add(bytes.len())
                .filter(|n| *n <= self.limit)
                .ok_or_else(|| std::io::Error::other("individual origin package exceeds bound"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Count { bytes: 0, limit };
    serde_json::to_writer(&mut count, value).map_err(|_| Error::TooLarge)?;
    add(&mut budget.bytes, count.bytes, MAX_AGGREGATE_ORIGIN_BYTES)
}

fn shallow_binding(origin: &Capsule, candidate: &Candidate) -> Result<(), Error> {
    if origin.schema_version != 1 || origin.inputs.len() > 1000 || origin.products.len() > 1000 {
        return Err(bad("invalid origin recipe schema or binding counts"));
    }
    run_material::shape(&origin.selection)?;
    run_material::event_shape(&origin.target_event)?;
    let plan = &candidate.plan;
    if candidate.plan_revision != crate::encoding::bounded_json::hash(plan)?
        || plan.target_revision != origin.target.revision()
        || origin.target_event.revision != plan.target_revision
        || origin.inputs.len() != plan.inputs.len()
        || origin.products.len() != plan.steps.len()
        || origin.selection.step_index >= origin.products.len()
    {
        return Err(bad("origin plan, target or product binding changed"));
    }
    for (binding, input) in origin.inputs.iter().zip(&plan.inputs) {
        run_material::event_shape(&binding.event)?;
        if binding.input_id != input.id || binding.event.revision != input.revision {
            return Err(bad("exact origin input binding changed"));
        }
    }
    for (index, product) in origin.products.iter().enumerate() {
        run_material::event_shape(&EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        })?;
        if product.step_index != index {
            return Err(bad("origin product order changed"));
        }
    }
    validate_input_origins(plan, &origin.inputs)?;
    Ok(())
}

/// Bind reconstruction declarations to the actual source event chosen by the
/// host. An unrelated equal-content alias is not the selected material parent.
pub fn validate_input_origins(
    plan: &DesignPlan,
    bindings: &[InputEventBinding],
) -> Result<(), Error> {
    for op in &plan.steps {
        let (template, selected) = match op {
            Operation::ReconstructRunProduct { template, origin } => {
                (template, &origin.selection.event)
            }
            Operation::ReconstructMaterial { template, origin } => (template, &origin.product),
            _ => continue,
        };
        let Source::Input(id) = template else {
            return Err(bad("saved material requires a saved Input event"));
        };
        let mut matching = bindings.iter().filter(|b| &b.input_id == id);
        let actual = matching
            .next()
            .ok_or_else(|| bad("saved material source event binding is absent"))?;
        if matching.next().is_some() || &actual.event != selected {
            return Err(bad(
                "saved material source event differs from the explicitly selected saved event",
            ));
        }
    }
    Ok(())
}

/// The tree is decoded iteratively, with aggregate limits charged BEFORE each
/// child envelope is decoded. No recursive Candidate::validate call is used here.

fn walk<'a>(
    roots: Vec<(usize, Pending<'a>)>,
    budget: Budget,
    visit: impl FnMut(&Capsule, &Candidate) -> Result<(), Error>,
    derived_visit: impl FnMut(
        &crate::material::derivation::Record,
        Option<&[crate::material::derivation::SourceSnapshot]>,
    ) -> Result<(), Error>,
    graph_visit: impl FnMut(
        &crate::cloning::topo::graph_history::Record,
        Option<&[crate::cloning::topo::Input]>,
    ) -> Result<(), Error>,
    observer: Option<&mut dyn DocumentaryVisitor>,
) -> Result<(), Error> {
    // No source clone, opaque decode, hash or recursive JSON pass precedes this
    // bounded borrowed model phase. Decoded opaque children subsequently enter
    // through the canonical native Model/Location decoder, then this traversal.
    walk_nodes(
        roots
            .iter()
            .map(|(depth, node)| (*depth, node.borrowed()))
            .collect(),
        Budget {
            resource_only: true,
            borrowed_models_only: true,
            ..Budget::default()
        },
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )?;
    walk_nodes(roots, budget, visit, derived_visit, graph_visit, observer)
}

fn walk_nodes<'a>(
    roots: Vec<(usize, Pending<'a>)>,
    mut budget: Budget,
    mut visit: impl FnMut(&Capsule, &Candidate) -> Result<(), Error>,
    mut derived_visit: impl FnMut(
        &crate::material::derivation::Record,
        Option<&[crate::material::derivation::SourceSnapshot]>,
    ) -> Result<(), Error>,
    mut graph_visit: impl FnMut(
        &crate::cloning::topo::graph_history::Record,
        Option<&[crate::cloning::topo::Input]>,
    ) -> Result<(), Error>,
    mut observer: Option<&mut dyn DocumentaryVisitor>,
) -> Result<(), Error> {
    let mut stack = roots;
    while let Some((depth, node)) = stack.pop() {
        if depth > MAX_NESTING {
            return Err(bad("mixed origin recipe nesting exceeds eight generations"));
        }
        match node {
            Pending::Run(origin) => {
                if budget.borrowed_models_only {
                    if origin.inputs.len() > 1000 || origin.products.len() > 1000 {
                        return Err(Error::TooLarge);
                    }
                    budget.model(&origin.target)?;
                    continue;
                }
                if origin.candidate.len() > MAX_CAPSULE_BYTES {
                    return Err(Error::TooLarge);
                }
                charge_serialized_bounded(
                    &mut budget,
                    origin.as_ref(),
                    MAX_AGGREGATE_ORIGIN_BYTES,
                )?;
                if origin.schema_version != 1
                    || origin.inputs.len() > 1000
                    || origin.products.len() > 1000
                {
                    return Err(bad("invalid origin recipe schema or binding counts"));
                }
                budget.model(&origin.target)?;
                let candidate = transfer::decode_candidate_shallow(&origin.candidate)?;

                if budget.resource_only {
                    budget.plan_resources(&candidate.plan)?;
                } else {
                    budget.plan(&candidate.plan)?;
                    shallow_binding(&origin, &candidate)?;
                }
                visit(&origin, &candidate)?;
                if let Some(visitor) = observer.as_deref_mut() {
                    visitor.run(&origin, &candidate)?;
                }
                for step in candidate.plan.steps {
                    match step {
                        Operation::ReconstructRunProduct { origin, .. } => {
                            stack.push((depth + 1, Pending::Run(std::borrow::Cow::Owned(origin))))
                        }
                        Operation::ReconstructMaterial { origin, .. } => stack
                            .push((depth + 1, Pending::Derived(std::borrow::Cow::Owned(origin)))),
                        Operation::Topo { request, .. }
                        | Operation::CheckedTopo { request, .. } => {
                            stack.extend(owned_graph_nodes(request).map(|n| (depth + 1, n)))
                        }
                        Operation::TopoActions { request, .. } => stack
                            .extend(owned_graph_nodes(request.preparation).map(|n| (depth + 1, n))),
                        _ => {}
                    }
                }
            }
            Pending::Derived(origin) => {
                if budget.borrowed_models_only {
                    if origin.source_snapshots.len() > crate::material::derivation::MAX_SOURCES {
                        return Err(Error::TooLarge);
                    }
                    for source in &origin.source_snapshots {
                        budget.model(&source.molecule)?;
                    }
                    continue;
                }
                // Account the opaque bytes and full wrapper BEFORE decoding it.
                charge_serialized_bounded(
                    &mut budget,
                    origin.as_ref(),
                    crate::material::derivation::MAX_CAPSULE_BYTES,
                )?;
                if origin.schema_version != 7 {
                    return Err(bad("unsupported material capsule schema"));
                }
                if origin.source_snapshots.len() > crate::material::derivation::MAX_SOURCES {
                    return Err(Error::TooLarge);
                }
                let record = if budget.resource_only {
                    crate::material::derivation::decode_record_resources(&origin.record_bytes)?
                } else {
                    run_material::event_shape(&origin.product)?;
                    let record =
                        crate::material::derivation::load_record_shallow(&origin.record_bytes)?;
                    crate::material::derivation::validate_source_snapshots(
                        &record.request,
                        &origin.source_snapshots,
                    )?;
                    if origin.product != record.product {
                        return Err(bad("material capsule source/product snapshot changed"));
                    }
                    record
                };
                for source in &origin.source_snapshots {
                    budget.model(&source.molecule)?;
                }
                add(&mut budget.steps, 1, MAX_STEPS)?;
                derived_visit(&record, Some(&origin.source_snapshots))?;
                if let Some(visitor) = observer.as_deref_mut() {
                    visitor.derived(Some(&origin), &record)?;
                }
                if let crate::material::derivation::Derivation::TopoGraphComponent {
                    origin, ..
                } = record.request.derivation
                {
                    stack.push((
                        depth + 1,
                        Pending::TopoGraph(std::borrow::Cow::Owned(origin)),
                    ));
                }
                for source in record.request.sources {
                    if let crate::material::derivation::SourceOrigin::Saved(saved) = source.origin {
                        stack.push((depth + 1, material_owned(saved)));
                    }
                }
            }
            Pending::TopoGraph(origin) => {
                if budget.borrowed_models_only {
                    if origin.source_snapshots.len() > 32 {
                        return Err(Error::TooLarge);
                    }
                    for source in &origin.source_snapshots {
                        budget.model(&source.molecule)?;
                    }
                    continue;
                }
                charge_serialized_bounded(
                    &mut budget,
                    origin.as_ref(),
                    crate::cloning::topo::graph_history::MAX_CAPSULE_BYTES,
                )?;
                for source in &origin.source_snapshots {
                    budget.model(&source.molecule)?;
                }
                let record = if budget.resource_only {
                    if origin.schema_version != 2 || origin.source_snapshots.len() > 32 {
                        return Err(bad("unsupported or oversized graph capsule"));
                    }
                    crate::cloning::topo::graph_history::decode_record_resources(
                        &origin.record_bytes,
                    )?
                } else {
                    origin.validate_shallow()?
                };
                add(
                    &mut budget.steps,
                    record
                        .request
                        .request
                        .steps
                        .len()
                        .checked_add(1)
                        .ok_or(Error::TooLarge)?,
                    MAX_STEPS,
                )?;
                graph_visit(&record, Some(&origin.source_snapshots))?;
                if let Some(visitor) = observer.as_deref_mut() {
                    visitor.graph(Some(&origin), &record)?;
                }
                for b in record.request.bindings {
                    if let Some(o) = b.origin {
                        stack.push((depth + 1, material_owned(o)));
                    }
                }
                stack.extend(owned_graph_nodes(record.request.request).map(|n| (depth + 1, n)));
            }
            Pending::TopoGraphRecord(record) => {
                if !budget.borrowed_models_only {
                    charge_serialized_bounded(
                        &mut budget,
                        record.as_ref(),
                        crate::cloning::topo::graph_history::MAX_RECORD_BYTES,
                    )?;
                }
                graph_resources(&record.request.request)?;
                if budget.resource_only {
                    if record.schema_version != 2
                        || record.request.bindings.len() > 32
                        || record.request.request.steps.len() > 64
                        || record.request.request.recipe.materials.len() > 64
                    {
                        return Err(bad("unsupported or oversized graph record"));
                    }
                } else {
                    record.validate_documentary()?;
                }
                add(
                    &mut budget.steps,
                    record
                        .request
                        .request
                        .steps
                        .len()
                        .checked_add(1)
                        .ok_or(Error::TooLarge)?,
                    MAX_STEPS,
                )?;
                graph_visit(&record, None)?;
                if let Some(visitor) = observer.as_deref_mut() {
                    visitor.graph(None, &record)?;
                }
                match record {
                    std::borrow::Cow::Borrowed(record) => {
                        for b in &record.request.bindings {
                            if let Some(o) = &b.origin {
                                stack.push((depth + 1, material_node(o)));
                            }
                        }
                        stack.extend(graph_nodes(&record.request.request).map(|n| (depth + 1, n)));
                    }
                    std::borrow::Cow::Owned(record) => {
                        for b in record.request.bindings {
                            if let Some(o) = b.origin {
                                stack.push((depth + 1, material_owned(o)));
                            }
                        }
                        stack.extend(
                            owned_graph_nodes(record.request.request).map(|n| (depth + 1, n)),
                        );
                    }
                }
            }
            Pending::DerivedRecord(record) => {
                if !budget.borrowed_models_only {
                    charge_serialized(&mut budget, record.as_ref())?;
                }
                if budget.resource_only {
                    if record.schema_version != 7
                        || record.request.sources.len() > crate::material::derivation::MAX_SOURCES
                    {
                        return Err(bad("unsupported or oversized native derivation record"));
                    }
                } else {
                    record.validate_shallow()?;
                }
                add(&mut budget.steps, 1, MAX_STEPS)?;
                derived_visit(&record, None)?;
                if let Some(visitor) = observer.as_deref_mut() {
                    visitor.derived(None, &record)?;
                }
                match record {
                    std::borrow::Cow::Borrowed(record) => {
                        if let Some(origin) = record.request.graph_origin() {
                            stack.push((
                                depth + 1,
                                Pending::TopoGraph(std::borrow::Cow::Borrowed(origin)),
                            ));
                        }
                        for source in &record.request.sources {
                            if let crate::material::derivation::SourceOrigin::Saved(saved) =
                                &source.origin
                            {
                                stack.push((depth + 1, material_node(saved)));
                            }
                        }
                    }
                    std::borrow::Cow::Owned(record) => {
                        if let crate::material::derivation::Derivation::TopoGraphComponent {
                            origin,
                            ..
                        } = record.request.derivation
                        {
                            stack.push((
                                depth + 1,
                                Pending::TopoGraph(std::borrow::Cow::Owned(origin)),
                            ));
                        }
                        for source in record.request.sources {
                            if let crate::material::derivation::SourceOrigin::Saved(saved) =
                                source.origin
                            {
                                stack.push((depth + 1, material_owned(saved)));
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
impl Capsule {
    /// Documentary consistency only. This never reconstructs a physical product.
    pub fn validate_documentary(&self) -> Result<(), Error> {
        walk(
            vec![(1, Pending::Run(std::borrow::Cow::Borrowed(self)))],
            Budget::default(),
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _| Ok(()),
            None,
        )
    }
}
/// Resource admission for a current editable plan. Input identity/revisions,
/// molecule semantics and dependency validity are independent engine checks.
/// Native origins retain the shared ancestry byte/base/step/input/depth budgets.
/// Their selection, revision and source semantics are checked only on actual use;
/// a bounded wrong origin does not invalidate unrelated independent branches.
pub fn plan_resource_preflight(plan: &DesignPlan) -> Result<(), Error> {
    let mut budget = Budget {
        resource_only: true,
        ..Budget::default()
    };
    budget.plan_resources(plan)?;
    walk(
        origins(&plan.steps)?,
        budget,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )?;
    crate::encoding::bounded_json::preflight(plan, MAX_AGGREGATE_ORIGIN_BYTES)
}
/// Current editable-operation resource admission through the same native origin
/// owner. No synthetic plan, source semantics or scientific reconstruction.
pub(crate) fn operation_resource_preflight(operation: &Operation) -> Result<(), Error> {
    let budget = Budget {
        resource_only: true,
        ..Budget::default()
    };
    budget.operation_resources(operation)?;
    walk(
        operation_origins(operation)?,
        budget,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )?;
    crate::encoding::bounded_json::preflight(operation, MAX_AGGREGATE_ORIGIN_BYTES)
}
/// One aggregate current-operation batch, through the SAME mixed-origin walker.
/// Models are admitted before enclosing JSON is counted, without a fake plan.
pub(crate) fn operations_resource_preflight(operations: &[&Operation]) -> Result<(), Error> {
    if operations.len() > crate::planning::editing::MAX_STEPS {
        return Err(Error::TooLarge);
    }
    let budget = Budget {
        resource_only: true,
        ..Budget::default()
    };
    let mut nodes = Vec::new();
    for operation in operations {
        budget.operation_resources(operation)?;
        for node in operation_origins(operation)? {
            if nodes.len() >= MAX_STEPS {
                return Err(Error::TooLarge);
            }
            nodes.push(node);
        }
    }
    walk(
        nodes,
        budget,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )?;
    crate::encoding::bounded_json::preflight(&operations, MAX_AGGREGATE_ORIGIN_BYTES)
}
pub fn plan_preflight(plan: &DesignPlan) -> Result<(), Error> {
    plan.parental_template_preflight()?;
    if let Some(declaration) = &plan.standard {
        declaration.validate()?;
    }
    if origins(&plan.steps)?.is_empty() {
        return Ok(());
    }
    let mut budget = Budget::default();
    budget.plan(plan)?;
    let nodes = origins(&plan.steps)?;
    walk(
        nodes,
        budget,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
pub fn capsules_preflight<'a>(origins: impl IntoIterator<Item = &'a Capsule>) -> Result<(), Error> {
    walk(
        origins
            .into_iter()
            .map(|o| (1, Pending::Run(std::borrow::Cow::Borrowed(o))))
            .collect(),
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
/// Borrowed roots let compilers reserve their aggregate budget before cloning.
pub enum MaterialOriginRef<'a> {
    Run(&'a Capsule),
    Derived(&'a crate::material::derivation::Capsule),
}
pub fn material_capsules_preflight<'a>(
    origins: impl IntoIterator<Item = MaterialOriginRef<'a>>,
) -> Result<(), Error> {
    walk(
        origins
            .into_iter()
            .map(|origin| {
                (
                    1,
                    match origin {
                        MaterialOriginRef::Run(o) => Pending::Run(std::borrow::Cow::Borrowed(o)),
                        MaterialOriginRef::Derived(o) => {
                            Pending::Derived(std::borrow::Cow::Borrowed(o))
                        }
                    },
                )
            })
            .collect(),
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
/// Scope references only; graph origins never become ordinary duplex MaterialOrigin.
pub enum NativeOriginRef<'a> {
    Run(&'a Capsule),
    Derived(&'a crate::material::derivation::Capsule),
    TopoGraph(&'a crate::cloning::topo::graph_history::Capsule),
}
fn native_nodes<'a>(
    roots: impl IntoIterator<Item = NativeOriginRef<'a>>,
) -> Vec<(usize, Pending<'a>)> {
    roots
        .into_iter()
        .map(|o| {
            (
                1,
                match o {
                    NativeOriginRef::Run(o) => Pending::Run(std::borrow::Cow::Borrowed(o)),
                    NativeOriginRef::Derived(o) => Pending::Derived(std::borrow::Cow::Borrowed(o)),
                    NativeOriginRef::TopoGraph(o) => {
                        Pending::TopoGraph(std::borrow::Cow::Borrowed(o))
                    }
                },
            )
        })
        .collect()
}
pub fn native_origins_preflight<'a>(
    roots: impl IntoIterator<Item = NativeOriginRef<'a>>,
) -> Result<(), Error> {
    walk(
        native_nodes(roots),
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
/// Exact native ownership only. Safe inside Workspace validation; no recursive
/// Workspace::validate, material replay or deserialized-state adoption.
#[cfg(not(target_arch = "wasm32"))]
pub fn validate_native_origins<'a>(
    workspace: &Workspace,
    roots: impl IntoIterator<Item = NativeOriginRef<'a>>,
) -> Result<(), Error> {
    workspace_walk(workspace, native_nodes(roots), Budget::default())
}
/// Aggregate both origin types before recipe compilers copy them.
pub fn material_origins_preflight<'a>(
    origins: impl IntoIterator<Item = &'a run_material::MaterialOrigin>,
) -> Result<(), Error> {
    walk(
        origins
            .into_iter()
            .map(|origin| {
                (
                    1,
                    match origin {
                        run_material::MaterialOrigin::Run(o) => {
                            Pending::Run(std::borrow::Cow::Borrowed(o))
                        }

                        run_material::MaterialOrigin::Derived(o) => {
                            Pending::Derived(std::borrow::Cow::Borrowed(o))
                        }
                    },
                )
            })
            .collect(),
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}

/// One mixed ledger, including opaque bytes before any derived-record decode.
pub(crate) fn derived_capsule_preflight(
    origin: &crate::material::derivation::Capsule,
) -> Result<(), Error> {
    walk(
        vec![(1, Pending::Derived(std::borrow::Cow::Borrowed(origin)))],
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
pub(crate) fn derived_record_preflight(
    record: &crate::material::derivation::Record,
) -> Result<(), Error> {
    walk(
        vec![(
            1,
            Pending::DerivedRecord(std::borrow::Cow::Borrowed(record)),
        )],
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}
/// Documentary dependency enumeration across all native material families.
pub(crate) fn derived_ancestry_walk(
    record: &crate::material::derivation::Record,
    visit: impl FnMut(&Capsule, &Candidate) -> Result<(), Error>,

    derived_visit: impl FnMut(
        &crate::material::derivation::Record,
        Option<&[crate::material::derivation::SourceSnapshot]>,
    ) -> Result<(), Error>,
    graph_visit: impl FnMut(
        &crate::cloning::topo::graph_history::Record,
        Option<&[crate::cloning::topo::Input]>,
    ) -> Result<(), Error>,
) -> Result<(), Error> {
    walk(
        vec![(
            1,
            Pending::DerivedRecord(std::borrow::Cow::Borrowed(record)),
        )],
        Budget::default(),
        visit,
        derived_visit,
        graph_visit,
        None,
    )
}

/// Typed documentary dependencies use the SAME mixed-family ledger, not a
/// separate graph parser or per-family ancestry allowance.
pub(crate) fn graph_ancestry_walk(
    record: &crate::cloning::topo::graph_history::Record,
    run_visit: impl FnMut(&Capsule, &Candidate) -> Result<(), Error>,
    derived_visit: impl FnMut(
        &crate::material::derivation::Record,
        Option<&[crate::material::derivation::SourceSnapshot]>,
    ) -> Result<(), Error>,
    graph_visit: impl FnMut(
        &crate::cloning::topo::graph_history::Record,
        Option<&[crate::cloning::topo::Input]>,
    ) -> Result<(), Error>,
) -> Result<(), Error> {
    walk(
        vec![(
            1,
            Pending::TopoGraphRecord(std::borrow::Cow::Borrowed(record)),
        )],
        Budget::default(),
        run_visit,
        derived_visit,
        graph_visit,
        None,
    )
}

/// Build a durable declaration only after the actual saved event has been freshly
/// reconstructed. Returned bytes carry instructions, never physical authority.
#[cfg(not(target_arch = "wasm32"))]
pub fn capsule(workspace: &Workspace, selection: &Selection) -> Result<Capsule, Error> {
    let mut roots = documentary_origins(
        workspace,
        &[run_material::MaterialSelection::Run(selection.clone())],
        &[],
    )?
    .materials;
    let run_material::MaterialOrigin::Run(origin) = roots.remove(0) else {
        return Err(bad("run capsule kind differs"));
    };
    let _fresh = run_material::reconstruct(workspace, selection)?;
    Ok(origin)
}

/// Build closed documentary recipes for explicitly selected native events.
/// This performs ownership/current record validation and ONE mixed-root budget,
/// before copying candidate bytes, source models or closed child capsules. It
/// never verifies a plan, calls reconstruct/replay, or creates live material.
/// The eventual native consumer must freshly replay the returned origins.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DocumentaryOrigins {
    pub context_revision: String,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, run_material::MaterialOrigin, 256>"
    )]
    pub materials: Vec<run_material::MaterialOrigin>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, crate::cloning::topo::graph_history::Capsule, 256>"
    )]
    pub graphs: Vec<crate::cloning::topo::graph_history::Capsule>,
}
impl DocumentaryOrigins {
    pub fn revision(
        workspace: &Workspace,
        selections: &[run_material::MaterialSelection],
        graphs: &[crate::cloning::topo::graph_history::Selection],
    ) -> Result<String, Error> {
        if selections
            .len()
            .checked_add(graphs.len())
            .is_none_or(|n| n > MAX_DOCUMENTARY_ORIGINS)
        {
            return Err(Error::TooLarge);
        }
        workspace.validate_receipt()?;
        crate::encoding::bounded_json::hash(&(
            "documentary-origins-1",
            run_lineage::workspace_receipt_fingerprint(workspace)?,
            selections,
            graphs,
        ))
    }
    pub fn validate_receipt(&self, expected: &str) -> Result<(), Error> {
        if self.context_revision != expected
            || !digest(expected)
            || self
                .materials
                .len()
                .checked_add(self.graphs.len())
                .is_none_or(|n| n > MAX_DOCUMENTARY_ORIGINS)
        {
            return Err(bad("documentary source context changed"));
        }
        crate::encoding::bounded_json::preflight(self, 128 * 1024 * 1024)
    }
}
#[cfg(not(target_arch = "wasm32"))]
pub fn documentary_origins(
    workspace: &Workspace,
    selections: &[run_material::MaterialSelection],
    graph_selections: &[crate::cloning::topo::graph_history::Selection],
) -> Result<DocumentaryOrigins, Error> {
    if selections
        .len()
        .checked_add(graph_selections.len())
        .is_none_or(|n| n > MAX_DOCUMENTARY_ORIGINS)
    {
        return Err(Error::TooLarge);
    }
    for selection in selections {
        selection.validate()?;
    }
    workspace.validate()?;
    enum Root {
        Run {
            index: usize,
            record: run_lineage::RunRecord,
        },
        Derived {
            index: usize,
            hash: String,
            record: crate::material::derivation::Record,
        },
    }
    let mut roots = Vec::with_capacity(selections.len());
    let mut loaded = Budget::default();
    // Current native loaders own all record decoding, never a partial/custom reader.
    for (index, selection) in selections.iter().enumerate() {
        match selection {
            run_material::MaterialSelection::Run(selection) => {
                let record = run_lineage::load_run(workspace, &selection.run_id)?;
                // Bound retained decoded roots as they enter the collection too;
                // repeated selection of a large run cannot accumulate uncharged copies
                // before the mixed ancestry phase checks its aggregate allowance.
                charge_serialized_bounded(&mut loaded, &record, MAX_AGGREGATE_ORIGIN_BYTES)?;
                run_material::selected_reference(workspace, selection, &record)?;
                roots.push(Root::Run { index, record });
            }
            run_material::MaterialSelection::Derived(event) => {
                let (hash, record) =
                    crate::material::derivation::documentary_capsule_parts(workspace, event)?;
                charge_serialized_bounded(&mut loaded, &record, MAX_AGGREGATE_ORIGIN_BYTES)?;
                roots.push(Root::Derived {
                    index,
                    hash,
                    record,
                });
            }
        }
    }
    let mut graph_records = Vec::with_capacity(graph_selections.len());
    for selection in graph_selections {
        let record =
            crate::cloning::topo::graph_history::documentary_capsule_parts(workspace, selection)?;
        charge_serialized_bounded(&mut loaded, &record, MAX_AGGREGATE_ORIGIN_BYTES)?;
        graph_records.push(record);
    }
    let mut budget = Budget::default();
    let mut nodes = vec![];
    for (record, selection) in graph_records.iter().zip(graph_selections) {
        let bytes = &workspace.attachments[&selection.record_hash].bytes;
        add(
            &mut budget.bytes,
            bytes.len().div_ceil(3) * 4,
            MAX_AGGREGATE_ORIGIN_BYTES,
        )?;
        add(&mut budget.bytes, 2048, MAX_AGGREGATE_ORIGIN_BYTES)?;
        for binding in &record.request.bindings {
            let source = run_material::resolve(workspace, &binding.event)?;
            charge_serialized_bounded(
                &mut budget,
                &(&binding.role, source),
                MAX_AGGREGATE_ORIGIN_BYTES,
            )?;
            budget.model(source)?;
            if let Some(origin) = &binding.origin {
                nodes.push((2, material_node(origin)));
            }
        }
        add(
            &mut budget.steps,
            record
                .request
                .request
                .steps
                .len()
                .checked_add(1)
                .ok_or(Error::TooLarge)?,
            MAX_STEPS,
        )?;
        nodes.extend(graph_nodes(&record.request.request).map(|n| (2, n)));
    }
    for root in &roots {
        match root {
            Root::Run { index, record } => {
                let target = run_material::resolve(workspace, &record.target)?;
                // Count the actual compact candidate shape without allocating
                // its envelope or cloning a rich source. Conservative reserves
                // cover the current CGP header and outer capsule field names.
                #[derive(Serialize)]
                struct CandidateDeclaration<'a> {
                    plan_revision: &'a str,
                    plan: &'a DesignPlan,
                }
                let candidate_bytes =
                    postcard::experimental::serialized_size(&CandidateDeclaration {
                        plan_revision: &record.plan_revision,
                        plan: &record.plan,
                    })
                    .map_err(|_| Error::TooLarge)?
                    .checked_add(64)
                    .filter(|n| *n <= MAX_CAPSULE_BYTES)
                    .ok_or(Error::TooLarge)?;
                add(
                    &mut budget.bytes,
                    candidate_bytes.div_ceil(3) * 4,
                    MAX_AGGREGATE_ORIGIN_BYTES,
                )?;
                add(&mut budget.bytes, 1024, MAX_AGGREGATE_ORIGIN_BYTES)?;
                charge_serialized_bounded(
                    &mut budget,
                    &(
                        1u16,
                        selections.get(*index),
                        &record.target,
                        &record.inputs,
                        &record.products,
                        target,
                    ),
                    MAX_AGGREGATE_ORIGIN_BYTES,
                )?;
                budget.plan(&record.plan)?;
                budget.model(target)?;
                nodes.extend(
                    origins(&record.plan.steps)?
                        .into_iter()
                        .map(|(depth, node)| (depth + 1, node)),
                );
            }
            Root::Derived { record, hash, .. } => {
                let bytes = &workspace.attachments[hash].bytes;
                // Charge every role-bound snapshot and descendant under the one
                // enclosing ledger BEFORE cloning any source or closed child.
                add(
                    &mut budget.bytes,
                    bytes.len().div_ceil(3) * 4,
                    MAX_AGGREGATE_ORIGIN_BYTES,
                )?;
                charge_serialized_bounded(
                    &mut budget,
                    &(6u16, &record.product),
                    MAX_AGGREGATE_ORIGIN_BYTES,
                )?;
                add(&mut budget.bytes, 1024, MAX_AGGREGATE_ORIGIN_BYTES)?;
                add(&mut budget.steps, 1, MAX_STEPS)?;
                if let Some(origin) = record.request.graph_origin() {
                    nodes.push((2, Pending::TopoGraph(std::borrow::Cow::Borrowed(origin))));
                }
                for binding in &record.request.sources {
                    let source = run_material::resolve(workspace, &binding.event)?;
                    charge_serialized_bounded(
                        &mut budget,
                        &(binding.role, source),
                        MAX_AGGREGATE_ORIGIN_BYTES,
                    )?;
                    budget.model(source)?;
                    if let crate::material::derivation::SourceOrigin::Saved(origin) =
                        &binding.origin
                    {
                        nodes.push((2, material_node(origin)));
                    }
                }
            }
        }
    }
    workspace_walk(workspace, nodes, budget)?;
    let mut result = Vec::with_capacity(roots.len());
    for root in roots {
        let origin = match root {
            Root::Run { index, record } => {
                let run_material::MaterialSelection::Run(selection) = &selections[index] else {
                    return Err(bad("root kind differs"));
                };
                let target = run_material::resolve(workspace, &record.target)?.clone();
                run_material::MaterialOrigin::Run(Capsule {
                    schema_version: 1,
                    selection: selection.clone(),
                    candidate: transfer::save_candidate(&Candidate::new(record.plan))?,
                    target,
                    target_event: record.target,
                    inputs: record.inputs,
                    products: record.products,
                })
            }
            Root::Derived {
                index,
                hash,
                record,
            } => {
                let run_material::MaterialSelection::Derived(product) = &selections[index] else {
                    return Err(bad("root kind differs"));
                };
                run_material::MaterialOrigin::Derived(crate::material::derivation::Capsule {
                    schema_version: 7,
                    product: product.clone(),
                    record_bytes: workspace.attachments[&hash].bytes.clone(),
                    source_snapshots: record
                        .request
                        .sources
                        .iter()
                        .map(|source| {
                            Ok(crate::material::derivation::SourceSnapshot {
                                role: source.role,
                                molecule: run_material::resolve(workspace, &source.event)?.clone(),
                            })
                        })
                        .collect::<Result<Vec<_>, Error>>()?,
                })
            }
        };
        result.push(origin);
    }
    // Check actual current serialized wrappers too; this cannot expand the
    // pre-copy allowance or grant another ancestry/replay budget.
    let mut graphs = Vec::with_capacity(graph_records.len());
    for (record, selection) in graph_records.into_iter().zip(graph_selections) {
        let mut snapshots = Vec::with_capacity(record.request.bindings.len());
        for b in record.request.bindings {
            snapshots.push(crate::cloning::topo::Input {
                role: b.role,
                molecule: run_material::resolve(workspace, &b.event)?.clone(),
            });
        }
        graphs.push(crate::cloning::topo::graph_history::Capsule {
            schema_version: 2,
            selection: selection.clone(),
            record_bytes: workspace.attachments[&selection.record_hash].bytes.clone(),
            source_snapshots: snapshots,
        });
    }
    native_origins_preflight(
        result
            .iter()
            .map(|o| match o {
                run_material::MaterialOrigin::Run(o) => NativeOriginRef::Run(o),
                run_material::MaterialOrigin::Derived(o) => NativeOriginRef::Derived(o),
            })
            .chain(graphs.iter().map(NativeOriginRef::TopoGraph)),
    )?;
    for origin in &result {
        origin.validate_for_workspace(workspace, origin.event())?;
    }
    validate_native_origins(workspace, graphs.iter().map(NativeOriginRef::TopoGraph))?;
    Ok(DocumentaryOrigins {
        context_revision: DocumentaryOrigins::revision(workspace, selections, graph_selections)?,
        materials: result,
        graphs,
    })
}

/// Workspace ownership only, safe inside workspace/run structural validation.
/// Does not call Workspace::validate/load_run (which would recurse back here),
/// replay science, deserialize material, or confer a current verdict.
fn attest_run(
    workspace: &Workspace,
    records: &BTreeMap<String, run_lineage::RunRecord>,
    origin: &Capsule,
    candidate: &Candidate,
) -> Result<(), Error> {
    let run = records
        .get(&origin.selection.run_id)
        .ok_or_else(|| bad("origin run is not retained in this workspace"))?;
    if run.plan_revision != candidate.plan_revision
        || crate::encoding::bounded_json::hash(&run.plan)?
            != crate::encoding::bounded_json::hash(&candidate.plan)?
        || run.target != origin.target_event
        || crate::encoding::bounded_json::hash(&run.inputs)?
            != crate::encoding::bounded_json::hash(&origin.inputs)?
        || crate::encoding::bounded_json::hash(&run.products)?
            != crate::encoding::bounded_json::hash(&origin.products)?
        || run_material::resolve(workspace, &run.target)? != &origin.target
    {
        return Err(bad("origin declaration differs from retained run/events"));
    }
    for (binding, input) in origin.inputs.iter().zip(&candidate.plan.inputs) {
        if run_material::resolve(workspace, &binding.event)? != &input.molecule {
            return Err(bad(
                "original input event no longer owns the declared snapshot",
            ));
        }
    }
    for product in &origin.products {
        run_material::resolve(
            workspace,
            &EventBinding {
                document_id: product.document_id.clone(),
                event_id: product.event_id.clone(),
                revision: product.revision.clone(),
            },
        )?;
    }
    let selected = run_material::resolve(workspace, &origin.selection.event)?;
    let product = &origin.products[origin.selection.step_index];
    let original = workspace
        .revisions
        .get(&product.revision)
        .ok_or_else(|| bad("origin product revision is unavailable"))?;
    if !cloning_outputs::same_reference(selected, original)
        || !run_material::name_only_ancestors(
            workspace,
            &origin.selection.event.event_id,
            selected,
        )?
        .contains(product.event_id.as_str())
    {
        return Err(bad(
            "selected saved event is not a name-only descendant of the origin product",
        ));
    }
    Ok(())
}
#[cfg(not(target_arch = "wasm32"))]
fn workspace_walk(
    workspace: &Workspace,
    nodes: Vec<(usize, Pending<'_>)>,
    budget: Budget,
) -> Result<(), Error> {
    // Reject the complete mixed declaration under one ledger before loading or
    // hashing retained owner records. The second pass only performs attestation;
    // it cannot introduce children or grant another ancestry allowance.
    let mut checked = Budget::default();
    checked.bytes = budget.bytes;
    checked.steps = budget.steps;
    checked.bases = budget.bases;
    checked.inputs = budget.inputs;
    let borrowed = nodes
        .iter()
        .map(|(depth, node)| {
            (
                *depth,
                match node {
                    Pending::Run(origin) => {
                        Pending::Run(std::borrow::Cow::Borrowed(origin.as_ref()))
                    }
                    Pending::Derived(origin) => {
                        Pending::Derived(std::borrow::Cow::Borrowed(origin.as_ref()))
                    }
                    Pending::DerivedRecord(record) => {
                        Pending::DerivedRecord(std::borrow::Cow::Borrowed(record.as_ref()))
                    }
                    Pending::TopoGraph(origin) => {
                        Pending::TopoGraph(std::borrow::Cow::Borrowed(origin.as_ref()))
                    }
                    Pending::TopoGraphRecord(record) => {
                        Pending::TopoGraphRecord(std::borrow::Cow::Borrowed(record.as_ref()))
                    }
                },
            )
        })
        .collect();
    walk(
        borrowed,
        checked,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )?;
    let mut records = BTreeMap::new();
    for attachment in workspace
        .attachments
        .values()
        .filter(|a| a.kind == run_lineage::WORKSPACE_ATTACHMENT_KIND)
    {
        let run = run_lineage::load_run_record(&attachment.bytes)?;
        if records.insert(run.run_id.clone(), run).is_some() {
            return Err(bad("duplicate retained origin run"));
        }
    }
    walk(
        nodes,
        budget,
        |origin, candidate| attest_run(workspace, &records, origin, candidate),
        |record, source| {
            crate::material::derivation::attest_record_shallow(workspace, record, source)
        },
        |record, snapshots| {
            crate::cloning::topo::graph_history::attest_record_shallow(workspace, record, snapshots)
        },
        None,
    )
}
/// Attest native origins carried by editable operations without pretending their
/// enclosing draft already has a bound target. The same mixed-origin walker
/// admits all nested run, derivation and TOPO graph roots under one ledger.
/// Source membership, ordering and complete plan admission remain caller-owned;
/// resolved plans must still pass `validate_plan_origins` before materialization.
#[cfg(not(target_arch = "wasm32"))]
pub fn validate_operations_origins(
    workspace: &Workspace,
    operations: &[Operation],
) -> Result<(), Error> {
    let nodes = origins(operations)?;
    if nodes.is_empty() {
        return Ok(());
    }
    let mut budget = Budget::default();
    add(&mut budget.steps, operations.len(), MAX_STEPS)?;
    for operation in operations {
        budget.operation_resources(operation)?;
    }
    workspace_walk(workspace, nodes, budget)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn validate_plan_origins(workspace: &Workspace, plan: &DesignPlan) -> Result<(), Error> {
    if origins(&plan.steps)?.is_empty() {
        return Ok(());
    }
    let mut budget = Budget::default();
    budget.plan(plan)?;
    let nodes = origins(&plan.steps)?;
    workspace_walk(workspace, nodes, budget)
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn validate_run_capsule_origins(
    workspace: &Workspace,
    origin: &Capsule,
) -> Result<(), Error> {
    workspace_walk(
        workspace,
        vec![(1, Pending::Run(std::borrow::Cow::Borrowed(origin)))],
        Budget::default(),
    )
}

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn validate_derived_request_origins(
    workspace: &Workspace,
    request: &crate::material::derivation::Request,
) -> Result<(), Error> {
    request.validate_shallow()?;
    let mut budget = Budget::default();
    charge_serialized(&mut budget, request)?;
    let mut nodes = vec![];
    if let Some(origin) = request.graph_origin() {
        nodes.push((2, Pending::TopoGraph(std::borrow::Cow::Borrowed(origin))));
    }
    for binding in &request.sources {
        let source = run_material::resolve(workspace, &binding.event)?;
        budget.model(source)?;
        if let crate::material::derivation::SourceOrigin::Saved(origin) = &binding.origin {
            if origin.event() != &binding.event {
                return Err(bad(
                    "derived request origin names another exact source event",
                ));
            }
            nodes.push((2, material_node(origin)));
        }
    }
    workspace_walk(workspace, nodes, budget)
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn validate_derived_capsule_origins(
    workspace: &Workspace,
    origin: &crate::material::derivation::Capsule,
) -> Result<(), Error> {
    workspace_walk(
        workspace,
        vec![(1, Pending::Derived(std::borrow::Cow::Borrowed(origin)))],
        Budget::default(),
    )
}
/// Attestation can visit current nested plans without another recursive decoder or
/// per-generation budget. The initial bytes are an origin's candidate envelope.
pub fn visit_candidate_plans(
    first: &[u8],
    mut visit: impl FnMut(&Candidate) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut budget = Budget::default();
    if first.len() > MAX_CAPSULE_BYTES {
        return Err(Error::TooLarge);
    }
    add(&mut budget.bytes, first.len(), MAX_AGGREGATE_ORIGIN_BYTES)?;
    let candidate = transfer::decode_candidate_shallow(first)?;
    budget.plan(&candidate.plan)?;
    visit(&candidate)?;
    let nodes = origins(&candidate.plan.steps)?
        .into_iter()
        .map(|(depth, node)| (depth + 1, node))
        .collect();
    walk(
        nodes,
        budget,
        |_, candidate| visit(candidate),
        |_, _| Ok(()),
        |_, _| Ok(()),
        None,
    )
}

struct Bounded(Vec<u8>);
impl Write for Bounded {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > MAX_REPORT_BYTES.saturating_sub(self.0.len()) {
            return Err(std::io::Error::other("saved material report exceeds32MiB"));
        }
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl ReplayEvidence {
    /// Decodes one bounded documentary report. It is never a material receipt.
    pub fn decode_report(&self) -> Result<VerificationReport, Error> {
        if self.current_report.len() > MAX_REPORT_BYTES {
            return Err(Error::TooLarge);
        }
        serde_json::from_slice(&self.current_report)
            .map_err(|_| bad("invalid documentary origin report"))
    }
    pub fn validate_documentary(&self) -> Result<(), Error> {
        self.origin.validate_documentary()?;
        if !digest(&self.material_revision) {
            return Err(bad("invalid material revision summary"));
        }
        let report = self.decode_report()?;
        report.validate_documentary()?;
        let mut bases = 0;
        for product in report.steps.iter().filter_map(|step| step.product.as_ref()) {
            add(&mut bases, product.sequence.len(), 32_000_000)?;
            collagene_model::bounds::model_preflight(&[product])?;
            product.validate()?;
        }
        let candidate = transfer::decode_candidate_shallow(&self.origin.candidate)?;
        report.validate_for_plan(&candidate.plan)?;
        if report.plan_revision != candidate.plan_revision
            || report.target_revision != self.origin.target_event.revision
            || report.status == Status::Invalid
            || report.steps.len() != self.origin.products.len()
            || !report
                .steps
                .iter()
                .zip(&self.origin.products)
                .all(|(step, binding)| {
                    step.state == crate::verification::evidence::StepState::Reconstructed
                        && step
                            .product
                            .as_ref()
                            .is_some_and(|product| product.revision() == binding.revision)
                })
            || report.engine_version.is_empty()
            || report.engine_version.len() > 128
        {
            return Err(bad("documentary origin report binding changed"));
        }
        Ok(())
    }
}

pub(crate) struct Replayed {
    pub retained: Option<crate::material::run::RetainedReplay>,
    pub reference: Molecule,
    pub tracked: TrackedDuplex,
    pub evidence: ReplayEvidence,
    pub incomplete: bool,
}
/// Native operation implementation: every use performs a new scoped evaluation.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn replay(origin: &Capsule, source: &Molecule) -> Result<Replayed, Error> {
    replay_native(origin, source, None)
}
/// Retained run receipts are produced by the same pass that proves tracked state.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn replay_scoped(
    origin: &Capsule,
    source: &Molecule,
    replay: &mut crate::verification::replay_budget::ReplayBudget<'_>,
    trace: Option<crate::verification::ancestry::TraceBudget>,
) -> Result<Replayed, Error> {
    replay_native(origin, source, Some((replay, trace)))
}
#[cfg(not(target_arch = "wasm32"))]
fn replay_native(
    origin: &Capsule,
    source: &Molecule,
    capture: Option<(
        &mut crate::verification::replay_budget::ReplayBudget<'_>,
        Option<crate::verification::ancestry::TraceBudget>,
    )>,
) -> Result<Replayed, Error> {
    origin.validate_documentary()?;
    if source.revision() != origin.selection.event.revision {
        return Err(Error::Format(
            "saved material recipe: selected outer source revision changed".into(),
        ));
    }
    let candidate = transfer::decode_candidate_shallow(&origin.candidate)?;
    let binding = crate::verification::ancestry::OriginBinding::Run {
        selection: origin.selection.clone(),
        plan_revision: candidate.plan.revision(),
        target_event: origin.target_event.clone(),
        inputs: origin.inputs.clone(),
        products: origin.products.clone(),
    };
    let evaluation = match capture {
        Some((replay, trace_budget)) => {
            let run = |scope: &mut crate::verification::replay_budget::ReplayBudget<'_>| {
                Ok(match trace_budget {
                    Some(budget) => verification::engine::verify_with_tracked_ancestry_budget(
                        &candidate.plan,
                        &origin.target,
                        scope,
                        budget,
                    ),
                    None => verification::engine::verify_with_tracked_scoped(
                        &candidate.plan,
                        &origin.target,
                        scope,
                    ),
                })
            };
            if replay.is_shared_job() {
                run(replay)?
            } else {
                replay.nested_local(run)?
            }
        }
        None => verification::engine::verify_with_tracked(&candidate.plan, &origin.target),
    };
    let verification::engine::Evaluation {
        mut report,
        tracked: mut states,
        trace,
        ..
    } = evaluation;
    report.validate_documentary()?;
    report.validate_for_plan(&candidate.plan)?;
    if report.status == Status::Invalid
        || report.steps.len() != origin.products.len()
        || !report
            .steps
            .iter()
            .zip(&origin.products)
            .all(|(step, binding)| {
                step.state == crate::verification::evidence::StepState::Reconstructed
                    && step
                        .product
                        .as_ref()
                        .is_some_and(|product| product.revision() == binding.revision)
            })
    {
        return Err(bad(
            "origin no longer reconstructs its complete recorded product set against its own target",
        ));
    }
    let product = report
        .product(origin.selection.step_index)
        .ok_or_else(|| bad("selected original step has no reconstructed product"))?;
    if !cloning_outputs::same_reference(source, product) {
        return Err(Error::Format(
            "saved material recipe: outer source differs from freshly reconstructed origin material".into(),
        ));
    }
    let tracked = states
        .get_mut(origin.selection.step_index)
        .and_then(Option::take)
        .ok_or_else(|| bad("selected origin has no reusable physical strand/modification state"))?;
    tracked.validate()?;
    let material_revision = tracked.summary()?.state_revision;
    let incomplete = report.status == Status::Incomplete;
    let mut writer = Bounded(Vec::new());
    serde_json::to_writer(&mut writer, &report).map_err(|_| Error::TooLarge)?;
    // The complete documentary report is already retained. Move the actual
    // admitted native model into its private receipt rather than copying it.
    let actual = trace.as_ref().map(|_| {
        report.steps[origin.selection.step_index]
            .product
            .take()
            .expect("validated selected native product")
    });
    Ok(Replayed {
        retained: trace.map(|trace| crate::material::run::RetainedReplay {
            binding,
            trace,
            selected_step: origin.selection.step_index,
            actual_reference: actual,
        }),
        reference: source.clone(),
        tracked,
        incomplete,
        evidence: ReplayEvidence {
            origin: origin.clone(),
            current_report: writer.0,
            material_revision,
        },
    })
}

#[cfg(test)]
mod scoped_replay_tests {
    use super::*;
    use crate::{
        chemistry::{Strand, tracked_duplex::CleavageBudget},
        documents::workspace::Workspace,
        material::{lineage::InputEventBinding, outputs},
        planning::plan::{Operation, PlanInput, Source},
        sequence::analysis::{ExactSearchBudget, Primer},
        verification::replay_budget::ReplayBudget,
    };
    use collagene_model::Topology;

    fn event(workspace: &Workspace, index: usize) -> EventBinding {
        let document = &workspace.documents[index];
        EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event.clone().unwrap(),
            revision: document.head.clone(),
        }
    }

    #[test]
    fn nested_saved_run_charges_one_qc_ledger_without_ancestry_capture() {
        let source = Molecule::dna("template", "ACGACCCCGGGGTAAC", Topology::Linear).unwrap();
        let target =
            Molecule::dna("independent target", "ACGACCCCGGGGTAAC", Topology::Linear).unwrap();
        let plan = DesignPlan {
            standard: None,
            name: "saved exact PCR".into(),
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "original".into(),
                revision: source.revision(),
                molecule: source.clone(),
            }],
            steps: vec![Operation::Pcr {
                binding: None,
                template: Source::Input("original".into()),
                forward: Primer::new("forward", "ACGACCCC", "").unwrap(),
                reverse: Primer::new("reverse", "GTTACCCC", "").unwrap(),
                template_strand: Strand::Top,

                parental_template_treatment: None,
            }],
        };
        let workspace =
            Workspace::from_documents("native saved run", vec![source, target], 1).unwrap();
        let commit = outputs::finalize(
            &workspace,
            &plan,
            event(&workspace, 1),
            vec![InputEventBinding {
                input_id: "original".into(),
                event: event(&workspace, 0),
            }],
            &outputs::Options {
                name: "saved PCR".into(),
                save_primers: false,
                show_prepared: false,
                allow_incomplete: true,
            },
        )
        .unwrap();
        let selected = crate::material::run::Selection {
            run_id: commit.receipt.run.run_id,
            step_index: 0,
            event: commit.receipt.construct,
        };
        let origin = capsule(&commit.workspace, &selected).unwrap();
        let saved = commit
            .workspace
            .head(&selected.event.document_id)
            .unwrap()
            .clone();
        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut baseline = ReplayBudget::shared_job(&mut cleavage);
        let fresh = replay_scoped(&origin, &saved, &mut baseline, None).unwrap();
        assert_eq!(fresh.reference, saved);
        assert!(fresh.retained.is_none());
        let work = baseline.pcr_used();
        assert!(work > 0);

        let mut cleavage = CleavageBudget::new(100_000_000).unwrap();
        let mut shared = ReplayBudget::shared_job(&mut cleavage);
        shared.pcr = ExactSearchBudget::new(work + work / 2).unwrap();
        assert!(replay_scoped(&origin, &saved, &mut shared, None).is_ok());
        assert_eq!(shared.pcr_used(), work);
        assert!(replay_scoped(&origin, &saved, &mut shared, None).is_err());
        assert!(shared.exhausted());
        let charged = shared.pcr_used();
        assert!(replay_scoped(&origin, &saved, &mut shared, None).is_err());
        assert_eq!(shared.pcr_used(), charged);
        // Ordinary replay still owns the original independent native scope.
        assert!(replay(&origin, &saved).is_ok());
    }
}

#[cfg(test)]
mod admission_tests;

/// Borrowed documentary facts emitted by the canonical mixed-family decoder.
/// Callbacks never receive material authority and may retain compact identities
/// only after their own output admission. All native package bounds still apply.
pub(crate) trait DocumentaryVisitor {
    fn run(&mut self, origin: &Capsule, candidate: &Candidate) -> Result<(), Error>;
    fn derived(
        &mut self,
        origin: Option<&crate::material::derivation::Capsule>,
        record: &crate::material::derivation::Record,
    ) -> Result<(), Error>;
    fn graph(
        &mut self,
        origin: Option<&crate::cloning::topo::graph_history::Capsule>,
        record: &crate::cloning::topo::graph_history::Record,
    ) -> Result<(), Error>;
}

pub(crate) fn visit_documentary(
    origin: &run_material::MaterialOrigin,
    visitor: &mut dyn DocumentaryVisitor,
) -> Result<(), Error> {
    walk(
        vec![(1, material_node(origin))],
        Budget::default(),
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _| Ok(()),
        Some(visitor),
    )
}

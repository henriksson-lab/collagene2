//! Compact facts collected from the SAME admitted mixed-family native walk.
use super::*;
use crate::{
    cloning::topo,
    documents::transfer::Candidate,
    material::{
        derivation,
        lineage::{InputEventBinding, ProductBinding},
    },
    planning::plan::{Operation, Source},
};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
const MAX_INDEX_NODES: usize = 4096;
const MAX_INDEX_EDGES: usize = 16384;
const MAX_INDEX_BYTES: usize = 4 << 20;
#[derive(Clone, Serialize)]
pub(super) struct IndexedNode {
    pub identity: Identity,
    pub title: String,
    pub operation: Option<String>,
    pub recorded: Option<Recorded>,
}
#[derive(Clone, Serialize)]
pub(super) struct IndexedEdge {
    pub parent: String,
    pub relation: Relation,
}
pub(super) struct Index<'a> {
    workspace: &'a Workspace,
    events: BTreeMap<&'a str, &'a crate::documents::workspace::RevisionEvent>,
    runs: BTreeMap<String, Recorded>,
    pub nodes: BTreeMap<String, IndexedNode>,
    pub edges: BTreeMap<String, Vec<IndexedEdge>>,
    bytes: usize,
    edge_count: usize,
    edge_keys: BTreeSet<String>,
}
impl<'a> Index<'a> {
    pub fn new(workspace: &'a Workspace) -> Result<Self, Error> {
        let mut runs = BTreeMap::new();
        let mut metadata_bytes = 0usize;
        let mut retained_metadata = 0usize;
        // One canonical record-loader pass; never load/parse a run anew for each
        // source occurrence, and never decode a capsule outside its own walker.
        for attachment in workspace
            .attachments
            .values()
            .filter(|a| a.kind == lineage::WORKSPACE_ATTACHMENT_KIND)
        {
            metadata_bytes = metadata_bytes
                .checked_add(attachment.bytes.len())
                .filter(|n| *n <= 32 << 20)
                .ok_or(Error::TooLarge)?;
            let record = lineage::load_run_record_receipt(&attachment.bytes)?;
            let size = serialized_size(
                &(
                    &record.run_id,
                    &record.assessment.engine_version,
                    record.assessment.status,
                ),
                1 << 20,
            )?;
            retained_metadata = retained_metadata
                .checked_add(size)
                .filter(|n| *n <= 1 << 20)
                .ok_or(Error::TooLarge)?;
            if runs
                .insert(
                    record.run_id,
                    Recorded::Run {
                        engine_version: record.assessment.engine_version,
                        status: record.assessment.status,
                    },
                )
                .is_some()
            {
                return Err(bad("duplicate run metadata identity"));
            }
        }
        Ok(Self {
            workspace,
            events: workspace
                .history
                .iter()
                .map(|e| (e.id.as_str(), e))
                .collect(),
            runs,
            nodes: BTreeMap::new(),
            edges: BTreeMap::new(),
            bytes: 0,
            edge_count: 0,
            edge_keys: BTreeSet::new(),
        })
    }
    fn charge(&mut self, value: &impl Serialize) -> Result<(), Error> {
        let size = serialized_size(value, MAX_INDEX_BYTES)?;
        self.bytes = self
            .bytes
            .checked_add(size)
            .filter(|n| *n <= MAX_INDEX_BYTES)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    fn title(&self, event: &EventBinding) -> Result<String, Error> {
        let actual = self
            .events
            .get(event.event_id.as_str())
            .ok_or_else(|| bad("route operand event unavailable"))?;
        if actual.document_id != event.document_id || actual.revision != event.revision {
            return Err(bad("route operand event binding changed"));
        }
        Ok(self
            .workspace
            .revisions
            .get(&event.revision)
            .ok_or_else(|| bad("route operand model unavailable"))?
            .name
            .clone())
    }
    fn node(
        &mut self,
        identity: Identity,
        title: String,
        operation: Option<String>,
        recorded: Option<Recorded>,
    ) -> Result<String, Error> {
        identity.validate()?;
        let key = identity.key()?;
        let next = IndexedNode {
            identity,
            title,
            operation,
            recorded,
        };
        if let Some(old) = self.nodes.get(&key) {
            if bounded_json::hash(old)? != bounded_json::hash(&next)? {
                return Err(bad("same exact route identity acquired conflicting facts"));
            }
            return Ok(key);
        }
        if self.nodes.len() == MAX_INDEX_NODES {
            return Err(Error::TooLarge);
        }
        self.charge(&next)?;
        self.nodes.insert(key.clone(), next);
        Ok(key)
    }
    fn edge(&mut self, child: &str, parent: String, relation: Relation) -> Result<(), Error> {
        let key = bounded_json::hash(&(child, &parent, &relation))?;
        if self.edge_keys.contains(&key) {
            return Ok(());
        }
        if self.edge_count == MAX_INDEX_EDGES {
            return Err(Error::TooLarge);
        }
        let edge = IndexedEdge { parent, relation };
        self.charge(&edge)?;
        self.edges.entry(child.into()).or_default().push(edge);
        self.edge_count += 1;
        self.edge_keys.insert(key);
        Ok(())
    }
    fn original(&mut self, event: &EventBinding) -> Result<String, Error> {
        self.node(
            Identity::OriginalOperand {
                event: event.clone(),
            },
            self.title(event)?,
            None,
            None,
        )
    }
    fn selected(&mut self, selection: &MaterialSelection) -> Result<String, Error> {
        self.node(
            Identity::SelectedMaterial {
                selection: selection.clone(),
            },
            self.title(selection.event())?,
            None,
            None,
        )
    }
    fn run_identity(
        run_id: &str,
        revision: &str,
        step: usize,
        products: &[ProductBinding],
    ) -> Result<Identity, Error> {
        let product = products
            .get(step)
            .ok_or_else(|| bad("route selected step product unavailable"))?;
        Ok(Identity::RunStep {
            run_id: run_id.into(),
            plan_revision: revision.into(),
            step_index: step,
            event: EventBinding {
                document_id: product.document_id.clone(),
                event_id: product.event_id.clone(),
                revision: product.revision.clone(),
            },
        })
    }
    fn operand(
        &mut self,
        source: &Source,
        run_id: &str,
        plan_revision: &str,
        bindings: &[InputEventBinding],
        products: &[ProductBinding],
    ) -> Result<String, Error> {
        match source {
            Source::Input(id) => {
                let binding = bindings
                    .iter()
                    .find(|b| b.input_id == *id)
                    .ok_or_else(|| bad("route input binding missing"))?;
                self.original(&binding.event)
            }
            Source::Step(step) => Self::run_identity(run_id, plan_revision, *step, products)?.key(),
        }
    }
    fn graph_materials(&mut self, child: &str, request: &topo::Request) -> Result<(), Error> {
        for (index, material) in request.recipe.materials.iter().enumerate() {
            if let topo::MaterialRecipe::SavedGraph {
                material_id,
                origin,
            } = material
            {
                let parent = Identity::SavedGraph {
                    selection: origin.selection.clone(),
                }
                .key()?;
                self.edge(
                    child,
                    parent,
                    Relation::SavedGraph {
                        material_index: index,
                        material_id: material_id.clone(),
                    },
                )?;
            }
        }
        Ok(())
    }
    fn operation_edges(
        &mut self,
        child: &str,
        operation: &Operation,
        index: usize,
        run_id: &str,
        revision: &str,
        bindings: &[InputEventBinding],
        products: &[ProductBinding],
    ) -> Result<(), Error> {
        // A saved reconstruction has a selected native recipe as its source.
        // Its template Input is an exact presentation binding, not a second
        // independent stock or an implicit traversal through history parents.
        let origin = match operation {
            Operation::ReconstructRunProduct { origin, .. } => {
                Some(MaterialSelection::Run(origin.selection.clone()))
            }
            Operation::ReconstructMaterial { origin, .. } => {
                Some(MaterialSelection::Derived(origin.product.clone()))
            }
            _ => None,
        };
        if let Some(selection) = origin {
            let parent = self.selected(&selection)?;
            let role = match operation {
                Operation::ReconstructRunProduct {
                    template: Source::Input(id),
                    ..
                }
                | Operation::ReconstructMaterial {
                    template: Source::Input(id),
                    ..
                } => Some(id.clone()),
                _ => None,
            };
            return self.edge(
                child,
                parent,
                Relation::RunOperand {
                    step_index: index,
                    operand_index: 0,
                    role,
                },
            );
        }
        for (ordinal, source) in operation.sources().into_iter().enumerate() {
            let role = match operation {
                Operation::Topo { sources, .. }
                | Operation::CheckedTopo { sources, .. }
                | Operation::TopoActions { sources, .. }
                | Operation::MultiSiteRecombineReference { sources, .. }
                | Operation::PhysicalRecombine { sources, .. } => {
                    sources.get(ordinal).map(|s| s.role.clone())
                }
                _ => match source {
                    Source::Input(id) => Some(id.clone()),
                    Source::Step(_) => None,
                },
            };
            let parent = self.operand(source, run_id, revision, bindings, products)?;
            self.edge(
                child,
                parent,
                Relation::RunOperand {
                    step_index: index,
                    operand_index: ordinal,
                    role,
                },
            )?;
        }
        match operation {
            Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                self.graph_materials(child, request)?
            }
            Operation::TopoActions { request, .. } => {
                self.graph_materials(child, &request.preparation)?
            }
            _ => {}
        }
        Ok(())
    }
}
impl capsule::DocumentaryVisitor for Index<'_> {
    fn run(&mut self, origin: &capsule::Capsule, candidate: &Candidate) -> Result<(), Error> {
        let selection = MaterialSelection::Run(origin.selection.clone());
        let root = self.selected(&selection)?;
        let recorded = self
            .runs
            .get(&origin.selection.run_id)
            .ok_or_else(|| bad("retained run assessment unavailable"))?
            .clone();
        for (index, operation) in candidate.plan.steps.iter().enumerate() {
            let identity = Self::run_identity(
                &origin.selection.run_id,
                &candidate.plan_revision,
                index,
                &origin.products,
            )?;
            let child = self.node(
                identity,
                candidate.plan.name.clone(),
                Some(operation_label(operation).into()),
                Some(recorded.clone()),
            )?;
            self.operation_edges(
                &child,
                operation,
                index,
                &origin.selection.run_id,
                &candidate.plan_revision,
                &origin.inputs,
                &origin.products,
            )?;
        }
        let parent = Self::run_identity(
            &origin.selection.run_id,
            &candidate.plan_revision,
            origin.selection.step_index,
            &origin.products,
        )?
        .key()?;
        self.edge(&root, parent, Relation::SelectedProduct)?;
        Ok(())
    }
    fn derived(
        &mut self,
        _origin: Option<&derivation::Capsule>,
        record: &derivation::Record,
    ) -> Result<(), Error> {
        let root = self.selected(&MaterialSelection::Derived(record.product.clone()))?;
        let child = self.node(
            Identity::Derived {
                event: record.product.clone(),
                context_revision: record.context_revision.clone(),
            },
            record.request.name.clone(),
            Some(derivation_label(&record.request.derivation).into()),
            Some(Recorded::Derivation {
                engine_version: record.engine_version.clone(),
                scientific_engine: record.scientific_engine.clone(),
                incomplete: record.incomplete,
            }),
        )?;
        self.edge(&root, child.clone(), Relation::SelectedProduct)?;
        if let derivation::Derivation::TopoGraphComponent {
            origin, selection, ..
        } = &record.request.derivation
        {
            self.edge(
                &child,
                Identity::SavedGraph {
                    selection: origin.selection.clone(),
                }
                .key()?,
                Relation::GraphComponent {
                    component: selection.component,
                    reference_seed: selection.reference_seed,
                },
            )?;
        }
        for (index, source) in record.request.sources.iter().enumerate() {
            let parent = match &source.origin {
                derivation::SourceOrigin::OriginalReference => self.original(&source.event)?,
                derivation::SourceOrigin::Saved(origin) => self.selected(&origin.selection())?,
            };
            self.edge(
                &child,
                parent,
                Relation::DerivedOperand {
                    source_index: index,
                    role: source.role,
                },
            )?;
        }
        Ok(())
    }
    fn graph(
        &mut self,
        origin: Option<&topo::graph_history::Capsule>,
        record: &topo::graph_history::Record,
    ) -> Result<(), Error> {
        let origin =
            origin.ok_or_else(|| bad("retained graph selection missing from native route"))?;
        let child = self.node(
            Identity::SavedGraph {
                selection: origin.selection.clone(),
            },
            record.request.name.clone(),
            Some("Saved TOPO graph".into()),
            Some(Recorded::Graph {
                engine_version: record.engine_version.clone(),
                scientific_engine: record.scientific_engine.clone(),
                incomplete: record.incomplete,
            }),
        )?;
        // Native graph bindings are typed declared dependencies. No claim that
        // every template atom appears in the selected final contour is made.
        for (index, binding) in record.request.bindings.iter().enumerate() {
            let parent = match &binding.origin {
                Some(origin) => self.selected(&origin.selection())?,
                None => self.original(&binding.event)?,
            };
            self.edge(
                &child,
                parent,
                Relation::GraphBinding {
                    binding_index: index,
                    role: binding.role.clone(),
                },
            )?;
        }
        self.graph_materials(&child, &record.request.request)
    }
}
fn derivation_label(value: &derivation::Derivation) -> &'static str {
    match value {
        derivation::Derivation::TopoGraphComponent { .. } => "Saved TOPO graph component",
        derivation::Derivation::ExactPcr { .. } => "Exact PCR",
        derivation::Derivation::MismatchPcr { .. } => "Mismatch PCR",
        derivation::Derivation::CatalogDigest { .. } => "Catalogue digest",
        derivation::Derivation::EndRepair { .. } => "End repair",
        derivation::Derivation::OverlapExtensionPcr { .. } => "Overlap-extension PCR",
        derivation::Derivation::TerminalProcessing { .. } => "Terminal processing",
        derivation::Derivation::AnnealedOligos { .. } => "Oligo annealing",
    }
}
fn operation_label(value: &Operation) -> &'static str {
    match value {
        Operation::Pcr { .. } => "Exact PCR",
        Operation::Overlap { .. } => "Reference overlap",
        Operation::Digest { .. } => "Digest",
        Operation::TreatEnds { .. } => "End treatment",
        Operation::Ligate { .. } => "Ligation",
        Operation::PcrWithMismatches { .. } => "Mismatch PCR",
        Operation::GoldenGate { .. } => "Golden Gate",
        Operation::RepairEnds { .. } => "End repair",
        Operation::AnnealOligos { .. } => "Oligo annealing",
        Operation::Tail3Prime { .. } => "3′ tailing",
        Operation::ProfiledOverlap { .. } => "Profiled reference overlap",
        Operation::DeclareSourceModifications { .. } => "Original generation declaration",
        Operation::CheckedDigest { .. } => "Checked digest",
        Operation::RecombineReference { .. } => "Two-parent reference exchange",
        Operation::Topo { .. } => "TOPO graph",
        Operation::CheckedTopo { .. } => "Checked TOPO graph",
        Operation::DeclareSourceTermini { .. } => "Original termini declaration",
        Operation::CatalogDigest { .. } => "Catalogue digest",
        Operation::StagedDigest { .. } => "Staged digest",
        Operation::SelectedGoldenGate { .. } => "Selected Golden Gate",
        Operation::TopoActions { .. } => "TOPO actions",
        Operation::MultiSiteRecombineReference { .. } => "Multi-parent reference exchange",
        Operation::ReconstructRunProduct { .. } => "Reconstruct saved run product",
        Operation::OverlapExtension { .. } => "Reciprocal polymerase extension",
        Operation::HomologyAssembly { .. } => "Homology assembly",
        Operation::ResectThreePrime { .. } => "3′ resection",
        Operation::HomologyAnnealing { .. } => "Homology annealing",
        Operation::ReconstructMaterial { .. } => "Reconstruct saved derivation",
        Operation::PhysicalRecombine { .. } => "Completed physical recombination",
    }
}

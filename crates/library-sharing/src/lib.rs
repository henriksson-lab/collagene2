//! Nonmutating selected-document publication, never a whole-workspace fallback.
//! Native immutable events, run declarations and origin capsules remain exact.
//! This module computes documentary dependency scope, not scientific authority.
#[cfg(not(target_arch = "wasm32"))]
mod digest_setup_closure;
pub mod import;
#[cfg(not(target_arch = "wasm32"))]
mod material_derivation_closure;
#[cfg(not(target_arch = "wasm32"))]
pub mod original_sources;
#[cfg(not(target_arch = "wasm32"))]
mod sbol_source;
pub mod sbol_subset;
pub const SBOL_SOURCE_ATTACHMENT_KIND: &str = "sbol-design-exchange-v1";
pub mod service;
#[cfg(not(target_arch = "wasm32"))]
pub mod workflow_sources;

use collagene_core::{
    documents::workspace::{self, Workspace, WorkspaceDocument},
    material::lineage::{self as run_lineage, EventBinding, ProductBinding},
    planning::plan::Operation,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
pub const ENGINE_VERSION: &str = "library-document-closure-7";
const MAX_REFERENCE_EDGES: usize = 1_000_000;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("native workspace validation: {0}")]
    Native(#[from] collagene_model::Error),
    #[error("selected native document/head/event does not match")]
    Selection,
    #[error("unsupported attachment reference contract: {0}")]
    UnsupportedAttachment(String),
    #[error("selected original source cannot be safely published: {0}")]
    OriginalSource(&'static str),
    #[error("selected SBOL source cannot be safely published: {0}")]
    SbolSource(&'static str),
    #[error("unresolved native publication dependency: {0}")]
    Unresolved(&'static str),
    #[error("publication dependency limits exceeded")]
    TooLarge,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Selection {
    pub document_id: String,
    pub revision: String,
    pub head_event: Option<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HeadPin {
    pub revision: String,
    pub head_event: Option<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Omitted {
    pub documents: usize,
    pub revisions: usize,
    pub events: usize,
    pub candidates: usize,
    pub attachments: usize,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inventory {
    pub engine_version: String,
    pub selection: Selection,
    pub documents: BTreeSet<String>,
    pub revisions: BTreeSet<String>,
    pub events: BTreeSet<String>,
    pub candidates: BTreeSet<String>,
    pub attachments: BTreeSet<String>,
    pub document_heads: BTreeMap<String, HeadPin>,
    pub omitted: Omitted,
}
pub struct Export {
    pub workspace: Workspace,
    pub archive: Vec<u8>,
    pub inventory: Inventory,
}
/// Encoding can be offloaded to an existing browser/native workspace worker.
pub struct Projection {
    pub workspace: Workspace,
    pub inventory: Inventory,
}

/// The supported run schema has self-contained plans. Standalone candidate
/// proposals and workspace UI state are not required foreign keys of a plasmid.
#[cfg(not(target_arch = "wasm32"))]
fn workspace_only(kind: &str) -> bool {
    // Coordinates currently have no sequence/event association. Retain them in
    // whole-workspace backups, but never infer plasmid ownership from their bytes.
    collagene_core::protein::structure::source_format(kind).is_some()
        || kind == collagene_core::cloning::assembly::library_history::ACTIVE_DRAFT_KIND
        || kind == collagene_core::cloning::golden_gate::domestication::preparation::REVIEW_EVIDENCE_KIND
        || kind == collagene_core::documents::workflow_session::ATTACHMENT_KIND
        || kind == collagene_core::output::layout::KIND
        || kind == collagene_core::output::quantities::KIND
        || kind == collagene_core::planning::combinatorial::batch::KIND
        || kind == collagene_core::planning::combinatorial::release::KIND
        || matches!(
            kind,
            "cloning-output-visibility-v1"
            | collagene_core::formats::oligos::TABLE_KIND
            | "restriction-enzyme-sets-v1"
            | collagene_core::cloning::assembly::library_history::KIND
            // Named working designs, unfinished primer text and visibility
            // preferences produce no immutable plasmid/run event themselves.
            | "assembly-design-v1"
            | "primer-pair-draft-v2"
            | "annotation-display-v1"
            | "feature-library-v1"
            | "lab-library-bindings-v1"
            | "lab-library-branches-v1"
        )
}
#[cfg(not(target_arch = "wasm32"))]
fn run_evidence(kind: &str) -> bool {
    matches!(
        kind,
        collagene_core::material::reference_evidence::KIND
            | collagene_core::material::physical_evidence::KIND
    )
}
// Explicit known-schema index projections. The original Workspace::validate
// checks complete run/evidence schemas before these borrowed-size indexes exist.
#[derive(Deserialize)]
struct RunIndex {
    run_id: String,
    products: Vec<ProductBinding>,
}
#[derive(Deserialize)]
struct EvidenceOwner {
    run_id: String,
}

struct Graph<'a> {
    source: &'a Workspace,
    events: BTreeMap<&'a str, &'a workspace::RevisionEvent>,
    run_headers: BTreeSet<String>,
    run_assets: BTreeMap<String, String>,
    owners: BTreeMap<String, String>,
    companions: BTreeMap<String, Vec<String>>,
    event_declarations: BTreeMap<String, Vec<String>>,
    kept_events: BTreeSet<String>,
    kept_revisions: BTreeSet<String>,
    kept_runs: BTreeSet<String>,
    kept_assets: BTreeSet<String>,
    pending_events: VecDeque<String>,
    pending_runs: VecDeque<String>,
    kept_graphs: BTreeMap<String, String>,
    pending_graphs: VecDeque<collagene_core::cloning::topo::graph_history::Selection>,
    edges: usize,
}
#[cfg(not(target_arch = "wasm32"))]
impl<'a> Graph<'a> {
    fn new(source: &'a Workspace) -> Result<Self, Error> {
        source.validate()?;
        let mut g = Self {
            source,
            events: source.history.iter().map(|e| (e.id.as_str(), e)).collect(),
            run_headers: BTreeSet::new(),
            run_assets: BTreeMap::new(),
            owners: BTreeMap::new(),
            companions: BTreeMap::new(),
            event_declarations: BTreeMap::new(),
            kept_events: BTreeSet::new(),
            kept_revisions: BTreeSet::new(),
            kept_runs: BTreeSet::new(),
            kept_assets: BTreeSet::new(),
            pending_events: VecDeque::new(),
            pending_runs: VecDeque::new(),
            kept_graphs: BTreeMap::new(),
            pending_graphs: VecDeque::new(),
            edges: 0,
        };
        for (hash, a) in &source.attachments {
            if a.kind == run_lineage::WORKSPACE_ATTACHMENT_KIND {
                let header: RunIndex =
                    serde_json::from_slice(&a.bytes).map_err(|_| Error::Unresolved("run index"))?;
                if g.run_headers.contains(&header.run_id) {
                    return Err(Error::Unresolved("duplicate run"));
                }
                for p in &header.products {
                    g.edge()?;
                    if g.owners
                        .insert(p.event_id.clone(), header.run_id.clone())
                        .is_some()
                    {
                        return Err(Error::Unresolved("multiple run owners for a product event"));
                    }
                }
                g.run_assets.insert(header.run_id.clone(), hash.clone());
                g.run_headers.insert(header.run_id);
            } else if a.kind == collagene_core::cloning::restriction::setups::KIND {
                // Exact source-event ownership and retained material origins are
                // indexed separately. Unrelated named setups are not published.
            } else if a.kind == collagene_core::material::derivation::WORKSPACE_ATTACHMENT_KIND {
                // Exact typed ownership is indexed in resolve. Merely having
                // an unrelated derivation never publishes its sources/assets.
            } else if a.kind
                == collagene_core::cloning::topo::graph_history::WORKSPACE_ATTACHMENT_KIND
            {
                // Native archive validation owns this current graph contract.
                // An unrelated graph record never publishes its source scope.
            } else if a.kind == collagene_core::documents::rna_history::KIND {
                let record: collagene_core::documents::rna_history::Record =
                    serde_json::from_slice(&a.bytes)
                        .map_err(|_| Error::Unresolved("RNA declaration source"))?;
                g.edge()?;
                g.event_declarations
                    .entry(record.source.event_id)
                    .or_default()
                    .push(hash.clone());
            } else if run_evidence(&a.kind) {
                let owner: EvidenceOwner = serde_json::from_slice(&a.bytes)
                    .map_err(|_| Error::Unresolved("run evidence owner"))?;
                g.companions
                    .entry(owner.run_id)
                    .or_default()
                    .push(hash.clone());
            } else if matches!(
                a.kind.as_str(),
                crate::SBOL_SOURCE_ATTACHMENT_KIND
                    | collagene_core::formats::original::source::KIND
                    | sbol_subset::SUBSET_KIND
                    | sbol_subset::RECEIPT_KIND
            ) {
                // Ownership is derived later from retained native revisions.
                // An unrelated documentary original must not block publication.
            } else if !workspace_only(&a.kind) {
                // The attachment extension point has no generic foreign-key
                // contract. Do not guess ownership by matching arbitrary text,
                // silently discard unknown ancestry, or publish unrelated data.
                return Err(Error::UnsupportedAttachment(a.kind.clone()));
            }
        }
        Ok(g)
    }
    fn edge(&mut self) -> Result<(), Error> {
        self.edges = self
            .edges
            .checked_add(1)
            .filter(|n| *n <= MAX_REFERENCE_EDGES)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    fn event(&mut self, id: &str) -> Result<(), Error> {
        self.edge()?;
        if !self.events.contains_key(id) {
            return Err(Error::Unresolved("event"));
        }
        if self.kept_events.insert(id.into()) {
            self.pending_events.push_back(id.into());
        }
        Ok(())
    }
    fn binding(&mut self, b: &EventBinding) -> Result<(), Error> {
        let event = self
            .events
            .get(b.event_id.as_str())
            .ok_or(Error::Unresolved("bound event"))?;
        if event.document_id != b.document_id || event.revision != b.revision {
            return Err(Error::Unresolved("exact event pin"));
        }
        self.event(&b.event_id)
    }
    fn run(&mut self, id: &str) -> Result<(), Error> {
        self.edge()?;
        if !self.run_headers.contains(id) {
            return Err(Error::Unresolved("owning origin run"));
        }
        if self.kept_runs.insert(id.into()) {
            self.pending_runs.push_back(id.into());
        }
        Ok(())
    }
    fn topo_graph(
        &mut self,
        selection: &collagene_core::cloning::topo::graph_history::Selection,
    ) -> Result<(), Error> {
        self.edge()?;
        if let Some(state) = self.kept_graphs.get(&selection.record_hash) {
            if state != &selection.state_revision {
                return Err(Error::Unresolved("graph selection state differs"));
            }
        } else {
            self.kept_graphs.insert(
                selection.record_hash.clone(),
                selection.state_revision.clone(),
            );
            self.pending_graphs.push_back(selection.clone());
        }
        Ok(())
    }
    fn resolve(&mut self) -> Result<(), Error> {
        let material = material_derivation_closure::Index::new(self.source)?;
        let digest_setups = digest_setup_closure::Index::new(self.source)?;
        material.validate_existing_owners(&self.owners)?;
        let mut selected_run_choices =
            BTreeMap::<String, Vec<collagene_core::material::run::Selection>>::new();
        while !self.pending_events.is_empty()
            || !self.pending_runs.is_empty()
            || !self.pending_graphs.is_empty()
        {
            while let Some(id) = self.pending_events.pop_front() {
                let event = *self
                    .events
                    .get(id.as_str())
                    .ok_or(Error::Unresolved("event"))?;
                if !self.source.revisions.contains_key(&event.revision) {
                    return Err(Error::Unresolved("event revision"));
                }
                self.kept_revisions.insert(event.revision.clone());
                digest_setups.follow_event(self, &id)?;
                if let Some(assets) = self.event_declarations.get(&id) {
                    self.kept_assets.extend(assets.iter().cloned());
                }
                // Actual-strand intent is documentary reference design. Its
                // small descriptors cannot invent publication parents: every
                // exact material event must ALREADY be retained native ancestry.
                let molecule = self
                    .source
                    .revisions
                    .get(&event.revision)
                    .ok_or(Error::Unresolved("intent source revision"))?;
                for descriptor in
                    collagene_core::cloning::assembly::intent::material_source_descriptors(
                        molecule,
                    )?
                {
                    let binding = &descriptor.event;
                    let mut pending = event.parents.clone();
                    let mut seen = BTreeSet::new();
                    let mut owned = false;
                    while let Some(parent) = pending.pop() {
                        if !seen.insert(parent.clone()) {
                            continue;
                        }
                        self.edge()?;
                        let ancestor = self
                            .events
                            .get(parent.as_str())
                            .ok_or(Error::Unresolved("intent ancestor event"))?;
                        if ancestor.id == binding.event_id {
                            if ancestor.document_id != binding.document_id
                                || ancestor.revision != binding.revision
                            {
                                return Err(Error::Unresolved(
                                    "intent material exact ancestor binding",
                                ));
                            }
                            owned = true;
                            break;
                        }
                        pending.extend(ancestor.parents.iter().cloned());
                    }
                    if !owned {
                        return Err(Error::Unresolved(
                            "intent material event is not a retained ancestor",
                        ));
                    }
                    match &descriptor.selection {
                        collagene_core::material::run::MaterialSelection::Run(selection) => {
                            if !selected_run_choices.contains_key(&binding.event_id) {
                                selected_run_choices.insert(
                                    binding.event_id.clone(),
                                    collagene_core::material::run::originating_products(
                                        self.source,
                                        binding,
                                    )?,
                                );
                            }
                            if !selected_run_choices[&binding.event_id].contains(selection) {
                                return Err(Error::Unresolved(
                                    "intent material run selection is not an actual native owner",
                                ));
                            }
                        }
                        collagene_core::material::run::MaterialSelection::Derived(event) => {
                            if event != binding || !material.owns(event) {
                                return Err(Error::Unresolved(
                                    "intent derived selection is not an actual native owner",
                                ));
                            }
                        }
                    }
                }
                for parent in &event.parents {
                    self.event(parent)?;
                }
                if let Some(owner) = self.owners.get(&id).cloned() {
                    self.run(&owner)?;
                } else if material.follow_product(self, &id)? {
                    // All source/closed-origin dependencies enter this same queue.
                }
                // This is a reserved native producer label, not a free-form
                // user description contract. An orphan cannot be published as
                // if its original reconstruction record were present.
                else if event.operation.starts_with("Cloning run ") {
                    return Err(Error::Unresolved("orphan cloning-run product event"));
                } else if event
                    .operation
                    .starts_with("Target-free saved-run digest fragment ")
                {
                    return Err(Error::Unresolved("orphan saved-run digest product event"));
                }
                material.reject_orphan(event)?;
            }
            while let Some(id) = self.pending_runs.pop_front() {
                let hash = self
                    .run_assets
                    .get(&id)
                    .cloned()
                    .ok_or(Error::Unresolved("run attachment"))?;
                self.kept_assets.insert(hash.clone());
                if let Some(assets) = self.companions.get(&id) {
                    self.kept_assets.extend(assets.iter().cloned());
                }
                let asset = self
                    .source
                    .attachments
                    .get(&hash)
                    .ok_or(Error::Unresolved("run bytes"))?;
                let run = run_lineage::load_run_record(&asset.bytes)?;
                self.binding(&run.target)?;
                for b in &run.inputs {
                    self.binding(&b.event)?;
                }
                for p in &run.products {
                    self.binding(&EventBinding {
                        document_id: p.document_id.clone(),
                        event_id: p.event_id.clone(),
                        revision: p.revision.clone(),
                    })?;
                }
                // Native origin validation already proves each capsule equals
                // its retained run declaration, including nested candidate bytes.
                // Following owner plans avoids independently interpreting opaque
                // serialized candidate packages or inventing material state.
                for op in &run.plan.steps {
                    self.operation(op, &material)?;
                }
            }
            while let Some(selection) = self.pending_graphs.pop_front() {
                let record = collagene_core::cloning::topo::graph_history::load(
                    self.source,
                    &selection.record_hash,
                )?;
                if record.state_revision != selection.state_revision {
                    return Err(Error::Unresolved("retained native graph state differs"));
                }
                self.kept_assets.insert(selection.record_hash.clone());
                for binding in
                    collagene_core::cloning::topo::graph_history::source_bindings(&record)?
                {
                    self.binding(&binding)?;
                }
                for run in collagene_core::cloning::topo::graph_history::required_run_ids(&record)?
                {
                    self.run(&run)?;
                }
                for graph in
                    collagene_core::cloning::topo::graph_history::required_graph_records(&record)?
                {
                    self.topo_graph(&graph)?;
                }
            }
        }
        Ok(())
    }
    /// Follow the same typed operation dependencies for run and workflow roots.
    fn operation(
        &mut self,
        op: &Operation,
        material: &material_derivation_closure::Index<'a>,
    ) -> Result<(), Error> {
        let preparation = match op {
            Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                Some(request)
            }
            Operation::TopoActions { request, .. } => Some(&request.preparation),
            _ => None,
        };
        if let Some(preparation) = preparation {
            for material in &preparation.recipe.materials {
                if let collagene_core::cloning::topo::MaterialRecipe::SavedGraph {
                    origin, ..
                } = material
                {
                    collagene_core::cloning::topo::graph_history::validate_capsule_for_workspace(
                        self.source,
                        origin,
                    )?;
                    self.topo_graph(&origin.selection)?;
                }
            }
        }
        if let Operation::ReconstructMaterial { origin, .. } = op {
            material.follow_capsule(self, origin)?;
        }
        if let Operation::ReconstructRunProduct { origin, .. } = op {
            self.run(&origin.selection.run_id)?;
            self.binding(&origin.selection.event)?;
            self.binding(&origin.target_event)?;
            for b in &origin.inputs {
                self.binding(&b.event)?;
            }
            for p in &origin.products {
                self.binding(&EventBinding {
                    document_id: p.document_id.clone(),
                    event_id: p.event_id.clone(),
                    revision: p.revision.clone(),
                })?;
            }
        }
        Ok(())
    }
    fn inventory(mut self, selection: &Selection, documentary: bool) -> Result<Inventory, Error> {
        let selected = self
            .source
            .documents
            .iter()
            .find(|d| d.id == selection.document_id)
            .ok_or(Error::Selection)?;
        if selected.head != selection.revision || selected.head_event != selection.head_event {
            return Err(Error::Selection);
        }
        self.kept_revisions.insert(selection.revision.clone());
        if let Some(event) = &selection.head_event {
            self.event(event)?;
        }
        self.finish_inventory(selection, documentary)
    }
    fn finish_inventory(
        mut self,
        selection: &Selection,
        documentary: bool,
    ) -> Result<Inventory, Error> {
        self.resolve()?;
        let originals = original_sources::required_assets(self.source, &self.kept_revisions)?;
        self.edges = self
            .edges
            .checked_add(originals.len())
            .filter(|count| *count <= MAX_REFERENCE_EDGES)
            .ok_or(Error::TooLarge)?;
        self.kept_assets.extend(originals);
        if documentary {
            let (sbol_assets, used) = sbol_source::required_assets(
                self.source,
                &self.kept_revisions,
                MAX_REFERENCE_EDGES.saturating_sub(self.edges),
            )?;
            self.edges = self
                .edges
                .checked_add(used)
                .filter(|n| *n <= MAX_REFERENCE_EDGES)
                .ok_or(Error::TooLarge)?;
            self.kept_assets.extend(sbol_assets);
        }
        let mut document_heads: BTreeMap<String, HeadPin> = BTreeMap::new();
        // Choose a stable retained head, rather than a dependency document's
        // possibly unrelated current/private branch. Keep all required events.
        // Lexical event-ID order is deterministic and grants no new ancestry.
        for id in &self.kept_events {
            let event = self
                .events
                .get(id.as_str())
                .ok_or(Error::Unresolved("retained event"))?;
            document_heads
                .entry(event.document_id.clone())
                .or_insert_with(|| HeadPin {
                    revision: event.revision.clone(),
                    head_event: Some(event.id.clone()),
                });
        }
        document_heads.insert(
            selection.document_id.clone(),
            HeadPin {
                revision: selection.revision.clone(),
                head_event: selection.head_event.clone(),
            },
        );
        for id in document_heads.keys() {
            if !self.source.documents.iter().any(|d| &d.id == id) {
                return Err(Error::Unresolved("source document identity"));
            }
        }
        let documents = document_heads.keys().cloned().collect::<BTreeSet<_>>();
        let omitted = Omitted {
            documents: self.source.documents.len() - documents.len(),
            revisions: self.source.revisions.len() - self.kept_revisions.len(),
            events: self.source.history.len() - self.kept_events.len(),
            candidates: self.source.candidates.len(),
            attachments: self.source.attachments.len() - self.kept_assets.len(),
        };
        Ok(Inventory {
            engine_version: ENGINE_VERSION.into(),
            selection: selection.clone(),
            documents,
            revisions: self.kept_revisions,
            events: self.kept_events,
            candidates: BTreeSet::new(),
            attachments: self.kept_assets,
            document_heads,
            omitted,
        })
    }
}
/// Derive permitted native scope independently from the source graph. No clone
/// of unneeded molecules/attachments, scientific replay or filesystem I/O occurs.
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect_document_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Inventory, Error> {
    let inventory = Graph::new(source)?.inventory(selection, true)?;
    original_sources::PublicationSources::from_records(
        inventory
            .revisions
            .iter()
            .filter_map(|revision| source.revisions.get(revision))
            .map(|molecule| (molecule, &source.attachments)),
    )?;
    Ok(inventory)
}

/// Validate remote-read native/SBOL scope. Original foreign bytes already
/// received do not authorize a new publication, which has its own source gate.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn inspect_document_closure_for_read(
    source: &Workspace,
    selection: &Selection,
) -> Result<Inventory, Error> {
    Graph::new(source)?.inventory(selection, true)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn project_document_closure_for_read(
    source: &Workspace,
    selection: &Selection,
) -> Result<Projection, Error> {
    project_inventory(
        source,
        selection,
        inspect_document_closure_for_read(source, selection)?,
    )
}

/// A selected native closure within an independently decoded, complete public
/// source batch. The caller must derive `sources` from its actual payloads.
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect_document_closure_in_batch(
    source: &Workspace,
    selection: &Selection,
    sources: &original_sources::PublicationSources,
) -> Result<Inventory, Error> {
    let inventory = Graph::new(source)?.inventory(selection, true)?;
    sources.validate(
        inventory
            .revisions
            .iter()
            .filter_map(|revision| source.revisions.get(revision))
            .map(|molecule| (molecule, &source.attachments)),
    )?;
    Ok(inventory)
}

/// Prepare one reviewed multi-record source import atomically. Every source
/// record must occur in the union of the selected native closures; unrelated
/// workspace records cannot satisfy this check and are never projected.
#[cfg(not(target_arch = "wasm32"))]
pub fn project_document_closures(
    source: &Workspace,
    selections: &[Selection],
) -> Result<Vec<Projection>, Error> {
    if selections.is_empty() || selections.len() > 1000 {
        return Err(Error::TooLarge);
    }
    let inventories = selections
        .iter()
        .map(|selection| Graph::new(source)?.inventory(selection, true))
        .collect::<Result<Vec<_>, Error>>()?;
    let revisions = inventories
        .iter()
        .flat_map(|inventory| inventory.revisions.iter())
        .collect::<BTreeSet<_>>();
    original_sources::PublicationSources::from_reviewed_source_batch(
        revisions
            .into_iter()
            .filter_map(|revision| source.revisions.get(revision))
            .map(|molecule| (molecule, &source.attachments)),
    )?;
    selections
        .iter()
        .zip(inventories)
        .map(|(selection, inventory)| project_inventory(source, selection, inventory))
        .collect()
}

/// Export a fresh view; the caller's local library, history and unpublished
/// branches remain untouched. Whole-workspace sharing is a separate host action.
#[cfg(not(target_arch = "wasm32"))]
pub fn project_document_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Projection, Error> {
    let inventory = inspect_document_closure(source, selection)?;
    project_inventory(source, selection, inventory)
}
/// Native-local open scope. The immutable native dependency closure is narrowed,
/// while its exact original documentary source bytes remain private. This API
/// must never be used as a server/public upload authorization inventory.
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect_private_document_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Inventory, Error> {
    let mut inventory = inspect_native_closure(source, selection)?;
    let documentary =
        sbol_source::required_private_assets(source, &inventory.revisions, MAX_REFERENCE_EDGES)?;
    inventory.attachments.extend(documentary);
    inventory.omitted.attachments = source.attachments.len() - inventory.attachments.len();
    Ok(inventory)
}
/// Project one plasmid for trusted native-local reopen, not public sharing.
/// Unrelated documents, navigation/UI sidecars and candidates are not restored.
#[cfg(not(target_arch = "wasm32"))]
pub fn project_private_document_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Projection, Error> {
    project_inventory(
        source,
        selection,
        inspect_private_document_closure(source, selection)?,
    )
}

/// Selected scientific ancestry for an isolated analysis session. Separate
/// original-file assets are not a grant to read other records in their container.
/// Embedded foreign originals retain their immutable identities and must pass
/// complete-batch admission in the receiving scientific session.
#[cfg(not(target_arch = "wasm32"))]
pub fn project_scientific_document_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Projection, Error> {
    let mut inventory = inspect_native_closure(source, selection)?;
    inventory.attachments.retain(|hash| {
        source
            .attachments
            .get(hash)
            .is_some_and(|asset| asset.kind != collagene_core::formats::original::source::KIND)
    });
    inventory.omitted.attachments = source.attachments.len() - inventory.attachments.len();
    project_inventory(source, selection, inventory)
}

#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn inspect_native_closure(
    source: &Workspace,
    selection: &Selection,
) -> Result<Inventory, Error> {
    Graph::new(source)?.inventory(selection, false)
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn project_inventory(
    source: &Workspace,
    selection: &Selection,
    inventory: Inventory,
) -> Result<Projection, Error> {
    let documents = inventory
        .document_heads
        .iter()
        .map(|(id, pin)| WorkspaceDocument {
            id: id.clone(),
            head: pin.revision.clone(),
            head_event: pin.head_event.clone(),
            undo: vec![],
            redo: vec![],
            undo_events: vec![],
            redo_events: vec![],
        })
        .collect();
    let frame = Workspace {
        name: "Plasmid publication".into(),
        active_document: selection.document_id.clone(),
        documents,
        revisions: source
            .revisions
            .iter()
            .filter(|(id, _)| inventory.revisions.contains(*id))
            .map(|(id, m)| (id.clone(), m.clone()))
            .collect(),
        history: source
            .history
            .iter()
            .filter(|e| inventory.events.contains(&e.id))
            .cloned()
            .collect(),
        candidates: vec![],
        active_candidate: None,
        attachments: source
            .attachments
            .iter()
            .filter(|(id, _)| inventory.attachments.contains(*id))
            .map(|(id, a)| (id.clone(), a.clone()))
            .collect(),
    };
    frame.validate()?;
    Ok(Projection {
        workspace: frame,
        inventory,
    })
}
/// Synchronous convenience for native hosts; browser hosts can encode Projection
/// through their existing bounded workspace worker.
#[cfg(not(target_arch = "wasm32"))]
pub fn document_closure(source: &Workspace, selection: &Selection) -> Result<Export, Error> {
    let projected = project_document_closure(source, selection)?;
    let archive = workspace::save_workspace(&projected.workspace)?;
    Ok(Export {
        workspace: projected.workspace,
        archive,
        inventory: projected.inventory,
    })
}

/// Explicit documentary plate publication. This scope intentionally includes
/// all references of indivisible retained batch/release records, not only wells.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolLayoutInventory {
    pub layout_hash: String,
    pub inventory: Inventory,
    pub notices: Vec<String>,
}
pub struct ProtocolLayoutProjection {
    pub workspace: Workspace,
    pub review: ProtocolLayoutInventory,
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect_protocol_layout_closure(
    source: &Workspace,
    layout_hash: &str,
) -> Result<ProtocolLayoutInventory, Error> {
    let layout = collagene_core::output::layout::load(source, layout_hash)?;
    let dependencies = collagene_core::output::layout::source_bindings(source, &layout)?;
    let primary = dependencies.events.first().ok_or(Error::Unresolved(
        "layout has no independently retained source event",
    ))?;
    let selection = Selection {
        document_id: primary.document_id.clone(),
        revision: primary.revision.clone(),
        head_event: Some(primary.event_id.clone()),
    };
    let mut graph = Graph::new(source)?;
    graph.kept_assets.insert(layout_hash.into());
    for hash in &dependencies.attachments {
        graph.edge()?;
        if !source.attachments.contains_key(hash) {
            return Err(Error::Unresolved("layout dependency attachment"));
        }
        let asset = &source.attachments[hash];
        if asset.kind == collagene_core::planning::combinatorial::batch::KIND {
            let record = collagene_core::planning::combinatorial::batch::load(source, hash)?;
            record.validate_source_closure(source)?;
        }
        graph.kept_assets.insert(hash.clone());
    }
    for event in &dependencies.events {
        graph.binding(event)?;
    }
    for run in &dependencies.runs {
        graph.run(run)?;
    }
    let inventory = graph.finish_inventory(&selection, true)?;
    original_sources::PublicationSources::from_records(
        inventory
            .revisions
            .iter()
            .filter_map(|revision| source.revisions.get(revision))
            .map(|molecule| (molecule, &source.attachments)),
    )?;
    Ok(ProtocolLayoutInventory{layout_hash:layout_hash.into(),inventory,notices:vec![
        "Explicit complete-layout publication includes all native references of retained indivisible batch/release records, including rows outside the assigned wells. Review document/event counts before publishing.".into(),
        "Ordinary selected-plasmid publication omits documentary plate layouts and does not imply this broader sharing scope.".into(),
        "Assignments and retained scientific assessments are documentary; no experimental execution or inventory authority is granted.".into(),
    ]})
}
#[cfg(not(target_arch = "wasm32"))]
pub fn project_protocol_layout_closure(
    source: &Workspace,
    layout_hash: &str,
) -> Result<ProtocolLayoutProjection, Error> {
    let review = inspect_protocol_layout_closure(source, layout_hash)?;
    let projected = project_inventory(
        source,
        &review.inventory.selection,
        review.inventory.clone(),
    )?;
    // Validate every retained layout reference against the projected exact scope.
    collagene_core::output::layout::load(&projected.workspace, layout_hash)?;
    Ok(ProtocolLayoutProjection {
        workspace: projected.workspace,
        review,
    })
}

//! Source identities and bounded documentary output; never an executable plan.
use super::*;
use crate::cloning::topo::graph_history;
use serde::{Deserialize, Serialize};

macro_rules! dto {
    ($($item:tt)*) => {
        #[derive(Clone, Debug, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $($item)*
    };
}

dto! {
    pub struct Limits {
        pub max_nodes: usize,
        pub max_edges: usize,
        pub max_depth: usize,
        pub max_display_bytes: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_nodes: 512,
            max_edges: 2048,
            max_depth: 32,
            max_display_bytes: 128 << 10,
            max_report_bytes: 1 << 20,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_nodes == 0
            || self.max_nodes > 2048
            || self.max_edges == 0
            || self.max_edges > 8192
            || self.max_depth == 0
            || self.max_depth > 64
            || self.max_display_bytes > 1 << 20
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
dto! {
    pub struct Request {
        pub root: MaterialSelection,
        pub limits: Limits,
    }
}
impl Request {
    pub fn validate(&self, workspace: &Workspace) -> Result<(), Error> {
        self.root.validate()?;
        self.limits.validate()?;
        workspace.validate_receipt()?;
        crate::planning::combinatorial::resolve_event(workspace, self.root.event())?;
        Ok(())
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub enum Identity {
        SelectedMaterial {
            selection: MaterialSelection,
        },
        RunStep {
            run_id: String,
            plan_revision: String,
            step_index: usize,
            event: EventBinding,
        },
        Derived {
            event: EventBinding,
            context_revision: String,
        },
        SavedGraph {
            selection: graph_history::Selection,
        },
        OriginalOperand {
            event: EventBinding,
        },
    }
}
impl Identity {
    pub(super) fn key(&self) -> Result<String, Error> {
        bounded_json::hash(&(ENGINE_VERSION, self))
    }
    pub(super) fn validate(&self) -> Result<(), Error> {
        match self {
            Self::SelectedMaterial { selection } => selection.validate()?,
            Self::RunStep {
                run_id,
                plan_revision,
                step_index,
                event,
            } => {
                if !digest(run_id) || !digest(plan_revision) || *step_index >= 1000 {
                    return Err(bad("invalid run-step identity"));
                }
                crate::material::run::event_shape(event)?;
            }
            Self::Derived {
                event,
                context_revision,
            } => {
                crate::material::run::event_shape(event)?;
                if !digest(context_revision) {
                    return Err(bad("invalid derivation identity"));
                }
            }
            Self::SavedGraph { selection } => {
                if !digest(&selection.record_hash) || !digest(&selection.state_revision) {
                    return Err(bad("invalid saved-graph identity"));
                }
            }
            Self::OriginalOperand { event } => crate::material::run::event_shape(event)?,
        }
        Ok(())
    }
}
dto! {
    pub enum Recorded {
        Run {
            engine_version: String,
            status: crate::verification::evidence::Status,
        },
        Derivation {
            engine_version: String,
            scientific_engine: String,
            incomplete: bool,
        },
        Graph {
            engine_version: String,
            scientific_engine: String,
            incomplete: bool,
        },
    }
}

dto! {
    pub struct DisplayText {
        pub value: String,
        pub complete: bool,
    }
}

dto! {
    pub struct Node {
        pub id: usize,
        pub identity: Identity,
        pub title: DisplayText,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub operation: Option<DisplayText>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub recorded: Option<Recorded>,
    }
}

dto! {
    pub enum Relation {
        SelectedProduct,
        RunOperand {
            step_index: usize,
            operand_index: usize,
            #[serde(deserialize_with = "crate::encoding::required_option")]
            #[cfg_attr(feature = "json-schema", schemars(required))]
            role: Option<String>,
        },
        DerivedOperand {
            source_index: usize,
            role: crate::material::derivation::SourceRole,
        },
        SavedGraph {
            material_index: usize,
            material_id: String,
        },
        GraphComponent {
            component: usize,
            reference_seed: crate::cloning::topo::physical::Call,
        },
        GraphBinding {
            binding_index: usize,
            role: String,
        },
    }
}

dto! {
    pub struct Edge {
        pub occurrence: usize,
        pub child: usize,
        pub parent: usize,
        pub relation: Relation,
    }
}

dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum LimitKind {
        Nodes,
        Edges,
        Depth,
        DisplayText,
        ReportBytes,
    }
}

dto! {
    pub struct Boundary {
        pub child: usize,
        pub reason: LimitKind,
        pub omitted_direct_occurrences: usize,
    }
}

dto! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub workspace_fingerprint: String,
        pub request: Request,
        pub root_node: usize,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Node, 2048>")]
        pub nodes: Vec<Node>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Edge, 8192>")]
        pub edges: Vec<Edge>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Boundary, 8192>")]
        pub boundaries: Vec<Boundary>,
        pub complete: bool,
        pub fresh_assessment_performed: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, LimitKind, 5>")]
        pub limits_hit: Vec<LimitKind>,
        pub statement: String,
        pub report_revision: String,
    }
}
impl Report {
    pub(super) fn contents_revision(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.workspace_fingerprint,
            &self.request,
            self.root_node,
            &self.nodes,
            &self.edges,
            &self.boundaries,
            self.complete,
            self.fresh_assessment_performed,
            &self.limits_hit,
            &self.statement,
        ))
    }
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        self.request.root.validate()?;
        self.request.limits.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != context
            || !digest(context)
            || !digest(&self.workspace_fingerprint)
            || !digest(&self.report_revision)
            || self.fresh_assessment_performed
            || self.statement != STATEMENT
            || self.nodes.is_empty()
            || self.nodes.len() > self.request.limits.max_nodes
            || self.edges.len() > self.request.limits.max_edges
            || self.boundaries.len() > 8192
            || self.root_node != 0
            || self.complete != self.limits_hit.is_empty()
            || !matches!(&self.nodes[0].identity,Identity::SelectedMaterial{selection} if selection==&self.request.root)
        {
            return Err(bad("route documentary context or bounds changed"));
        }
        let mut display = 0usize;
        for (index, node) in self.nodes.iter().enumerate() {
            node.identity.validate()?;
            if node.id != index {
                return Err(bad("route node indexing changed"));
            }
            if let Some(recorded) = &node.recorded {
                let (engine, scientific) = match recorded {
                    Recorded::Run { engine_version, .. } => (engine_version, None),
                    Recorded::Derivation {
                        engine_version,
                        scientific_engine,
                        ..
                    }
                    | Recorded::Graph {
                        engine_version,
                        scientific_engine,
                        ..
                    } => (engine_version, Some(scientific_engine)),
                };
                if engine.is_empty()
                    || engine.len() > 128
                    || scientific.is_some_and(|value| value.is_empty() || value.len() > 128)
                {
                    return Err(bad("recorded assessment engine bounds changed"));
                }
            }
            for text in std::iter::once(&node.title).chain(node.operation.iter()) {
                if text.value.len() > 256 {
                    return Err(Error::TooLarge);
                }
                display = display
                    .checked_add(text.value.len())
                    .filter(|n| *n <= self.request.limits.max_display_bytes)
                    .ok_or(Error::TooLarge)?;
            }
        }
        for (index, edge) in self.edges.iter().enumerate() {
            if edge.occurrence != index
                || edge.child >= self.nodes.len()
                || edge.parent >= self.nodes.len()
            {
                return Err(bad("route edge indexing changed"));
            }
            match &edge.relation {
                Relation::SelectedProduct => {}
                Relation::RunOperand {
                    step_index,
                    operand_index,
                    role,
                } => {
                    if *step_index >= 1000
                        || *operand_index >= 1000
                        || role.as_ref().is_some_and(|s| s.is_empty() || s.len() > 256)
                    {
                        return Err(bad("invalid declared run operand"));
                    }
                }
                Relation::DerivedOperand { source_index, .. } => {
                    if *source_index >= 2 {
                        return Err(bad("invalid derivation source index"));
                    }
                }
                Relation::SavedGraph {
                    material_index,
                    material_id,
                } => {
                    if *material_index >= 64 || material_id.is_empty() || material_id.len() > 256 {
                        return Err(bad("invalid saved graph operand"));
                    }
                }
                Relation::GraphComponent {
                    component,
                    reference_seed,
                } => {
                    if *component >= 64
                        || reference_seed.strand >= 32
                        || reference_seed.index >= 100_000
                    {
                        return Err(bad("invalid selected graph component/Call"));
                    }
                }
                Relation::GraphBinding {
                    binding_index,
                    role,
                } => {
                    if *binding_index >= 32 || role.is_empty() || role.len() > 256 {
                        return Err(bad("invalid graph source binding"));
                    }
                }
            }
        }
        for boundary in &self.boundaries {
            if boundary.child >= self.nodes.len()
                || boundary.omitted_direct_occurrences == 0
                || !self.limits_hit.contains(&boundary.reason)
            {
                return Err(bad("route frontier changed"));
            }
        }
        let mut unique = Vec::new();
        for limit in &self.limits_hit {
            if unique.contains(limit) {
                return Err(bad("duplicate route limit"));
            }
            unique.push(*limit);
        }
        if self.contents_revision()? != self.report_revision {
            return Err(bad("route content binding changed"));
        }
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        Ok(())
    }
    /// Exact documentary association only; does not rerun a native experiment.
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        self.validate_binding(&revision(workspace, request)?)?;
        if bounded_json::hash(&self.request)? != bounded_json::hash(request)? {
            return Err(bad("route request changed"));
        }
        Ok(())
    }
}

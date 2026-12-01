use collagene_core::{
    documents::workspace::Workspace,
    material::{lineage::workspace_receipt_fingerprint, route, run::MaterialSelection},
};

/// Capture only on an explicit projection request; never clone a workspace in a
/// reactive render or perform source/recipe projection on the UI thread.
pub(crate) struct Capture {
    pub request: route::Request,
    pub context: String,
    pub fingerprint: String,
    pub epoch: u64,
}
fn same_limits(left: &route::Limits, right: &route::Limits) -> bool {
    left.max_nodes == right.max_nodes
        && left.max_edges == right.max_edges
        && left.max_depth == right.max_depth
        && left.max_display_bytes == right.max_display_bytes
        && left.max_report_bytes == right.max_report_bytes
}
impl Capture {
    pub fn new(frame: &Workspace, root: MaterialSelection, epoch: u64) -> Result<Self, String> {
        let request = route::Request {
            root,
            limits: route::Limits::default(),
        };
        let context = route::revision(frame, &request).map_err(|error| error.to_string())?;
        let fingerprint =
            workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?;
        Ok(Self {
            request,
            context,
            fingerprint,
            epoch,
        })
    }
    pub fn selected(&self, root: Option<&MaterialSelection>, epoch: u64) -> Result<(), String> {
        if epoch != self.epoch || root != Some(&self.request.root) {
            return Err("The selected material or workspace changed; show its route again.".into());
        }
        Ok(())
    }
    pub fn current(
        &self,
        frame: &Workspace,
        root: Option<&MaterialSelection>,
        epoch: u64,
    ) -> Result<(), String> {
        self.selected(root, epoch)?;
        if workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?
            != self.fingerprint
        {
            return Err("The workspace changed after this route was requested.".into());
        }
        Ok(())
    }
    pub fn validate_report(&self, report: &route::Report) -> Result<(), String> {
        report
            .validate_binding(&self.context)
            .map_err(|error| error.to_string())?;
        if report.workspace_fingerprint != self.fingerprint
            || report.request.root != self.request.root
            || !same_limits(&report.request.limits, &self.request.limits)
        {
            return Err(
                "The route response belongs to another selected recipe or limit set.".into(),
            );
        }
        Ok(())
    }
}
pub(crate) fn limit_label(limit: route::LimitKind) -> &'static str {
    match limit {
        route::LimitKind::Nodes => "stage/operand count",
        route::LimitKind::Edges => "dependency occurrence count",
        route::LimitKind::Depth => "route depth",
        route::LimitKind::DisplayText => "display text",
        route::LimitKind::ReportBytes => "report size",
    }
}
pub(crate) fn relation_label(relation: &route::Relation) -> String {
    match relation {
        route::Relation::SelectedProduct => "Selected material → retained product".into(),
        route::Relation::RunOperand {
            step_index,
            operand_index,
            role,
        } => format!(
            "Step {} · operand {}{}",
            step_index + 1,
            operand_index + 1,
            role.as_ref()
                .map(|role| format!(" · {role}"))
                .unwrap_or_default()
        ),
        route::Relation::DerivedOperand { source_index, role } => {
            format!("Derived source {} · {:?}", source_index + 1, role)
        }
        route::Relation::SavedGraph {
            material_index,
            material_id,
        } => format!(
            "Declared graph material {} · {}",
            material_index + 1,
            material_id
        ),
        route::Relation::GraphComponent {
            component,
            reference_seed,
        } => format!(
            "Selected graph component {} · source strand {}, base {}",
            component + 1,
            reference_seed.strand + 1,
            reference_seed.index + 1,
        ),
        route::Relation::GraphBinding {
            binding_index,
            role,
        } => format!("Declared graph binding {} · {}", binding_index + 1, role),
    }
}
pub(crate) fn recorded_label(recorded: Option<&route::Recorded>) -> String {
    match recorded {
        Some(route::Recorded::Run {
            engine_version,
            status,
        }) => format!(
            "Recorded overall run status: {} · engine {engine_version}",
            match status {
                collagene_core::verification::evidence::Status::ConsistentUnderAssumptions =>
                    "consistent under stated assumptions",
                collagene_core::verification::evidence::Status::Incomplete => "incomplete",
                collagene_core::verification::evidence::Status::Invalid => "inconsistent",
            }
        ),
        Some(route::Recorded::Derivation {
            engine_version,
            scientific_engine,
            incomplete,
        }) => format!(
            "Recorded derivation · engine {engine_version} / science {scientific_engine} · incomplete {incomplete}"
        ),
        Some(route::Recorded::Graph {
            engine_version,
            scientific_engine,
            incomplete,
        }) => format!(
            "Recorded graph · engine {engine_version} / science {scientific_engine} · incomplete {incomplete}"
        ),
        None => "No recorded assessment attached to this dependency node".into(),
    }
}

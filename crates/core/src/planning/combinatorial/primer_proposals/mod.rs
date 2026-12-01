//! Explicit library proposal review over the existing whole-construct primer kernel.
//! Private sessions retain execution evidence; imported summaries cannot apply edits.
use super::{MAX_INPUTS, Method, Recipe, SelectedConstruct, batch};
use crate::{
    cloning::{
        assembly::{edited_primers as native, recipe},
        overlap::extension::primers as extension,
    },
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::lineage::{InputEventBinding, workspace_receipt_fingerprint},
    verification::evidence::Status,
};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::io::{self, Write};

pub const ENGINE_VERSION: &str = "library-primer-proposals-1";
pub const MAX_REPORT_BYTES: usize = 32 << 20;
pub const MAX_WORK: usize = 100_000_000;
pub const MAX_MATERIALIZED_BASES: usize = 64 << 20;
/// Selected source occurrences admitted before the row's three native phases.
/// Nested native origins retain their own existing depth, work and byte limits.
pub const MAX_SAVED_SOURCE_ADMISSIONS: usize = 32;
pub const MAX_SAVED_SOURCE_BYTES: usize = 32 << 20;
macro_rules! dto {($($t:tt)*)=>{#[derive(Clone, Debug, Serialize, Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {
    pub struct Limits {
        pub max_work: usize,
        pub max_materialized_bases: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: MAX_WORK,
            max_materialized_bases: MAX_MATERIALIZED_BASES,
            max_report_bytes: MAX_REPORT_BYTES,
        }
    }
}
dto! {
    pub struct Request {
        pub matrix: batch::Request,
        pub options: extension::Options,
        pub limits: Limits,
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum State {
    DraftError,
    Unsupported,
    Failed,
    Proposed,
    NotEvaluatedLimit,
}
dto! {
    pub struct Row {
        pub index: usize,
        pub construct_id: String,
        pub name: String,
        pub state: State,
        pub row_revision: String,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, InputEventBinding, { MAX_INPUTS }>")]
        pub source_bindings: Vec<InputEventBinding>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub target_revision: Option<String>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub status: Option<Status>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub message: Option<String>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub proposal_revision: Option<String>,
        pub report_bytes: usize,
    }
}
dto! {
    pub struct Progress {
        pub context_revision: String,
        pub next_index: usize,
        pub total_rows: usize,
        pub finished: bool,
        pub work_used: usize,
        pub materialized_bases: usize,
        pub retained_report_bytes: usize,
        pub saved_source_admissions: usize,
        pub saved_source_bytes: usize,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub row: Option<Row>,
    }
}
dto! {
    pub struct Inspection {
        pub context_revision: String,
        pub row: Row,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required,with="Option<serde_json::Value>"))]
        pub proposal: Option<native::Report>,
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum Action {
        Skip,
        Accept { acknowledge_incomplete: bool },
    }
}
dto! {
    pub struct Decision {
        pub construct_id: String,
        pub row_revision: String,
        pub action: Action,
    }
}
dto! {
    pub struct Applied {
        pub context_revision: String,
        pub request_revision: String,
        pub matrix: batch::Request,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Decision, 256>")]
        pub decisions: Vec<Decision>,
    }
}

struct Retained {
    row: Row,
    proposal: Option<native::Report>,
}
pub struct Session {
    workspace: Workspace,
    request: Request,
    context_revision: String,
    rows: Vec<Retained>,
    budget: extension::Budget,
    retained_report_bytes: usize,
    exhausted: bool,
    saved_source_admissions: usize,
    saved_source_bytes: usize,
}
fn bad(s: &str) -> Error {
    Error::Format(format!("Library primer proposals: {s}"))
}
fn digest(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
struct Counter {
    used: usize,
    limit: usize,
}
impl Write for Counter {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.used = self
            .used
            .checked_add(b.len())
            .filter(|v| *v <= self.limit)
            .ok_or_else(|| io::Error::other("proposal byte budget"))?;
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
fn bytes(value: &impl Serialize, limit: usize) -> Result<usize, Error> {
    let mut c = Counter { used: 0, limit };
    serde_json::to_writer(&mut c, value).map_err(|_| Error::TooLarge)?;
    Ok(c.used)
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.matrix.validate()?;
        if self.limits.max_work == 0
            || self.limits.max_work > MAX_WORK
            || self.limits.max_materialized_bases == 0
            || self.limits.max_materialized_bases > MAX_MATERIALIZED_BASES
            || self.limits.max_report_bytes < 4096
            || self.limits.max_report_bytes > MAX_REPORT_BYTES
        {
            return Err(Error::TooLarge);
        }
        if self.limits.max_report_bytes < self.matrix.rows.len().saturating_mul(1024) {
            return Err(Error::TooLarge);
        }
        bytes(self, MAX_REPORT_BYTES)?;
        Ok(())
    }
}
pub fn preflight(workspace: &Workspace, request: &Request) -> Result<(), Error> {
    request.validate()?;
    batch::preflight(workspace, &request.matrix)
}
pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    preflight(workspace, request)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        workspace_receipt_fingerprint(workspace)?,
        request,
    ))
}
fn identity(row: &batch::RowRequest) -> (&str, &str) {
    match row {
        batch::RowRequest::Ready(c) => (&c.id, &c.name),
        batch::RowRequest::DraftError { id, name, .. } => (id, name),
    }
}
impl Row {
    fn validate(&self) -> Result<(), Error> {
        if self.index >= super::MAX_SELECTED
            || self.construct_id.is_empty()
            || self.construct_id.len() > 48
            || self.name.len() > 256
            || !digest(&self.row_revision)
            || self.source_bindings.len() > super::MAX_INPUTS
            || self.message.as_ref().is_some_and(|s| s.len() > 8192)
            || self.report_bytes > MAX_REPORT_BYTES
            || self.target_revision.as_ref().is_some_and(|s| !digest(s))
            || self.proposal_revision.as_ref().is_some_and(|s| !digest(s))
            || if self.state == State::Proposed {
                self.proposal_revision.is_none() || self.status.is_none() || self.report_bytes == 0
            } else {
                self.proposal_revision.is_some() || self.status.is_some() || self.report_bytes != 0
            }
        {
            return Err(bad("invalid indexed row evidence"));
        }
        for binding in &self.source_bindings {
            if binding.input_id.is_empty() || binding.input_id.len() > 128 {
                return Err(bad("invalid source input identity"));
            }
            super::binding(&binding.event)?;
        }
        Ok(())
    }
}
impl Progress {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if !digest(context)
            || self.context_revision != context
            || self.total_rows == 0
            || self.total_rows > super::MAX_SELECTED
            || self.next_index > self.total_rows
            || self.finished != (self.next_index == self.total_rows)
            || self.work_used > MAX_WORK
            || self.materialized_bases > MAX_MATERIALIZED_BASES
            || self.retained_report_bytes > MAX_REPORT_BYTES
            || self.saved_source_admissions > MAX_SAVED_SOURCE_ADMISSIONS
            || self.saved_source_bytes > MAX_SAVED_SOURCE_BYTES
        {
            return Err(bad("invalid progress binding or resource counters"));
        }
        if (self.next_index == 0) != self.row.is_none() {
            return Err(bad("progress row presence changed"));
        }
        if let Some(row) = &self.row {
            row.validate()?;
            if row.index >= self.next_index {
                return Err(bad("row not computed"));
            }
        }
        bytes(self, 1 << 20)?;
        Ok(())
    }
}
impl Inspection {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if !digest(context) || self.context_revision != context {
            return Err(bad("inspection context changed"));
        }
        self.row.validate()?;
        match (&self.proposal, &self.row.proposal_revision) {
            (Some(p), Some(pin)) => {
                p.validate_binding(pin)?;
                if self.row.status != Some(p.preview.verification.status)
                    || self.row.source_bindings.len() != p.preview.compiled.plan.inputs.len()
                    || self
                        .row
                        .source_bindings
                        .iter()
                        .zip(&p.preview.compiled.plan.inputs)
                        .any(|(binding, input)| {
                            binding.input_id != input.id || binding.event.revision != input.revision
                        })
                    || bytes(p, MAX_REPORT_BYTES)? != self.row.report_bytes
                {
                    return Err(bad("inspection proposal evidence changed"));
                }
            }
            (None, None) => {}
            _ => return Err(bad("proposal presence changed")),
        }
        Ok(())
    }
}
impl Applied {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if !digest(context)
            || self.context_revision != context
            || !digest(&self.request_revision)
            || self.decisions.len() != self.matrix.rows.len()
        {
            return Err(bad("applied matrix binding changed"));
        }
        self.matrix.validate()?;
        for (row, d) in self.matrix.rows.iter().zip(&self.decisions) {
            if identity(row).0 != d.construct_id || !digest(&d.row_revision) {
                return Err(bad("decision order changed"));
            }
        }
        if bounded_json::hash(&(
            ENGINE_VERSION,
            "applied",
            context,
            &self.matrix,
            &self.decisions,
        ))? != self.request_revision
        {
            return Err(bad("applied declarations changed"));
        }
        bytes(self, MAX_REPORT_BYTES)?;
        Ok(())
    }
}
#[cfg(not(target_arch = "wasm32"))]
impl Session {
    pub fn begin(workspace: Workspace, request: Request) -> Result<Self, Error> {
        let context_revision = revision(&workspace, &request)?;
        let budget = extension::Budget {
            used: 0,
            limit: request.limits.max_work,
            materialized: 0,
            material_limit: request.limits.max_materialized_bases,
            design_bytes: 0,
            work_refusals: 0,
            material_refusals: 0,
        };
        Ok(Self {
            workspace,
            request,
            context_revision,
            rows: Vec::new(),
            budget,
            retained_report_bytes: 0,
            exhausted: false,
            saved_source_admissions: 0,
            saved_source_bytes: 0,
        })
    }
    pub fn request(&self) -> &Request {
        &self.request
    }
    /// Bounded borrowed accounting; does not copy a workspace or replay science.
    pub fn retained_bytes(&self) -> Result<usize, Error> {
        let overhead = bytes(&(&self.workspace, &self.request), 192 << 20)?;
        overhead
            .checked_add(self.retained_report_bytes)
            .ok_or(Error::TooLarge)
    }
    pub fn summary(&self) -> Progress {
        Progress {
            context_revision: self.context_revision.clone(),
            next_index: self.rows.len(),
            total_rows: self.request.matrix.rows.len(),
            finished: self.rows.len() == self.request.matrix.rows.len(),
            work_used: self.budget.used,
            materialized_bases: self.budget.materialized,
            retained_report_bytes: self.retained_report_bytes,
            saved_source_admissions: self.saved_source_admissions,
            saved_source_bytes: self.saved_source_bytes,
            row: self.rows.last().map(|r| r.row.clone()),
        }
    }
    pub fn advance(&mut self, context: &str, index: usize) -> Result<Progress, Error> {
        if context != self.context_revision {
            return Err(bad("session context changed"));
        }
        if index < self.rows.len() {
            let mut p = self.summary();
            p.row = Some(self.rows[index].row.clone());
            return Ok(p);
        }
        if index != self.rows.len() || index >= self.request.matrix.rows.len() {
            return Err(bad("advance the next original row"));
        }
        let requested = &self.request.matrix.rows[index];
        let (id, name) = identity(requested);
        let mut row = Row {
            index,
            construct_id: id.into(),
            name: name.into(),
            state: State::Failed,
            row_revision: String::new(),
            source_bindings: vec![],
            target_revision: None,
            status: None,
            message: None,
            proposal_revision: None,
            report_bytes: 0,
        };
        let before_refusals = (self.budget.work_refusals, self.budget.material_refusals);
        let outcome = if self.exhausted {
            Err(Error::TooLarge)
        } else {
            match requested {
                batch::RowRequest::DraftError { message, .. } => {
                    row.state = State::DraftError;
                    Err(bad(message))
                }
                batch::RowRequest::Ready(construct) => {
                    let design = self
                        .request
                        .matrix
                        .design
                        .as_ref()
                        .ok_or_else(|| bad("source design absent"))?;
                    admit_saved_sources(
                        design,
                        construct,
                        &mut self.saved_source_admissions,
                        &mut self.saved_source_bytes,
                    )
                    .and_then(|()| {
                        propose(
                            design,
                            construct,
                            &self.workspace,
                            &self.request.options,
                            &mut self.budget,
                            &mut row,
                        )
                    })
                }
            }
        };
        let mut proposal = None;
        match outcome {
            Ok(p) => {
                let reserved_rows = (self.request.matrix.rows.len() - index - 1) * 1024;
                let remaining = self
                    .request
                    .limits
                    .max_report_bytes
                    .saturating_sub(self.retained_report_bytes)
                    .saturating_sub(reserved_rows + 1024);
                match bytes(&p, remaining) {
                    Ok(n) => {
                        row.state = State::Proposed;
                        row.status = Some(p.preview.verification.status);
                        row.proposal_revision = Some(p.context_revision.clone());
                        row.report_bytes = n;
                        proposal = Some(p);
                    }
                    Err(_) => {
                        self.exhausted = true;
                        row.state = State::NotEvaluatedLimit;
                        row.message=Some("Aggregate retained proposal byte budget reached; no proposal installed.".into());
                    }
                }
            }
            Err(e) => {
                if row.state != State::DraftError {
                    row.state = match &e {
                        Error::Unsupported(_) => State::Unsupported,
                        Error::TooLarge => State::NotEvaluatedLimit,
                        _ => State::Failed,
                    };
                }
                if before_refusals != (self.budget.work_refusals, self.budget.material_refusals) {
                    row.state = State::NotEvaluatedLimit;
                }
                row.message = Some(
                    if before_refusals != (self.budget.work_refusals, self.budget.material_refusals)
                    {
                        "This row could not reserve its shared comparison or material budget; later smaller rows remain eligible.".into()
                    } else {
                        e.to_string().chars().take(2048).collect()
                    },
                );
            }
        }
        row.row_revision =
            bounded_json::hash(&(ENGINE_VERSION, &self.context_revision, requested, &row))?;
        row.validate()?;
        let remaining = self
            .request
            .limits
            .max_report_bytes
            .saturating_sub(self.retained_report_bytes);
        let pending = (self.request.matrix.rows.len() - index - 1) * 1024;
        if bytes(&(&row, &proposal), remaining.saturating_sub(pending)).is_err() {
            self.exhausted = true;
            proposal = None;
            row.state = State::NotEvaluatedLimit;
            row.source_bindings.clear();
            row.target_revision = None;
            row.status = None;
            row.proposal_revision = None;
            row.report_bytes = 0;
            row.message = Some("Aggregate retained evidence budget reached; selected source identities remain in the request.".into());
            row.row_revision.clear();
            row.row_revision =
                bounded_json::hash(&(ENGINE_VERSION, &self.context_revision, requested, &row))?;
        }
        let retained = bytes(&(&row, &proposal), remaining.saturating_sub(pending))?;
        self.retained_report_bytes = self
            .retained_report_bytes
            .checked_add(retained)
            .ok_or(Error::TooLarge)?;
        self.rows.push(Retained { row, proposal });
        let p = self.summary();
        p.validate_binding(context)?;
        Ok(p)
    }
    pub fn inspect(&self, context: &str, index: usize) -> Result<Inspection, Error> {
        if context != self.context_revision {
            return Err(bad("inspection context changed"));
        }
        let r = self
            .rows
            .get(index)
            .ok_or_else(|| bad("row not computed"))?;
        let value = Inspection {
            context_revision: context.into(),
            row: r.row.clone(),
            proposal: r.proposal.clone(),
        };
        value.validate_binding(context)?;
        Ok(value)
    }
    pub fn apply(
        &self,
        current: &Workspace,
        current_request: &Request,
        context: &str,
        decisions: &[Decision],
    ) -> Result<Applied, Error> {
        if context != self.context_revision
            || revision(current, current_request)? != context
            || self.rows.len() != self.request.matrix.rows.len()
            || decisions.len() != self.rows.len()
        {
            return Err(bad("stale or incomplete decision roster"));
        }
        // Validate every decision and every existing private proposal before cloning.
        for ((saved, decision), requested) in self
            .rows
            .iter()
            .zip(decisions)
            .zip(&self.request.matrix.rows)
        {
            if saved.row.construct_id != decision.construct_id
                || saved.row.row_revision != decision.row_revision
            {
                return Err(bad("decision row identity changed"));
            }
            if let Action::Accept {
                acknowledge_incomplete,
            } = decision.action
            {
                let p = saved
                    .proposal
                    .as_ref()
                    .ok_or_else(|| bad("this row has no retained native proposal"))?;
                p.validate_binding(
                    saved
                        .row
                        .proposal_revision
                        .as_deref()
                        .ok_or_else(|| bad("proposal pin missing"))?,
                )?;
                match p.preview.verification.status {
                    Status::Invalid => return Err(bad("invalid diagnostic proposal cannot apply")),
                    Status::Incomplete if !acknowledge_incomplete => {
                        return Err(bad(
                            "incomplete diagnostic proposal requires explicit acknowledgement",
                        ));
                    }
                    _ => {}
                }
                if !matches!(requested, batch::RowRequest::Ready(_)) {
                    return Err(bad("draft-error row cannot apply"));
                }
            }
        }
        // Both the original matrix and all accepted preparation payloads are
        // bounded before staged copies. The resulting current matrix still has
        // the ordinary 32MiB contract; no partial draft is ever published.
        let accepted = self
            .rows
            .iter()
            .zip(decisions)
            .filter_map(|(saved, decision)| match decision.action {
                Action::Skip => None,
                Action::Accept { .. } => saved.proposal.as_ref().map(|p| &p.recipe.fragments),
            })
            .collect::<Vec<_>>();
        bytes(&(&self.request.matrix, &accepted, decisions), 64 << 20)?;
        let mut matrix = self.request.matrix.clone();
        let design = matrix.design.as_ref();
        for ((row, saved), decision) in matrix.rows.iter_mut().zip(&self.rows).zip(decisions) {
            if matches!(decision.action, Action::Skip) {
                continue;
            }
            let batch::RowRequest::Ready(construct) = row else {
                return Err(bad("accepted draft error"));
            };
            install(
                design.ok_or_else(|| bad("source design absent"))?,
                construct,
                saved
                    .proposal
                    .as_ref()
                    .ok_or_else(|| bad("proposal missing"))?,
            )?;
        }
        let request_revision =
            bounded_json::hash(&(ENGINE_VERSION, "applied", context, &matrix, decisions))?;
        let result = Applied {
            context_revision: context.into(),
            request_revision,
            matrix,
            decisions: decisions.to_vec(),
        };
        result.validate_request(current_request, context)?;
        Ok(result)
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn propose(
    design: &super::Design,
    construct: &SelectedConstruct,
    workspace: &Workspace,
    options: &extension::Options,
    budget: &mut extension::Budget,
    row: &mut Row,
) -> Result<native::Report, Error> {
    let (method, _) = super::effective(design, construct);
    let Method::Overlap {
        overlaps,
        options: profile_options,
        finishing,
    } = method
    else {
        return Err(Error::Unsupported(
            "Library primer proposals support explicit overlap constructs only".into(),
        ));
    };
    if overlaps.is_empty() || overlaps.iter().any(|n| *n != overlaps[0]) {
        return Err(Error::Unsupported(
            "Whole-construct primer kernel requires a uniform nonempty overlap vector".into(),
        ));
    }
    if matches!(construct.target, super::TargetDeclaration::Existing(_)) {
        return Err(Error::Unsupported(
            "Existing target alone does not declare mutation or primer placement intent".into(),
        ));
    }
    let resolved = super::resolve_validated(design, construct, workspace)?;
    row.source_bindings = resolved.bindings.clone();
    row.target_revision = Some(resolved.target.revision());
    let Recipe::Overlap { recipe, .. } = &resolved.recipe else {
        return Err(bad("resolved overlap recipe absent"));
    };
    for fragment in &recipe.fragments {
        let child = match &fragment.preparation {
            recipe::Preparation::FromRun { preparation, .. }
            | recipe::Preparation::FromDerived { preparation, .. } => preparation.preparation()?,
            p => p.clone(),
        };
        if !matches!(
            child,
            recipe::Preparation::WholeLinear
                | recipe::Preparation::ExactPcr { .. }
                | recipe::Preparation::MismatchPcr { .. }
                | recipe::Preparation::OverlapExtensionPcr { .. }
        ) {
            return Err(Error::Unsupported("Active digest, paired oligo or declared chemistry must remain in its explicit manual workflow".into()));
        }
    }
    let mut intent = resolved
        .intent
        .as_ref()
        .ok_or_else(|| bad("independent literal intent absent"))?
        .edited_request();
    // A genuine saved preparation is an exact event-bound native material source,
    // not a reference stock reconstructed from marker metadata.
    for (fragment, binding) in recipe.fragments.iter().zip(&resolved.bindings) {
        let origin = match &fragment.preparation {
            recipe::Preparation::FromRun { origin, .. } => {
                Some(crate::material::run::MaterialOrigin::Run(origin.clone()))
            }
            recipe::Preparation::FromDerived { origin, .. } => Some(
                crate::material::run::MaterialOrigin::Derived(origin.clone()),
            ),
            _ => None,
        };
        if let Some(origin) = origin {
            if !intent
                .base
                .base
                .material_bindings
                .iter()
                .any(|b| b.input_id == fragment.input_id)
            {
                intent.base.base.material_bindings.push(
                    crate::cloning::assembly::intent::MaterialBinding {
                        input_id: fragment.input_id.clone(),
                        event: binding.event.clone(),
                        origin,
                    },
                );
            }
        }
    }
    let request = native::Request {
        intent,
        overlap: overlaps[0],
        options: options.clone(),
        profile_options: profile_options.clone(),
        finishing: finishing.clone(),
    };
    let report = native::design_with_budget(
        &resolved.inputs,
        &request,
        Some(workspace),
        budget,
        Some(recipe),
    )?;
    if report.intent.target.sequence != resolved.target.sequence
        || report.intent.target.topology != resolved.target.topology
    {
        return Err(bad("proposal changed independently declared intended DNA"));
    }
    Ok(report)
}
fn install(
    design: &super::Design,
    construct: &mut SelectedConstruct,
    proposal: &native::Report,
) -> Result<(), Error> {
    let choices = design.selected(&construct.choices)?;
    if choices.len() != proposal.recipe.fragments.len() {
        return Err(bad("proposal role count changed"));
    }
    let mut replacements = Vec::with_capacity(choices.len());
    for ((bin, choice), fragment) in choices.iter().zip(&proposal.recipe.fragments) {
        let (id, role) = super::source_role_ids(&design.id, &construct.id, &bin.id, &choice.id)?;
        if fragment.input_id != id || fragment.role != role {
            return Err(bad(
                "proposal input role differs from selected contribution",
            ));
        }
        let old = super::preparation_override(construct, &bin.id);
        replacements.push(super::PreparationOverride {
            bin_id: bin.id.clone(),
            preparation_reverse: old
                .map(|o| o.preparation_reverse)
                .unwrap_or(choice.preparation_reverse),
            preparation: Some(fragment.preparation.clone()),
            treatment: old.map(|o| o.treatment).unwrap_or(choice.treatment),
            generation: old
                .map(|o| o.generation.clone())
                .unwrap_or_else(|| choice.generation.clone()),
        });
    }
    match &mut construct.overrides {
        Some(overrides) => overrides.preparations = replacements,
        None => {
            construct.overrides = Some(super::ConstructOverrides {
                preparations: replacements,
                method: None,
                circular: None,
            })
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;

impl Applied {
    /// Documentary application whitelist, without importing private session authority.
    pub fn validate_request(&self, request: &Request, context: &str) -> Result<(), Error> {
        self.validate_binding(context)?;
        request.validate()?;
        if self.matrix.rows.len() != request.matrix.rows.len()
            || bounded_json::hash(&self.matrix.design)?
                != bounded_json::hash(&request.matrix.design)?
        {
            return Err(bad("application changed the shared library design"));
        }
        for ((before, after), decision) in request
            .matrix
            .rows
            .iter()
            .zip(&self.matrix.rows)
            .zip(&self.decisions)
        {
            if matches!(decision.action, Action::Skip) {
                if bounded_json::hash(before)? != bounded_json::hash(after)? {
                    return Err(bad("skipped row changed"));
                }
                continue;
            }
            let (batch::RowRequest::Ready(old), batch::RowRequest::Ready(next)) = (before, after)
            else {
                return Err(bad("accepted draft-error row"));
            };
            let design = request
                .matrix
                .design
                .as_ref()
                .ok_or_else(|| bad("source design missing"))?;
            if bounded_json::hash(&(
                &old.id,
                &old.name,
                &old.choices,
                &old.target,
                &old.standard,
                old.overrides.as_ref().and_then(|o| o.method.as_ref()),
                old.overrides.as_ref().and_then(|o| o.circular),
            ))? != bounded_json::hash(&(
                &next.id,
                &next.name,
                &next.choices,
                &next.target,
                &next.standard,
                next.overrides.as_ref().and_then(|o| o.method.as_ref()),
                next.overrides.as_ref().and_then(|o| o.circular),
            ))? {
                return Err(bad(
                    "application changed independent construct declarations",
                ));
            }
            let choices = design.selected(&old.choices)?;
            let overrides = next
                .overrides
                .as_ref()
                .ok_or_else(|| bad("accepted overrides absent"))?;
            if overrides.preparations.len() != choices.len() {
                return Err(bad("preparation override count changed"));
            }
            for ((bin, choice), prepared) in choices.iter().zip(&overrides.preparations) {
                let prior = super::preparation_override(old, &bin.id);
                let original = prior
                    .and_then(|p| p.preparation.as_ref())
                    .or(choice.preparation.as_ref())
                    .ok_or_else(|| bad("original preparation absent"))?;
                let reverse = prior
                    .map(|p| p.preparation_reverse)
                    .unwrap_or(choice.preparation_reverse);
                let generation = prior
                    .map(|p| p.generation.as_ref())
                    .unwrap_or(choice.generation.as_ref());
                let treatment = prior.map(|p| p.treatment).unwrap_or(choice.treatment);
                if prepared.bin_id != bin.id
                    || prepared.preparation_reverse != reverse
                    || prepared.treatment != treatment
                    || bounded_json::hash(&prepared.generation)? != bounded_json::hash(&generation)?
                {
                    return Err(bad("application changed physical source declarations"));
                }
                let (input_id, role) =
                    super::source_role_ids(&design.id, &old.id, &bin.id, &choice.id)?;
                let before = recipe::FragmentSpec {
                    role: role.clone(),
                    input_id: input_id.clone(),
                    reverse,
                    generation: generation.cloned(),
                    preparation: original.clone(),
                };
                let after = recipe::FragmentSpec {
                    role,
                    input_id,
                    reverse,
                    generation: prepared.generation.clone(),
                    preparation: prepared
                        .preparation
                        .as_ref()
                        .ok_or_else(|| bad("proposed preparation absent"))?
                        .clone(),
                };
                native::proposed_fragment(&before, &after)?;
            }
        }
        Ok(())
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn admit_saved_sources(
    design: &super::Design,
    construct: &SelectedConstruct,
    count: &mut usize,
    total: &mut usize,
) -> Result<(), Error> {
    let choices = design.selected(&construct.choices)?;
    let mut admitted_count = 0usize;
    let mut admitted_bytes = 0usize;
    for (bin, choice) in choices {
        let preparation = super::preparation_override(construct, &bin.id)
            .map(|p| p.preparation.as_ref())
            .unwrap_or(choice.preparation.as_ref());
        let size = match preparation {
            Some(recipe::Preparation::FromRun { origin, .. }) => {
                Some(bytes(origin, MAX_SAVED_SOURCE_BYTES)?)
            }
            Some(recipe::Preparation::FromDerived { origin, .. }) => {
                Some(bytes(origin, MAX_SAVED_SOURCE_BYTES)?)
            }
            _ => design
                .material_bindings
                .iter()
                .find(|b| b.event == choice.source)
                .map(|b| bytes(&b.origin, MAX_SAVED_SOURCE_BYTES))
                .transpose()?,
        };
        if let Some(size) = size {
            admitted_count = admitted_count.checked_add(1).ok_or(Error::TooLarge)?;
            admitted_bytes = admitted_bytes.checked_add(size).ok_or(Error::TooLarge)?;
        }
    }
    let next_count = count
        .checked_add(admitted_count)
        .filter(|n| *n <= MAX_SAVED_SOURCE_ADMISSIONS)
        .ok_or(Error::TooLarge)?;
    let next_bytes = total
        .checked_add(admitted_bytes)
        .filter(|n| *n <= MAX_SAVED_SOURCE_BYTES)
        .ok_or(Error::TooLarge)?;
    *count = next_count;
    *total = next_bytes;
    Ok(())
}

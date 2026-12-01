//! Inspect an actual live-plan reaction without inventing intermediate inputs.
//! Public pool data is documentary; selection reruns the same native prefix.
use super::{GoldenGateOptions, GoldenGateReport, prepared::Selection};
use crate::{
    encoding::bounded_json,
    material::capsule,
    planning::{
        editing,
        plan::{DesignPlan, Operation, Source},
    },
    verification::{
        self,
        checks::{CheckFinding, CheckScope, CheckVerdict, MAX_FINDINGS, RuleId},
        evidence::StepState,
    },
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};

pub const ENGINE_VERSION: &str = "live-plan-golden-gate-1";
pub const MAX_BYTES: usize = 32 << 20;
const SCOPE: &str = "One actual live-plan reaction prefix; all source fragments and finite alternatives remain visible. No intermediate target is inferred, no candidate is chosen by DNA or target correspondence, and public reports do not establish physical stock. Apply an explicit path, then verify the complete plan against its independent target.";

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub plan: DesignPlan,
    pub step_index: usize,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub engine_version: String,
    pub context_revision: String,
    pub plan_revision: String,
    pub target_revision: String,
    pub step_index: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 32>")]
    pub templates: Vec<Source>,
    pub options: GoldenGateOptions,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, StepState, 1000>")]
    pub upstream_states: Vec<StepState>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, CheckFinding, MAX_FINDINGS>"
    )]
    pub diagnostics: Vec<CheckFinding>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(
        feature = "json-schema",
        schemars(required, with = "Option<serde_json::Value>")
    )]
    pub pool: Option<GoldenGateReport>,
    pub scope: String,
    pub report_revision: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Selected {
    pub context_revision: String,
    pub parent_context: String,
    pub selection: Selection,
    pub step_index: usize,
    pub plan: DesignPlan,
    pub scope: String,
}
fn bad(message: &str) -> Error {
    Error::Format(format!("Live-plan Golden Gate: {message}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}
impl Request {
    fn reaction(&self) -> Result<(&[Source], &GoldenGateOptions), Error> {
        match self.plan.steps.get(self.step_index) {
            Some(
                Operation::GoldenGate {
                    templates, options, ..
                }
                | Operation::SelectedGoldenGate {
                    templates, options, ..
                },
            ) => {
                options.validate()?;
                if templates.is_empty() || templates.len() > 32 {
                    return Err(bad("Choose 1–32 actual input or earlier-step substrates"));
                }
                Ok((templates, options))
            }
            _ => Err(bad("Choose an existing Golden Gate operation")),
        }
    }
    /// Admit the complete authored plan before cloning its bounded native prefix.
    pub fn revision(&self, target: &Molecule) -> Result<String, Error> {
        capsule::plan_resource_preflight(&self.plan)?;
        collagene_model::bounds::model_preflight(&[target])?;
        bounded_json::preflight(&(self, target), MAX_BYTES)?;
        target.validate()?;
        if self.plan.target_revision != target.revision() {
            return Err(bad("The independent final target changed"));
        }
        let ids = self
            .plan
            .inputs
            .iter()
            .map(|input| input.id.clone())
            .collect::<Vec<_>>();
        editing::validate_steps(&ids, &self.plan.steps)?;
        self.reaction()?;
        bounded_json::hash(&(
            ENGINE_VERSION,
            verification::ENGINE_VERSION,
            &self.plan,
            self.step_index,
            target,
        ))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn inspect(&self, target: &Molecule) -> Result<Report, Error> {
        let context_revision = self.revision(target)?;
        let (templates, options) = self.reaction()?;
        // A prefix remains the same canonical plan type. Advisory declarations
        // belong to whole-plan review; omitting them here never changes chemistry.
        let prefix = DesignPlan {
            name: self.plan.name.clone(),
            target_revision: self.plan.target_revision.clone(),
            inputs: self.plan.inputs.clone(),
            steps: self.plan.steps[..self.step_index]
                .iter()
                .cloned()
                .chain(std::iter::once(Operation::GoldenGate {
                    templates: templates.to_vec(),
                    options: options.clone(),
                    // Exactly outside the admitted output range, on every platform.
                    // The probe exposes a pool without silently selecting candidate zero.
                    candidate_index: options.max_products,
                }))
                .collect(),
            standard: None,
        };
        let evaluation = verification::engine::verify_with_tracked(&prefix, target);
        let pool = evaluation.golden_gate;
        if let Some(pool) = &pool {
            let actual = templates
                .iter()
                .map(|source| match source {
                    Source::Input(id) => prefix
                        .inputs
                        .iter()
                        .find(|input| &input.id == id)
                        .map(|input| &input.molecule)
                        .ok_or_else(|| bad("Original source unavailable")),
                    Source::Step(index) => evaluation
                        .report
                        .product(*index)
                        .ok_or_else(|| bad("Actual upstream product unavailable")),
                })
                .collect::<Result<Vec<_>, Error>>()?;
            pool.validate_sources(&actual, options)?;
        }
        let diagnostics = evaluation
            .report
            .findings
            .into_iter()
            .filter(|finding| {
                if matches!(
                    finding.rule,
                    RuleId::TargetAgreement | RuleId::TargetBinding
                ) || matches!(
                    finding.verdict,
                    CheckVerdict::Pass | CheckVerdict::Informational
                ) {
                    return false;
                }
                match finding.scope {
                    CheckScope::Step { step_index } => {
                        step_index < self.step_index
                            || (step_index == self.step_index && pool.is_none())
                    }
                    CheckScope::Target { .. } => false,
                    _ => true,
                }
            })
            .collect();
        let mut report = Report {
            engine_version: ENGINE_VERSION.into(),
            context_revision,
            plan_revision: self.plan.revision(),
            target_revision: target.revision(),
            step_index: self.step_index,
            templates: templates.to_vec(),
            options: options.clone(),
            upstream_states: evaluation
                .report
                .steps
                .iter()
                .take(self.step_index)
                .map(|step| step.state)
                .collect(),
            diagnostics,
            pool,
            scope: SCOPE.into(),
            report_revision: String::new(),
        };
        report.report_revision = report.identity()?;
        report.validate_binding(&report.context_revision)?;
        Ok(report)
    }
    fn selected_plan(&self, selection: &Selection) -> Result<DesignPlan, Error> {
        let (templates, options) = self.reaction()?;
        self.plan.clone().replaced(
            self.step_index,
            Operation::SelectedGoldenGate {
                templates: templates.to_vec(),
                options: options.clone(),
                candidate_index: selection.candidate_index,
                directed_sequence_key: selection.directed_sequence_key.clone(),
                physical_sequence_key: selection.physical_sequence_key.clone(),
            },
        )
    }
    pub fn selection_revision(
        &self,
        target: &Molecule,
        selection: &Selection,
    ) -> Result<String, Error> {
        let context = self.revision(target)?;
        if selection.context_revision != context
            || selection.candidate_index >= self.reaction()?.1.max_products
            || !digest(&selection.directed_sequence_key)
            || !digest(&selection.physical_sequence_key)
        {
            return Err(bad("Selected path context or keys changed"));
        }
        let plan = self.selected_plan(selection)?;
        bounded_json::hash(&(
            ENGINE_VERSION,
            &context,
            self.step_index,
            selection,
            plan.revision(),
        ))
    }
    /// Recompute the pool; no supplied Report/duplex can authorize this edit.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn select(&self, target: &Molecule, selection: &Selection) -> Result<Selected, Error> {
        let context_revision = self.selection_revision(target, selection)?;
        let report = self.inspect(target)?;
        let candidate = report
            .pool
            .as_ref()
            .and_then(|pool| pool.candidates.get(selection.candidate_index))
            .ok_or_else(|| bad("Selected path is unavailable in the fresh native pool"))?;
        if candidate.directed_sequence_key != selection.directed_sequence_key
            || candidate.physical_sequence_key != selection.physical_sequence_key
            || !candidate.cleavage.complete
            || !candidate.restriction_site_free
        {
            return Err(bad(
                "Selected path keys changed or restriction-site absence is unproven",
            ));
        }
        let plan = self.selected_plan(selection)?;
        let selected = Selected {
            context_revision,
            parent_context: report.context_revision,
            selection: selection.clone(),
            step_index: self.step_index,
            plan,
            scope: SCOPE.into(),
        };
        selected.validate_binding(&selected.context_revision)?;
        Ok(selected)
    }
}
impl Report {
    fn preflight(&self) -> Result<(), Error> {
        if self.diagnostics.len() > MAX_FINDINGS {
            return Err(Error::TooLarge);
        }
        let mut coordinates = collagene_model::bounds::ModelBudget::default();
        for finding in &self.diagnostics {
            if finding.coordinates.len() > 64 {
                return Err(Error::TooLarge);
            }
            for location in &finding.coordinates {
                coordinates.location(location)?;
            }
            finding.validate()?;
        }
        bounded_json::preflight(self, MAX_BYTES)
    }
    fn identity(&self) -> Result<String, Error> {
        self.preflight()?;
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.plan_revision,
            &self.target_revision,
            self.step_index,
            &self.templates,
            &self.options,
            &self.upstream_states,
            &self.diagnostics,
            &self.pool,
            &self.scope,
        ))
    }
    /// Current transport integrity only; selection always reconstructs afresh.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.preflight()?;
        self.options.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || !digest(&self.plan_revision)
            || !digest(&self.target_revision)
            || self.step_index >= editing::MAX_STEPS
            || self.templates.is_empty()
            || self.templates.len() > 32
            || self.upstream_states.len() > self.step_index
            || self.diagnostics.len() > MAX_FINDINGS
            || self.scope != SCOPE
            || self.report_revision != self.identity()?
        {
            return Err(bad("Reaction report binding or shape changed"));
        }
        for source in &self.templates {
            match source {
                Source::Input(id) if !id.is_empty() && id.len() <= 128 => {}
                Source::Step(index) if *index < self.step_index => {}
                _ => return Err(bad("Reaction source locator changed")),
            }
        }
        if let Some(pool) = &self.pool {
            pool.validate_documentary()?;
            if pool.options != self.options || pool.sources.len() != self.templates.len() {
                return Err(bad("Reaction pool source scope differs"));
            }
        }
        Ok(())
    }
}
impl Selected {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        capsule::plan_resource_preflight(&self.plan)?;
        bounded_json::preflight(self, MAX_BYTES)?;
        if self.context_revision != expected
            || self.parent_context != self.selection.context_revision
            || !digest(expected)
            || !digest(&self.parent_context)
            || self.scope != SCOPE
            || self.step_index >= editing::MAX_STEPS
            || self.context_revision
                != bounded_json::hash(&(
                    ENGINE_VERSION,
                    &self.parent_context,
                    self.step_index,
                    &self.selection,
                    self.plan.revision(),
                ))?
        {
            return Err(bad("Selected operation binding changed"));
        }
        match self.plan.steps.get(self.step_index) {
            Some(Operation::SelectedGoldenGate {
                candidate_index,
                directed_sequence_key,
                physical_sequence_key,
                ..
            }) if *candidate_index == self.selection.candidate_index
                && directed_sequence_key == &self.selection.directed_sequence_key
                && physical_sequence_key == &self.selection.physical_sequence_key =>
            {
                Ok(())
            }
            _ => Err(bad(
                "Selected operation does not retain the requested exact keys",
            )),
        }
    }
}

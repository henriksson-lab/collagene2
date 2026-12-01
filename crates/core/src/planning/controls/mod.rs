//! Opt-in reference controls for explicitly declared comparisons over one plan.
//! Sources are existing inputs or products from the same fresh native replay;
//! neither a control label nor a sequence reference asserts biological function.
use crate::{
    documents::transfer::Candidate,
    encoding::bounded_json,
    planning::plan::{DesignPlan, Operation, Source},
    sequence::analysis,
    verification::{self, checks::CheckVerdict, evidence::Status},
};
use collagene_model::{Alphabet, Error, Molecule, Topology};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const ENGINE: &str = "requested-control-constructs-1";
pub const MAX_COMPARISONS: usize = 16;
pub const MAX_REPORT_BYTES: usize = 8 * 1024 * 1024;
const MAX_SOURCE_BYTES: usize = 4 * 1024 * 1024;
pub const STATEMENT: &str = "Requested sequence-reference controls from the listed inputs or reconstructed intermediates. These retain the plan's assumptions and do not establish a functional control or completed preparation. Sequence differences do not prove phenotypic discrimination.";

macro_rules! dto {
    ($item:item) => {
        #[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
pub mod export;

dto! {
    pub enum Purpose {
        /// Uses the actual template of this PCR operation, including a freshly
        /// reconstructed preceding template. It does not omit a reaction reagent.
        UnmodifiedPcrTemplate { step_index: usize },
        /// The user declares which contributing input is the background vector.
        /// Gene/function identity is not inferred from its name or annotations.
        AssemblyInputBackground { input_id: String },
        /// An explicit comparator, e.g. an untagged or previously working source.
        /// The rationale is a user statement, never evidence of that function.
        DeclaredReference { source: Source, rationale: String },
    }
}
dto! {
    pub struct Comparison {
        pub id: String,
        pub purpose: Purpose,
    }
}
dto! {
    pub struct Request {
        pub expected_plan_revision: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Comparison, MAX_COMPARISONS>")]
        pub comparisons: Vec<Comparison>,
    }
}
dto! {
    pub enum Outcome {
        Proposed { control_id: String },
        /// Literal sequence/topology equivalence includes circular rotation and
        /// reverse-complement representation, not physical strandedness/end state.
        EquivalentReference { source: Source },
        Unavailable { reason: String },
    }
}
dto! {
    pub struct ComparisonOutcome {
        pub id: String,
        pub outcome: Outcome,
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Control {
    pub id: String,
    pub source: Source,
    pub source_revision: String,
    /// One source can serve several requested purposes without cloning a panel.
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, String, MAX_COMPARISONS>"
    )]
    pub comparison_ids: Vec<String>,
    pub molecule: Molecule,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub engine: String,
    pub context_revision: String,
    pub report_revision: String,
    pub plan_revision: String,
    pub target_revision: String,
    pub request: Request,
    pub intended_status: Status,
    pub intended_failed_checks: usize,
    pub intended_blocked_checks: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
    pub assumptions: Vec<String>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, ComparisonOutcome, MAX_COMPARISONS>"
    )]
    pub outcomes: Vec<ComparisonOutcome>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, Control, MAX_COMPARISONS>"
    )]
    pub controls: Vec<Control>,
}

fn bad(reason: &str) -> Error {
    Error::Format(format!("control proposal: {reason}"))
}
fn token(value: &str, max: usize) -> bool {
    !value.trim().is_empty() && value.len() <= max && !value.chars().any(char::is_control)
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn source_shape(source: &Source) -> bool {
    match source {
        Source::Input(id) => token(id, 128),
        Source::Step(index) => *index < 1000,
    }
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        let mut seen = BTreeSet::new();
        if !digest(&self.expected_plan_revision)
            || self.comparisons.is_empty()
            || self.comparisons.len() > MAX_COMPARISONS
        {
            return Err(bad(
                "choose one to16 explicit comparisons for an exact plan",
            ));
        }
        bounded_json::preflight(self, 64 * 1024)?;
        for row in &self.comparisons {
            row.validate()?;
            if !seen.insert(&row.id) {
                return Err(bad("comparison IDs must be distinct bounded text"));
            }
        }
        Ok(())
    }
    pub fn revision(&self, candidate: &Candidate, target: &Molecule) -> Result<String, Error> {
        self.validate()?;
        candidate.validate_receipt()?;
        collagene_model::bounds::native_frame_preflight(
            [target],
            crate::formats::sequence::MAX_IMPORT_BYTES,
        )?;
        target.validate()?;
        if candidate.plan_revision != self.expected_plan_revision
            || target.revision() != candidate.plan.target_revision
        {
            return Err(bad("plan or target changed; request comparisons again"));
        }
        let catalog = crate::cloning::restriction::catalog::browsing_catalog()?;
        bounded_json::hash(&(
            ENGINE,
            verification::ENGINE_VERSION,
            catalog.content_hash(),
            &candidate.plan_revision,
            &candidate.plan.target_revision,
            self,
        ))
    }
}
impl Comparison {
    pub fn validate(&self) -> Result<(), Error> {
        let valid = token(&self.id, 128)
            && match &self.purpose {
                Purpose::UnmodifiedPcrTemplate { step_index } => *step_index < 1000,
                Purpose::AssemblyInputBackground { input_id } => token(input_id, 128),
                Purpose::DeclaredReference { source, rationale } => {
                    source_shape(source) && token(rationale, 2048)
                }
            };
        if !valid {
            return Err(bad("invalid comparison ID, source or rationale"));
        }
        Ok(())
    }
}
impl Purpose {
    /// Directly declared associations can be checked without replay. The exact
    /// PCR template association still requires the fresh plan inspection above.
    fn accepts_source(&self, source: &Source) -> bool {
        match self {
            Self::AssemblyInputBackground { input_id } => {
                matches!(source, Source::Input(id) if id == input_id)
            }
            Self::DeclaredReference {
                source: expected, ..
            } => expected == source,
            Self::UnmodifiedPcrTemplate { step_index } => match source {
                Source::Input(_) => true,
                Source::Step(index) => index < step_index,
            },
        }
    }
}

/// A graph reachability question, not a guess that an input is a biological vector.
fn contributes(plan: &DesignPlan, id: &str) -> bool {
    let Some(last) = plan.steps.len().checked_sub(1) else {
        return false;
    };
    let mut pending = vec![last];
    let mut seen = BTreeSet::new();
    while let Some(index) = pending.pop() {
        if !seen.insert(index) {
            continue;
        }
        let Some(step) = plan.steps.get(index) else {
            continue;
        };
        for source in step.sources() {
            match source {
                Source::Input(input) if input == id => return true,
                Source::Step(previous) if *previous < index => pending.push(*previous),
                _ => (),
            }
        }
    }
    false
}
fn source_for(plan: &DesignPlan, purpose: &Purpose) -> Result<Source, &'static str> {
    match purpose {
        Purpose::UnmodifiedPcrTemplate { step_index } => match plan.steps.get(*step_index) {
            Some(
                Operation::Pcr { template, .. } | Operation::PcrWithMismatches { template, .. },
            ) => {
                if matches!(template, Source::Step(index) if index >= step_index) {
                    return Err("The PCR template is not a preceding source.");
                }
                Ok(template.clone())
            }
            _ => Err("The requested operation is not an actual PCR step."),
        },
        Purpose::AssemblyInputBackground { input_id } => {
            if !contributes(plan, input_id) {
                return Err(
                    "The declared background input does not contribute to the final route.",
                );
            }
            Ok(Source::Input(input_id.clone()))
        }
        Purpose::DeclaredReference { source, .. } => Ok(source.clone()),
    }
}
fn reference_equivalent(a: &Molecule, b: &Molecule) -> bool {
    if a.topology != b.topology
        || a.sequence.alphabet() != b.sequence.alphabet()
        || a.sequence.len() != b.sequence.len()
    {
        return false;
    }
    let same = |seq: &str| {
        seq == b.sequence.as_str()
            || (a.topology == Topology::Circular
                && analysis::rotation_offset(seq, b.sequence.as_str()).is_some())
    };
    same(a.sequence.as_str())
        || a.sequence
            .reverse_complement()
            .is_ok_and(|rc| same(rc.as_str()))
}

/// Performs one ordinary native verification. Controls are not new cloning plans
/// and do not gain chemical authority from an imported report or requested label.
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(
    candidate: &Candidate,
    target: &Molecule,
    request: &Request,
    cancel: &mut impl FnMut() -> bool,
) -> Result<Report, Error> {
    candidate.validate()?;
    let context_revision = request.revision(candidate, target)?;
    if cancel() {
        return Err(Error::Unsupported("control proposal cancelled".into()));
    }
    let native = verification::engine::verify(&candidate.plan, target);
    let plan = &candidate.plan;
    let mut selected = Vec::<(Source, &Molecule, Vec<String>)>::new();
    let mut outcomes = Vec::with_capacity(request.comparisons.len());
    for comparison in &request.comparisons {
        if cancel() {
            return Err(Error::Unsupported("control proposal cancelled".into()));
        }
        let prepared = (|| -> Result<(Source, &Molecule), &'static str> {
            let source = source_for(plan, &comparison.purpose)?;
            let molecule = match &source {
                Source::Input(id) => plan
                    .inputs
                    .iter()
                    .find(|input| &input.id == id)
                    .map(|input| &input.molecule),
                Source::Step(index) => native.product(*index),
            }
            .ok_or("The requested source was not an input or a freshly reconstructed product.")?;
            if molecule.sequence.alphabet() != Alphabet::Dna {
                return Err("The requested construct comparison requires a DNA reference.");
            }
            Ok((source, molecule))
        })();
        if let Ok((_, molecule)) = &prepared {
            collagene_model::bounds::native_frame_preflight([*molecule], MAX_SOURCE_BYTES)?;
        }
        let outcome = match prepared {
            Err(reason) => Outcome::Unavailable {
                reason: reason.into(),
            },
            Ok((source, molecule)) if reference_equivalent(molecule, target) => {
                Outcome::EquivalentReference { source }
            }
            Ok((source, molecule)) => {
                let id = control_id(&context_revision, &source, &molecule.revision())?;
                if let Some((_, _, ids)) = selected.iter_mut().find(|(s, _, _)| *s == source) {
                    ids.push(comparison.id.clone());
                } else {
                    selected.push((source, molecule, vec![comparison.id.clone()]));
                }
                Outcome::Proposed { control_id: id }
            }
        };
        outcomes.push(ComparisonOutcome {
            id: comparison.id.clone(),
            outcome,
        });
    }
    // Borrowed aggregate admission precedes every amplified control-source clone.
    collagene_model::bounds::native_frame_preflight(
        selected.iter().map(|(_, molecule, _)| *molecule),
        MAX_SOURCE_BYTES,
    )?;
    let controls = selected
        .into_iter()
        .map(|(source, molecule, ids)| {
            let source_revision = molecule.revision();
            Ok(Control {
                id: control_id(&context_revision, &source, &source_revision)?,
                source,
                source_revision,
                comparison_ids: ids,
                molecule: molecule.clone(),
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let mut report = Report {
        engine: ENGINE.into(),
        context_revision,
        report_revision: String::new(),
        plan_revision: candidate.plan_revision.clone(),
        target_revision: target.revision(),
        request: request.clone(),
        intended_status: native.status,
        intended_failed_checks: native
            .findings
            .iter()
            .filter(|finding| finding.verdict == CheckVerdict::Fail)
            .count(),
        intended_blocked_checks: native
            .findings
            .iter()
            .filter(|finding| finding.verdict == CheckVerdict::Blocked)
            .count(),
        assumptions: native.assumptions,
        outcomes,
        controls,
    };
    report.report_revision = report.seal()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}
fn control_id(context: &str, source: &Source, revision: &str) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE, context, source, revision))
}
impl Report {
    fn seal(&self) -> Result<String, Error> {
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        bounded_json::hash(&(
            ENGINE,
            &self.context_revision,
            &self.plan_revision,
            &self.target_revision,
            &self.request,
            self.intended_status,
            self.intended_failed_checks,
            self.intended_blocked_checks,
            &self.assumptions,
            &self.outcomes,
            &self.controls,
        ))
    }
    /// Integrity/current shape only. Imported reports never replace inspect().
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if self.controls.len() > MAX_COMPARISONS
            || self.outcomes.len() > MAX_COMPARISONS
            || self.assumptions.len() > 64
        {
            return Err(Error::TooLarge);
        }
        collagene_model::bounds::native_frame_preflight(
            self.controls.iter().map(|c| &c.molecule),
            MAX_SOURCE_BYTES,
        )?;
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        self.request.validate()?;
        if self.engine != ENGINE
            || self.context_revision != expected
            || !digest(expected)
            || !digest(&self.plan_revision)
            || !digest(&self.target_revision)
            || self.plan_revision != self.request.expected_plan_revision
            || self.controls.len() > MAX_COMPARISONS
            || self.outcomes.len() != self.request.comparisons.len()
            || self.assumptions.len() > 64
            || self.assumptions.iter().any(|s| s.len() > 8192)
            || self.intended_failed_checks > verification::checks::MAX_FINDINGS
            || self.intended_blocked_checks > verification::checks::MAX_FINDINGS
        {
            return Err(bad("report binding or resource shape differs"));
        }
        let mut ids = BTreeSet::new();
        let mut proposed_comparisons = BTreeSet::new();
        for (index, control) in self.controls.iter().enumerate() {
            control.molecule.validate()?;
            if !ids.insert(&control.id)
                || !source_shape(&control.source)
                || self.controls[..index]
                    .iter()
                    .any(|previous| previous.source == control.source)
                || control.molecule.sequence.alphabet() != Alphabet::Dna
                || control.source_revision != control.molecule.revision()
                || control.id != control_id(expected, &control.source, &control.source_revision)?
                || control.comparison_ids.is_empty()
                || control.comparison_ids.len() > MAX_COMPARISONS
            {
                return Err(bad("control source integrity differs"));
            }
            for comparison in &control.comparison_ids {
                if !proposed_comparisons.insert(comparison)
                    || !self.request.comparisons.iter().any(|row| &row.id == comparison)
                    || !self.outcomes.iter().any(|row| &row.id == comparison && matches!(&row.outcome, Outcome::Proposed { control_id } if control_id == &control.id))
                { return Err(bad("control has an extra or duplicate comparison")); }
            }
        }
        for (comparison, outcome) in self.request.comparisons.iter().zip(&self.outcomes) {
            if comparison.id != outcome.id {
                return Err(bad("comparison order differs"));
            }
            match &outcome.outcome {
                Outcome::Proposed { control_id }
                    if self
                        .controls
                        .iter()
                        .filter(|control| {
                            &control.id == control_id
                                && control.comparison_ids.contains(&comparison.id)
                                && comparison.purpose.accepts_source(&control.source)
                        })
                        .count()
                        == 1 =>
                {
                    ()
                }
                Outcome::EquivalentReference { source }
                    if source_shape(source) && comparison.purpose.accepts_source(source) =>
                {
                    ()
                }
                Outcome::Unavailable { reason } if token(reason, 4096) => (),
                _ => return Err(bad("comparison outcome differs")),
            }
        }
        if self.report_revision != self.seal()? {
            return Err(bad("report integrity differs"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;

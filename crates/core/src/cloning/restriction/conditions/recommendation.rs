//! Bounded documentary stage recommendations; this never executes a digest.
use super::{CommonCondition, EvidenceAssessment, EvidenceStatus, ReactionConditions, catalog};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, io::Write};

pub const MAX_OPTIONS: usize = 256;
pub const MAX_SEQUENCES: usize = 16;
const MAX_WORK: usize = 2_000_000;
const MAX_BYTES: usize = 192 * 1024;
pub const STRATEGY: &str = "exact-activity-greedy-stage-cover-1";
macro_rules! dto { ($($item:tt)*) => {
    #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
    #[cfg_attr(feature="json-schema", derive(schemars::JsonSchema))]
    #[serde(deny_unknown_fields)] $($item)*
}; }
dto! {
    pub struct Product {
        pub enzyme_id: String,
        pub formulation_id: Option<String>,
        pub activity: EvidenceAssessment,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, catalog::FactValue, 64>")]
        pub values: Vec<catalog::FactValue>,
    }
}
dto! {
    pub struct Stage {
        pub buffer: String,
        pub temperature_milli_c: i32,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Product, 64>")]
        pub products: Vec<Product>,
        pub activity_status: EvidenceStatus,
        /// Present only when the existing single-stage form can express the contexts.
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema", schemars(required))]
        pub choice: Option<CommonCondition>,
    }
}
dto! {
    pub struct StageUse {
        pub option_index: usize,
        /// Exact indices into the enclosing conditions report's ordered formulations.
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, usize, 64>")]
        pub enzyme_indices: Vec<usize>,
    }
}
dto! {
    pub enum Action {
        HeatInactivate {
            enzyme_index: usize,
            instruction_index: usize,
            temperature_milli_c: i32,
            minutes: u32,
        },
        /// A required operator action, not a claim of recovery or enzyme removal.
        CleanupAndRebuffer {
            buffer: String,
            #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, usize, 16>")]
            guidance_indices: Vec<usize>,
        },
        SetTemperature { temperature_milli_c: i32 },
    }
}
dto! {
    #[derive(Copy)]
    pub enum TransitionStatus { DocumentedActions, MissingEvidence }
}
dto! {
    pub struct Transition {
        pub after_stage: usize,
        pub status: TransitionStatus,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Action, 66>")]
        pub actions: Vec<Action>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, String, 8>")]
        pub unresolved: Vec<String>,
    }
}
dto! {
    pub struct Sequential {
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, StageUse, 64>")]
        pub stages: Vec<StageUse>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Transition, 63>")]
        pub transitions: Vec<Transition>,
    }
}
dto! {
    pub struct Report {
        pub strategy: String,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Stage, MAX_OPTIONS>")]
        pub options: Vec<Stage>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Sequential, MAX_SEQUENCES>")]
        pub sequential: Vec<Sequential>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, catalog::setup::SequentialGuidance, 16>")]
        pub transition_guidance: Vec<catalog::setup::SequentialGuidance>,
        pub candidate_enumeration_complete: bool,
        /// The bounded greedy stage cover is never an exhaustive order optimizer.
        pub sequential_search_exhaustive: bool,
        /// Explicit enumeration/product/cover decisions; not total runtime or cleavage work.
        pub work_used: usize,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, String, 64>")]
        pub limitations: Vec<String>,
    }
}
impl Product {
    pub fn activity_values(&self) -> String {
        self.values
            .iter()
            .map(|value| match value {
                catalog::FactValue::Percent(value) => format!("{value}% relative activity"),
                catalog::FactValue::LessThanPercent(value) => {
                    format!("<{value}% relative activity")
                }
                catalog::FactValue::Untested => "not tested".into(),
                catalog::FactValue::Unknown(reason) => format!("unknown: {reason}"),
                _ => "not an activity observation".into(),
            })
            .collect::<Vec<_>>()
            .join("; ")
    }
}
struct Work(usize);
impl Work {
    fn charge(&mut self) -> bool {
        if self.0 == MAX_WORK {
            return false;
        }
        self.0 += 1;
        true
    }
}
struct Count(usize);
impl Write for Count {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0 = self
            .0
            .checked_add(bytes.len())
            .filter(|size| *size <= MAX_BYTES)
            .ok_or_else(|| std::io::Error::other("recommendation size bound"))?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn size(value: &impl Serialize) -> Option<usize> {
    let mut count = Count(0);
    serde_json::to_writer(&mut count, value).ok()?;
    Some(count.0)
}
fn fits(value: &impl Serialize) -> bool {
    size(value).is_some()
}
fn candidate_fits(value: &impl Serialize) -> bool {
    size(value).is_some_and(|size| size <= MAX_BYTES - 4096)
}
impl Report {
    pub fn simultaneous_count(&self) -> usize {
        self.options
            .iter()
            .filter(|stage| stage.activity_status == EvidenceStatus::Known)
            .count()
    }
    /// Checks documentary references against the retained exact formulation records.
    pub(super) fn validate(
        &self,
        forms: &[super::FormulationAssessment],
        options: &ReactionConditions,
    ) -> Result<(), Error> {
        if self.strategy != STRATEGY
            || self.options.len() > MAX_OPTIONS
            || self.sequential.len() > MAX_SEQUENCES
            || self.transition_guidance.len() > 16
            || self.sequential_search_exhaustive
            || self.work_used > MAX_WORK
            || !fits(self)
        {
            return Err(super::bad("invalid bounded recommendation shape"));
        }
        for stage in &self.options {
            if stage.products.len() != forms.len()
                || stage.buffer.is_empty()
                || stage.buffer.len() > 128
                || !(0..=100_000).contains(&stage.temperature_milli_c)
                || stage.activity_status
                    != super::combined(stage.products.iter().map(|product| product.activity.status))
            {
                return Err(super::bad("invalid condition option"));
            }
            for (product, form) in stage.products.iter().zip(forms) {
                if product.enzyme_id != form.enzyme_id
                    || product.formulation_id.as_ref()
                        != form.formulation.as_ref().map(|form| &form.id)
                    || product.activity.evidence_indices.len() > 64
                    || product.activity.available_contexts.len() > 64
                    || product.values.len() != product.activity.evidence_indices.len()
                {
                    return Err(super::bad("invalid recommendation product binding"));
                }
                for (index, value) in product
                    .activity
                    .evidence_indices
                    .iter()
                    .zip(&product.values)
                {
                    let fact = form
                        .formulation
                        .as_ref()
                        .and_then(|form| form.evidence.get(*index))
                        .ok_or_else(|| super::bad("missing recommendation evidence row"))?;
                    if fact.condition
                        != (catalog::Condition::BufferActivity {
                            buffer: stage.buffer.clone(),
                            temperature_milli_c: stage.temperature_milli_c,
                        })
                        || &fact.value != value
                    {
                        return Err(super::bad(
                            "recommendation observation differs from retained evidence",
                        ));
                    }
                }
            }
            if let Some(choice) = &stage.choice {
                if stage.activity_status != EvidenceStatus::Known
                    || choice.buffer != stage.buffer
                    || choice.temperature_milli_c != stage.temperature_milli_c
                    || !super::text(&choice.activity_context, 256)
                    || choice.temperature_context.len() > 256
                {
                    return Err(super::bad("condition application choice differs"));
                }
            }
        }
        let borrowed = forms
            .iter()
            .map(|form| form.formulation.as_ref())
            .collect::<Vec<_>>();
        for sequence in &self.sequential {
            if !(2..=forms.len()).contains(&sequence.stages.len())
                || sequence.transitions.len() + 1 != sequence.stages.len()
            {
                return Err(super::bad("invalid sequential stage roster"));
            }
            let mut selected = BTreeSet::new();
            for stage in &sequence.stages {
                let option = self
                    .options
                    .get(stage.option_index)
                    .ok_or_else(|| super::bad("missing sequential condition option"))?;
                if stage.enzyme_indices.is_empty() || stage.enzyme_indices.len() > forms.len() {
                    return Err(super::bad("invalid sequential product roster"));
                }
                for index in &stage.enzyme_indices {
                    if !selected.insert(*index)
                        || option
                            .products
                            .get(*index)
                            .is_none_or(|product| product.activity.status != EvidenceStatus::Known)
                    {
                        return Err(super::bad(
                            "sequential stage repeats or lacks supported product activity",
                        ));
                    }
                }
            }
            if selected.len() != options.formulations.len() {
                return Err(super::bad(
                    "sequential roster does not cover every requested formulation",
                ));
            }
            for (index, pair) in sequence.stages.windows(2).enumerate() {
                let prior = sequence.stages[..=index]
                    .iter()
                    .flat_map(|stage| stage.enzyme_indices.iter().copied())
                    .collect::<Vec<_>>();
                let expected = transition(
                    index,
                    &pair[0],
                    &pair[1],
                    &prior,
                    &self.options,
                    &borrowed,
                    &self.transition_guidance,
                );
                if sequence.transitions[index] != expected {
                    return Err(super::bad(
                        "transition differs from its literal documentary instructions",
                    ));
                }
            }
        }
        Ok(())
    }
    pub fn protocol_lines(&self, names: &[String]) -> Vec<String> {
        let name = |index: usize| {
            names
                .get(index)
                .cloned()
                .unwrap_or_else(|| format!("Enzyme {}", index + 1))
        };
        let mut lines = Vec::new();
        for option in self
            .options
            .iter()
            .filter(|option| option.activity_status == EvidenceStatus::Known)
        {
            let products = option
                .products
                .iter()
                .enumerate()
                .map(|(index, product)| format!("{}: {}", name(index), product.activity_values()))
                .collect::<Vec<_>>()
                .join("; ");
            lines.push(format!(
                "Activity-supported alternative: {} at {} °C. {}.",
                option.buffer,
                option.temperature_milli_c as f64 / 1000.0,
                products
            ));
        }
        for (index, sequence) in self
            .sequential
            .iter()
            .filter(|sequence| sequence.stages.len() > 1)
            .enumerate()
        {
            lines.push(format!(
                "Sequential alternative {} — review before use:",
                index + 1
            ));
            for (stage_index, stage) in sequence.stages.iter().enumerate() {
                if let Some(option) = self.options.get(stage.option_index) {
                    lines.push(format!(
                        "Stage {}: {} in {} at {} °C.",
                        stage_index + 1,
                        stage
                            .enzyme_indices
                            .iter()
                            .map(|index| name(*index))
                            .collect::<Vec<_>>()
                            .join(" + "),
                        option.buffer,
                        option.temperature_milli_c as f64 / 1000.0
                    ));
                }
                if let Some(transition) = sequence.transitions.get(stage_index) {
                    for action in &transition.actions {
                        lines.push(match action {
                            Action::HeatInactivate { enzyme_index, temperature_milli_c, minutes, .. } => format!("Heat-inactivation guidance for {}: {} °C for {} minutes.", name(*enzyme_index), *temperature_milli_c as f64 / 1000.0, minutes),
                            Action::CleanupAndRebuffer { buffer, .. } => format!("Required: isolate DNA and reconstitute in {buffer}. Recovery and residual carryover are not established."),
                            Action::SetTemperature { temperature_milli_c } => format!("Set the next stage to {} °C.", *temperature_milli_c as f64 / 1000.0),
                        });
                    }
                    lines.extend(transition.unresolved.iter().cloned());
                }
            }
        }
        if !self.candidate_enumeration_complete {
            lines.push("Not all buffer and temperature combinations were assessed.".into());
        }
        lines.extend(self.limitations.iter().cloned());
        lines
    }
}

pub(super) fn generate(
    forms: &[Option<&catalog::Formulation>],
    options: &ReactionConditions,
    guidance: &[catalog::setup::SequentialGuidance],
) -> Report {
    let mut report = Report {
        strategy: STRATEGY.into(),
        options: Vec::new(),
        sequential: Vec::new(),
        transition_guidance: guidance.to_vec(),
        candidate_enumeration_complete: true,
        sequential_search_exhaustive: false,
        work_used: 0,
        limitations: vec![
            "Activity percentages describe recorded assays, not digestion yield, completion time or star safety. No HF substitution is made.".into(),
            "Sequential alternatives require operator review. They do not insert operations, change material chemistry or prove cleanup/removal. Stage duration is not extrapolated from activity.".into(),
        ],
    };
    let mut work = Work(0);
    let mut settings = BTreeSet::new();
    'enumerate: for form in forms.iter().flatten() {
        for evidence in &form.evidence {
            if !work.charge() {
                report.candidate_enumeration_complete = false;
                break 'enumerate;
            }
            if let catalog::Condition::BufferActivity {
                buffer,
                temperature_milli_c,
            } = &evidence.condition
            {
                settings.insert((buffer.as_str(), *temperature_milli_c));
            }
        }
    }
    for (buffer, temperature) in settings {
        if report.options.len() == MAX_OPTIONS {
            report.candidate_enumeration_complete = false;
            break;
        }
        let condition = catalog::Condition::BufferActivity {
            buffer: buffer.into(),
            temperature_milli_c: temperature,
        };
        let mut local = options.clone();
        local.buffer = buffer.into();
        local.temperature_milli_c = temperature;
        let mut products = Vec::new();
        for (form, choice) in forms.iter().zip(&options.formulations) {
            if !work.charge() {
                report.candidate_enumeration_complete = false;
                break;
            }
            let activity = form.map_or_else(super::unknown, |form| {
                super::assessment(
                    form,
                    &condition,
                    options.activity_context.as_deref(),
                    &local,
                )
            });
            let values = form.map_or_else(Vec::new, |form| {
                activity
                    .evidence_indices
                    .iter()
                    .map(|index| form.evidence[*index].value.clone())
                    .collect()
            });
            products.push(Product {
                enzyme_id: choice.enzyme_id.clone(),
                formulation_id: choice.formulation_id.clone(),
                activity,
                values,
            });
        }
        if products.len() != forms.len() {
            break;
        }
        let activity_status =
            super::combined(products.iter().map(|product| product.activity.status));
        let contexts = products
            .iter()
            .flat_map(|product| &product.activity.available_contexts)
            .collect::<BTreeSet<_>>();
        let activity_context = options
            .activity_context
            .as_ref()
            .or_else(|| (contexts.len() == 1).then(|| *contexts.first().unwrap()));
        let choice = (activity_status == EvidenceStatus::Known)
            .then(|| {
                activity_context.map(|context| CommonCondition {
                    buffer: buffer.into(),
                    temperature_milli_c: temperature,
                    activity_context: context.clone(),
                    temperature_context: options.temperature_context.clone().unwrap_or_default(),
                })
            })
            .flatten();
        report.options.push(Stage {
            buffer: buffer.into(),
            temperature_milli_c: temperature,
            products,
            activity_status,
            choice,
        });
        if !candidate_fits(&report) {
            report.options.pop();
            report.candidate_enumeration_complete = false;
            break;
        }
    }
    // One alternative per initial option, greedily covering the largest remaining
    // set; ties retain canonical buffer/temperature order. No optimality claim.
    for seed in 0..report.options.len() {
        if report.sequential.len() == MAX_SEQUENCES || work.0 == MAX_WORK {
            break;
        }
        let mut remaining = (0..forms.len()).collect::<BTreeSet<_>>();
        let mut stages = Vec::new();
        let mut candidate = seed;
        loop {
            let covered = remaining
                .iter()
                .copied()
                .filter(|index| {
                    report.options[candidate].products[*index].activity.status
                        == EvidenceStatus::Known
                })
                .collect::<Vec<_>>();
            if covered.is_empty() {
                break;
            }
            for index in &covered {
                remaining.remove(index);
            }
            stages.push(StageUse {
                option_index: candidate,
                enzyme_indices: covered,
            });
            if remaining.is_empty() {
                break;
            }
            let mut best = None;
            for (index, option) in report.options.iter().enumerate() {
                let mut coverage = 0;
                for product in &remaining {
                    if !work.charge() {
                        break;
                    }
                    coverage += usize::from(
                        option.products[*product].activity.status == EvidenceStatus::Known,
                    );
                }
                if coverage > best.map_or(0, |(_, count)| count) {
                    best = Some((index, coverage));
                }
            }
            let Some((index, _)) = best else {
                break;
            };
            if work.0 == MAX_WORK {
                break;
            }
            candidate = index;
        }
        if !remaining.is_empty() || stages.len() < 2 || work.0 == MAX_WORK {
            continue;
        }
        let transitions = stages
            .windows(2)
            .enumerate()
            .map(|(index, pair)| {
                let prior = stages[..=index]
                    .iter()
                    .flat_map(|stage| stage.enzyme_indices.iter().copied())
                    .collect::<Vec<_>>();
                transition(
                    index,
                    &pair[0],
                    &pair[1],
                    &prior,
                    &report.options,
                    forms,
                    guidance,
                )
            })
            .collect();
        let sequence = Sequential {
            stages,
            transitions,
        };
        if !report.sequential.contains(&sequence) {
            report.sequential.push(sequence);
            if !candidate_fits(&report) {
                report.sequential.pop();
                break;
            }
        }
    }
    if work.0 == MAX_WORK {
        report.limitations.push("The recommendation work limit was reached; unexplored conditions/orders remain unknown.".into());
    }
    if report.sequential.is_empty() && report.simultaneous_count() == 0 {
        report.limitations.push("The retained evidence did not supply a complete stage cover. Missing, conflicting or unresolved contexts must be resolved before proposing that combination.".into());
    }
    report.work_used = work.0;
    report
}
fn transition(
    index: usize,
    previous: &StageUse,
    next: &StageUse,
    prior: &[usize],
    options: &[Stage],
    forms: &[Option<&catalog::Formulation>],
    guidance: &[catalog::setup::SequentialGuidance],
) -> Transition {
    let mut actions = Vec::new();
    let mut unresolved = Vec::new();
    let mut missing_heat = false;
    let mut status = TransitionStatus::DocumentedActions;
    if index > 0 {
        unresolved.push("Carryover from earlier stages remains unestablished; previous cleanup or heating is not treated as proof of removal.".into());
    }
    for enzyme_index in &previous.enzyme_indices {
        if let Some((instruction_index, instruction)) = forms[*enzyme_index]
            .and_then(|form| form.setup.as_ref())
            .and_then(|setup| setup.heat_inactivation.iter().enumerate().next())
        {
            actions.push(Action::HeatInactivate {
                enzyme_index: *enzyme_index,
                instruction_index,
                temperature_milli_c: instruction.temperature_milli_c,
                minutes: instruction.minutes,
            });
        } else {
            missing_heat = true;
        }
    }
    let buffer_changed = options[previous.option_index].buffer != options[next.option_index].buffer;
    if buffer_changed || missing_heat {
        let vendors = prior
            .iter()
            .filter_map(|index| forms[*index].map(|form| form.vendor.as_str()))
            .collect::<BTreeSet<_>>();
        let references = guidance
            .iter()
            .enumerate()
            .filter(|(_, row)| vendors.contains(row.vendor.as_str()))
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        let supported = vendors.iter().all(|vendor| {
            references
                .iter()
                .any(|index| guidance[*index].vendor == *vendor)
        });
        if supported && !references.is_empty() {
            actions.push(Action::CleanupAndRebuffer {
                buffer: options[next.option_index].buffer.clone(),
                guidance_indices: references,
            });
            unresolved.push("Cleanup recovery, residual enzymes and buffer carryover are not established; review the chosen cleanup method and next-stage setup.".into());
        } else {
            status = TransitionStatus::MissingEvidence;
            unresolved.push("No admitted cleanup/rebuffer instruction covers every previous-stage formulation; this transition is unresolved.".into());
        }
    } else {
        unresolved.push("Heat-inactivation instructions are documentary support; complete inactivation and downstream compatibility in this mixture are not established.".into());
    }
    actions.push(Action::SetTemperature {
        temperature_milli_c: options[next.option_index].temperature_milli_c,
    });
    Transition {
        after_stage: index,
        status,
        actions,
        unresolved,
    }
}

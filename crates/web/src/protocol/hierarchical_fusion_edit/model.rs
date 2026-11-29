use collagene_core::{
    cloning::{
        golden_gate::{fusion_design, hierarchical_fusion as native},
        ligation::profiles,
    },
    planning::plan::{DesignPlan, Operation},
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReactionDraft {
    pub step: usize,
    pub enabled: bool,
    pub profile_id: String,
    pub weight_numerator: String,
    pub weight_denominator: String,
    pub windows: String,
    pub reject_palindromes: bool,
    pub distinct_reverse_complements: bool,
    pub minimum_hamming: String,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Form {
    pub reactions: Vec<ReactionDraft>,
    pub mutable: Vec<(usize, bool)>,
    pub states: String,
    pub candidates: String,
    pub search_work: String,
    pub scoring_work: String,
    pub native_evaluations: String,
    pub capture_bytes: String,
    pub report_bytes: String,
}
#[derive(Clone, Debug)]
pub struct Settings {
    pub reactions: Vec<native::Reaction>,
    pub mutable_preparations: Vec<usize>,
    pub limits: native::Limits,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stamp {
    pub parent_revision: String,
    pub epoch: u64,
    pub source_generation: u64,
    pub invalidation: u64,
    pub form: Form,
}
impl Stamp {
    pub fn validate(&self, current: &Self) -> Result<(), String> {
        if self != current {
            return Err(
                "The plan, source versions or search settings changed. Inspect again.".into(),
            );
        }
        Ok(())
    }
}
fn number(value: &str) -> Result<usize, String> {
    if value.is_empty() || value.len() > 20 || !value.bytes().all(|b| b.is_ascii_digit()) {
        return Err("Enter a bounded whole number.".into());
    }
    value
        .parse()
        .map_err(|_| "Whole number exceeds its bound.".into())
}
impl Form {
    pub fn new(plan: &DesignPlan) -> Self {
        let limits = native::Limits::default();
        Self {
            reactions: plan
                .steps
                .iter()
                .enumerate()
                .filter_map(|(step, operation)| {
                    matches!(operation, Operation::SelectedGoldenGate { .. }).then(|| {
                        ReactionDraft {
                            step,
                            enabled: false,
                            profile_id: String::new(),
                            weight_numerator: "1".into(),
                            weight_denominator: "1".into(),
                            windows: String::new(),
                            reject_palindromes: false,
                            distinct_reverse_complements: false,
                            minimum_hamming: "0".into(),
                        }
                    })
                })
                .collect(),
            mutable: plan
                .steps
                .iter()
                .enumerate()
                .filter_map(|(step, operation)| {
                    matches!(operation, Operation::Pcr { .. }).then_some((step, false))
                })
                .collect(),
            states: limits.max_states.to_string(),
            candidates: limits.max_candidates.to_string(),
            search_work: limits.max_search_work.to_string(),
            scoring_work: limits.max_scoring_work.to_string(),
            native_evaluations: limits.max_native_evaluations.to_string(),
            capture_bytes: limits.max_capture_work_bytes.to_string(),
            report_bytes: limits.max_report_bytes.to_string(),
        }
    }
    pub fn settings(&self, catalogue: &[profiles::Summary]) -> Result<Settings, String> {
        if self.reactions.len() > 1000 || self.mutable.len() > 1000 {
            return Err("The plan step roster exceeds its bound.".into());
        }
        // Disabled text is bounded too; toggling a row cannot bypass admission.
        for row in &self.reactions {
            if row.profile_id.len() > 256
                || row.windows.len() > 4096
                || row.weight_numerator.len() > 20
                || row.weight_denominator.len() > 20
                || row.minimum_hamming.len() > 20
            {
                return Err("Reaction settings exceed their text bounds.".into());
            }
        }
        let mut reactions = Vec::new();
        for row in self.reactions.iter().filter(|row| row.enabled) {
            let profile = catalogue
                .iter()
                .find(|profile| profile.profile.profile_id == row.profile_id)
                .ok_or(
                    "Choose an explicit published pairing profile for every selected reaction.",
                )?;
            let mut windows = Vec::new();
            for line in row.windows.lines().filter(|line| !line.trim().is_empty()) {
                let words = line.split_whitespace().collect::<Vec<_>>();
                if words.len() != 3 || windows.len() >= 32 {
                    return Err(
                        "Each window needs: junction number, minimum shift, maximum shift.".into(),
                    );
                }
                let junction = number(words[0])?
                    .checked_sub(1)
                    .ok_or("Junction numbers start at 1.")?;
                let min_shift: i32 = words[1].parse().map_err(|_| "Invalid minimum shift.")?;
                let max_shift: i32 = words[2].parse().map_err(|_| "Invalid maximum shift.")?;
                if min_shift < -128 || max_shift > 128 || min_shift > max_shift {
                    return Err("Shifts must form an ordered range within −128…128.".into());
                }
                if windows
                    .iter()
                    .any(|window: &fusion_design::Window| window.junction == junction)
                {
                    return Err("Declare a junction only once in each reaction.".into());
                }
                windows.push(fusion_design::Window {
                    junction,
                    min_shift,
                    max_shift,
                });
            }
            windows.sort_by_key(|window| window.junction);
            let numerator =
                u32::try_from(number(&row.weight_numerator)?).map_err(|_| "Weight too large.")?;
            let denominator =
                u32::try_from(number(&row.weight_denominator)?).map_err(|_| "Weight too large.")?;
            reactions.push(native::Reaction {
                assembly_step: row.step,
                profile: profile.profile.clone(),
                enzyme_formulation: profile.enzyme_formulation.clone(),
                weight: native::PositiveWeight::new(numerator, denominator)
                    .map_err(|error| error.to_string())?,
                windows,
                constraints: fusion_design::Constraints {
                    reject_palindromes: row.reject_palindromes,
                    distinct_reverse_complements: row.distinct_reverse_complements,
                    minimum_hamming: number(&row.minimum_hamming)?,
                },
            });
        }
        let mutable_preparations = self
            .mutable
            .iter()
            .filter(|(_, enabled)| *enabled)
            .map(|(step, _)| *step)
            .collect::<Vec<_>>();
        if reactions.is_empty()
            || reactions.len() > native::MAX_REACTIONS
            || mutable_preparations.is_empty()
            || mutable_preparations.len() > native::MAX_VARIABLES
        {
            return Err(
                "Choose 1–8 selected Golden Gate reactions and 1–128 mutable exact PCR steps."
                    .into(),
            );
        }
        let limits = native::Limits {
            max_states: number(&self.states)?,
            max_candidates: number(&self.candidates)?,
            max_search_work: number(&self.search_work)?,
            max_scoring_work: number(&self.scoring_work)?,
            max_native_evaluations: number(&self.native_evaluations)?,
            max_capture_work_bytes: number(&self.capture_bytes)?,
            max_report_bytes: number(&self.report_bytes)?,
        };
        limits.validate().map_err(|error| error.to_string())?;
        Ok(Settings {
            reactions,
            mutable_preparations,
            limits,
        })
    }
}

pub fn validate_staged(parent: &DesignPlan, result: &native::Materialized) -> Result<(), String> {
    result
        .validate_binding(&result.context_revision)
        .map_err(|error| error.to_string())?;
    if parent.inputs.len() != result.plan.inputs.len()
        || parent
            .inputs
            .iter()
            .zip(&result.plan.inputs)
            .any(|(left, right)| {
                left.id != right.id
                    || left.revision != right.revision
                    || left.molecule != right.molecule
            })
        || parent.target_revision != result.plan.target_revision
        || parent.name != result.plan.name
        || parent.steps.len() != result.plan.steps.len()
    {
        return Err("The returned plan changed the bound sources, target or stage roster.".into());
    }
    Ok(())
}

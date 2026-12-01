use crate::restriction::reaction_conditions_model::Draft as ConditionsDraft;
use collagene_core::cloning::restriction::{
    catalog::{self, catalog::browsing::BrowsingCatalog},
    stages::{self, Action},
};

#[derive(Clone, PartialEq, Eq)]
pub(super) struct Stage {
    pub enzyme_ids: Vec<String>,
    pub conditions: ConditionsDraft,
    pub after: Vec<Action>,
}

#[derive(Clone, PartialEq, Eq)]
pub(super) struct Form {
    pub checked: bool,
    pub stages: Vec<Stage>,
    pub path: Vec<usize>,
    pub limits: stages::Limits,
}
impl Form {
    pub fn capture(request: &stages::Request) -> Self {
        Self {
            checked: matches!(request.mode, stages::Mode::PositionalChecked),
            stages: request
                .stages
                .iter()
                .map(|stage| Stage {
                    enzyme_ids: stage
                        .selection
                        .enzymes
                        .iter()
                        .map(|enzyme| enzyme.id.clone())
                        .collect(),
                    conditions: ConditionsDraft::from_saved(stage.conditions.clone()),
                    after: stage.after.clone(),
                })
                .collect(),
            path: request.selected_path.clone(),
            limits: request.limits.clone(),
        }
    }
    pub fn request(&self, catalogue: &BrowsingCatalog) -> Result<stages::Request, String> {
        if self.stages.is_empty() || self.stages.len() > 8 || self.path.len() > 8 {
            return Err("Declare 1–8 digest stages".into());
        }
        let mut stages = Vec::with_capacity(self.stages.len());
        for stage in &self.stages {
            if stage.enzyme_ids.is_empty()
                || stage.enzyme_ids.len() > 12
                || stage.enzyme_ids.iter().any(|id| id.len() > 96)
                || stage.after.len() > 16
            {
                return Err(
                    "Choose 1–12 active enzymes per stage and at most 16 transitions".into(),
                );
            }
            stage.conditions.validate_raw()?;
            let selection =
                catalog::select(catalogue, &stage.enzyme_ids).map_err(|error| error.to_string())?;
            let conditions = stage.conditions.options(catalogue, &selection)?;
            stages.push(stages::Stage {
                selection,
                conditions,
                after: stage.after.clone(),
            });
        }
        let request = stages::Request {
            mode: if self.checked {
                stages::Mode::PositionalChecked
            } else {
                stages::Mode::AssumedComplete
            },
            stages,
            selected_path: self.path.clone(),
            limits: self.limits.clone(),
        };
        request.validate().map_err(|error| error.to_string())?;
        Ok(request)
    }
    pub fn add_stage(&mut self) -> Result<(), String> {
        if self.stages.len() >= 8 {
            return Err("At most 8 digest stages are supported".into());
        }
        self.stages.push(Stage {
            enzyme_ids: Vec::new(),
            conditions: ConditionsDraft::from_saved(None),
            after: Vec::new(),
        });
        // A changed roster needs a new explicit product choice.
        self.path.clear();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request() -> stages::Request {
        let catalogue = catalog::browsing_catalog().unwrap();
        stages::Request {
            mode: stages::Mode::PositionalChecked,
            stages: vec![stages::Stage {
                selection: catalog::select(&catalogue, &["bsai".into()]).unwrap(),
                conditions: None,
                after: vec![Action::CleanupAndRebuffer {
                    guidance_index: 0,
                    buffer: "rCutSmart".into(),
                    assumption: "Declared complete cleanup; no recovery claim".into(),
                }],
            }],
            selected_path: vec![1],
            limits: stages::Limits::default(),
        }
    }

    #[test]
    fn staged_form_roundtrip_retains_exact_transition_and_selected_path() {
        let mut request = request();
        let catalogue = catalog::browsing_catalog().unwrap();
        let enzyme_id = request.stages[0].selection.enzymes[0].id.clone();
        let product = catalogue
            .edition()
            .formulations
            .iter()
            .find(|product| product.id == "neb-r3733" && product.enzyme == enzyme_id)
            .unwrap();
        request.stages[0].conditions = Some(
            collagene_core::cloning::restriction::conditions::ReactionConditions {
                schema_version: 2,
                formulations: vec![
                    collagene_core::cloning::restriction::conditions::ChosenFormulation {
                        enzyme_id: enzyme_id.clone(),
                        formulation_id: Some(product.id.clone()),
                    },
                ],
                buffer: "rCutSmart".into(),
                temperature_milli_c: 37_000,
                incubation_minutes: 60,
                minimum_activity_percent: 50,
                activity_context: None,
                temperature_context: None,
                setup: None,
            },
        );
        let captured = Form::capture(&request);
        assert_eq!(captured.stages[0].enzyme_ids, [enzyme_id]);
        assert_ne!(
            captured.stages[0].enzyme_ids[0],
            request.stages[0].selection.enzymes[0].enzyme.name
        );
        let restored = captured.request(&catalogue).unwrap();
        assert_eq!(restored.mode, request.mode);
        assert_eq!(restored.stages[0].selection, request.stages[0].selection);
        assert_eq!(restored.stages[0].after, request.stages[0].after);
        assert_eq!(restored.selected_path, [1]);
        assert_eq!(restored.stages[0].conditions, request.stages[0].conditions);
    }

    #[test]
    fn adding_stage_clears_only_path_and_disabled_conditions_remain_bounded() {
        let request = request();
        let catalogue = catalog::browsing_catalog().unwrap();
        let mut form = Form::capture(&request);
        let first = form.stages[0].clone();
        form.add_stage().unwrap();
        assert!(form.path.is_empty());
        assert!(form.stages[0] == first);
        assert!(form.stages[1].enzyme_ids.is_empty());
        form.stages.pop();
        form.stages[0].conditions.buffer = "x".repeat(257);
        assert!(form.request(&catalogue).is_err());
    }
}

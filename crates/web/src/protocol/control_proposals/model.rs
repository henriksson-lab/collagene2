//! Immutable publication/export guards for one explicitly requested comparison set.
use collagene_core::planning::controls as native;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scope {
    pub epoch: u64,
    pub edit_generation: u64,
    pub source_generation: u64,
}
#[derive(Clone, Debug)]
pub struct Roster {
    pub scope: Scope,
    pub rows: Vec<native::Comparison>,
}
impl Roster {
    pub fn new(scope: Scope) -> Self {
        Self {
            scope,
            rows: Vec::new(),
        }
    }
    pub fn reset(&mut self, scope: Scope) -> bool {
        if self.scope == scope {
            return false;
        }
        self.scope = scope;
        self.rows.clear();
        true
    }
    pub fn add(&mut self, scope: Scope, comparison: native::Comparison) -> Result<(), String> {
        self.current(scope)?;
        comparison.validate().map_err(|e| e.to_string())?;
        if self.rows.len() >= native::MAX_COMPARISONS
            || self.rows.iter().any(|row| row.id == comparison.id)
        {
            return Err("Choose a distinct comparison name and at most16 comparisons.".into());
        }
        self.rows.push(comparison);
        Ok(())
    }
    pub fn current(&self, scope: Scope) -> Result<&[native::Comparison], String> {
        if self.scope != scope {
            return Err("The plan/source scope changed; choose comparisons again.".into());
        }
        Ok(&self.rows)
    }
    pub fn remove(&mut self, id: &str) {
        self.rows.retain(|row| row.id != id);
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Capture {
    pub scope: Scope,
    pub plan_revision: String,
    pub request_revision: String,
    pub request: native::Request,
}
impl Capture {
    pub fn guard(
        &self,
        scope: Scope,
        plan_revision: &str,
        comparisons: &[native::Comparison],
    ) -> Result<(), String> {
        if self.scope != scope
            || self.plan_revision != plan_revision
            || self.request.comparisons != comparisons
        {
            return Err(
                "Plan, requested comparisons or source versions changed; propose controls again."
                    .into(),
            );
        }
        Ok(())
    }
    pub fn report(&self, report: &native::Report) -> Result<(), String> {
        report
            .validate_binding(&self.request_revision)
            .map_err(|e| e.to_string())?;
        if report.request != self.request || report.plan_revision != self.plan_revision {
            return Err("Control reply names another request.".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn control_publication_keeps_comparison_order_plan_sources_and_workspace_distinct() {
        let comparisons = vec![
            native::Comparison {
                id: "parent".into(),
                purpose: native::Purpose::UnmodifiedPcrTemplate { step_index: 0 },
            },
            native::Comparison {
                id: "background".into(),
                purpose: native::Purpose::AssemblyInputBackground {
                    input_id: "vector".into(),
                },
            },
        ];
        let capture = Capture {
            scope: Scope {
                epoch: 3,
                edit_generation: 4,
                source_generation: 5,
            },
            plan_revision: "a".repeat(64),
            request_revision: "b".repeat(64),
            request: native::Request {
                expected_plan_revision: "a".repeat(64),
                comparisons: comparisons.clone(),
            },
        };
        capture
            .guard(capture.scope, &"a".repeat(64), &comparisons)
            .unwrap();
        for (epoch, edit, sources, plan) in [
            (4, 4, 5, "a"),
            (3, 6, 5, "a"),
            (3, 4, 6, "a"),
            (3, 4, 5, "c"),
        ] {
            assert!(
                capture
                    .guard(
                        Scope {
                            epoch,
                            edit_generation: edit,
                            source_generation: sources
                        },
                        &plan.repeat(64),
                        &comparisons
                    )
                    .is_err()
            );
        }
        let mut changed = comparisons.clone();
        changed.reverse();
        assert!(
            capture
                .guard(capture.scope, &"a".repeat(64), &changed)
                .is_err()
        );
        changed = comparisons;
        changed[0].purpose = native::Purpose::UnmodifiedPcrTemplate { step_index: 1 };
        assert!(
            capture
                .guard(capture.scope, &"a".repeat(64), &changed)
                .is_err()
        );
    }
    #[test]
    fn queued_step_comparisons_cannot_retarget_after_plan_or_source_edits() {
        let scope = Scope {
            epoch: 1,
            edit_generation: 2,
            source_generation: 3,
        };
        let row = native::Comparison {
            id: "original-pcr".into(),
            purpose: native::Purpose::UnmodifiedPcrTemplate { step_index: 0 },
        };
        let mut roster = Roster::new(scope);
        roster.add(scope, row.clone()).unwrap();
        let inserted_step = Scope {
            edit_generation: 3,
            ..scope
        };
        assert!(
            roster.current(inserted_step).is_err(),
            "refuse before a delayed UI reset effect runs"
        );
        assert!(roster.add(inserted_step, row.clone()).is_err());
        assert!(roster.reset(inserted_step));
        assert!(roster.current(inserted_step).unwrap().is_empty());
        roster.add(inserted_step, row).unwrap();
        assert!(!roster.reset(inserted_step));
        assert_eq!(roster.rows.len(), 1);
        assert!(roster.reset(Scope {
            source_generation: 4,
            ..inserted_step
        }));
        assert!(roster.rows.is_empty());
    }
}

use collagene_core::cloning::recombination::{Selection, physical};
use serde::{Deserialize, Serialize};

/// Persisted user choices, never restored physical state or activity evidence.
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) enum Execution {
    ReferenceOnly,
    CompletedExchange { rationale: String },
}
impl Default for Execution {
    fn default() -> Self {
        Self::ReferenceOnly
    }
}
impl Execution {
    pub fn validate_shape(&self) -> Result<(), String> {
        if let Self::CompletedExchange { rationale } = self {
            if rationale.len() > 4096 {
                return Err("The declared substrate-activity rationale exceeds 4096 bytes.".into());
            }
        }
        Ok(())
    }
    pub fn physical(&self) -> bool {
        matches!(self, Self::CompletedExchange { .. })
    }
    pub fn hypothesis(&self) -> Result<Option<physical::Hypothesis>, String> {
        self.validate_shape()?;
        match self {
            Self::ReferenceOnly => Ok(None),
            Self::CompletedExchange { rationale } => {
                physical::Hypothesis::completed(rationale.clone())
                    .map(Some)
                    .map_err(|error| error.to_string())
            }
        }
    }
    pub fn request(
        &self,
        exchange: physical::Exchange,
        selection: Selection,
    ) -> Result<Option<physical::Request>, String> {
        Ok(self.hypothesis()?.map(|hypothesis| physical::Request {
            exchange,
            selection,
            hypothesis,
            capture_limits: physical::CaptureLimits::default(),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn physical_execution_is_explicit_and_invalid_assumptions_never_become_reference_fallback() {
        assert!(Execution::ReferenceOnly.hypothesis().unwrap().is_none());
        let blank = Execution::CompletedExchange {
            rationale: String::new(),
        };
        assert!(blank.hypothesis().is_err());
        let declared = Execution::CompletedExchange {
            rationale: "Declared active deposited BP/LR substrates; no empirical yield claim"
                .into(),
        };
        let hypothesis = declared.hypothesis().unwrap().unwrap();
        assert_eq!(hypothesis.model_version, physical::MODEL_VERSION);
        let physical::ActivityAssumption::DeclaredActive { rationale } =
            hypothesis.substrate_activity;
        assert!(rationale.contains("no empirical yield"));
        let too_large = Execution::CompletedExchange {
            rationale: "A".repeat(4097),
        };
        assert!(too_large.hypothesis().is_err());
        let bytes = serde_json::to_vec(&declared).unwrap();
        let reopened: Execution = serde_json::from_slice(&bytes).unwrap();
        assert!(reopened == declared);
    }
}

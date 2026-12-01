use crate::restriction::reaction_conditions_model;
use collagene_core::{
    chemistry::tracked_duplex::GenerationAssumptions,
    cloning::{
        pcr::{mutagenesis::ParentalTemplateTreatment, template_carryover::Treatment},
        restriction::catalog::{ProfileRef, browsing_catalog},
    },
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub(crate) struct Draft {
    pub enabled: bool,
    #[serde(deserialize_with = "Option::deserialize")]
    pub profile: Option<ProfileRef>,
    pub generation: GenerationAssumptions,
    pub conditions: reaction_conditions_model::Draft,
}
impl Draft {
    pub fn native(&self, saved_origin: bool) -> Result<Option<ParentalTemplateTreatment>, String> {
        self.conditions.validate_raw()?;
        self.generation
            .validate()
            .map_err(|error| error.to_string())?;
        if !self.enabled {
            return Ok(None);
        }
        let profile = self
            .profile
            .as_ref()
            .ok_or("Choose the exact parental-template treatment profile.")?;
        let catalog = browsing_catalog().map_err(|error| error.to_string())?;
        let treatment = Treatment {
            profile: profile.clone(),
            conditions: self.conditions.options(&catalog, &profile.selection)?,
        };
        treatment.validate().map_err(|error| error.to_string())?;
        Ok(Some(ParentalTemplateTreatment {
            treatment,
            original_generation: (!saved_origin).then(|| self.generation.clone()),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::chemistry::methylation::MethylationState;

    #[test]
    fn explicit_profile_and_generation_roundtrip_without_claiming_saved_state() {
        let mut draft = Draft::default();
        assert!(draft.native(false).unwrap().is_none());
        draft.enabled = true;
        assert!(draft.native(false).is_err());
        draft.profile = Some(ProfileRef::dpni_current().unwrap());
        draft.generation.dam = MethylationState::FullyModified;
        draft.generation.dcm = MethylationState::Unmodified;
        draft.generation.cpg = MethylationState::Unmodified;
        let restored: Draft = serde_json::from_slice(&serde_json::to_vec(&draft).unwrap()).unwrap();
        assert_eq!(restored, draft);
        let original = restored.native(false).unwrap().unwrap();
        assert_eq!(original.original_generation, Some(draft.generation.clone()));
        assert!(original.treatment.conditions.is_none());
        let saved = restored.native(true).unwrap().unwrap();
        assert!(saved.original_generation.is_none());
        assert_eq!(saved.treatment, original.treatment);
        draft.conditions.minutes = "0".repeat(33);
        draft.enabled = false;
        assert!(draft.native(false).is_err());
    }
}

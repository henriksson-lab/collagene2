//! One explicit per-component source preparation recipe shared by cloning methods.
use crate::{
    chemistry::{EndRepairMethod, EndTreatment},
    cloning::ligation::tailing::TailingBase,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerPair {
    pub forward: crate::sequence::analysis::Primer,
    pub reverse: crate::sequence::analysis::Primer,
}
/// Acquisition is documentary: a supplier name never establishes chemistry.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum Acquisition {
    Supplied,
    DesignedSynthesis { supplier: Option<String> },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrimerTails {
    /// Both tails use the original top-reference orientation. The reverse primer
    /// receives the reverse complement of `suffix`.
    pub prefix: String,
    pub suffix: String,
}
impl PrimerTails {
    pub fn validate(&self) -> Result<(), String> {
        for bases in [&self.prefix, &self.suffix] {
            if bases.len() > 100
                || (!bases.is_empty()
                    && collagene_model::Sequence::dna(bases)
                        .map_err(|error| error.to_string())?
                        .as_str()
                        != bases)
            {
                return Err("Use at most 100 normalized DNA bases per primer tail.".into());
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum Preparation {
    /// An actual catalog fragment, optionally obtained from a tail-bearing PCR.
    /// Without PCR, a forward placement captures the repaired top-strand source
    /// interval; a reverse placement captures the bottom-strand projection into
    /// the original top-reference frame. Start is canonical, end may exceed the
    /// source length only for a wrapped interval on circular DNA.
    Digest {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        generation: Option<crate::chemistry::tracked_duplex::GenerationAssumptions>,
        /// Exact catalog enzyme IDs; aliases and formulations are not enzymes.
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
        enzymes: Vec<String>,
        fragment_index: usize,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        conditions: Option<crate::cloning::restriction::conditions::ReactionConditions>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        pcr: Option<PrimerTails>,
        /// Declared retained cloning-site DNA in the placed strand's 5′→3′
        /// frame. Selecting a source preparation may declare these bases; the
        /// final ligation product never supplies or changes this declaration.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        product_flanks: Option<PrimerTails>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        repair: Option<EndRepairMethod>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        tail: Option<TailingBase>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        end_treatment: Option<EndTreatment>,
    },
    /// An exact blunt PCR product; A/T tails and phosphorylation are separate,
    /// explicit operations. Imported DNA never supplies these end assumptions.
    Pcr {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        tail: Option<TailingBase>,
        phosphorylate: bool,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        primers: Option<PrimerPair>,
    },
    Anneal {
        bottom: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        candidate_index: Option<usize>,
        options: crate::chemistry::AnnealOptions,
        phosphorylate: bool,
    },
    Supplied {
        input: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        generation: Option<crate::chemistry::tracked_duplex::GenerationAssumptions>,
        acquisition: Acquisition,
        left: crate::chemistry::Terminus,
        right: crate::chemistry::Terminus,
    },
}
impl Preparation {
    pub fn annealing_settings(&self, top: &str) -> Option<super::annealing::Settings> {
        match self {
            Self::Anneal {
                bottom,
                candidate_index,
                options,
                ..
            } => Some(super::annealing::Settings {
                top: top.into(),
                bottom: bottom.clone(),
                candidate_index: *candidate_index,
                options: options.clone(),
            }),
            _ => None,
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Self::Pcr {
                primers: Some(pair),
                ..
            } => {
                pair.validate()?;
            }
            Self::Supplied {
                input,
                acquisition,
                generation,
                ..
            } => {
                if let Some(generation) = generation {
                    generation.validate().map_err(|error| error.to_string())?;
                }
                if input.is_empty() || input.len() > 256 {
                    return Err("Choose the complete supplied fragment.".into());
                }
                if let Acquisition::DesignedSynthesis {
                    supplier: Some(supplier),
                } = acquisition
                {
                    if supplier.len() > 256 || supplier.chars().any(char::is_control) {
                        return Err("Invalid synthesis supplier.".into());
                    }
                }
            }
            _ => (),
        }
        if let Some(settings) = self.annealing_settings("") {
            settings.validate()?;
        }
        if let Self::Digest {
            generation,
            enzymes,
            fragment_index,
            conditions,
            pcr,
            product_flanks,
            ..
        } = self
        {
            if let Some(generation) = generation {
                generation.validate().map_err(|error| error.to_string())?;
                if pcr.is_some() {
                    return Err(
                        "PCR products use their newly synthesized modification state.".into(),
                    );
                }
            }
            // An empty selection is an unresolved draft, not an arbitrary first
            // enzyme/fragment. Native generation requires an actual selection.
            if enzymes.len() > 64 || *fragment_index > 100_000 {
                return Err("Choose at most 64 enzymes and an actual digest fragment.".into());
            }
            let mut ids = std::collections::BTreeSet::new();
            for id in enzymes {
                if id.is_empty()
                    || id.len() > 96
                    || id.chars().any(char::is_control)
                    || !ids.insert(id)
                {
                    return Err("Choose distinct exact enzyme IDs.".into());
                }
            }
            if let Some(tails) = pcr {
                tails.validate()?;
            }
            if let Some(flanks) = product_flanks {
                flanks.validate()?;
            }
            if let Some(conditions) = conditions {
                crate::encoding::bounded_json::preflight(
                    conditions,
                    crate::cloning::restriction::conditions::MAX_OPTIONS_BYTES,
                )
                .map_err(|error| error.to_string())?;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComponentPreparation {
    pub component: String,
    pub preparation: Preparation,
}

impl PrimerPair {
    pub fn validate(&self) -> Result<(), String> {
        for primer in [&self.forward, &self.reverse] {
            if primer.name.len() > 256
                || !(8..=200).contains(&primer.annealing.len())
                || primer.tail.len() > 100
                || primer.annealing.alphabet() != collagene_model::Alphabet::Dna
                || (!primer.tail.is_empty()
                    && collagene_model::Sequence::dna(&primer.tail)
                        .map_err(|error| error.to_string())?
                        .as_str()
                        != primer.tail)
            {
                return Err(
                    "Use 8–200 annealing bases and at most 100 tail bases per primer.".into(),
                );
            }
        }
        Ok(())
    }
}

impl super::Workflow {
    pub fn source_material_origin(
        &self,
        input: &str,
    ) -> Option<&crate::material::run::MaterialOrigin> {
        let input = self.source_input(input).ok()?;
        let component = self
            .components
            .iter()
            .find(|component| component.id == input)?;
        component.material_origin.as_ref().or_else(|| {
            component
                .digest_capture
                .as_ref()
                .and_then(|capture| match &capture.recipe.origin {
                    crate::material::derivation::SourceOrigin::Saved(origin) => Some(origin),
                    _ => None,
                })
        })
    }
}

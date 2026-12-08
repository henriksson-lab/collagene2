//! Explicit native preparation of captured components for ordered ligation.
//! Source ranges describe the intended retained strand, not a search target.
use super::Workflow;
#[cfg(not(target_arch = "wasm32"))]
use super::native_sources::NativeSources;
use crate::{chemistry::EndTreatment, cloning::ligation::outcomes};
use serde::{Deserialize, Serialize};

use super::preparation::{ComponentPreparation, Preparation, PrimerTails};

/// A native digest selection projected into the captured source coordinates.
/// `end` is unwrapped and may cross source zero once on circular DNA. For a
/// reversed placement, the interval describes the actual bottom strand before
/// any optional untemplated tail is added.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct FragmentChoice {
    pub fragment_index: usize,
    pub start: usize,
    pub end: usize,
    pub length: usize,
    pub prefix: String,
    pub suffix: String,
    pub label: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ComponentChoices {
    pub component: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, FragmentChoice, 128>")]
    pub choices: Vec<FragmentChoice>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub pairings: Option<super::annealing::PairingChoices>,
    /// A native proposal only; applying it is an explicit builder edit.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub suggested_pcr: Option<PrimerTails>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub error: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, ComponentPreparation, 32>"
    )]
    pub preparations: Vec<ComponentPreparation>,
    pub allow_nicked: bool,
    /// Plan kinase for known hydroxyl ends when a fully sealed ligation needs
    /// it. Explicit component treatment and nicked-product choices take priority.
    /// This is a generation policy, never a declaration about incoming stock.
    pub automatic_phosphorylation: bool,
    pub outcomes: outcomes::Options,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            preparations: vec![],
            allow_nicked: false,
            automatic_phosphorylation: true,
            outcomes: Default::default(),
        }
    }
}
impl Settings {
    pub fn validate(&self) -> Result<(), String> {
        self.outcomes
            .validate()
            .map_err(|error| error.to_string())?;
        if self.preparations.len() > 32 {
            return Err("At most 32 prepared components.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        for preparation in &self.preparations {
            if preparation.component.is_empty()
                || preparation.component.len() > 256
                || !ids.insert(&preparation.component)
            {
                return Err("Choose one preparation per captured component.".into());
            }
            preparation.preparation.validate()?;
        }
        Ok(())
    }

    /// Preview each source independently of the currently chosen range/index.
    /// A preview never changes the builder. Rows with an error may still contain
    /// other usable fragments; the error explains any withheld preparations.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn choices(&self, workflow: &Workflow) -> Vec<ComponentChoices> {
        let sources = NativeSources::frozen(workflow);
        self.choices_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn choices_with_sources(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
    ) -> Vec<ComponentChoices> {
        let invalid = self
            .validate()
            .and_then(|()| workflow.validate_structure())
            .and_then(|()| sources.admit_captures())
            .err();
        workflow
            .components
            .iter()
            .take(32)
            .map(|component| {
                if invalid.is_none() {
                    if let Some(settings) = self
                        .preparations
                        .iter()
                        .find(|entry| entry.component == component.id)
                        .and_then(|entry| entry.preparation.annealing_settings(&component.id))
                    {
                        return match settings.choices_with_sources(workflow, sources) {
                            Ok(pairings) => ComponentChoices {
                                component: component.id.clone(),
                                choices: vec![],
                                pairings: Some(pairings),
                                suggested_pcr: None,
                                error: None,
                            },
                            Err(error) => ComponentChoices {
                                component: component.id.clone(),
                                choices: vec![],
                                pairings: None,
                                suggested_pcr: None,
                                error: Some(error),
                            },
                        };
                    }
                }
                let (suggested_pcr, suggestion_error) = if invalid.is_none() {
                    match self.suggested_pcr(workflow, &component.id) {
                        Ok(proposal) => (proposal, None),
                        Err(error) => (None, Some(error)),
                    }
                } else {
                    (None, None)
                };
                let result = if let Some(error) = invalid.as_ref().or(suggestion_error.as_ref()) {
                    Err(error.clone())
                } else {
                    self.component_choices(workflow, sources, &component.id)
                };
                match result {
                    Ok((choices, error)) => ComponentChoices {
                        component: component.id.clone(),
                        choices,
                        pairings: None,
                        suggested_pcr,
                        error,
                    },
                    Err(error) => ComponentChoices {
                        component: component.id.clone(),
                        choices: vec![],
                        pairings: None,
                        suggested_pcr,
                        error: Some(error),
                    },
                }
            })
            .collect()
    }

    /// Conventional recognition-site tails, not a cleavage/activity prediction.
    /// Both actual primers receive clamp then recognition site in their 5′→3′
    /// order. Stored suffix is the top-reference reverse-primer contribution.
    #[cfg(not(target_arch = "wasm32"))]
    fn suggested_pcr(
        &self,
        workflow: &Workflow,
        component: &str,
    ) -> Result<Option<PrimerTails>, String> {
        let Some(Preparation::Digest { enzymes, .. }) = self
            .preparations
            .iter()
            .find(|entry| entry.component == component)
            .map(|entry| &entry.preparation)
        else {
            return Ok(None);
        };
        if enzymes.is_empty() {
            return Ok(None);
        }
        let catalog = crate::cloning::restriction::catalog::builtin_catalog()
            .map_err(|error| error.to_string())?;
        let selection = crate::cloning::restriction::catalog::select(&catalog, enzymes)
            .map_err(|error| error.to_string())?;
        for selected in &selection.enzymes {
            if !selected
                .enzyme
                .recognition
                .bytes()
                .all(|base| b"ACGT".contains(&base))
            {
                return Ok(None);
            }
            let Ok(cuts) = selected.enzyme.mechanism.require_single_pair() else {
                return Ok(None);
            };
            let inside = |offset| {
                usize::try_from(offset)
                    .is_ok_and(|offset| offset <= selected.enzyme.recognition.len())
            };
            if !inside(cuts.top) || !inside(cuts.bottom) {
                return Ok(None);
            }
        }
        let first = selection
            .enzymes
            .first()
            .ok_or("Choose restriction enzymes.")?;
        let last = selection
            .enzymes
            .last()
            .ok_or("Choose restriction enzymes.")?;
        let prefix = format!("GCGC{}", first.enzyme.recognition);
        let suffix = super::reverse_complement(&format!("GCGC{}", last.enzyme.recognition))?;
        let reverse = workflow
            .builder
            .as_ref()
            .and_then(|builder| {
                builder
                    .arrangement
                    .iter()
                    .find_map(|placement| match placement {
                        super::Placement::Component {
                            component: id,
                            reverse,
                        } if id == component => Some(*reverse),
                        _ => None,
                    })
            })
            .unwrap_or(workflow.component(component)?.reverse);
        let proposal = if reverse {
            PrimerTails {
                prefix: super::reverse_complement(&suffix)?,
                suffix: super::reverse_complement(&prefix)?,
            }
        } else {
            PrimerTails { prefix, suffix }
        };
        proposal.validate()?;
        Ok(Some(proposal))
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn component_choices(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
        component: &str,
    ) -> Result<(Vec<FragmentChoice>, Option<String>), String> {
        use crate::chemistry;
        let preparation = &self
            .preparations
            .iter()
            .find(|p| p.component == component)
            .ok_or("Choose a preparation for this component.")?
            .preparation;
        let Preparation::Digest {
            enzymes,
            pcr,
            repair,
            conditions,
            ..
        } = preparation
        else {
            return Ok((vec![], None));
        };
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component)
            .ok_or("Captured source is unavailable.")?;
        let reverse = workflow
            .builder
            .as_ref()
            .and_then(|builder| {
                builder
                    .arrangement
                    .iter()
                    .find_map(|placement| match placement {
                        super::Placement::Component {
                            component: id,
                            reverse,
                        } if id == component => Some(*reverse),
                        _ => None,
                    })
            })
            .unwrap_or(workflow.component(component)?.reverse);
        if enzymes.is_empty() {
            return Err(format!(
                "Choose restriction cuts for {}.",
                workflow.component(component)?.label
            ));
        }
        let catalog = crate::cloning::restriction::catalog::builtin_catalog()
            .map_err(|error| error.to_string())?;
        let selection = crate::cloning::restriction::catalog::select(&catalog, enzymes)
            .map_err(|error| error.to_string())?;
        if let Some(conditions) = conditions {
            conditions
                .validate_for(&catalog, &selection)
                .map_err(|error| error.to_string())?;
        }
        let cleavage = selection
            .assumed_cleavage_enzymes(&catalog)
            .map_err(|error| error.to_string())?;
        let substrate = if let Some(tails) = pcr {
            amplify(workflow, sources, component, tails, None, &mut vec![])?.1
        } else {
            sources.material_input(component, &mut Vec::new())?.1
        };
        let fragments =
            chemistry::digest(&substrate, &cleavage).map_err(|error| error.to_string())?;
        if fragments.len() > 128 {
            return Err(format!(
                "The digest has {} fragments; choose fewer enzymes to view at most 128 choices.",
                fragments.len()
            ));
        }
        let mut choices = vec![];
        let mut errors = vec![];
        let mut withheld = 0usize;
        for (index, fragment) in fragments.into_iter().enumerate() {
            let prepared = (|| {
                let material = if let Some(method) = repair {
                    chemistry::repair_ends(&fragment.duplex, *method)
                        .map_err(|error| error.to_string())?
                        .duplex
                } else {
                    fragment.duplex
                };
                let (start, end, prefix, suffix, label) = if let Some(tails) = pcr {
                    let Some((prefix, suffix)) = match_pcr_core(
                        workflow,
                        component,
                        tails,
                        fragment.top_start,
                        &material,
                        reverse,
                    )?
                    else {
                        return Ok(None);
                    };
                    let captured = workflow.component(component)?;
                    let length = if reverse {
                        material.bottom.len()
                    } else {
                        material.top.len()
                    };
                    let label = format!(
                        "Fragment {} · {} bp · 5′ {} · 3′ {}",
                        index + 1,
                        length,
                        if prefix.is_empty() { "—" } else { &prefix },
                        if suffix.is_empty() { "—" } else { &suffix }
                    );
                    (captured.start, captured.end, prefix, suffix, label)
                } else {
                    let (start, end) =
                        source_interval(&input.molecule, fragment.top_start, &material, reverse)?;
                    (
                        start,
                        end,
                        String::new(),
                        String::new(),
                        format!(
                            "Fragment {} · {} bp · {}–{}",
                            index + 1,
                            end - start,
                            start + 1,
                            end
                        ),
                    )
                };
                Ok::<_, String>(Some(FragmentChoice {
                    fragment_index: index,
                    start,
                    end,
                    length: end - start,
                    prefix,
                    suffix,
                    label,
                }))
            })();
            match prepared {
                Ok(Some(choice)) => choices.push(choice),
                Ok(None) => (),
                Err(error) => {
                    withheld += 1;
                    if errors.len() < 4 {
                        errors.push(format!("Fragment {}: {error}", index + 1));
                    }
                }
            }
        }
        let error = if choices.is_empty() && pcr.is_some() && withheld == 0 {
            Some("No digest fragment retains the complete captured PCR component; choose different sites or primer tails.".into())
        } else if withheld == 0 {
            None
        } else {
            Some(format!(
                "{} fragment preparations are unavailable. {}",
                withheld,
                errors.join("; ")
            ))
        };
        Ok((choices, error))
    }

    /// Compile only declared preparations and the intended component order.
    /// Spacers remain part of the independent target: the compiler neither
    /// manufactures them nor changes the target to match a reconstructed product.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(
        &self,
        workflow: &Workflow,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        let sources = NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        sources.admit_captures()?;
        use super::Placement;
        use crate::{chemistry, planning::plan::Operation};

        self.validate()?;
        workflow.validate_structure()?;
        for preparation in &self.preparations {
            workflow.component(&preparation.component)?;
        }
        let builder = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?;
        let mut steps = vec![];
        let mut fragments = vec![];
        let mut materials = vec![];
        let mut placed = std::collections::BTreeSet::new();
        for placement in &builder.arrangement {
            let Placement::Component { component, reverse } = placement else {
                continue;
            };
            if !placed.insert(component) || fragments.len() >= 32 {
                return Err("Arrange up to 32 distinct captured components.".into());
            }
            let config = self
                .preparations
                .iter()
                .find(|preparation| preparation.component == *component)
                .ok_or_else(|| {
                    format!(
                        "Choose a preparation for {}.",
                        workflow
                            .component(component)
                            .map(|c| c.label.as_str())
                            .unwrap_or(component)
                    )
                })?;
            let (mut source, mut material) = self.prepare(
                workflow,
                sources,
                component,
                *reverse,
                &config.preparation,
                None,
                &mut steps,
            )?;
            if self.needs_phosphorylation(&config.preparation, &material) {
                material = material
                    .treat(EndTreatment::Phosphorylate)
                    .map_err(|error| error.to_string())?;
                source = emit(
                    &mut steps,
                    Operation::TreatEnds {
                        template: source,
                        treatment: EndTreatment::Phosphorylate,
                    },
                )?;
            }
            let (left, right) = material.ends().map_err(|error| error.to_string())?;
            match builder.method.as_ref() {
                Some(super::BuilderMethod::BluntLigation(_))
                    if [&left, &right]
                        .iter()
                        .any(|end| end.polarity != chemistry::Polarity::Blunt) =>
                {
                    return Err("Blunt cloning requires blunt-ended components; choose end repair or a different method.".into());
                }
                Some(super::BuilderMethod::TaCloning(_))
                    if [&left, &right].iter().any(|end| {
                        end.polarity != chemistry::Polarity::ThreePrime
                            || !matches!(end.overhang.as_str(), "A" | "T")
                    }) =>
                {
                    return Err(
                        "TA cloning requires single-base 3′ A/T overhangs on every component."
                            .into(),
                    );
                }
                _ => (),
            }
            fragments.push(crate::planning::plan::OrientedSource {
                source,
                reverse: *reverse,
            });
            materials.push(if *reverse {
                material.reverse().map_err(|error| error.to_string())?
            } else {
                material
            });
        }
        if fragments.is_empty() {
            return Err("Add components to the construct first.".into());
        }
        chemistry::ligate(&materials, builder.circular, self.allow_nicked)
            .map_err(|error| format!("The selected ends cannot be ligated: {error}"))?;
        emit(
            &mut steps,
            Operation::Ligate {
                fragments,
                circular: builder.circular,
                allow_nicked: self.allow_nicked,
                options: self.outcomes.clone(),
            },
        )?;
        Ok(steps)
    }

    /// Only known accessible termini get an automatic treatment. In particular,
    /// do not turn an unknown supplied group into a positive material claim, or
    /// silently reverse an explicit dephosphorylation/background-reduction step.
    #[cfg(not(target_arch = "wasm32"))]
    fn needs_phosphorylation(
        &self,
        preparation: &Preparation,
        material: &crate::chemistry::Duplex,
    ) -> bool {
        use crate::chemistry::{FivePrime, ThreePrime};
        if !self.automatic_phosphorylation
            || self.allow_nicked
            || material.topology != collagene_model::Topology::Linear
            || !material.nicks.is_empty()
            || matches!(
                preparation,
                Preparation::Digest {
                    end_treatment: Some(_),
                    ..
                }
            )
        {
            return false;
        }
        let termini = [material.left, material.right];
        termini.iter().all(|end| {
            end.three_prime == ThreePrime::Hydroxyl && end.five_prime != FivePrime::Unknown
        }) && termini
            .iter()
            .any(|end| end.five_prime == FivePrime::Hydroxyl)
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn prepare(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
        component: &str,
        reverse: bool,
        preparation: &Preparation,
        expected_overlap_fragment: Option<&str>,
        steps: &mut Vec<crate::planning::plan::Operation>,
    ) -> Result<(crate::planning::plan::Source, crate::chemistry::Duplex), String> {
        use crate::{
            chemistry,
            planning::plan::{Operation, Source},
        };
        let (mut source, mut material, tail, treatment) = match preparation {
            Preparation::Pcr {
                tail,
                phosphorylate,
                primers,
            } => {
                let (source, material) = amplify(
                    workflow,
                    sources,
                    component,
                    &PrimerTails {
                        prefix: String::new(),
                        suffix: String::new(),
                    },
                    primers.as_ref(),
                    steps,
                )?;
                (
                    source,
                    material,
                    *tail,
                    phosphorylate.then_some(EndTreatment::Phosphorylate),
                )
            }
            Preparation::Anneal { phosphorylate, .. } => {
                let settings = preparation
                    .annealing_settings(component)
                    .ok_or("Choose an annealing preparation.")?;
                let (operation, material) =
                    settings.compile_preparation_with_sources(workflow, component, sources)?;
                (
                    emit(steps, operation)?,
                    material,
                    None,
                    phosphorylate.then_some(EndTreatment::Phosphorylate),
                )
            }
            Preparation::Supplied {
                generation,
                input,
                acquisition,
                left,
                right,
            } => {
                let frozen = workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|source| source.id == *input)
                    .ok_or("The supplied fragment is unavailable.")?;
                if frozen.molecule.topology != collagene_model::Topology::Linear
                    || frozen.molecule.sequence.as_str() != workflow.piece(component, false)?
                {
                    return Err("The supplied fragment must exactly match the complete captured linear component.".into());
                }
                if matches!(
                    acquisition,
                    super::preparation::Acquisition::DesignedSynthesis { .. }
                ) && frozen
                    .molecule
                    .metadata
                    .get("acquisition:kind")
                    .map(String::as_str)
                    != Some("planned_synthesis")
                {
                    return Err("Declare the complete synthesis fragment before using it.".into());
                }
                let (source, material) =
                    sources.prepare(input, generation.as_ref(), Some((*left, *right)), steps)?;
                let material = material.duplex;
                (source, material, None, None)
            }
            Preparation::Digest {
                generation,
                enzymes,
                fragment_index,
                conditions,
                pcr,
                product_flanks,
                repair,
                tail,
                end_treatment,
            } => {
                if enzymes.is_empty() {
                    return Err(format!(
                        "Choose restriction cuts for {}.",
                        workflow.component(component)?.label
                    ));
                }
                let catalog = crate::cloning::restriction::catalog::builtin_catalog()
                    .map_err(|error| error.to_string())?;
                let selection = crate::cloning::restriction::catalog::select(&catalog, enzymes)
                    .map_err(|error| error.to_string())?;
                if let Some(conditions) = conditions {
                    conditions
                        .validate_for(&catalog, &selection)
                        .map_err(|error| error.to_string())?;
                }
                let cleavage = selection
                    .assumed_cleavage_enzymes(&catalog)
                    .map_err(|error| error.to_string())?;
                let (template, substrate) = if let Some(tails) = pcr {
                    let result = amplify(workflow, sources, component, tails, None, steps)?;
                    if let Some(generation) = generation {
                        let molecule = collagene_model::Molecule::dna(
                            "PCR",
                            result.1.top.as_str(),
                            result.1.topology,
                        )
                        .map_err(|e| e.to_string())?;
                        let physical = crate::chemistry::tracked_duplex::TrackedDuplex::exact_pcr(
                            &result.1.top,
                        )
                        .map_err(|e| e.to_string())?;
                        super::native_sources::assert_generation(&molecule, &physical, generation)?;
                    }
                    result
                } else {
                    let (source, material) =
                        sources.prepare(component, generation.as_ref(), None, steps)?;
                    (source, material.duplex)
                };
                let fragments =
                    chemistry::digest(&substrate, &cleavage).map_err(|error| error.to_string())?;
                let fragment = fragments.get(*fragment_index).ok_or_else(|| {
                    format!(
                        "The digest has {} fragments; choose a current fragment.",
                        fragments.len()
                    )
                })?;
                let mut material = fragment.duplex.clone();
                let mut source = emit(
                    steps,
                    Operation::CatalogDigest {
                        template,
                        selection,
                        conditions: conditions.clone(),
                        fragment_index: *fragment_index,
                    },
                )?;
                if let Some(method) = repair {
                    material = chemistry::repair_ends(&material, *method)
                        .map_err(|error| error.to_string())?
                        .duplex;
                    source = emit(
                        steps,
                        Operation::RepairEnds {
                            template: source,
                            method: *method,
                        },
                    )?;
                }
                if let Some(tails) = pcr {
                    if match_pcr_core(
                        workflow,
                        component,
                        tails,
                        fragment.top_start,
                        &material,
                        reverse,
                    )?
                    .is_none()
                    {
                        return Err(format!(
                            "The selected digest cuts inside {}. Choose different sites or adjust the captured component.",
                            workflow.component(component)?.label
                        ));
                    }
                } else {
                    if let Some(expected) = expected_overlap_fragment {
                        let (start, end) = source_interval(
                            &input_molecule(workflow, component)?,
                            fragment.top_start,
                            &material,
                            reverse,
                        )?;
                        let captured = workflow.component(component)?;
                        let source_length = input_molecule(workflow, component)?.sequence.len();
                        let contains_core =
                            [captured.start, captured.start.saturating_add(source_length)]
                                .iter()
                                .any(|core_start| {
                                    start <= *core_start
                                        && core_start
                                            .checked_add(captured.end - captured.start)
                                            .is_some_and(|core_end| core_end <= end)
                                });
                        let actual = if reverse {
                            material.bottom.as_str()
                        } else {
                            material.top.as_str()
                        };
                        if !contains_core || actual != expected {
                            return Err("The selected digest fragment does not retain the declared component and homology arms.".into());
                        }
                    } else {
                        match_source_interval(
                            workflow,
                            component,
                            reverse,
                            fragment.top_start,
                            &material,
                        )?;
                    }
                }
                if let Some(flanks) = product_flanks
                    .as_ref()
                    .filter(|_| expected_overlap_fragment.is_none())
                {
                    let expected = format!(
                        "{}{}{}",
                        flanks.prefix,
                        workflow.piece(component, reverse)?,
                        flanks.suffix
                    );
                    let actual = if reverse {
                        &material.bottom
                    } else {
                        &material.top
                    };
                    if actual.as_str() != expected {
                        return Err(format!(
                            "The prepared fragment for {} differs from its declared cloning-site bases. Choose a current digest fragment.",
                            workflow.component(component)?.label
                        ));
                    }
                }
                (source, material, *tail, *end_treatment)
            }
        };
        if let Some(base) = tail {
            material = crate::cloning::ligation::tailing::tail_blunt_duplex(&material, base)
                .map_err(|error| error.to_string())?
                .duplex;
            source = emit(
                steps,
                Operation::Tail3Prime {
                    template: source,
                    base,
                },
            )?;
        }
        if let Some(treatment) = treatment {
            material = material
                .treat(treatment)
                .map_err(|error| error.to_string())?;
            source = emit(
                steps,
                Operation::TreatEnds {
                    template: source,
                    treatment,
                },
            )?;
        }
        Ok((source, material))
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn input_molecule(
    workflow: &Workflow,
    component: &str,
) -> Result<collagene_model::Molecule, String> {
    workflow
        .plan
        .inputs
        .iter()
        .find(|input| input.id == component)
        .map(|input| input.molecule.clone())
        .ok_or("Captured source is unavailable.".into())
}

#[cfg(not(target_arch = "wasm32"))]
fn emit(
    steps: &mut Vec<crate::planning::plan::Operation>,
    operation: crate::planning::plan::Operation,
) -> Result<crate::planning::plan::Source, String> {
    if steps.len() >= 64 {
        return Err("The workflow exceeds 64 preparation and assembly steps.".into());
    }
    let source = crate::planning::plan::Source::Step(steps.len());
    steps.push(operation);
    Ok(source)
}

#[cfg(not(target_arch = "wasm32"))]
fn amplify(
    workflow: &Workflow,
    sources: &NativeSources<'_>,
    component: &str,
    tails: &PrimerTails,
    primers: Option<&super::preparation::PrimerPair>,
    steps: &mut Vec<crate::planning::plan::Operation>,
) -> Result<(crate::planning::plan::Source, crate::chemistry::Duplex), String> {
    use crate::{planning::plan::Operation, sequence::analysis};
    tails.validate()?;
    let mut operation = workflow.default_pcr(component, false, &tails.prefix, &tails.suffix)?;
    if let Operation::Pcr { template, .. } = &mut operation {
        *template = sources.template(component, steps)?;
    }
    let input = workflow
        .plan
        .inputs
        .iter()
        .find(|input| input.id == component)
        .ok_or("Captured source is unavailable.")?;
    if let Operation::Pcr {
        forward, reverse, ..
    } = &mut operation
    {
        let generated = super::preparation::PrimerPair {
            forward: super::preparation::OrderedPrimer::from_primer(forward)?,
            reverse: super::preparation::OrderedPrimer::from_primer(reverse)?,
        };
        let captured = workflow.component(component)?;
        (*forward, *reverse) =
            primers
                .unwrap_or(&generated)
                .resolve(&input.molecule, captured.start, captured.end)?;
    }
    let Operation::Pcr {
        forward, reverse, ..
    } = &operation
    else {
        unreachable!("default PCR owner returns PCR")
    };
    let products = analysis::simulate_pcr(&input.molecule, forward, reverse)
        .map_err(|error| error.to_string())?;
    let expected = format!(
        "{}{}{}",
        tails.prefix,
        workflow.piece(component, false)?,
        tails.suffix
    );
    if products.len() != 1 || products[0].sequence.as_str() != expected {
        return Err(format!(
            "The primers for {} do not produce one complete captured component.",
            workflow.component(component)?.label
        ));
    }
    let material = crate::chemistry::Duplex::exact_pcr(&products[0].sequence)
        .map_err(|error| error.to_string())?;
    Ok((emit(steps, operation)?, material))
}

/// Retained native primer/site flanks around the original captured PCR core.
/// A fragment not containing both full source strands is ineligible, not a
/// target-selected product. Complete core matches are never a final-target test.
#[cfg(not(target_arch = "wasm32"))]
fn match_pcr_core(
    workflow: &Workflow,
    component: &str,
    tails: &PrimerTails,
    top_start: usize,
    material: &crate::chemistry::Duplex,
    reverse: bool,
) -> Result<Option<(String, String)>, String> {
    let captured = workflow.component(component)?;
    let core_start = tails.prefix.len();
    let core_end = core_start
        .checked_add(captured.end - captured.start)
        .ok_or("Component is too large.")?;
    let top_end = top_start
        .checked_add(material.top.len())
        .ok_or("Fragment is too large.")?;
    let bottom_start = i64::try_from(top_start)
        .map_err(|_| "Fragment is too large.")?
        .checked_add(material.bottom_start)
        .ok_or("Fragment is too large.")?;
    let bottom_end = bottom_start
        .checked_add(i64::try_from(material.bottom.len()).map_err(|_| "Fragment is too large.")?)
        .ok_or("Fragment is too large.")?;
    if top_start > core_start
        || top_end < core_end
        || bottom_start > core_start as i64
        || bottom_end < core_end as i64
    {
        return Ok(None);
    }
    let (strand, start, end) = if reverse {
        (
            &material.bottom,
            usize::try_from(bottom_end - core_end as i64).map_err(|_| "Invalid PCR fragment.")?,
            usize::try_from(bottom_end - core_start as i64).map_err(|_| "Invalid PCR fragment.")?,
        )
    } else {
        (&material.top, core_start - top_start, core_end - top_start)
    };
    if strand.as_str().get(start..end) != Some(workflow.piece(component, reverse)?.as_str()) {
        return Err(
            "The prepared PCR fragment does not retain its captured source component.".into(),
        );
    }
    Ok(Some((
        strand.as_str()[..start].into(),
        strand.as_str()[end..].into(),
    )))
}

#[cfg(not(target_arch = "wasm32"))]
fn source_interval(
    source: &collagene_model::Molecule,
    top_start: usize,
    material: &crate::chemistry::Duplex,
    reverse: bool,
) -> Result<(usize, usize), String> {
    if material.topology != collagene_model::Topology::Linear {
        return Err("The selected enzymes did not produce a linear fragment.".into());
    }
    let (start, length) = if reverse {
        (
            i64::try_from(top_start)
                .map_err(|_| "Fragment is too large.")?
                .checked_add(material.bottom_start)
                .ok_or("Fragment is too large.")?,
            material.bottom.len(),
        )
    } else {
        (
            i64::try_from(top_start).map_err(|_| "Fragment is too large.")?,
            material.top.len(),
        )
    };
    let source_length = source.sequence.len();
    if length == 0 || length > source_length {
        return Err("Prepared strand is not one captured source interval; declare introduced junction bases separately.".into());
    }
    let start = if source.topology == collagene_model::Topology::Circular {
        let source_length = i64::try_from(source_length).map_err(|_| "Source is too large.")?;
        usize::try_from(start.rem_euclid(source_length))
            .map_err(|_| "Invalid circular fragment.")?
    } else {
        usize::try_from(start).map_err(|_| "Selected fragment extends outside the source.")?
    };
    let end = start.checked_add(length).ok_or("Fragment is too large.")?;
    if start >= source_length
        || (source.topology == collagene_model::Topology::Linear && end > source_length)
    {
        return Err("Selected fragment extends outside the source.".into());
    }
    Ok((start, end))
}

#[cfg(not(target_arch = "wasm32"))]
fn match_source_interval(
    workflow: &Workflow,
    component: &str,
    reverse: bool,
    top_start: usize,
    material: &crate::chemistry::Duplex,
) -> Result<(), String> {
    let captured = workflow.component(component)?;
    let input = workflow
        .plan
        .inputs
        .iter()
        .find(|input| input.id == component)
        .ok_or("Captured source is unavailable.")?;
    let (start, end) = source_interval(&input.molecule, top_start, material, reverse)?;
    let strand = if reverse {
        &material.bottom
    } else {
        &material.top
    };
    if start != captured.start
        || end != captured.end
        || strand.as_str() != workflow.piece(component, reverse)?
    {
        return Err(format!(
            "The selected digest fragment does not match the captured {} interval. Select its actual {}-strand boundaries.",
            captured.label,
            if reverse { "bottom" } else { "top" }
        ));
    }
    Ok(())
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{chemistry::EndRepairMethod, cloning::ligation::tailing::TailingBase};
    use crate::{
        planning::{plan::Operation, workflow::Placement},
        verification::{
            self,
            evidence::{PhysicalProcessingEvidence, Status, VerificationReport},
        },
    };
    use collagene_model::{Molecule, Topology};

    fn bases(seed: u64) -> String {
        let mut state = seed;
        (0..80)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect()
    }
    fn capture(
        workflow: &mut Workflow,
        sequence: &str,
        start: usize,
        end: usize,
        reverse: bool,
    ) -> String {
        let molecule = Molecule::dna("Source", sequence, Topology::Linear).unwrap();
        workflow
            .capture(
                &molecule,
                "document".into(),
                "source-event".into(),
                Some((start, end)),
                false,
            )
            .unwrap();
        let id = workflow.components.last().unwrap().id.clone();
        workflow
            .builder
            .as_mut()
            .unwrap()
            .arrangement
            .push(Placement::Component {
                component: id.clone(),
                reverse,
            });
        id
    }
    fn checked(workflow: &Workflow, settings: &Settings) -> VerificationReport {
        let mut plan = workflow.plan.clone();
        plan.steps = settings.compile(workflow).unwrap();
        let target = workflow.target().unwrap();
        plan.target_revision = target.revision();
        let report = verification::engine::verify(&plan, &target);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.findings
        );
        assert!(verification::engine::plan_target_matches(
            &plan,
            report.final_product().unwrap(),
            &target
        ));
        let outcomes = report
            .physical_processing_reports
            .iter()
            .find_map(|step| match &step.evidence {
                PhysicalProcessingEvidence::LigationOutcomes(evidence) => Some(&evidence.report),
                _ => None,
            })
            .expect("native intended path and alternative products");
        assert!(!outcomes.alternatives.is_empty());
        assert_eq!(outcomes.intended.path[0].reverse, false);
        report
    }
    fn digest(pcr: Option<PrimerTails>) -> Preparation {
        Preparation::Digest {
            generation: None,
            enzymes: vec!["ecori".into()],
            fragment_index: 1,
            conditions: None,
            pcr,
            product_flanks: None,
            repair: None,
            tail: None,
            end_treatment: None,
        }
    }
    #[test]
    fn automatic_phosphorylation_is_an_operation_not_a_stock_claim() {
        let mut workflow = Workflow::new("PCR ligation".into());
        let mut settings = Settings::default();
        for seed in [731, 879] {
            let sequence = bases(seed);
            let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
            settings.preparations.push(ComponentPreparation {
                component,
                preparation: Preparation::Pcr {
                    tail: None,
                    phosphorylate: false,
                    primers: None,
                },
            });
        }
        let steps = settings.compile(&workflow).unwrap();
        assert_eq!(
            steps
                .iter()
                .filter(|step| matches!(
                    step,
                    Operation::TreatEnds {
                        treatment: EndTreatment::Phosphorylate,
                        ..
                    }
                ))
                .count(),
            2
        );
        assert!(settings.preparations.iter().all(|entry| matches!(
            entry.preparation,
            Preparation::Pcr {
                phosphorylate: false,
                ..
            }
        )));
        checked(&workflow, &settings);

        // The explicit experimental route can suppress the policy; the native
        // ligation then refuses unsealed termini rather than inventing kinase.
        settings.automatic_phosphorylation = false;
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("cannot be ligated")
        );
    }

    #[test]
    fn automatic_policy_preserves_cleaved_ends_and_explicit_dephosphorylation() {
        let mut workflow = Workflow::new("Restriction ligation".into());
        let mut settings = Settings::default();
        for seed in [731, 879] {
            let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(seed));
            let component = capture(&mut workflow, &sequence, 4, 90, false);
            settings.preparations.push(ComponentPreparation {
                component,
                preparation: digest(None),
            });
        }
        let steps = settings.compile(&workflow).unwrap();
        assert!(
            !steps
                .iter()
                .any(|step| matches!(step, Operation::TreatEnds { .. }))
        );
        let Preparation::Digest { end_treatment, .. } = &mut settings.preparations[0].preparation
        else {
            unreachable!()
        };
        *end_treatment = Some(EndTreatment::Dephosphorylate);
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("cannot be ligated")
        );
    }

    #[test]
    fn pending_restriction_choice_saves_without_inventing_an_enzyme() {
        let mut workflow = Workflow::new("Unresolved digest".into());
        let sequence = bases(731);
        let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
        workflow.builder.as_mut().unwrap().method = Some(
            super::super::BuilderMethod::RestrictionLigation(Settings::default()),
        );
        workflow.ensure_preparations();
        workflow.validate_structure().unwrap();
        let settings = workflow
            .builder
            .as_ref()
            .unwrap()
            .method
            .as_ref()
            .unwrap()
            .ligation_settings()
            .unwrap();
        assert!(matches!(
            &settings.preparations[0].preparation,
            Preparation::Digest { enzymes, .. } if enzymes.is_empty()
        ));
        let expected = format!(
            "Choose restriction cuts for {}.",
            workflow.component(&component).unwrap().label
        );
        assert_eq!(settings.compile(&workflow).unwrap_err(), expected);
        let choices = settings.choices(&workflow);
        assert_eq!(choices[0].error.as_deref(), Some(expected.as_str()));
        assert!(choices[0].suggested_pcr.is_none());
    }

    #[test]
    fn catalog_ligation_uses_actual_forward_and_reverse_strand_boundaries() {
        for reverse in [false, true] {
            let mut workflow = Workflow::new("Restriction clone".into());
            let mut settings = Settings::default();
            for (index, seed) in [731, 879].into_iter().enumerate() {
                let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(seed));
                let reversed = index == 1 && reverse;
                let start = if reversed { 8 } else { 4 };
                let component = capture(&mut workflow, &sequence, start, start + 86, reversed);
                settings.preparations.push(ComponentPreparation {
                    component,
                    preparation: digest(None),
                });
            }
            checked(&workflow, &settings);
            if reverse {
                let id = workflow.components[1].id.clone();
                let component = workflow.components.iter_mut().find(|c| c.id == id).unwrap();
                component.start = 4;
                component.end = 90;
                assert!(
                    settings
                        .compile(&workflow)
                        .unwrap_err()
                        .contains("bottom-strand boundaries")
                );
            }
        }
    }
    #[test]
    fn blunt_and_ta_preparations_keep_the_independent_target_and_alternatives() {
        for ta in [false, true] {
            let mut workflow = Workflow::new("Insert clone".into());
            let mut settings = Settings::default();
            for (index, seed) in [731, 879].into_iter().enumerate() {
                let sequence = bases(seed);
                let component = capture(&mut workflow, &sequence, 0, sequence.len(), index == 1);
                let tail = ta.then_some(if index == 0 {
                    TailingBase::T
                } else {
                    TailingBase::A
                });
                if let Some(base) = tail {
                    workflow
                        .builder
                        .as_mut()
                        .unwrap()
                        .arrangement
                        .push(Placement::Spacer {
                            bases: base.as_str().into(),
                        });
                }
                settings.preparations.push(ComponentPreparation {
                    component,
                    preparation: Preparation::Pcr {
                        tail,
                        phosphorylate: true,
                        primers: None,
                    },
                });
            }
            let report = checked(&workflow, &settings);
            let product = report.final_product().unwrap();
            assert_eq!(product.sequence.len(), 160 + if ta { 2 } else { 0 });
            if ta {
                let original_steps = settings.compile(&workflow).unwrap();
                let Placement::Spacer { bases } =
                    &mut workflow.builder.as_mut().unwrap().arrangement[1]
                else {
                    unreachable!()
                };
                *bases = "C".into();
                assert_eq!(
                    serde_json::to_value(settings.compile(&workflow).unwrap()).unwrap(),
                    serde_json::to_value(original_steps).unwrap()
                );
                assert_ne!(workflow.target().unwrap().sequence, product.sequence);
            }
        }
    }
    #[test]
    fn pcr_digest_retains_declared_cloning_site_residues_without_inventing_them() {
        let mut workflow = Workflow::new("PCR restriction clone".into());
        let mut settings = Settings::default();
        for seed in [731, 879] {
            workflow
                .builder
                .as_mut()
                .unwrap()
                .arrangement
                .push(Placement::Spacer {
                    bases: "AATTC".into(),
                });
            let sequence = bases(seed);
            let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
            workflow
                .builder
                .as_mut()
                .unwrap()
                .arrangement
                .push(Placement::Spacer { bases: "G".into() });
            settings.preparations.push(ComponentPreparation {
                component,
                preparation: digest(Some(PrimerTails {
                    prefix: "CGCGGAATTC".into(),
                    suffix: "GAATTCGCGC".into(),
                })),
            });
        }
        let previews = settings.choices(&workflow);
        assert_eq!(previews.len(), 2);
        for preview in previews {
            assert!(preview.error.is_none());
            assert_eq!(preview.choices.len(), 1);
            let choice = &preview.choices[0];
            assert_eq!(
                (
                    choice.fragment_index,
                    choice.start,
                    choice.end,
                    choice.length
                ),
                (1, 0, 80, 80)
            );
            assert!(choice.label.contains("86 bp"));
            assert!(choice.label.contains("5′ AATTC"));
            assert!(choice.label.contains("3′ G"));
        }
        let steps = settings.compile(&workflow).unwrap();
        assert_eq!(steps.len(), 5);
        assert!(matches!(&steps[0], Operation::Pcr { .. }));
        assert!(matches!(&steps[1], Operation::CatalogDigest { .. }));
        checked(&workflow, &settings);
    }
    #[test]
    fn incompatible_tails_and_stale_fragment_choices_are_rejected() {
        let mut workflow = Workflow::new("Incomplete preparation".into());
        let mut settings = Settings::default();
        for (index, seed) in [731, 879].into_iter().enumerate() {
            let sequence = bases(seed);
            let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
            settings.preparations.push(ComponentPreparation {
                component,
                preparation: Preparation::Pcr {
                    tail: if index == 0 {
                        Some(TailingBase::T)
                    } else {
                        None
                    },
                    phosphorylate: true,
                    primers: None,
                },
            });
        }
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("cannot be ligated")
        );
        let mut workflow = Workflow::new("Wrong digest fragment".into());
        let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(731));
        let component = capture(&mut workflow, &sequence, 4, 90, false);
        let mut preparation = digest(None);
        let Preparation::Digest { fragment_index, .. } = &mut preparation else {
            unreachable!()
        };
        *fragment_index = 0;
        let settings = Settings {
            preparations: vec![ComponentPreparation {
                component,
                preparation,
            }],
            ..Default::default()
        };
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("does not match the captured")
        );
    }
    #[test]
    fn fragment_choices_are_independent_and_use_actual_repaired_strand_ranges() {
        for (reverse, repair, expected_start, expected_end) in [
            (false, None, 4, 90),
            (true, None, 8, 94),
            (false, Some(EndRepairMethod::Blunt), 4, 94),
            (true, Some(EndRepairMethod::Blunt), 4, 94),
        ] {
            let mut workflow = Workflow::new("Choose actual fragment".into());
            let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(731));
            let component = capture(&mut workflow, &sequence, 0, sequence.len(), reverse);
            let mut preparation = digest(None);
            let Preparation::Digest {
                repair: configured,
                fragment_index,
                ..
            } = &mut preparation
            else {
                unreachable!()
            };
            *configured = repair;
            *fragment_index = 99;
            let mut settings = Settings {
                preparations: vec![ComponentPreparation {
                    component,
                    preparation,
                }],
                ..Default::default()
            };
            let choices = settings.choices(&workflow);
            assert_eq!(choices.len(), 1);
            let choice = choices[0]
                .choices
                .iter()
                .find(|c| c.fragment_index == 1)
                .unwrap();
            assert_eq!(
                (choice.start, choice.end, choice.length),
                (expected_start, expected_end, expected_end - expected_start)
            );
            assert_eq!(
                (workflow.components[0].start, workflow.components[0].end),
                (0, sequence.len())
            );
            workflow.components[0].start = choice.start;
            workflow.components[0].end = choice.end;
            let Preparation::Digest { fragment_index, .. } =
                &mut settings.preparations[0].preparation
            else {
                unreachable!()
            };
            *fragment_index = choice.fragment_index;
            assert!(settings.compile(&workflow).is_ok());
        }
    }

    #[test]
    fn circular_fragment_choices_preserve_wrapped_captured_coordinates() {
        let mut workflow = Workflow::new("Wrapped vector".into());
        let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(731));
        let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
        let input = &mut workflow.plan.inputs[0];
        input.molecule.topology = Topology::Circular;
        input.revision = input.molecule.revision();
        let mut settings = Settings {
            preparations: vec![ComponentPreparation {
                component,
                preparation: digest(None),
            }],
            ..Default::default()
        };
        let choices = settings.choices(&workflow);
        let choice = choices[0]
            .choices
            .iter()
            .find(|choice| choice.end > sequence.len())
            .unwrap();
        assert_eq!((choice.start, choice.end, choice.length), (90, 102, 12));
        workflow.components[0].start = choice.start;
        workflow.components[0].end = choice.end;
        let Preparation::Digest { fragment_index, .. } = &mut settings.preparations[0].preparation
        else {
            unreachable!()
        };
        *fragment_index = choice.fragment_index;
        let mut plan = workflow.plan.clone();
        plan.steps = settings.compile(&workflow).unwrap();
        let target = workflow.target().unwrap();
        plan.target_revision = target.revision();
        let report = verification::engine::verify(&plan, &target);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.findings
        );
        assert!(verification::engine::plan_target_matches(
            &plan,
            report.final_product().unwrap(),
            &target
        ));
    }

    #[test]
    fn source_conditions_are_retained_and_required_in_current_recipe_encoding() {
        use crate::cloning::restriction::conditions::{ChosenFormulation, ReactionConditions};
        let mut workflow = Workflow::new("Chosen reaction conditions".into());
        let sequence = format!("CCCGAATTC{}GAATTCTTT", bases(731));
        let component = capture(&mut workflow, &sequence, 4, 90, false);
        let conditions = ReactionConditions {
            schema_version: 2,
            formulations: vec![ChosenFormulation {
                enzyme_id: "ecori".into(),
                formulation_id: None,
            }],
            buffer: "rCutSmart".into(),
            temperature_milli_c: 37_000,
            incubation_minutes: 30,
            minimum_activity_percent: 100,
            activity_context: None,
            temperature_context: None,
            setup: None,
        };
        let mut preparation = digest(None);
        let Preparation::Digest {
            conditions: chosen, ..
        } = &mut preparation
        else {
            unreachable!()
        };
        *chosen = Some(conditions.clone());
        let settings = Settings {
            preparations: vec![ComponentPreparation {
                component,
                preparation: preparation.clone(),
            }],
            ..Default::default()
        };
        let steps = settings.compile(&workflow).unwrap();
        let Operation::CatalogDigest {
            conditions: actual, ..
        } = &steps[0]
        else {
            unreachable!()
        };
        assert_eq!(actual.as_ref(), Some(&conditions));
        let mut encoded = serde_json::to_value(preparation).unwrap();
        encoded["Digest"]
            .as_object_mut()
            .unwrap()
            .remove("conditions");
        assert!(serde_json::from_value::<Preparation>(encoded).is_err());
    }

    #[test]
    fn excessive_or_unavailable_fragment_choices_have_explicit_errors() {
        let mut workflow = Workflow::new("Many digest fragments".into());
        let sequence = "GAATTC".repeat(130);
        let component = capture(&mut workflow, &sequence, 0, sequence.len(), false);
        let settings = Settings {
            preparations: vec![ComponentPreparation {
                component,
                preparation: digest(None),
            }],
            ..Default::default()
        };
        let choices = settings.choices(&workflow);
        assert!(choices[0].choices.is_empty());
        assert!(choices[0].error.as_ref().unwrap().contains("at most 128"));
        let mut invalid = settings;
        let Preparation::Digest { enzymes, .. } = &mut invalid.preparations[0].preparation else {
            unreachable!()
        };
        *enzymes = vec!["absent-enzyme".into()];
        let choices = invalid.choices(&workflow);
        assert!(choices[0].choices.is_empty());
        assert!(choices[0].error.is_some());
        let choice = FragmentChoice {
            fragment_index: 0,
            start: 0,
            end: 1,
            length: 1,
            prefix: String::new(),
            suffix: String::new(),
            label: "fragment".into(),
        };
        let forged = ComponentChoices {
            component: "component-1".into(),
            choices: vec![choice; 129],
            pairings: None,
            suggested_pcr: None,
            error: None,
        };
        assert!(
            serde_json::from_value::<ComponentChoices>(serde_json::to_value(forged).unwrap())
                .is_err()
        );
    }
    #[test]
    fn catalog_vector_accepts_a_fresh_annealed_insert_and_retains_its_alternative() {
        let mut workflow = Workflow::new("Annealed oligo insertion".into());
        let vector = format!("CCCGAATTC{}GAATTCTTT", bases(731));
        let vector_id = capture(&mut workflow, &vector, 4, 90, false);
        let top_id = capture(&mut workflow, "AATTACGTTGCA", 0, 12, false);
        let bottom_id = capture(&mut workflow, "AATTTGCAACGT", 0, 12, false);
        workflow.builder.as_mut().unwrap().arrangement.pop();
        let mut options = crate::chemistry::AnnealOptions::default();
        options.min_paired_bases = 8;
        let mut settings = Settings {
            preparations: vec![
                ComponentPreparation {
                    component: vector_id,
                    preparation: digest(None),
                },
                ComponentPreparation {
                    component: top_id.clone(),
                    preparation: Preparation::Anneal {
                        bottom: bottom_id,
                        candidate_index: None,
                        options,
                        phosphorylate: true,
                    },
                },
            ],
            ..Default::default()
        };
        workflow.builder.as_mut().unwrap().method = Some(
            super::super::BuilderMethod::RestrictionLigation(settings.clone()),
        );
        let menus = settings.choices(&workflow);
        let insert = menus.iter().find(|row| row.component == top_id).unwrap();
        assert!(insert.choices.is_empty());
        insert.validate_receipt(&workflow).unwrap();
        let pairings = insert.pairings.as_ref().unwrap();
        assert!(pairings.complete && pairings.unique);
        assert_eq!(pairings.choices[0].bottom_start, 4);
        let Preparation::Anneal {
            candidate_index, ..
        } = &mut settings.preparations[1].preparation
        else {
            unreachable!()
        };
        *candidate_index = Some(pairings.choices[0].candidate_index);
        workflow.builder.as_mut().unwrap().method = Some(
            super::super::BuilderMethod::RestrictionLigation(settings.clone()),
        );
        let steps = settings.compile(&workflow).unwrap();
        assert_eq!(steps.len(), 4);
        assert!(matches!(&steps[1], Operation::AnnealOligos { .. }));
        assert!(matches!(
            &steps[2],
            Operation::TreatEnds {
                treatment: EndTreatment::Phosphorylate,
                ..
            }
        ));
        let report = checked(&workflow, &settings);
        assert_eq!(report.final_product().unwrap().sequence.len(), 98);
        let fresh = settings.choices(&workflow);
        let insert = fresh.iter().find(|row| row.component == top_id).unwrap();
        insert.validate_receipt(&workflow).unwrap();
        let mut stale = workflow;
        let Some(super::super::BuilderMethod::RestrictionLigation(current)) =
            stale.builder.as_mut().unwrap().method.as_mut()
        else {
            unreachable!()
        };
        let Preparation::Anneal { options, .. } = &mut current.preparations[1].preparation else {
            unreachable!()
        };
        options.min_paired_bases = 9;
        assert!(insert.validate_receipt(&stale).is_err());
    }
    #[test]
    fn current_workflow_retains_selected_cloning_site_declaration_and_strict_scar_target() {
        let mut workflow = Workflow::new("Declared restriction-site junctions".into());
        let mut settings = Settings::default();
        for (index, seed) in [731, 879].into_iter().enumerate() {
            let core = bases(seed);
            let component = capture(&mut workflow, &core, 0, core.len(), index == 1);
            let mut preparation = digest(Some(PrimerTails {
                prefix: "CGCGGAATTC".into(),
                suffix: "GAATTCGCGC".into(),
            }));
            let Preparation::Digest { fragment_index, .. } = &mut preparation else {
                unreachable!()
            };
            *fragment_index = 0;
            settings.preparations.push(ComponentPreparation {
                component,
                preparation,
            });
        }
        workflow.builder.as_mut().unwrap().method = Some(
            super::super::BuilderMethod::RestrictionLigation(settings.clone()),
        );
        let menus = settings.choices(&workflow);
        assert_eq!(menus.len(), 2);
        for row in &menus {
            row.validate_receipt(&workflow).unwrap();
            let [choice] = row.choices.as_slice() else {
                panic!("One source-core retaining digest fragment expected");
            };
            assert_eq!(choice.prefix, "AATTC");
            assert_eq!(choice.suffix, "G");
            let preparation = settings
                .preparations
                .iter_mut()
                .find(|entry| entry.component == row.component)
                .unwrap();
            let Preparation::Digest {
                fragment_index,
                product_flanks,
                ..
            } = &mut preparation.preparation
            else {
                unreachable!()
            };
            *fragment_index = choice.fragment_index;
            *product_flanks = Some(PrimerTails {
                prefix: choice.prefix.clone(),
                suffix: choice.suffix.clone(),
            });
        }
        workflow.builder.as_mut().unwrap().method = Some(
            super::super::BuilderMethod::RestrictionLigation(settings.clone()),
        );
        let expected = format!(
            "AATTC{}GAATTC{}G",
            bases(731),
            super::super::reverse_complement(&bases(879)).unwrap()
        );
        assert_eq!(workflow.target().unwrap().sequence.as_str(), expected);
        workflow.refresh_builder().unwrap();
        workflow.validate().unwrap();
        checked(&workflow, &settings);
        let encoded = workflow.encode().unwrap();
        assert!(encoded.starts_with(b"CG2WORKFLOW\x0e"));
        let restored = Workflow::decode(&encoded).unwrap();
        assert_eq!(restored.target().unwrap().sequence.as_str(), expected);
        assert_eq!(restored.encode().unwrap(), encoded);
        let Some(super::super::BuilderMethod::RestrictionLigation(mut changed)) = restored
            .builder
            .as_ref()
            .and_then(|builder| builder.method.clone())
        else {
            unreachable!()
        };
        let Preparation::Digest {
            product_flanks: Some(flanks),
            ..
        } = &mut changed.preparations[0].preparation
        else {
            unreachable!()
        };
        flanks.prefix = "A".into();
        assert!(
            changed
                .compile(&restored)
                .unwrap_err()
                .contains("declared cloning-site bases")
        );
        let mut wrong = restored;
        wrong.builder.as_mut().unwrap().method =
            Some(super::super::BuilderMethod::RestrictionLigation(changed));
        assert!(wrong.refresh_builder().is_err());
        assert!(wrong.plan.steps.is_empty());
        assert_ne!(wrong.target().unwrap().sequence.as_str(), expected);
        let mut forged = menus[0].clone();
        forged.choices[0].prefix = "A".repeat(101);
        assert!(forged.validate_receipt(&workflow).is_err());
        let Preparation::Digest { product_flanks, .. } = &settings.preparations[0].preparation
        else {
            unreachable!()
        };
        assert!(product_flanks.is_some());
        let mut missing = serde_json::to_value(&settings.preparations[0].preparation).unwrap();
        missing["Digest"]
            .as_object_mut()
            .unwrap()
            .remove("product_flanks");
        assert!(serde_json::from_value::<Preparation>(missing).is_err());
    }
    #[test]
    fn suggested_sites_follow_actual_primer_direction_and_preserve_the_cut_core() {
        for reverse in [false, true] {
            let mut workflow = Workflow::new("Conventional site-tail proposal".into());
            workflow.builder.as_mut().unwrap().circular = false;
            let core = bases(731);
            let component = capture(&mut workflow, &core, 0, core.len(), reverse);
            let preparation = Preparation::Digest {
                generation: None,
                enzymes: vec!["bbvci".into(), "ecori".into()],
                fragment_index: 0,
                conditions: None,
                pcr: Some(PrimerTails {
                    prefix: String::new(),
                    suffix: String::new(),
                }),
                product_flanks: None,
                repair: None,
                tail: None,
                end_treatment: None,
            };
            let mut settings = Settings {
                preparations: vec![ComponentPreparation {
                    component: component.clone(),
                    preparation,
                }],
                ..Default::default()
            };
            workflow.builder.as_mut().unwrap().method = Some(
                super::super::BuilderMethod::RestrictionLigation(settings.clone()),
            );
            let previews = settings.choices(&workflow);
            let proposal = previews[0].suggested_pcr.clone().unwrap();
            previews[0].validate_receipt(&workflow).unwrap();
            assert_eq!(
                proposal.prefix,
                if reverse { "GCGCGAATTC" } else { "GCGCCCTCAGC" }
            );
            assert_eq!(
                proposal.suffix,
                if reverse { "GCTGAGGGCGC" } else { "GAATTCGCGC" }
            );
            let pcr = workflow
                .default_pcr(&component, false, &proposal.prefix, &proposal.suffix)
                .unwrap();
            let Operation::Pcr {
                forward,
                reverse: reverse_primer,
                ..
            } = pcr
            else {
                unreachable!()
            };
            assert_eq!(forward.tail, proposal.prefix);
            assert_eq!(
                reverse_primer.tail,
                if reverse { "GCGCCCTCAGC" } else { "GCGCGAATTC" }
            );
            let Preparation::Digest { pcr, .. } = &mut settings.preparations[0].preparation else {
                unreachable!()
            };
            *pcr = Some(proposal);
            workflow.builder.as_mut().unwrap().method = Some(
                super::super::BuilderMethod::RestrictionLigation(settings.clone()),
            );
            let previews = settings.choices(&workflow);
            let [choice] = previews[0].choices.as_slice() else {
                panic!("One real fragment must retain the complete captured core");
            };
            assert_eq!(choice.prefix, "TCAGC");
            assert_eq!(choice.suffix, "G");
            let Preparation::Digest {
                fragment_index,
                product_flanks,
                ..
            } = &mut settings.preparations[0].preparation
            else {
                unreachable!()
            };
            *fragment_index = choice.fragment_index;
            *product_flanks = Some(PrimerTails {
                prefix: choice.prefix.clone(),
                suffix: choice.suffix.clone(),
            });
            workflow.builder.as_mut().unwrap().method = Some(
                super::super::BuilderMethod::RestrictionLigation(settings.clone()),
            );
            workflow.refresh_builder().unwrap();
            let target = workflow.target().unwrap();
            let expected = format!(
                "TCAGC{}G",
                if reverse {
                    super::super::reverse_complement(&core).unwrap()
                } else {
                    core
                }
            );
            assert_eq!(target.sequence.as_str(), expected);
            let mut plan = workflow.plan.clone();
            plan.target_revision = target.revision();
            let report = verification::engine::verify(&plan, &target);
            assert_eq!(
                report.status,
                Status::ConsistentUnderAssumptions,
                "{:?}",
                report.findings
            );
            assert_eq!(report.final_product().unwrap().sequence, target.sequence);
            for id in ["bsai", "apeki"] {
                let mut unsupported = settings.clone();
                let Preparation::Digest { enzymes, .. } =
                    &mut unsupported.preparations[0].preparation
                else {
                    unreachable!()
                };
                *enzymes = vec![id.into()];
                assert!(unsupported.choices(&workflow)[0].suggested_pcr.is_none());
            }
            let mut forged = previews[0].clone();
            forged.suggested_pcr = Some(PrimerTails {
                prefix: "A".repeat(101),
                suffix: String::new(),
            });
            assert!(forged.validate_receipt(&workflow).is_err());
        }
    }
}

impl ComponentChoices {
    pub fn validate_receipt(&self, workflow: &Workflow) -> Result<(), String> {
        let component = workflow.component(&self.component)?;
        if let Some(proposal) = &self.suggested_pcr {
            proposal.validate()?;
        }
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component.id)
            .ok_or("Fragment preview source is missing.")?;
        let preparation = workflow
            .builder
            .as_ref()
            .and_then(|builder| builder.method.as_ref())
            .and_then(|method| method.preparations())
            .and_then(|preparations| {
                preparations
                    .iter()
                    .find(|entry| entry.component == self.component)
            })
            .map(|entry| &entry.preparation);
        let annealing =
            preparation.and_then(|preparation| preparation.annealing_settings(&self.component));
        match (&self.pairings, annealing) {
            (Some(pairings), Some(settings)) if self.choices.is_empty() && self.error.is_none() => {
                pairings.validate_receipt(workflow, &settings)?
            }
            (Some(_), _) => return Err("Pairing preview belongs to another preparation.".into()),
            (None, Some(_)) if self.error.is_none() || !self.choices.is_empty() => {
                return Err("Annealing preparation is missing its pairing preview.".into());
            }
            _ => (),
        }
        if self.choices.len() > 128
            || self
                .error
                .as_ref()
                .is_some_and(|error| error.is_empty() || error.len() > 4096)
        {
            return Err("Invalid fragment preview.".into());
        }
        let mut indices = std::collections::BTreeSet::new();
        for choice in &self.choices {
            PrimerTails {
                prefix: choice.prefix.clone(),
                suffix: choice.suffix.clone(),
            }
            .validate()?;
            match preparation {
                Some(Preparation::Digest { pcr: Some(_), .. }) => {
                    if choice.start != component.start || choice.end != component.end {
                        return Err("PCR digest preview changed its captured source core.".into());
                    }
                }
                Some(Preparation::Digest { pcr: None, .. })
                    if choice.prefix.is_empty() && choice.suffix.is_empty() =>
                {
                    ()
                }
                _ => return Err("Fragment preview belongs to another preparation.".into()),
            }
            if choice.length == 0
                || choice.end.checked_sub(choice.start) != Some(choice.length)
                || choice.fragment_index > 100_000
                || choice.label.len() > 1024
                || !indices.insert(choice.fragment_index)
            {
                return Err("Invalid fragment preview geometry.".into());
            }
            let mut selected = component.clone();
            selected.start = choice.start;
            selected.end = choice.end;
            selected.source_spans(&input.molecule)?;
        }
        Ok(())
    }
}

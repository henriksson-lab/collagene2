//! Exact per-component preparation for ordered homology assembly.
#[cfg(not(target_arch = "wasm32"))]
use super::native_sources::NativeSources;
use super::{Placement, Workflow};
use crate::{
    cloning::overlap::{
        annealing, assembly,
        profiles::{OverlapMethod, ProfileOptions},
        resection,
    },
    planning::plan::{Operation, OrientedSource, Source},
};
use collagene_model::Topology;
use serde::{Deserialize, Serialize};

use super::preparation::{Acquisition, ComponentPreparation, Preparation};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    pub method: OverlapMethod,
    pub overlap: usize,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub backbone: Option<String>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, ComponentPreparation, 32>"
    )]
    pub preparations: Vec<ComponentPreparation>,
}
impl Settings {
    pub fn new(method: OverlapMethod, overlap: usize) -> Self {
        Self {
            method,
            overlap,
            backbone: None,
            preparations: Vec::new(),
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        validate_overlap(self.overlap)?;
        if self
            .backbone
            .as_ref()
            .is_some_and(|id| id.is_empty() || id.len() > 256)
        {
            return Err("Choose an existing backbone component.".into());
        }
        if self.preparations.len() > 32 {
            return Err("Too many component preparations.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        for entry in &self.preparations {
            if entry.component.is_empty()
                || entry.component.len() > 256
                || !ids.insert(&entry.component)
            {
                return Err("Choose one preparation per component.".into());
            }
            entry.preparation.validate()?;
            match &entry.preparation {
                recipe @ Preparation::Digest { .. } => recipe.validate()?,
                Preparation::Supplied {
                    input, acquisition, ..
                } => {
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
        }
        Ok(())
    }
}
fn validate_overlap(overlap: usize) -> Result<(), String> {
    if !(12..=80).contains(&overlap) {
        return Err("Choose an overlap of 12–80 bases.".into());
    }
    Ok(())
}

impl Settings {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(&self, workflow: &Workflow) -> Result<Vec<Operation>, String> {
        let sources = NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
    ) -> Result<Vec<Operation>, String> {
        sources.admit_captures()?;
        self.validate()?;
        let method = self.method;
        let overlap = self.overlap;
        let builder = workflow.builder.as_ref().ok_or("No builder attached.")?;
        let mut components = Vec::new();

        for placement in &builder.arrangement {
            match placement {
                Placement::Spacer { .. } => (),
                Placement::Component { component, reverse } => {
                    components.push((component, *reverse, workflow.piece(component, *reverse)?));
                }
            }
        }
        if components.is_empty() || components.len() > 32 {
            return Err("Arrange 1–32 components before choosing an assembly method.".into());
        }
        if (components.len() > 1 || builder.circular)
            && components
                .iter()
                .any(|(_, _, bases)| bases.len() < overlap + 12)
        {
            return Err(format!(
                "Choose components of at least {} bases for this overlap.",
                overlap + 12
            ));
        }
        let mut steps = Vec::new();
        let mut prepared = Vec::new();
        for (component, reverse, _) in &components {
            let (_, prefix, suffix) = self.component_flanks(workflow, component)?;
            let source = self.prepare(
                workflow, sources, component, *reverse, &prefix, &suffix, &mut steps,
            )?;
            prepared.push(OrientedSource {
                source,
                reverse: *reverse,
            });
        }
        // A single linear amplicon is already the requested construct.
        if components.len() == 1 && !builder.circular {
            return Ok(steps);
        }
        let backbone_fragment = self
            .backbone
            .as_ref()
            .map(|selected| {
                components
                    .iter()
                    .position(|(id, _, _)| *id == selected)
                    .ok_or("The selected backbone is not part of this assembly.")
            })
            .transpose()?;
        let fragments = prepared;
        let options = ProfileOptions {
            method,
            ..Default::default()
        };
        let topology = if builder.circular {
            Topology::Circular
        } else {
            Topology::Linear
        };
        let overlaps = vec![overlap; components.len() - 1 + usize::from(builder.circular)];
        if method == OverlapMethod::InFusion {
            // In-Fusion uses the existing 3′-processing/annealing owner. Cellular
            // rescue is declared, not replaced by an invented ligation reaction.
            let cuts = (0..components.len())
                .map(|i| resection::Cuts {
                    left: if i > 0 || builder.circular {
                        overlap
                    } else {
                        0
                    },
                    right: if i + 1 < components.len() || builder.circular {
                        overlap
                    } else {
                        0
                    },
                })
                .collect();
            steps.push(Operation::HomologyAnnealing {
                backbone_fragment,
                fragments,
                options,
                policy: annealing::Options {
                    overlaps,
                    topology,
                    cuts,
                    min_paired_bases: 12,
                    max_comparisons: 20_000_000,
                    max_candidates: 100,
                    planned_rescue: Some(annealing::PlannedRescue::EcoliTransformation),
                },
            });
        } else {
            steps.push(Operation::HomologyAssembly {
                backbone_fragment,
                fragments,
                options,
                policy: assembly::Options {
                    overlaps,
                    topology,
                    ..Default::default()
                },
            });
        }
        Ok(steps)
    }
}

impl Settings {
    /// A declaration from neighbouring intended cores, independent of calculated products.
    pub fn designed_fragment(
        &self,
        workflow: &Workflow,
        component: &str,
    ) -> Result<collagene_model::Molecule, String> {
        let (reverse, prefix, suffix) = self.component_flanks(workflow, component)?;
        let oriented = format!(
            "{}{}{}",
            prefix,
            workflow.piece(component, reverse)?,
            suffix
        );
        let bases = if reverse {
            super::reverse_complement(&oriented)?
        } else {
            oriented
        };
        collagene_model::Molecule::dna(
            format!("{} synthesis", workflow.component(component)?.label),
            &bases,
            Topology::Linear,
        )
        .map_err(|error| error.to_string())
    }
    pub fn component_flanks(
        &self,
        workflow: &Workflow,
        wanted: &str,
    ) -> Result<(bool, String, String), String> {
        self.validate()?;
        let builder = workflow.builder.as_ref().ok_or("No builder attached.")?;
        let mut entries = Vec::new();
        let mut pending = String::new();
        for placement in &builder.arrangement {
            match placement {
                Placement::Spacer { bases } => pending.push_str(bases),
                Placement::Component { component, reverse } => {
                    entries.push((component, *reverse, std::mem::take(&mut pending)))
                }
            }
        }
        if builder.circular && !entries.is_empty() {
            entries[0].2 = format!("{}{}", pending, entries[0].2);
            pending.clear();
        }
        let index = entries
            .iter()
            .position(|(id, _, _)| id.as_str() == wanted)
            .ok_or("Add this component to the construct first.")?;
        let mut prefixes = vec![String::new(); entries.len()];
        let mut suffixes = prefixes.clone();
        if !builder.circular {
            prefixes[0] = entries[0].2.clone();
            suffixes[entries.len() - 1] = pending;
        }
        for right in 0..entries.len() {
            if right == 0 && !builder.circular {
                continue;
            }
            let left = if right > 0 {
                right - 1
            } else {
                entries.len() - 1
            };
            // Fixed digest/supplied material cannot silently acquire tails. Put
            // both arms on its modifiable neighbour when necessary.
            if self.can_add_arms(entries[right].0) || !self.can_add_arms(entries[left].0) {
                let left_bases = workflow.piece(entries[left].0, entries[left].1)?;
                if left_bases.len() < self.overlap {
                    return Err("A component is shorter than its overlap.".into());
                }
                prefixes[right] = format!(
                    "{}{}",
                    &left_bases[left_bases.len() - self.overlap..],
                    entries[right].2
                );
            } else {
                let right_bases = workflow.piece(entries[right].0, entries[right].1)?;
                if right_bases.len() < self.overlap {
                    return Err("A component is shorter than its overlap.".into());
                }
                suffixes[left] = format!("{}{}", entries[right].2, &right_bases[..self.overlap]);
            }
        }
        Ok((
            entries[index].1,
            prefixes[index].clone(),
            suffixes[index].clone(),
        ))
    }
    fn can_add_arms(&self, component: &str) -> bool {
        self.preparations
            .iter()
            .find(|entry| entry.component == component)
            .is_none_or(|entry| {
                matches!(
                    &entry.preparation,
                    Preparation::Pcr { .. }
                        | Preparation::Supplied {
                            acquisition: Acquisition::DesignedSynthesis { .. },
                            ..
                        }
                        | Preparation::Digest { pcr: Some(_), .. }
                )
            })
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn prepare(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
        component: &str,
        reverse: bool,
        prefix: &str,
        suffix: &str,
        steps: &mut Vec<Operation>,
    ) -> Result<Source, String> {
        let expected = format!(
            "{}{}{}",
            prefix,
            workflow.piece(component, reverse)?,
            suffix
        );
        let recipe = self
            .preparations
            .iter()
            .find(|entry| entry.component == component)
            .map(|entry| &entry.preparation);
        match recipe {
            Some(Preparation::Supplied {
                generation,
                input,
                acquisition,
                left,
                right,
            }) => {
                let frozen = workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|source| source.id == *input)
                    .ok_or("The complete supplied fragment is unavailable.")?;
                if frozen.molecule.topology != Topology::Linear {
                    return Err("Direct use requires a complete linear fragment.".into());
                }
                let actual = if reverse {
                    super::reverse_complement(frozen.molecule.sequence.as_str())?
                } else {
                    frozen.molecule.sequence.as_str().into()
                };
                if actual != expected {
                    return Err("The supplied fragment does not contain the required core, overlaps and spacer bases. Select PCR or design a synthesis fragment.".into());
                }
                if matches!(acquisition, Acquisition::DesignedSynthesis { .. })
                    && frozen
                        .molecule
                        .metadata
                        .get("acquisition:kind")
                        .map(String::as_str)
                        != Some("planned_synthesis")
                {
                    return Err("Declare the complete synthesis fragment before using it.".into());
                }
                sources
                    .prepare(input, generation.as_ref(), Some((*left, *right)), steps)
                    .map(|(source, _)| source)
            }
            Some(recipe @ Preparation::Digest { .. }) => {
                let settings = super::ligation::Settings::default();
                let (source, material) = settings.prepare(
                    workflow,
                    sources,
                    component,
                    reverse,
                    recipe,
                    Some(&expected),
                    steps,
                )?;
                let actual = if reverse {
                    material.bottom.as_str()
                } else {
                    material.top.as_str()
                };
                if actual != expected {
                    return Err("The prepared restriction fragment does not contain the required homology arms.".into());
                }
                Ok(source)
            }
            Some(Preparation::Anneal { .. }) => Err(
                "Choose PCR, a restriction fragment or supplied linear DNA for homology assembly."
                    .into(),
            ),
            recipe => {
                if matches!(recipe, Some(Preparation::Pcr { tail: Some(_), .. })) {
                    return Err("Homology preparation requires the declared exact component and arms, without an untemplated A/T tail.".into());
                }
                let mut operation = workflow.default_pcr(component, reverse, prefix, suffix)?;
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
                    forward,
                    reverse: reverse_primer,
                    ..
                } = &mut operation
                {
                    let generated = super::preparation::PrimerPair {
                        forward: super::preparation::OrderedPrimer::from_primer(forward)?,
                        reverse: super::preparation::OrderedPrimer::from_primer(reverse_primer)?,
                    };
                    let pair = match recipe {
                        Some(Preparation::Pcr {
                            primers: Some(pair),
                            ..
                        }) => pair,
                        _ => &generated,
                    };
                    let captured = workflow.component(component)?;
                    (*forward, *reverse_primer) =
                        pair.resolve(&input.molecule, captured.start, captured.end)?;
                }
                let Operation::Pcr {
                    forward,
                    reverse: reverse_primer,
                    ..
                } = &operation
                else {
                    unreachable!()
                };
                let products = crate::sequence::analysis::simulate_pcr(
                    &input.molecule,
                    forward,
                    reverse_primer,
                )
                .map_err(|error| error.to_string())?;
                let expected_reference = if reverse {
                    super::reverse_complement(&expected)?
                } else {
                    expected
                };
                if products.len() != 1 || products[0].sequence.as_str() != expected_reference {
                    return Err("The primers must produce exactly the declared component and homology arms.".into());
                }
                let single_reverse = reverse
                    && workflow.builder.as_ref().is_some_and(|builder| {
                        !builder.circular
                            && builder
                                .arrangement
                                .iter()
                                .filter(|placement| {
                                    matches!(placement, Placement::Component { .. })
                                })
                                .count()
                                == 1
                    });
                if single_reverse {
                    let source = if !sources.is_original(component)? {
                        match &operation {
                            Operation::Pcr { template, .. } => template.clone(),
                            _ => unreachable!(),
                        }
                    } else {
                        let source = Source::Step(steps.len());
                        steps.push(Operation::DeclareSourceModifications {
                            template: Source::Input(component.into()),
                            assumptions: Default::default(),
                        });
                        source
                    };
                    if let Operation::Pcr {
                        forward,
                        reverse,
                        template,
                        template_strand,
                        ..
                    } = &mut operation
                    {
                        std::mem::swap(forward, reverse);
                        *template_strand = crate::chemistry::Strand::Bottom;
                        *template = source;
                    }
                }
                if !matches!(
                    recipe,
                    Some(Preparation::Pcr {
                        primers: Some(_),
                        ..
                    })
                ) {
                    if let Operation::Pcr {
                        forward, reverse, ..
                    } = &mut operation
                    {
                        [forward.name, reverse.name] =
                            workflow.generated_primer_names(component)?;
                    }
                }
                let mut source = Source::Step(steps.len());
                steps.push(operation);
                if matches!(
                    recipe,
                    Some(Preparation::Pcr {
                        phosphorylate: true,
                        ..
                    })
                ) {
                    let next = Source::Step(steps.len());
                    steps.push(Operation::TreatEnds {
                        template: source,
                        treatment: crate::chemistry::EndTreatment::Phosphorylate,
                    });
                    source = next;
                }
                Ok(source)
            }
        }
    }
}

impl Workflow {
    /// Freeze a proposed, explicitly planned acquisition before reconstruction.
    /// This adds an original input declaration, not a manufacturing operation.
    pub fn declare_synthesis(
        &mut self,
        component: &str,
        supplier: Option<String>,
        left: crate::chemistry::Terminus,
        right: crate::chemistry::Terminus,
    ) -> Result<(), String> {
        let mut molecule = match self
            .builder
            .as_ref()
            .and_then(|builder| builder.method.as_ref())
        {
            Some(super::BuilderMethod::Overlap(settings)) => {
                settings.designed_fragment(self, component)?
            }
            Some(super::BuilderMethod::GoldenGate(settings)) => {
                settings.designed_fragment(self, component)?
            }
            _ => {
                return Err(
                    "Choose overlap assembly or Golden Gate to design a synthesis fragment.".into(),
                );
            }
        };
        molecule
            .metadata
            .insert("acquisition:kind".into(), "planned_synthesis".into());
        if let Some(supplier) = &supplier {
            molecule
                .metadata
                .insert("acquisition:supplier".into(), supplier.clone());
        }
        let id = format!("synthesis-{component}");
        let mut next = self.clone();
        next.plan.inputs.retain(|input| input.id != id);
        next.plan.inputs.push(crate::planning::plan::PlanInput {
            id: id.clone(),
            revision: molecule.revision(),
            molecule,
        });
        let preparations = next
            .builder
            .as_mut()
            .and_then(|builder| builder.method.as_mut())
            .and_then(super::BuilderMethod::preparations_mut)
            .ok_or("The method has no component preparation settings.")?;
        preparations.retain(|entry| entry.component != component);
        preparations.push(ComponentPreparation {
            component: component.into(),
            preparation: Preparation::Supplied {
                generation: Some(crate::chemistry::tracked_duplex::GenerationAssumptions {
                    host: None,
                    dam: crate::chemistry::methylation::MethylationState::Unmodified,
                    dcm: crate::chemistry::methylation::MethylationState::Unmodified,
                    cpg: crate::chemistry::methylation::MethylationState::Unmodified,
                }),
                input: id,
                acquisition: Acquisition::DesignedSynthesis { supplier },
                left,
                right,
            },
        });
        next.plan.steps.clear();
        next.validate_structure()?;
        *self = next;
        Ok(())
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        chemistry::{Duplex, Terminus},
        cloning::restriction::catalog,
        planning::workflow::{BuilderMethod, preparation::PrimerPair},
        verification::engine::{plan_target_matches, verify},
    };
    use collagene_model::Molecule;

    fn dna(seed: u64) -> String {
        let mut state = seed;
        (0..100)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect()
    }
    fn add(
        workflow: &mut Workflow,
        molecule: Molecule,
        range: Option<(usize, usize)>,
        reverse: bool,
    ) -> String {
        workflow
            .capture(
                &molecule,
                "document".into(),
                "source-event".into(),
                range,
                reverse,
            )
            .unwrap();
        let id = workflow.components.last().unwrap().id.clone();
        workflow.place_component(&id).unwrap();
        id
    }
    fn assert_product(workflow: &mut Workflow) -> Vec<Operation> {
        workflow.refresh_builder().unwrap();
        let target = workflow.target().unwrap();
        let report = verify(&workflow.plan, &target);
        assert!(report.final_product().is_some(), "{:?}", report.findings);
        assert!(
            plan_target_matches(&workflow.plan, report.final_product().unwrap(), &target),
            "{:?}",
            report.findings
        );
        workflow.plan.steps.clone()
    }
    #[test]
    fn mixed_digest_backbone_and_pcr_insert_allocate_both_arms_without_mutating_sources() {
        for method in [
            OverlapMethod::Gibson,
            OverlapMethod::HiFi,
            OverlapMethod::InFusion,
        ] {
            for reverse in [false, true] {
                let mut workflow = Workflow::new("Mixed clone".into());
                let source = Molecule::dna(
                    "Backbone",
                    &format!("TTTTGATATC{}GATATCAAAA", dna(873)),
                    Topology::Linear,
                )
                .unwrap();
                let catalog = catalog::builtin_catalog().unwrap();
                let selection = catalog::select(&catalog, &["ecorv".into()]).unwrap();
                let enzymes = selection.assumed_cleavage_enzymes(&catalog).unwrap();
                let fragments =
                    crate::chemistry::digest(&Duplex::from_molecule(&source).unwrap(), &enzymes)
                        .unwrap();
                assert_eq!(fragments.len(), 3);
                let fragment = &fragments[1];
                let vector = add(
                    &mut workflow,
                    source,
                    Some((
                        fragment.top_start,
                        fragment.top_start + fragment.duplex.top.len(),
                    )),
                    false,
                );
                add(
                    &mut workflow,
                    Molecule::dna("Insert", &dna(1993), Topology::Linear).unwrap(),
                    None,
                    reverse,
                );
                let mut settings = Settings::new(method, 20);
                settings.preparations.push(ComponentPreparation {
                    component: vector.clone(),
                    preparation: Preparation::Digest {
                        generation: None,
                        enzymes: vec!["ecorv".into()],
                        fragment_index: 1,
                        conditions: None,
                        pcr: None,
                        product_flanks: None,
                        repair: None,
                        tail: None,
                        end_treatment: None,
                    },
                });
                let (_, prefix, suffix) = settings.component_flanks(&workflow, &vector).unwrap();
                assert!(prefix.is_empty() && suffix.is_empty());
                workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(settings));
                let before = serde_json::to_value(&workflow.plan.inputs).unwrap();
                let steps = assert_product(&mut workflow);
                assert_eq!(
                    steps
                        .iter()
                        .filter(|step| matches!(step, Operation::Pcr { .. }))
                        .count(),
                    1
                );
                assert_eq!(serde_json::to_value(&workflow.plan.inputs).unwrap(), before);
            }
        }
    }
    #[test]
    fn supplied_insert_is_used_directly_and_does_not_invent_a_pcr() {
        let mut workflow = Workflow::new("Supplied insert".into());
        add(
            &mut workflow,
            Molecule::dna("Vector", &dna(131), Topology::Linear).unwrap(),
            None,
            false,
        );
        let insert = add(
            &mut workflow,
            Molecule::dna("Synthetic insert", &dna(543), Topology::Linear).unwrap(),
            None,
            false,
        );
        let mut settings = Settings::new(OverlapMethod::HiFi, 20);
        settings.preparations.push(ComponentPreparation {
            component: insert.clone(),
            preparation: Preparation::Supplied {
                generation: None,
                input: insert,
                acquisition: Acquisition::Supplied,
                left: Terminus::PCR,
                right: Terminus::PCR,
            },
        });
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(settings));
        let steps = assert_product(&mut workflow);
        assert_eq!(
            steps
                .iter()
                .filter(|step| matches!(step, Operation::Pcr { .. }))
                .count(),
            1
        );
        assert!(
            steps
                .iter()
                .any(|step| matches!(step, Operation::DeclareSourceTermini { .. }))
        );
    }
    #[test]
    fn synthesis_declaration_is_frozen_before_reconstruction_and_wrong_primers_are_rejected() {
        let mut workflow = Workflow::new("Synthesis design".into());
        add(
            &mut workflow,
            Molecule::dna("Vector", &dna(135), Topology::Linear).unwrap(),
            None,
            false,
        );
        let insert = add(
            &mut workflow,
            Molecule::dna("Insert", &dna(273), Topology::Linear).unwrap(),
            None,
            true,
        );
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(Settings::new(
            OverlapMethod::HiFi,
            20,
        )));
        workflow
            .declare_synthesis(
                &insert,
                Some("Supplier".into()),
                Terminus::PCR,
                Terminus::PCR,
            )
            .unwrap();
        let frozen = serde_json::to_value(&workflow.plan.inputs).unwrap();
        let steps = assert_product(&mut workflow);
        assert_eq!(
            steps
                .iter()
                .filter(|step| matches!(step, Operation::Pcr { .. }))
                .count(),
            1
        );
        assert_eq!(serde_json::to_value(&workflow.plan.inputs).unwrap(), frozen);
        let Some(BuilderMethod::Overlap(settings)) =
            workflow.builder.as_mut().unwrap().method.as_mut()
        else {
            unreachable!()
        };
        settings.preparations.push(ComponentPreparation {
            component: "component-1".into(),
            preparation: Preparation::Pcr {
                tail: None,
                phosphorylate: false,
                primers: Some(PrimerPair {
                    forward: super::super::preparation::OrderedPrimer::new(
                        "Bad forward",
                        "ACGTACGTACGT",
                    )
                    .unwrap(),
                    reverse: super::super::preparation::OrderedPrimer::new(
                        "Bad reverse",
                        "ACGTACGTACGT",
                    )
                    .unwrap(),
                }),
            },
        });
        assert!(workflow.generate().is_err());
        let synthesis = workflow
            .plan
            .inputs
            .iter_mut()
            .find(|input| input.id.starts_with("synthesis-"))
            .unwrap();
        synthesis.molecule.sequence = collagene_model::Sequence::dna(&dna(874)).unwrap();
        synthesis.revision = synthesis.molecule.revision();
        assert!(workflow.generate().is_err());
    }
    #[test]
    fn regenerated_gibson_preserves_authored_primer_names_and_full_oligos() {
        let mut workflow = Workflow::new("Named primers".into());
        workflow.builder.as_mut().unwrap().circular = false;
        let id = add(
            &mut workflow,
            Molecule::dna("Insert", &dna(987), Topology::Linear).unwrap(),
            None,
            false,
        );
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(Settings::new(
            OverlapMethod::Gibson,
            20,
        )));
        let generated = assert_product(&mut workflow);
        let Operation::Pcr {
            forward, reverse, ..
        } = &generated[0]
        else {
            panic!("PCR preparation")
        };
        let mut pair = PrimerPair {
            forward: super::super::preparation::OrderedPrimer::from_primer(forward).unwrap(),
            reverse: super::super::preparation::OrderedPrimer::from_primer(reverse).unwrap(),
        };
        pair.forward.name = "My manually named forward primer beyond twenty-five characters".into();
        pair.reverse.name = "My manually named reverse primer beyond twenty-five characters".into();
        let Some(BuilderMethod::Overlap(settings)) =
            workflow.builder.as_mut().unwrap().method.as_mut()
        else {
            unreachable!()
        };
        settings.preparations.push(ComponentPreparation {
            component: id,
            preparation: Preparation::Pcr {
                tail: None,
                phosphorylate: false,
                primers: Some(pair.clone()),
            },
        });
        let regenerated = assert_product(&mut workflow);
        let Operation::Pcr {
            forward, reverse, ..
        } = &regenerated[0]
        else {
            panic!("PCR preparation")
        };
        assert_eq!(forward.name, pair.forward.name);
        assert_eq!(reverse.name, pair.reverse.name);
        assert_eq!(forward.ordered_sequence(), pair.forward.sequence.as_str());
        assert_eq!(reverse.ordered_sequence(), pair.reverse.sequence.as_str());
    }
}

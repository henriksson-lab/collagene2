//! Source-bound Type IIS preparation and an explicit ordered Golden Gate path.
#[cfg(not(target_arch = "wasm32"))]
use super::native_sources::NativeSources;
use super::{Placement, Workflow};
use crate::cloning::golden_gate::GoldenGateEnzyme;
#[cfg(not(target_arch = "wasm32"))]
use crate::planning::plan::Operation;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    pub enzyme: GoldenGateEnzyme,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, super::preparation::ComponentPreparation, 32>"
    )]
    pub preparations: Vec<super::preparation::ComponentPreparation>,
    pub annealing_length: usize,
    pub clamp: String,
    pub spacer: String,
    pub max_products: usize,
    pub max_states: usize,
}
impl Default for Settings {
    fn default() -> Self {
        Self::for_enzyme(GoldenGateEnzyme::BsaI)
    }
}
impl Settings {
    pub fn for_enzyme(enzyme: GoldenGateEnzyme) -> Self {
        Self {
            enzyme,
            preparations: Vec::new(),
            annealing_length: 20,
            clamp: "GCGC".into(),
            spacer: if enzyme == GoldenGateEnzyme::BbsI {
                "AA"
            } else {
                "A"
            }
            .into(),
            max_products: 128,
            max_states: 50_000,
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        if self.preparations.len() > 32 {
            return Err("Too many component preparations.".into());
        }
        let mut components = std::collections::BTreeSet::new();
        for entry in &self.preparations {
            if entry.component.is_empty()
                || entry.component.len() > 256
                || !components.insert(&entry.component)
            {
                return Err("Choose one preparation per component.".into());
            }
            entry.preparation.validate()?;
        }
        let profile = self.enzyme.profile();
        let cuts = profile
            .mechanism
            .require_single_pair()
            .map_err(|error| error.to_string())?;
        let spacer = usize::try_from(cuts.top)
            .ok()
            .and_then(|cut| cut.checked_sub(profile.recognition.len()))
            .ok_or("Unsupported Type IIS cut geometry.")?;
        if !(8..=80).contains(&self.annealing_length)
            || self.clamp.is_empty()
            || self.clamp.len() > 12
            || !self.clamp.bytes().all(|base| b"ACGT".contains(&base))
            || self.spacer.len() != spacer
            || !self.spacer.bytes().all(|base| b"ACGT".contains(&base))
            || !(1..=1000).contains(&self.max_products)
            || !(1..=1_000_000).contains(&self.max_states)
        {
            return Err("Choose 8–80 annealing bases, a 1–12-base DNA clamp and the enzyme's cut spacer; use bounded search limits.".into());
        }
        Ok(())
    }

    /// Freeze a complete ordered Type IIS substrate, including both recognition
    /// sites and the next part's fusion bases. This is a synthesis declaration;
    /// no amplification, cleavage, ligation or physical state is inferred.
    pub fn designed_fragment(
        &self,
        workflow: &Workflow,
        wanted: &str,
    ) -> Result<collagene_model::Molecule, String> {
        use collagene_model::{Molecule, Topology};
        self.validate()?;
        let builder = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?;
        if !builder.circular {
            return Err("Golden Gate requires a circular product.".into());
        }
        let parts = Parts::collect(workflow)?;
        let matching = parts
            .entries
            .iter()
            .enumerate()
            .filter(|(_, part)| part.component == wanted)
            .collect::<Vec<_>>();
        let [(index, part)] = matching.as_slice() else {
            return Err("Place the synthesis component exactly once in the construct.".into());
        };
        let next = &parts.entries[(index + 1) % parts.entries.len()];
        let profile = self.enzyme.profile();
        let cuts = profile
            .mechanism
            .require_single_pair()
            .map_err(|error| error.to_string())?;
        let fusion = usize::try_from(cuts.bottom - cuts.top)
            .map_err(|_| "Unsupported Type IIS fusion length.")?;
        let right = format!("{}{}", next.prefix, next.bases)
            .get(..fusion)
            .ok_or("Every Golden Gate junction needs concrete fusion bases.")?
            .to_owned();
        let core = format!("{}{}", part.prefix, part.bases);
        if core.len() < fusion
            || !core
                .bytes()
                .chain(right.bytes())
                .all(|base| b"ACGT".contains(&base))
        {
            return Err(
                "Golden Gate substrates require concrete fusion and component bases.".into(),
            );
        }
        let left_flank = format!("{}{}{}", self.clamp, profile.recognition, self.spacer);
        let oriented = format!(
            "{left_flank}{core}{right}{}",
            super::reverse_complement(&left_flank)?
        );
        let bases = if part.reverse {
            super::reverse_complement(&oriented)?
        } else {
            oriented
        };
        Molecule::dna(
            format!("{} synthesis", workflow.component(wanted)?.label),
            &bases,
            Topology::Linear,
        )
        .map_err(|error| error.to_string())
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(&self, workflow: &Workflow) -> Result<Vec<Operation>, String> {
        let sources = NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        native_sources: &NativeSources<'_>,
    ) -> Result<Vec<Operation>, String> {
        native_sources.admit_captures()?;
        use crate::{
            chemistry::{
                Strand,
                tracked_duplex::{CleavageBudget, TrackedDuplex},
            },
            cloning::{
                golden_gate::{self, primers},
                restriction::catalog,
            },
            planning::plan::Source,
            sequence::analysis,
        };
        use collagene_model::{Molecule, Topology};

        self.validate()?;
        workflow.validate_structure()?;
        let builder = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?;
        if !builder.circular {
            return Err("Golden Gate requires a circular product. Use restriction/ligation for a linear product.".into());
        }
        let target = workflow.target()?;
        let parts = Parts::collect(workflow)?;
        let profile = self.enzyme.profile();
        let cuts = profile
            .mechanism
            .require_single_pair()
            .map_err(|error| error.to_string())?;
        let fusion_length = usize::try_from(cuts.bottom - cuts.top)
            .map_err(|_| "Unsupported Type IIS fusion length.")?;
        let request = primers::Request {
            name: workflow.name.clone(),
            enzyme: self.enzyme,
            clamp: self.clamp.clone(),
            spacer: self.spacer.clone(),
            fragments: parts
                .entries
                .iter()
                .enumerate()
                .map(|(index, part)| {
                    let component = workflow.component(&part.component)?;
                    let next = &parts.entries[(index + 1) % parts.entries.len()];
                    let next_bases = format!("{}{}", next.prefix, next.bases);
                    let overhang = next_bases
                        .get(..fusion_length)
                        .filter(|value| value.bytes().all(|base| b"ACGT".contains(&base)))
                        .ok_or("Every Golden Gate junction needs concrete fusion bases.")?;
                    Ok(primers::Fragment {
                        role: format!("Part {}", index + 1),
                        input_id: part.component.clone(),
                        start: component.start,
                        end: component.end,
                        reverse: part.reverse,
                        forward_length: self.annealing_length,
                        reverse_length: self.annealing_length,
                        right_overhang: overhang.into(),
                    })
                })
                .collect::<Result<Vec<_>, String>>()?,
        };
        // This owner constructs literal tails from source coordinates and the
        // declared adjacent fusion, never from a comparison with target DNA.
        let designed = primers::design(&workflow.plan.inputs, &target, &request)
            .map_err(|error| format!("Golden Gate preparation: {error}"))?;
        let catalogue = catalog::builtin_catalog().map_err(|error| error.to_string())?;
        let mut rows = designed.rows;
        for (index, part) in parts.entries.iter().enumerate() {
            if part.prefix.is_empty() {
                continue;
            }
            let input = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == part.component)
                .ok_or("Captured template is unavailable.")?;
            let selection = &rows[index].selection;
            let enzymes = selection
                .assumed_cleavage_enzymes(&catalogue)
                .map_err(|error| error.to_string())?;
            let (_, row) = primers::design_row_with_flanks(
                input,
                &request,
                &request.fragments[index],
                &part.prefix,
                "",
                selection,
                &enzymes,
            )
            .map_err(|error| format!("Golden Gate spacer preparation: {error}"))?;
            rows[index] = row;
        }
        let mut steps = Vec::with_capacity(rows.len() + 1);
        let mut amplicons = Vec::with_capacity(rows.len());
        let mut substrates = Vec::with_capacity(rows.len());
        let mut sources = Vec::with_capacity(rows.len());
        for (index, row) in rows.iter().enumerate() {
            let input = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == row.input_id)
                .ok_or("Captured template is unavailable.")?;
            let mut forward = row.forward.clone();
            let mut reverse = row.reverse.clone();
            [forward.name, reverse.name] = workflow.generated_primer_names(&row.input_id)?;
            let recipe = self
                .preparations
                .iter()
                .find(|entry| entry.component == row.input_id)
                .map(|entry| &entry.preparation);
            let generated = super::preparation::PrimerPair {
                forward: super::preparation::OrderedPrimer::from_primer(&forward)?,
                reverse: super::preparation::OrderedPrimer::from_primer(&reverse)?,
            };
            let pair = match recipe {
                Some(super::preparation::Preparation::Pcr {
                    primers: Some(pair),
                    ..
                }) => pair,
                _ => &generated,
            };
            let captured = workflow.component(&row.input_id)?;
            (forward, reverse) = pair.resolve(&input.molecule, captured.start, captured.end)?;
            let products = analysis::simulate_pcr_geometry(&input.molecule, &forward, &reverse)
                .map_err(|error| error.to_string())?;
            let [product] = products.as_slice() else {
                return Err("Golden Gate primers must amplify one source interval. Change the annealing length.".into());
            };
            let expected = format!(
                "{}{}",
                parts.entries[index].prefix, parts.entries[index].bases
            );
            if row.oriented_top != expected {
                return Err(
                    "Golden Gate preparation differs from the declared component and spacer."
                        .into(),
                );
            }
            let (amplicon, substrate, source) = match recipe {
                Some(super::preparation::Preparation::Supplied {
                    generation,
                    input: source_input,
                    acquisition,
                    left,
                    right,
                }) => {
                    let frozen = workflow
                        .plan
                        .inputs
                        .iter()
                        .find(|source| source.id == *source_input)
                        .ok_or("The complete supplied Type IIS fragment is unavailable.")?;
                    if frozen.molecule.topology != Topology::Linear {
                        return Err("Use a complete linear supplied Type IIS fragment.".into());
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
                        return Err(
                            "Declare the complete synthesis fragment before using it.".into()
                        );
                    }
                    let (source, substrate) = native_sources.prepare(
                        source_input,
                        generation.as_ref(),
                        Some((*left, *right)),
                        &mut steps,
                    )?;
                    (frozen.molecule.clone(), substrate, source)
                }
                Some(super::preparation::Preparation::Digest {
                    generation,
                    enzymes,
                    pcr: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                    conditions,
                    ..
                }) => {
                    if enzymes.len() != 1
                        || enzymes[0]
                            != match self.enzyme {
                                GoldenGateEnzyme::BsaI => "bsai",
                                GoldenGateEnzyme::BsmBI => "bsmbi",
                                GoldenGateEnzyme::BbsI => "bbsi",
                                GoldenGateEnzyme::SapI => "sapi",
                            }
                    {
                        return Err(
                            "Golden Gate preparation must use the chosen Type IIS enzyme.".into(),
                        );
                    }
                    if conditions.is_some() {
                        return Err(
                            "Set Golden Gate reaction conditions on the Golden Gate operation."
                                .into(),
                        );
                    }
                    let (source, substrate) = native_sources.prepare(
                        &row.input_id,
                        generation.as_ref(),
                        None,
                        &mut steps,
                    )?;
                    (input.molecule.clone(), substrate, source)
                }
                Some(
                    super::preparation::Preparation::Digest { .. }
                    | super::preparation::Preparation::Anneal { .. },
                ) => {
                    return Err("Golden Gate accepts PCR, supplied Type IIS DNA or an unmodified Type IIS source digest.".into());
                }
                _ => {
                    if matches!(
                        recipe,
                        Some(super::preparation::Preparation::Pcr { tail: Some(_), .. })
                    ) {
                        return Err("Golden Gate PCR must retain its declared Type IIS ends without A/T tailing.".into());
                    }
                    let expected_products = analysis::simulate_pcr_geometry(
                        &input.molecule,
                        &row.forward,
                        &row.reverse,
                    )
                    .map_err(|error| error.to_string())?;
                    if expected_products.len() != 1
                        || expected_products[0].product.sequence != product.product.sequence
                    {
                        return Err(
                            "The primers differ from the declared Golden Gate fragment.".into()
                        );
                    }
                    let amplicon = Molecule::dna(
                        format!("{} PCR", workflow.component(&row.input_id)?.label),
                        product.product.sequence.as_str(),
                        Topology::Linear,
                    )
                    .map_err(|error| error.to_string())?;
                    let mut substrate = TrackedDuplex::exact_pcr(&amplicon.sequence)
                        .map_err(|error| error.to_string())?;
                    let template = native_sources.template(&row.input_id, &mut steps)?;
                    let mut source = Source::Step(steps.len());
                    steps.push(Operation::Pcr {
                        binding: Some(crate::planning::plan::PcrBinding {
                            component: Some(row.input_id.clone()),
                            start: workflow.component(&row.input_id)?.start,
                            end: workflow.component(&row.input_id)?.end,
                        }),
                        template,
                        forward,
                        reverse,
                        template_strand: Strand::Top,
                        parental_template_treatment: None,
                    });
                    if matches!(
                        recipe,
                        Some(super::preparation::Preparation::Pcr {
                            phosphorylate: true,
                            ..
                        })
                    ) {
                        substrate = substrate
                            .treat(crate::chemistry::EndTreatment::Phosphorylate)
                            .map_err(|error| error.to_string())?;
                        let next = Source::Step(steps.len());
                        steps.push(Operation::TreatEnds {
                            template: source,
                            treatment: crate::chemistry::EndTreatment::Phosphorylate,
                        });
                        source = next;
                    }
                    (amplicon, substrate, source)
                }
            };
            substrates.push(substrate);
            amplicons.push(amplicon);
            sources.push(source);
        }
        let options = golden_gate::GoldenGateOptions {
            enzyme: self.enzyme,
            circular: true,
            both_orientations: true,
            min_fragments: 1,
            max_fragments: 32,
            max_products: self.max_products,
            max_states: self.max_states,
        };
        let mut budget = CleavageBudget::new(100_000_000).map_err(|error| error.to_string())?;
        let pool =
            golden_gate::simulate_tracked(&amplicons, &substrates, &options, None, &mut budget)
                .map_err(|error| format!("Golden Gate reaction: {error}"))?
                .report;
        if !pool.enumeration_complete || !pool.products_determined {
            return Err("Golden Gate search limit reached. Use fewer parts or distinct junctions, or increase the search limit.".into());
        }
        let expected = rows
            .iter()
            .enumerate()
            .map(|(index, row)| {
                pool.fragments
                    .iter()
                    .enumerate()
                    .find_map(|(fragment_index, fragment)| {
                        if fragment.source_index != index {
                            return None;
                        }
                        let oriented = if parts.entries[index].reverse {
                            fragment.duplex.reverse().ok()?
                        } else {
                            fragment.duplex.clone()
                        };
                        let recipe = self
                            .preparations
                            .iter()
                            .find(|entry| entry.component == row.input_id)
                            .map(|entry| &entry.preparation);
                        let declared_index = match recipe {
                            Some(super::preparation::Preparation::Digest {
                                fragment_index,
                                ..
                            }) => Some(*fragment_index),
                            Some(super::preparation::Preparation::Supplied { .. }) => None,
                            _ => Some(row.fragment_index),
                        };
                        (oriented.top.as_str() == row.oriented_top
                            && declared_index
                                .is_none_or(|selected| selected == fragment.fragment_index))
                        .then_some((fragment_index, parts.entries[index].reverse))
                    })
                    .ok_or_else(|| {
                        "Golden Gate did not recover the declared prepared fragment.".to_string()
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        // Select the source/fragment/orientation path itself. Target sequence
        // matching belongs to the later independent native workflow verifier.
        let (candidate_index, candidate) = pool
            .candidates
            .iter()
            .enumerate()
            .find(|(_, candidate)| {
                candidate.path.len() == expected.len()
                    && (0..expected.len()).any(|offset| {
                        candidate.path.iter().enumerate().all(|(index, actual)| {
                            let (fragment, reverse) = expected[(offset + index) % expected.len()];
                            actual.fragment == fragment && actual.reverse == reverse
                        })
                    })
            })
            .ok_or("The declared Golden Gate part order cannot be ligated with these junctions.")?;
        if !candidate.restriction_site_free || !candidate.cleavage.complete {
            return Err(format!(
                "The intended Golden Gate product retains a {} site. Change the junction or remove the internal site.",
                profile.name
            ));
        }
        steps.push(Operation::SelectedGoldenGate {
            templates: sources,
            options,
            candidate_index,
            directed_sequence_key: candidate.directed_sequence_key.clone(),
            physical_sequence_key: candidate.physical_sequence_key.clone(),
        });
        Ok(steps)
    }
}

struct Part {
    component: String,
    reverse: bool,
    prefix: String,
    bases: String,
}
struct Parts {
    entries: Vec<Part>,
}
impl Parts {
    fn collect(workflow: &Workflow) -> Result<Self, String> {
        let builder = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?;
        let mut entries = Vec::new();
        let mut pending = String::new();
        for placement in &builder.arrangement {
            match placement {
                Placement::Spacer { bases } => pending.push_str(bases),
                Placement::Component { component, reverse } => entries.push(Part {
                    component: component.clone(),
                    reverse: *reverse,
                    prefix: std::mem::take(&mut pending),
                    bases: workflow.piece(component, *reverse)?,
                }),
            }
        }
        if entries.is_empty() || entries.len() > 32 {
            return Err("Arrange 1–32 captured components for Golden Gate.".into());
        }
        // A trailing spacer belongs before the first part around the circle.
        entries[0].prefix = format!("{}{}", pending, entries[0].prefix);
        if entries.iter().any(|entry| {
            entry.prefix.len() > 100 || !entry.prefix.bytes().all(|base| b"ACGT".contains(&base))
        }) {
            return Err(
                "Golden Gate spacers must contain at most 100 concrete DNA bases per junction."
                    .into(),
            );
        }
        Ok(Self { entries })
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        cloning::golden_gate::protocol::Evidence,
        planning::{plan::DesignPlan, workflow::Builder},
        verification::{
            engine::{plan_target_matches, verify},
            evidence::Status,
        },
    };
    use collagene_model::{Molecule, Topology};

    fn source(seed: u64) -> Molecule {
        let mut state = seed;
        let bases = (0..180)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect::<String>();
        Molecule::dna(format!("Source {seed}"), &bases, Topology::Linear).unwrap()
    }
    fn fixture(reverse: bool, spacer: bool) -> Workflow {
        let mut workflow = Workflow::new("Golden Gate construct".into());
        for seed in [1901, 2843] {
            workflow
                .capture(
                    &source(seed),
                    "document".into(),
                    "event".into(),
                    Some((25, 135)),
                    false,
                )
                .unwrap();
        }
        let mut arrangement = vec![Placement::Component {
            component: "component-1".into(),
            reverse: false,
        }];
        if spacer {
            arrangement.push(Placement::Spacer {
                bases: "GCACT".into(),
            });
        }
        arrangement.push(Placement::Component {
            component: "component-2".into(),
            reverse,
        });
        workflow.builder = Some(Builder {
            enabled: true,
            method: None,
            arrangement,
            circular: true,
        });
        workflow
    }
    fn verified_plan(
        workflow: &Workflow,
        settings: &Settings,
    ) -> (
        DesignPlan,
        crate::verification::evidence::VerificationReport,
    ) {
        let target = workflow.target().unwrap();
        let mut plan = workflow.plan.clone();
        plan.name = workflow.name.clone();
        plan.target_revision = target.revision();
        plan.steps = settings.compile(workflow).unwrap();
        let report = verify(&plan, &target);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.findings
        );
        assert!(plan_target_matches(
            &plan,
            report.final_product().unwrap(),
            &target
        ));
        (plan, report)
    }
    #[test]
    fn native_type_iis_preparation_preserves_sources_order_orientation_and_spacers() {
        for enzyme in [
            GoldenGateEnzyme::BsaI,
            GoldenGateEnzyme::BsmBI,
            GoldenGateEnzyme::BbsI,
            GoldenGateEnzyme::SapI,
        ] {
            for reverse in [false, true] {
                let workflow = fixture(reverse, true);
                let before = serde_json::to_value(&workflow.plan.inputs).unwrap();
                let (plan, report) = verified_plan(&workflow, &Settings::for_enzyme(enzyme));
                assert_eq!(serde_json::to_value(&workflow.plan.inputs).unwrap(), before);
                assert_eq!(plan.steps.len(), 3);
                assert_eq!(report.reconstructed_count(), 3);
                let evidence = report
                    .step_reports
                    .iter()
                    .find_map(|row| row.golden_gate_protocol())
                    .unwrap();
                let Evidence::Detailed(details) = evidence else {
                    panic!("expected retained reaction pool")
                };
                assert!(details.accepted.is_some());
                assert!(details.capture_complete);
                assert!(
                    details
                        .candidates
                        .iter()
                        .any(|candidate| Some(candidate.index) != details.accepted)
                );
            }
        }
    }
    #[test]
    fn designed_synthesis_freezes_full_type_iis_substrates_without_a_pcr_step() {
        use crate::{chemistry::Terminus, planning::workflow::BuilderMethod};
        for (enzyme, reverse) in [
            (GoldenGateEnzyme::BsaI, false),
            (GoldenGateEnzyme::BsaI, true),
            (GoldenGateEnzyme::SapI, false),
            (GoldenGateEnzyme::SapI, true),
        ] {
            let mut workflow = fixture(reverse, true);
            workflow.builder.as_mut().unwrap().method =
                Some(BuilderMethod::GoldenGate(Settings::for_enzyme(enzyme)));
            workflow
                .declare_synthesis(
                    "component-2",
                    Some("Ordered fragment".into()),
                    Terminus::PCR,
                    Terminus::PCR,
                )
                .unwrap();
            let source = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == "synthesis-component-2")
                .unwrap();
            assert_eq!(
                source
                    .molecule
                    .metadata
                    .get("acquisition:kind")
                    .map(String::as_str),
                Some("planned_synthesis")
            );
            assert!(
                source
                    .molecule
                    .sequence
                    .as_str()
                    .contains(enzyme.profile().recognition.as_str())
            );
            let Some(BuilderMethod::GoldenGate(settings)) =
                &workflow.builder.as_ref().unwrap().method
            else {
                panic!()
            };
            if enzyme == GoldenGateEnzyme::BsaI && !reverse {
                let mut unknown = settings.clone();
                let super::super::preparation::Preparation::Supplied { generation, .. } =
                    &mut unknown.preparations[0].preparation
                else {
                    panic!()
                };
                *generation = None;
                assert!(
                    unknown.compile(&workflow).is_err(),
                    "Synthesis metadata must not establish positional chemistry"
                );
            }
            let (plan, _) = verified_plan(&workflow, settings);
            assert_eq!(
                plan.steps
                    .iter()
                    .filter(|operation| matches!(operation, Operation::Pcr { .. }))
                    .count(),
                1
            );
            assert!(plan.steps.iter().any(|operation|matches!(operation,Operation::DeclareSourceTermini{template:crate::planning::plan::Source::Input(input),..}if input=="synthesis-component-2")));
        }
    }
    #[test]
    fn actual_type_iis_vector_can_mix_with_pcr_under_an_explicit_generation_model() {
        use crate::{
            chemistry::{methylation::MethylationState, tracked_duplex::GenerationAssumptions},
            planning::workflow::preparation::{ComponentPreparation, Preparation},
        };
        let mut workflow = fixture(false, false);
        let mut settings = Settings::default();
        let mut vector = settings
            .designed_fragment(&workflow, "component-2")
            .unwrap();
        let core = workflow.piece("component-2", false).unwrap();
        let start = vector.sequence.as_str().find(&core).unwrap();
        vector.topology = collagene_model::Topology::Circular;
        let source = &mut workflow.plan.inputs[1];
        source.revision = vector.revision();
        source.molecule = vector;
        workflow.components[1].start = start;
        workflow.components[1].end = start + core.len();
        settings.preparations.push(ComponentPreparation {
            component: "component-2".into(),
            preparation: Preparation::Digest {
                generation: Some(GenerationAssumptions {
                    host: None,
                    dam: MethylationState::Unmodified,
                    dcm: MethylationState::Unmodified,
                    cpg: MethylationState::Unmodified,
                }),
                enzymes: vec!["bsai".into()],
                fragment_index: 0,
                conditions: None,
                pcr: None,
                product_flanks: None,
                repair: None,
                tail: None,
                end_treatment: None,
            },
        });
        let (plan, _) = verified_plan(&workflow, &settings);
        assert!(plan.steps.iter().any(|operation|matches!(operation,Operation::DeclareSourceModifications{template:crate::planning::plan::Source::Input(input),..}if input=="component-2")));
        assert!(!plan.steps.iter().any(|operation|matches!(operation,Operation::Pcr{template:crate::planning::plan::Source::Input(input),..}if input=="component-2")));
        let Preparation::Digest { generation, .. } = &mut settings.preparations[0].preparation
        else {
            panic!()
        };
        *generation = None;
        assert!(settings.compile(&workflow).is_err());
    }
    #[test]
    fn incompatible_configuration_internal_sites_and_search_truncation_are_not_hidden() {
        let mut workflow = fixture(false, false);
        let settings = Settings::default();
        workflow.builder.as_mut().unwrap().circular = false;
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("circular")
        );
        workflow.builder.as_mut().unwrap().circular = true;
        workflow.plan.inputs[0].molecule.sequence =
            collagene_model::Sequence::dna(&format!("{}GGTCTC{}", "A".repeat(50), "C".repeat(124)))
                .unwrap();
        workflow.plan.inputs[0].revision = workflow.plan.inputs[0].molecule.revision();
        assert!(settings.compile(&workflow).is_err());
        let workflow = fixture(false, false);
        let limited = Settings {
            max_states: 1,
            ..Settings::default()
        };
        assert!(limited.compile(&workflow).is_err());
        let mut invalid = Settings::for_enzyme(GoldenGateEnzyme::BbsI);
        invalid.spacer = "A".into();
        assert!(invalid.validate().is_err());
    }
}

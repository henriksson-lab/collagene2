//! Explicit original-oligo pairing and native preparation of one annealed duplex.
use super::Workflow;
use crate::chemistry::{self, AnnealOptions};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    pub top: String,
    pub bottom: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub candidate_index: Option<usize>,
    pub options: AnnealOptions,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            top: String::new(),
            bottom: String::new(),
            candidate_index: None,
            options: AnnealOptions::default(),
        }
    }
}
impl Settings {
    /// Choose source roles by the declared arrangement, never by desired DNA or
    /// a pairing score. A native candidate still needs explicit selection.
    pub fn suggested(workflow: &Workflow) -> Result<Self, String> {
        let top = workflow
            .builder
            .as_ref()
            .and_then(|builder| {
                builder
                    .arrangement
                    .iter()
                    .find_map(|placement| match placement {
                        super::Placement::Component { component, .. } => Some(component.as_str()),
                        _ => None,
                    })
            })
            .or_else(|| {
                workflow
                    .components
                    .first()
                    .map(|component| component.id.as_str())
            })
            .ok_or("Collect top and bottom oligos first.")?;
        let bottom = workflow
            .components
            .iter()
            .find(|component| component.id != top)
            .ok_or("Collect a second oligo for the complementary strand.")?;
        let length = |id: &str| {
            workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id)
                .map(|input| input.molecule.sequence.len())
                .ok_or("Captured oligo source is unavailable.")
        };
        let shortest = length(top)?.min(length(&bottom.id)?);
        let mut options = AnnealOptions::default();
        options.min_paired_bases = options.min_paired_bases.min(shortest).max(1);
        let settings = Self {
            top: top.into(),
            bottom: bottom.id.clone(),
            candidate_index: None,
            options,
        };
        settings.validate()?;
        Ok(settings)
    }

    /// Empty source selectors are valid drafts. Scientific preparation requires
    /// the actual original sources and an explicit native candidate below.
    pub fn validate(&self) -> Result<(), String> {
        for id in [&self.top, &self.bottom] {
            if id.len() > 256 || id.chars().any(char::is_control) {
                return Err("Oligo source identity exceeds its bound.".into());
            }
        }
        if self
            .candidate_index
            .is_some_and(|index| index >= chemistry::MAX_ANNEAL_CANDIDATES)
            || !(1..=chemistry::MAX_ANNEAL_OLIGO_BASES).contains(&self.options.min_paired_bases)
            || !(1..=chemistry::MAX_ANNEAL_COMPARISONS).contains(&self.options.max_comparisons)
            || !(1..=chemistry::MAX_ANNEAL_CANDIDATES).contains(&self.options.max_candidates)
        {
            return Err("Choose bounded oligo pairing limits and a current candidate.".into());
        }
        Ok(())
    }

    fn context_revision(&self, workflow: &Workflow) -> Result<String, String> {
        self.validate()?;
        let binding = |id: &str| {
            let component = workflow
                .components
                .iter()
                .find(|component| component.id == id)
                .map(|component| (component.start, component.end, component.reverse));
            let source = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == id)
                .map(|input| (&input.revision, input.molecule.revision()));
            (component, source)
        };
        crate::encoding::bounded_json::hash(&(
            "workflow-oligo-annealing-1",
            self,
            binding(&self.top),
            binding(&self.bottom),
        ))
        .map_err(|error| error.to_string())
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn preview(
        &self,
        workflow: &Workflow,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<crate::verification::terminal::AnnealPreview, String> {
        self.validate()?;
        sources.admit_captures()?;
        let (top, bottom) = self::sources(workflow, self)?;
        crate::verification::terminal::simulate_oligo_annealing(top, bottom, &self.options)
            .map_err(|error| error.to_string())
    }

    /// A compact fresh pairing menu. Invalid source choices remain documentary
    /// errors bound to this draft; malformed request bounds are rejected.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn choices(&self, workflow: &Workflow) -> Result<PairingChoices, String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        self.choices_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn choices_with_sources(
        &self,
        workflow: &Workflow,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<PairingChoices, String> {
        let context_revision = self.context_revision(workflow)?;
        let preview = match self.preview(workflow, sources) {
            Ok(preview) => preview,
            Err(error) => {
                return Ok(PairingChoices {
                    context_revision,
                    choices: vec![],
                    complete: false,
                    unique: false,
                    error: Some(error),
                });
            }
        };
        let report = preview.annealing;
        let choices = report
            .candidates
            .iter()
            .enumerate()
            .map(|(index, candidate)| {
                let (left, right) = candidate.duplex.ends().map_err(|error| error.to_string())?;
                let end_label = |end: &chemistry::End| match end.polarity {
                    chemistry::Polarity::Blunt => "blunt".into(),
                    chemistry::Polarity::FivePrime => {
                        format!("{}-base 5′ overhang", end.overhang.len())
                    }
                    chemistry::Polarity::ThreePrime => {
                        format!("{}-base 3′ overhang", end.overhang.len())
                    }
                };
                Ok::<_, String>(PairingChoice {
                    candidate_index: index,
                    bottom_start: candidate.duplex.bottom_start,
                    paired_start: candidate.paired_start,
                    paired_end: candidate.paired_end,
                    paired_bases: candidate.paired_bases,
                    top_length: candidate.duplex.top.len(),
                    bottom_length: candidate.duplex.bottom.len(),
                    label: format!(
                        "Pairing {} · {} bp paired · left {} · right {}",
                        index + 1,
                        candidate.paired_bases,
                        end_label(&left),
                        end_label(&right)
                    ),
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let error = if !report.complete {
            Some(
                "Pairing search is incomplete; increase its limits before choosing a product."
                    .into(),
            )
        } else if choices.is_empty() {
            Some("No complementary pairing meets the minimum paired length.".into())
        } else {
            None
        };
        let result = PairingChoices {
            context_revision,
            choices,
            complete: report.complete,
            unique: report.unique,
            error,
        };
        result.validate_receipt(workflow, self)?;
        Ok(result)
    }

    /// Fresh native preparation usable by an enclosing ligation compiler. This
    /// does not alter source orientation, add terminal bases or select by target.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile_preparation(
        &self,
        workflow: &Workflow,
        top_component: &str,
    ) -> Result<(crate::planning::plan::Operation, chemistry::Duplex), String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        self.compile_preparation_with_sources(workflow, top_component, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_preparation_with_sources(
        &self,
        workflow: &Workflow,
        top_component: &str,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<(crate::planning::plan::Operation, chemistry::Duplex), String> {
        if top_component != self.top {
            return Err("Choose this preparation's original top oligo component.".into());
        }
        let preview = self.preview(workflow, sources)?;
        if !preview.annealing.complete {
            return Err("Pairing search is incomplete; increase its limits first.".into());
        }
        let index = self.candidate_index.ok_or("Choose an annealing pairing.")?;
        let candidate = preview
            .annealing
            .candidates
            .get(index)
            .ok_or("The selected pairing is unavailable; choose a current candidate.")?;
        Ok((
            crate::planning::plan::Operation::AnnealOligos {
                top: crate::planning::plan::Source::Input(self.top.clone()),
                bottom: crate::planning::plan::Source::Input(self.bottom.clone()),
                options: self.options.clone(),
                candidate_index: index,
            },
            candidate.duplex.clone(),
        ))
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(
        &self,
        workflow: &Workflow,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        let sources = super::native_sources::NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        sources: &super::native_sources::NativeSources<'_>,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        sources.admit_captures()?;
        let builder = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?;
        if builder.circular {
            return Err(
                "Annealed oligos are linear. Turn off Circular product or add a ligation workflow."
                    .into(),
            );
        }
        match builder.arrangement.as_slice() {
            [super::Placement::Component {component,reverse:false}] if *component==self.top=>(),
            _=>return Err("Place only the original top oligo in the construct; keep its complementary oligo collected. Choose the opposite oligo as top to change strands.".into()),
        }
        self.compile_preparation_with_sources(workflow, &self.top, sources)
            .map(|(operation, _)| vec![operation])
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PairingChoice {
    pub candidate_index: usize,
    pub bottom_start: i64,
    pub paired_start: usize,
    pub paired_end: usize,
    pub paired_bases: usize,
    pub top_length: usize,
    pub bottom_length: usize,
    pub label: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PairingChoices {
    pub context_revision: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PairingChoice, 1000>")]
    pub choices: Vec<PairingChoice>,
    pub complete: bool,
    pub unique: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub error: Option<String>,
}
impl PairingChoices {
    /// Binding/geometry admission only: complementarity is recomputed by the
    /// native annealing owner, never replayed on the browser from a menu receipt.
    pub fn validate_receipt(&self, workflow: &Workflow, settings: &Settings) -> Result<(), String> {
        if self.context_revision != settings.context_revision(workflow)?
            || self.choices.len() > settings.options.max_candidates
            || self.unique != (self.complete && self.choices.len() == 1)
            || self
                .error
                .as_ref()
                .is_some_and(|error| error.is_empty() || error.len() > 4096)
            || ((!self.complete || self.choices.is_empty()) && self.error.is_none())
            || (self.unique && self.error.is_some())
        {
            return Err("Invalid annealing choice receipt.".into());
        }
        if self.choices.is_empty() {
            return Ok(());
        }
        let (top, bottom) = sources(workflow, settings)?;
        let n = i64::try_from(top.sequence.len()).map_err(|_| "Oligo is too large.")?;
        let m = i64::try_from(bottom.sequence.len()).map_err(|_| "Oligo is too large.")?;
        for (index, choice) in self.choices.iter().enumerate() {
            let end = choice
                .bottom_start
                .checked_add(m)
                .ok_or("Invalid pairing coordinates.")?;
            let start = choice.bottom_start.max(0);
            let stop = end.min(n);
            if choice.candidate_index != index
                || choice.bottom_start <= -m
                || choice.bottom_start >= n
                || stop <= start
                || choice.paired_start != start as usize
                || choice.paired_end != stop as usize
                || choice.paired_bases
                    != usize::try_from(stop - start).map_err(|_| "Invalid pairing length.")?
                || choice.paired_bases < settings.options.min_paired_bases
                || choice.top_length != top.sequence.len()
                || choice.bottom_length != bottom.sequence.len()
                || choice.label.is_empty()
                || choice.label.len() > 256
                || choice.label.chars().any(char::is_control)
            {
                return Err("Invalid annealing pairing geometry.".into());
            }
        }
        Ok(())
    }
}

fn sources<'a>(
    workflow: &'a Workflow,
    settings: &Settings,
) -> Result<(&'a collagene_model::Molecule, &'a collagene_model::Molecule), String> {
    if settings.top.is_empty() || settings.bottom.is_empty() {
        return Err("Choose top and bottom oligos.".into());
    }
    if settings.top == settings.bottom {
        return Err("Choose two original oligo components for the complementary strands.".into());
    }
    let original = |id: &str| -> Result<&'a collagene_model::Molecule, String> {
        let component = workflow.component(id)?;
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == id)
            .ok_or("Captured oligo source is unavailable.")?;
        if input.molecule.topology != collagene_model::Topology::Linear
            || input.molecule.sequence.alphabet() != collagene_model::Alphabet::Dna
            || component.start != 0
            || component.end != input.molecule.sequence.len()
            || input.molecule.sequence.len() > chemistry::MAX_ANNEAL_OLIGO_BASES
        {
            return Err(
                "Use a complete original linear oligo, not a cropped or circular sequence.".into(),
            );
        }
        Ok(&input.molecule)
    };
    Ok((original(&settings.top)?, original(&settings.bottom)?))
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{
        chemistry::{FivePrime, Terminus},
        planning::{plan::Operation, workflow::Placement},
        verification::{engine, evidence::Status},
    };
    use collagene_model::{Molecule, Topology};

    fn fixture(top: &str, bottom: &str, min: usize) -> (Workflow, Settings) {
        let mut workflow = Workflow::new("Annealed insert".into());
        for (index, bases) in [top, bottom].into_iter().enumerate() {
            let molecule =
                Molecule::dna(format!("Oligo {}", index + 1), bases, Topology::Linear).unwrap();
            workflow
                .capture(
                    &molecule,
                    format!("doc{index}"),
                    "original-oligo".into(),
                    None,
                    false,
                )
                .unwrap();
        }
        let builder = workflow.builder.as_mut().unwrap();
        builder.circular = false;
        builder.arrangement = vec![Placement::Component {
            component: "component-1".into(),
            reverse: false,
        }];
        let mut settings = Settings::suggested(&workflow).unwrap();
        settings.options.min_paired_bases = min;
        (workflow, settings)
    }
    fn verified(
        workflow: &Workflow,
        settings: &Settings,
    ) -> crate::verification::evidence::VerificationReport {
        let mut plan = workflow.plan.clone();
        plan.steps = settings.compile(workflow).unwrap();
        let target = workflow.target().unwrap();
        plan.target_revision = target.revision();
        let report = engine::verify(&plan, &target);
        report.validate_for_plan(&plan).unwrap();
        assert_eq!(report.final_product().unwrap().sequence, target.sequence);
        report
    }
    #[test]
    fn exact_original_pairing_reconstructs_the_declared_linear_product() {
        let (workflow, mut settings) = fixture("ACGTTGCA", "TGCAACGT", 8);
        assert_eq!(settings.candidate_index, None);
        let choices = settings.choices(&workflow).unwrap();
        assert!(choices.complete && choices.unique);
        assert_eq!(choices.choices.len(), 1);
        choices.validate_receipt(&workflow, &settings).unwrap();
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("Choose an annealing pairing")
        );
        settings.candidate_index = Some(choices.choices[0].candidate_index);
        let report = verified(&workflow, &settings);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.findings
        );
        let steps = settings.compile(&workflow).unwrap();
        assert!(matches!(&steps[0], Operation::AnnealOligos { .. }));
        let mut circular = workflow.clone();
        circular.builder.as_mut().unwrap().circular = true;
        assert!(settings.compile(&circular).unwrap_err().contains("linear"));
    }
    #[test]
    fn actual_unpaired_bases_and_declared_terminal_groups_are_preserved() {
        let (workflow, mut settings) = fixture("GGGGACGTTGCA", "TGCAACGT", 8);
        settings.options.top_chemistry = Terminus::CLEAVED;
        settings.options.bottom_chemistry = Terminus::PCR;
        let choices = settings.choices(&workflow).unwrap();
        assert!(choices.unique);
        assert_eq!(choices.choices[0].bottom_start, 4);
        assert!(choices.choices[0].label.contains("4-base 5′ overhang"));
        settings.candidate_index = Some(choices.choices[0].candidate_index);
        let (_, material) = settings
            .compile_preparation(&workflow, &settings.top)
            .unwrap();
        assert_eq!(material.top.as_str(), "GGGGACGTTGCA");
        assert_eq!(material.bottom.as_str(), "TGCAACGT");
        assert_eq!(material.bottom_start, 4);
        assert_eq!(material.left.five_prime, FivePrime::Phosphate);
        assert_eq!(material.right.five_prime, FivePrime::Hydroxyl);
        assert_eq!(
            verified(&workflow, &settings).status,
            Status::ConsistentUnderAssumptions
        );
    }
    #[test]
    fn antisense_uses_the_other_original_oligo_not_an_invented_reverse_strand() {
        let (mut workflow, mut settings) = fixture("ACGTTGCA", "TGCAACGT", 8);
        std::mem::swap(&mut settings.top, &mut settings.bottom);
        workflow.builder.as_mut().unwrap().arrangement = vec![Placement::Component {
            component: settings.top.clone(),
            reverse: false,
        }];
        let choices = settings.choices(&workflow).unwrap();
        settings.candidate_index = Some(choices.choices[0].candidate_index);
        let report = verified(&workflow, &settings);
        assert_eq!(
            report.final_product().unwrap().sequence.as_str(),
            "TGCAACGT"
        );
        let Placement::Component { reverse, .. } =
            &mut workflow.builder.as_mut().unwrap().arrangement[0]
        else {
            unreachable!()
        };
        *reverse = true;
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("original top oligo")
        );
        let mut placed_bottom = workflow.clone();
        placed_bottom
            .builder
            .as_mut()
            .unwrap()
            .arrangement
            .push(Placement::Component {
                component: settings.bottom.clone(),
                reverse: false,
            });
        assert!(settings.compile(&placed_bottom).is_err());
    }
    #[test]
    fn cropped_circular_or_imported_material_cannot_be_redeclared_as_original_oligos() {
        let (workflow, settings) = fixture("ACGTTGCA", "TGCAACGT", 8);
        let mut cropped = workflow.clone();
        cropped.components[0].end -= 1;
        let menu = settings.choices(&cropped).unwrap();
        assert!(menu.choices.is_empty());
        assert!(
            menu.error
                .as_ref()
                .unwrap()
                .contains("complete original linear oligo")
        );
        menu.validate_receipt(&cropped, &settings).unwrap();
        let mut circular = workflow.clone();
        circular.plan.inputs[1].molecule.topology = Topology::Circular;
        circular.plan.inputs[1].revision = circular.plan.inputs[1].molecule.revision();
        assert!(
            settings
                .choices(&circular)
                .unwrap()
                .error
                .unwrap()
                .contains("linear oligo")
        );
        let mut forged = workflow;
        forged.plan.inputs[0]
            .molecule
            .metadata
            .insert("duplex_model".into(), "untrusted".into());
        forged.plan.inputs[0].revision = forged.plan.inputs[0].molecule.revision();
        assert!(
            settings
                .choices(&forged)
                .unwrap()
                .error
                .unwrap()
                .contains("ssDNA")
        );
    }
    #[test]
    fn finite_ambiguous_pairings_remain_explicit_and_partial_search_cannot_select_a_product() {
        let (workflow, mut settings) = fixture("ACACACACACAC", "GTGTGTGTGTGT", 4);
        let menu = settings.choices(&workflow).unwrap();
        assert!(menu.complete && !menu.unique);
        assert!(menu.choices.len() > 1);
        assert!(settings.compile(&workflow).is_err());
        settings.candidate_index = Some(
            menu.choices
                .iter()
                .find(|choice| choice.bottom_start == 0)
                .unwrap()
                .candidate_index,
        );
        let report = verified(&workflow, &settings);
        assert_ne!(report.status, Status::ConsistentUnderAssumptions);
        assert_eq!(report.reconstructed_count(), 1);
        settings.options.max_candidates = 1;
        settings.candidate_index = Some(0);
        let limited = settings.choices(&workflow).unwrap();
        assert!(!limited.complete && !limited.unique);
        assert!(limited.error.is_some());
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("incomplete")
        );
    }
    #[test]
    fn pairing_receipts_bind_sources_options_and_bounded_native_geometry() {
        let (workflow, settings) = fixture("ACGTTGCA", "TGCAACGT", 8);
        let menu = settings.choices(&workflow).unwrap();
        let mut changed = settings.clone();
        changed.options.top_chemistry = Terminus::CLEAVED;
        assert!(menu.validate_receipt(&workflow, &changed).is_err());
        let mut forged = menu.clone();
        forged.choices[0].bottom_start = i64::MAX;
        assert!(forged.validate_receipt(&workflow, &settings).is_err());
        let mut forged = menu.clone();
        forged.choices[0].paired_bases += 1;
        assert!(forged.validate_receipt(&workflow, &settings).is_err());
        let mut forged = menu.clone();
        forged.complete = false;
        assert!(forged.validate_receipt(&workflow, &settings).is_err());
        let mut forged = menu;
        forged.choices = vec![forged.choices[0].clone(); 1001];
        assert!(
            serde_json::from_value::<PairingChoices>(serde_json::to_value(forged).unwrap())
                .is_err()
        );
        let mut empty = settings;
        empty.top.clear();
        empty.bottom.clear();
        empty.validate().unwrap();
        let draft = empty.choices(&workflow).unwrap();
        assert!(draft.error.is_some());
        draft.validate_receipt(&workflow, &empty).unwrap();
        let mut one = workflow;
        one.components.pop();
        one.plan.inputs.pop();
        assert!(Settings::suggested(&one).is_err());
    }
}

//! Explicit intended reference edits and native inverse-PCR preparation.
#[cfg(not(target_arch = "wasm32"))]
use super::native_sources::{Kind, NativeSources};
use super::{Placement, Workflow};
use crate::cloning::pcr::mutagenesis::InversePcrOptions;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    pub component: String,
    pub options: InversePcrOptions,
}
impl Settings {
    pub fn suggested(workflow: &Workflow) -> Self {
        let component = workflow
            .builder
            .as_ref()
            .and_then(|builder| {
                builder
                    .arrangement
                    .iter()
                    .find_map(|placement| match placement {
                        Placement::Component { component, .. } => Some(component.clone()),
                        _ => None,
                    })
            })
            .or_else(|| {
                workflow
                    .components
                    .first()
                    .map(|component| component.id.clone())
            })
            .unwrap_or_default();
        Self {
            component,
            options: Default::default(),
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        let options = &self.options;
        if self.component.len() > 256
            || options.edit_start > options.edit_end
            || options.edit_end > 1_000_000
            || options.inserted.len() > 1024
            || !(8..=80).contains(&options.forward_length)
            || !(8..=80).contains(&options.reverse_length)
            || options.reverse_tail_bases > options.inserted.len()
            || !options.inserted.bytes().all(|base| b"ACGT".contains(&base))
        {
            return Err(
                "Choose a source interval, DNA replacement and 8–80-base primer domains.".into(),
            );
        }
        if let Some(treatment) = &options.parental_template_treatment {
            treatment
                .treatment
                .validate()
                .map_err(|error| error.to_string())?;
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn source<'a>(&self, workflow: &'a Workflow) -> Result<&'a collagene_model::Molecule, String> {
        self.validate()?;
        let builder = workflow.builder.as_ref().ok_or("No builder attached.")?;
        if !builder.circular
            || builder.arrangement.len() != 1
            || !matches!(&builder.arrangement[0],Placement::Component {component,reverse:false} if component==&self.component)
        {
            return Err("Arrange one complete circular template for inverse PCR.".into());
        }
        let component = workflow.component(&self.component)?;
        let source = &workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == self.component)
            .ok_or("Choose a mutagenesis template.")?
            .molecule;
        if source.topology != collagene_model::Topology::Circular
            || component.end - component.start != source.sequence.len()
        {
            return Err("Choose the complete circular template for inverse PCR.".into());
        }
        if self.options.edit_start > source.sequence.len()
            || self.options.edit_end - self.options.edit_start >= source.sequence.len()
        {
            return Err("Replace less than one complete template turn.".into());
        }
        Ok(source)
    }
    /// Expected DNA follows the literal requested edit, never a PCR result.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn target(&self, workflow: &Workflow) -> Result<collagene_model::Molecule, String> {
        use crate::documents::reference_edit::Operation;
        let source = self.source(workflow)?;
        source
            .sequence
            .len()
            .checked_sub(self.options.edit_end - self.options.edit_start)
            .and_then(|retained| retained.checked_add(self.options.inserted.len()))
            .filter(|length| *length <= super::MAX_BASES)
            .ok_or("Intended product exceeds 500,000 bases.")?;
        let target = if self.options.edit_end <= source.sequence.len() {
            Operation::apply_all(
                source,
                &[Operation::ReplaceSequence {
                    start: self.options.edit_start,
                    end: self.options.edit_end,
                    replacement: self.options.inserted.clone(),
                }],
            )
        } else {
            Operation::apply_all(
                source,
                &[
                    Operation::RotateOrigin {
                        new_origin: self.options.edit_start,
                    },
                    Operation::ReplaceSequence {
                        start: 0,
                        end: self.options.edit_end - self.options.edit_start,
                        replacement: self.options.inserted.clone(),
                    },
                ],
            )
        }
        .map_err(|error| error.to_string())?;
        let mut target = target;
        target.name = workflow.name.clone();
        Ok(target)
    }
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
        use crate::{cloning::pcr::mutagenesis, planning::plan::Source};
        let source = self.source(workflow)?;
        if self.options.edit_start == self.options.edit_end && self.options.inserted.is_empty() {
            return Err("Specify bases to remove or DNA to insert.".into());
        }
        let target = self.target(workflow)?;
        let input = sources.input(&self.component)?;
        if matches!(input.kind, Kind::Intermediate) {
            let material = input
                .material
                .as_ref()
                .ok_or("Inverse PCR requires reconstructed native strand material.")?;
            if let Some(generation) = self
                .options
                .parental_template_treatment
                .as_ref()
                .and_then(|declaration| declaration.original_generation.as_ref())
            {
                super::native_sources::assert_generation(source, material, generation)?;
            }
            let template = sources.template(&self.component, &mut Vec::new())?;
            return mutagenesis::compile_inverse_pcr_native(
                source,
                material,
                template,
                &self.options,
            )
            .map_err(|error| error.to_string());
        }
        let origin = match &input.kind {
            Kind::Retained(origin) => Some(origin),
            _ => None,
        };
        let prepared = mutagenesis::compile_inverse_pcr(source, &target, origin, &self.options)
            .map_err(|error| error.to_string())?;
        let mut steps = prepared.plan.steps;
        let root = workflow.source_input(&self.component)?;
        for step in &mut steps {
            for source in step.sources_mut() {
                if let Source::Input(id) = source {
                    if id != "template" {
                        return Err(
                            "Inverse-PCR preparation referenced an unexpected template.".into()
                        );
                    }
                    *id = root.into();
                }
            }
        }
        Ok(steps)
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::{
        planning::workflow::BuilderMethod,
        verification::engine::{plan_target_matches, verify},
    };
    use collagene_model::{Molecule, Topology};
    pub(in crate::planning::workflow) fn template() -> Molecule {
        let mut seed = 731u64;
        let bases = (0..180)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                b"ACGT"[(seed & 3) as usize] as char
            })
            .collect::<String>();
        Molecule::dna("Template", &bases, Topology::Circular).unwrap()
    }
    #[test]
    fn literal_substitution_insertion_deletion_and_wrapped_edits_reconstruct_from_actual_primers() {
        let source = template();
        for (start, end, inserted) in [
            (50, 53, "TTC"),
            (65, 65, "GAC"),
            (70, 75, ""),
            (170, 190, "CCA"),
        ] {
            let mut workflow = Workflow::new("Mutant".into());
            workflow
                .capture(&source, "doc".into(), "event".into(), None, false)
                .unwrap();
            let id = workflow.components[0].id.clone();
            workflow.place_component(&id).unwrap();
            let mut settings = Settings::suggested(&workflow);
            settings.options.edit_start = start;
            settings.options.edit_end = end;
            settings.options.inserted = inserted.into();
            workflow.builder.as_mut().unwrap().method =
                Some(BuilderMethod::Mutagenesis(settings.clone()));
            let expected = settings.target(&workflow).unwrap();
            workflow.refresh_builder().unwrap();
            let (plan, target) = workflow.request().unwrap();
            let target = target.unwrap();
            assert_eq!(expected.revision(), target.revision());
            let report = verify(&plan, &target);
            report.validate_for_plan(&plan).unwrap();
            assert!(
                plan_target_matches(&plan, report.final_product().unwrap(), &target),
                "{:?}",
                report.findings
            );
            assert_eq!(workflow.plan.inputs[0].molecule.sequence, source.sequence);
        }
    }
}

#[cfg(test)]
mod size_tests {
    use super::*;
    use collagene_model::{Molecule, Topology};
    #[test]
    fn intended_insertion_is_bounded_before_constructing_a_larger_target() {
        let source = Molecule::dna(
            "Maximum template",
            &"A".repeat(super::super::MAX_BASES),
            Topology::Circular,
        )
        .unwrap();
        let mut workflow = Workflow::new("Oversized mutant".into());
        workflow
            .capture(&source, "doc".into(), "event".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        let mut settings = Settings::suggested(&workflow);
        settings.options.inserted = "A".into();
        assert!(settings.target(&workflow).unwrap_err().contains("500,000"));
    }
}

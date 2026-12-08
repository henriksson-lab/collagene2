//! Primer projections between scientific operations and full-oligo authoring.
use collagene_core::planning::{
    plan::{Operation, Source},
    workflow::{
        Workflow,
        preparation::{OrderedPrimer, Preparation, PrimerPair},
    },
};

#[cfg(target_arch = "wasm32")]
pub(crate) mod view;

fn original_input(workflow: &Workflow, source: &Source, before: usize) -> Option<String> {
    match source {
        Source::Input(id) => Some(id.clone()),
        Source::Step(index) if *index < before => {
            let sources = workflow.plan.steps.get(*index)?.sources();
            (sources.len() == 1)
                .then(|| original_input(workflow, sources[0], *index))
                .flatten()
        }
        _ => None,
    }
}
fn pairs(workflow: &Workflow) -> Vec<(String, PrimerPair)> {
    let mut pairs: Vec<_> = workflow
        .plan
        .steps
        .iter()
        .filter_map(|operation| {
            let Operation::Pcr {
                forward,
                reverse,
                template_strand,
                ..
            } = operation
            else {
                return None;
            };
            let component = operation.pcr_binding()?.component.clone()?;
            let method = workflow
                .builder
                .as_ref()
                .filter(|builder| builder.enabled)?
                .method
                .as_ref()?;
            let preparation = method
                .preparations()?
                .iter()
                .find(|entry| entry.component == component);
            if preparation
                .is_some_and(|entry| !matches!(entry.preparation, Preparation::Pcr { .. }))
            {
                return None;
            }
            if let Some(Preparation::Pcr {
                primers: Some(pair),
                ..
            }) = preparation.map(|entry| &entry.preparation)
            {
                return Some((component, pair.clone()));
            }
            let (forward, reverse) =
                if *template_strand == collagene_core::chemistry::Strand::Bottom {
                    (reverse, forward)
                } else {
                    (forward, reverse)
                };
            Some((
                component,
                PrimerPair {
                    forward: OrderedPrimer::from_primer(forward).ok()?,
                    reverse: OrderedPrimer::from_primer(reverse).ok()?,
                },
            ))
        })
        .collect();
    if let Some(preparations) = workflow
        .builder
        .as_ref()
        .filter(|builder| builder.enabled)
        .and_then(|builder| builder.method.as_ref())
        .and_then(|method| method.preparations())
    {
        for entry in preparations {
            if let Preparation::Pcr {
                primers: Some(pair),
                ..
            } = &entry.preparation
            {
                if !pairs.iter().any(|(id, _)| id == &entry.component) {
                    pairs.push((entry.component.clone(), pair.clone()));
                }
            }
        }
    }
    pairs
}
fn generated_pairs(workflow: &Workflow) -> Vec<(usize, Source, PrimerPair)> {
    let editable = pairs(workflow);
    workflow
        .plan
        .steps
        .iter()
        .enumerate()
        .filter_map(|(index, operation)| {
            let (template, forward, reverse) = match operation {
                Operation::Pcr {
                    template,
                    forward,
                    reverse,
                    template_strand,
                    ..
                } => {
                    if *template_strand == collagene_core::chemistry::Strand::Bottom {
                        (template, reverse, forward)
                    } else {
                        (template, forward, reverse)
                    }
                }
                Operation::PcrWithMismatches {
                    template,
                    forward,
                    reverse,
                    ..
                } => (template, forward, reverse),
                _ => return None,
            };
            if operation.pcr_binding().is_some_and(|binding| {
                editable
                    .iter()
                    .any(|(id, _)| Some(id.as_str()) == binding.component.as_deref())
            }) {
                return None;
            }
            Some((
                index,
                template.clone(),
                PrimerPair {
                    forward: OrderedPrimer::from_primer(forward).ok()?,
                    reverse: OrderedPrimer::from_primer(reverse).ok()?,
                },
            ))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{
        chemistry::Strand,
        cloning::overlap::profiles::OverlapMethod,
        planning::workflow::{BuilderMethod, overlap, preparation::ComponentPreparation},
        sequence::analysis::Primer,
    };
    use collagene_model::{Molecule, Topology};

    fn default_gibson_pair() -> Workflow {
        let source = Molecule::dna(
            "Insert",
            "ACGACCCGGGATCGATCCGTAGATGCTACGA",
            Topology::Linear,
        )
        .unwrap();
        let mut workflow = Workflow::new("Gibson".into());
        workflow
            .capture(&source, "source".into(), "original".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
            overlap::Settings::new(OverlapMethod::Gibson, 20),
        ));
        workflow.plan.steps.push(Operation::Pcr {
            binding: Some(collagene_core::planning::plan::PcrBinding {
                component: Some("component-1".into()),
                start: 0,
                end: source.sequence.len(),
            }),
            template: Source::Input("component-1".into()),
            forward: Primer::new("Insert_fwd", "ACGACCCGGGAT", "GGAA").unwrap(),
            reverse: Primer::new("Insert_rev", "TCGTAGCATCTA", "CCGG").unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        });
        workflow
    }

    #[test]
    fn default_gibson_primers_are_editable_without_explicit_preparation_entries() {
        let workflow = default_gibson_pair();
        let editable = pairs(&workflow);
        assert_eq!(editable.len(), 1);
        assert_eq!(editable[0].0, "component-1");
        assert_eq!(editable[0].1.forward.name, "Insert_fwd");
        assert_eq!(editable[0].1.forward.sequence.as_str(), "GGAAACGACCCGGGAT");
        assert!(generated_pairs(&workflow).is_empty());
    }

    #[test]
    fn edited_names_and_full_oligos_remain_visible_while_native_workflow_updates() {
        let mut workflow = default_gibson_pair();
        let mut pair = pairs(&workflow).remove(0).1;
        pair.forward = OrderedPrimer::new("Custom name", "TTACGACCCGGGAT").unwrap();
        workflow
            .builder
            .as_mut()
            .unwrap()
            .method
            .as_mut()
            .unwrap()
            .preparations_mut()
            .unwrap()
            .push(ComponentPreparation {
                component: "component-1".into(),
                preparation: Preparation::Pcr {
                    tail: None,
                    phosphorylate: false,
                    primers: Some(pair),
                },
            });
        workflow.plan.steps.clear();
        let editable = pairs(&workflow);
        assert_eq!(editable.len(), 1);
        assert_eq!(editable[0].1.forward.name, "Custom name");
        assert_eq!(editable[0].1.forward.sequence.as_str(), "TTACGACCCGGGAT");
    }

    #[test]
    fn bottom_strand_operations_keep_the_reference_primer_identity_in_the_editor() {
        let mut workflow = default_gibson_pair();
        let Operation::Pcr {
            forward,
            reverse,
            template_strand,
            ..
        } = &mut workflow.plan.steps[0]
        else {
            panic!("PCR fixture")
        };
        std::mem::swap(forward, reverse);
        *template_strand = Strand::Bottom;
        let editable = pairs(&workflow);
        assert_eq!(editable[0].1.forward.name, "Insert_fwd");
        assert_eq!(editable[0].1.reverse.name, "Insert_rev");
        assert_eq!(editable[0].1.forward.sequence.as_str(), "GGAAACGACCCGGGAT");
    }
}

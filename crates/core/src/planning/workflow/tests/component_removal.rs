use super::*;
use crate::planning::workflow::preparation::{
    Acquisition, ComponentPreparation, OrderedPrimer, Preparation, PrimerPair,
};

fn recipes(id: &str) -> Vec<Preparation> {
    vec![
        Preparation::Pcr {
            tail: None,
            phosphorylate: true,
            primers: Some(PrimerPair {
                forward: OrderedPrimer::new("Old forward", "ACGTACGT").unwrap(),
                reverse: OrderedPrimer::new("Old reverse", "TGCATGCA").unwrap(),
            }),
        },
        Preparation::Digest {
            generation: None,
            enzymes: vec!["EcoRI".into()],
            fragment_index: 2,
            conditions: None,
            pcr: None,
            product_flanks: None,
            repair: None,
            tail: None,
            end_treatment: None,
        },
        Preparation::Supplied {
            input: id.into(),
            generation: None,
            acquisition: Acquisition::Supplied,
            left: crate::chemistry::Terminus::UNKNOWN,
            right: crate::chemistry::Terminus::UNKNOWN,
        },
    ]
}

#[test]
fn replacing_overlap_and_golden_gate_components_never_inherits_a_preparation() {
    for golden_gate in [false, true] {
        for recipe in recipes("component-1") {
            let mut workflow = design(true, false);
            let id = workflow.components[0].id.clone();
            let mut method = if golden_gate {
                BuilderMethod::GoldenGate(Default::default())
            } else {
                let mut settings = overlap::Settings::new(OverlapMethod::Gibson, 20);
                settings.backbone = Some(id.clone());
                BuilderMethod::Overlap(settings)
            };
            method
                .preparations_mut()
                .unwrap()
                .push(ComponentPreparation {
                    component: id.clone(),
                    preparation: recipe,
                });
            workflow.builder.as_mut().unwrap().method = Some(method);
            workflow.remove_component(&id).unwrap();
            let method = workflow.builder.as_ref().unwrap().method.as_ref().unwrap();
            assert!(method.preparations().unwrap().is_empty());
            if let BuilderMethod::Overlap(settings) = method {
                assert!(settings.backbone.is_none());
            }
            workflow
                .capture(
                    &source(882),
                    "replacement".into(),
                    "new-event".into(),
                    None,
                    false,
                )
                .unwrap();
            assert_eq!(workflow.components.last().unwrap().id, id);
            workflow.place_component(&id).unwrap();
            let method = workflow.builder.as_ref().unwrap().method.as_ref().unwrap();
            let replacement = method
                .preparations()
                .unwrap()
                .iter()
                .find(|entry| entry.component == id)
                .unwrap();
            assert!(matches!(
                replacement.preparation,
                Preparation::Pcr {
                    tail: None,
                    phosphorylate: false,
                    primers: None
                }
            ));
        }
    }
}

#[test]
fn removed_supporting_sources_withdraw_dependent_preparation_and_native_choice() {
    let mut method = BuilderMethod::Overlap(overlap::Settings::new(OverlapMethod::Gibson, 20));
    method
        .preparations_mut()
        .unwrap()
        .push(ComponentPreparation {
            component: "retained".into(),
            preparation: Preparation::Anneal {
                bottom: "removed".into(),
                candidate_index: Some(0),
                options: Default::default(),
                phosphorylate: false,
            },
        });
    method.remove_component("removed");
    assert!(method.preparations().unwrap().is_empty());
    let mut method = BuilderMethod::Recombination(recombination::Settings {
        sources: ["retained".into(), "removed".into()],
        candidate_id: Some(0),
        component_id: Some(1),
        ..Default::default()
    });
    method.remove_component("removed");
    let BuilderMethod::Recombination(settings) = method else {
        unreachable!()
    };
    assert_eq!(settings.sources, ["retained", ""]);
    assert!(settings.candidate_id.is_none());
    assert!(settings.component_id.is_none());
}

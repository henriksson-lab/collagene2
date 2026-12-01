use super::model::*;
use collagene_core::{
    planning::plan::{Operation, Source},
    verification::engine::verify,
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
fn design(circular: bool, reverse: bool) -> Workflow {
    let mut w = Workflow::new("Reporter".into());
    for (index, seed) in [731, 879].into_iter().enumerate() {
        w.capture(
            &source(seed),
            format!("doc{index}"),
            "event1".into(),
            Some((25, 135)),
            false,
        )
        .unwrap();
    }
    w.builder = Some(Builder {
        enabled: true,
        method: Some(BuilderMethod::PcrHifi),
        arrangement: w
            .components
            .iter()
            .enumerate()
            .map(|(i, c)| Placement::Component {
                component: c.id.clone(),
                reverse: reverse && i == 1,
            })
            .collect(),
        circular,
    });
    w
}
fn calculate(w: &Workflow) -> Assessment {
    let (plan, target) = w.request().unwrap();
    let report = verify(&plan, &target);
    report.validate_for_plan(&plan).unwrap();
    let assessment = w.assess(&plan, &target, &report);
    if assessment.label == "Cannot yet check" {
        panic!("{}: {:?}", assessment.detail, report.findings);
    }
    assessment
}
#[test]
fn captured_sources_are_frozen_and_binary_roundtrip_keeps_partial_builder() {
    let mut parent = source(731);
    let original = parent.sequence.clone();
    let mut w = Workflow::new("Components only".into());
    w.capture(
        &parent,
        "document".into(),
        "event1".into(),
        Some((25, 135)),
        true,
    )
    .unwrap();
    parent.sequence = collagene_model::Sequence::dna("AAAA").unwrap();
    assert_eq!(w.plan.inputs[0].molecule.sequence, original);
    assert_eq!(
        w.piece(&w.components[0].id, true).unwrap(),
        reverse_complement(&original.as_str()[25..135]).unwrap()
    );
    let bytes = w.encode().unwrap();
    let decoded = Workflow::decode(&bytes).unwrap();
    assert!(decoded.builder.as_ref().unwrap().arrangement.is_empty());
    assert!(decoded.plan.steps.is_empty());
    assert_eq!(decoded.encode().unwrap(), bytes);
    let mut bad = bytes.clone();
    bad[11] = 1;
    assert!(Workflow::decode(&bad).is_err());
    let mut unsupported = bytes.clone();
    unsupported[11] = 2;
    assert!(Workflow::decode(&unsupported).is_err());
    let mut trailing = bytes;
    trailing.push(0);
    assert!(Workflow::decode(&trailing).is_err());
}
#[test]
fn generated_pcr_overlap_reconstructs_both_topologies_and_reversed_components() {
    for circular in [false, true] {
        for orientation_mask in 0..4 {
            let mut w = design(circular, orientation_mask & 1 != 0);
            if let Placement::Component { reverse, .. } =
                &mut w.builder.as_mut().unwrap().arrangement[0]
            {
                *reverse = orientation_mask & 2 != 0;
            }
            w.plan.steps = w.generate().unwrap();
            assert_eq!(calculate(&w).label, "Matches builder");
            if circular {
                let (plan, target) = w.request().unwrap();
                let report = verify(&plan, &target);
                let mut rotated = target.clone();
                let s = target.sequence.as_str();
                rotated.sequence =
                    collagene_model::Sequence::dna(&format!("{}{}", &s[17..], &s[..17])).unwrap();
                assert!(collagene_core::verification::engine::plan_target_matches(
                    &plan,
                    report.final_product().unwrap(),
                    &rotated
                ));
            }
        }
    }
}
#[test]
fn changed_builder_rejects_stale_steps_and_refreshes_the_workflow() {
    let mut w = design(false, false);
    w.plan.steps = w.generate().unwrap();
    let steps = serde_json::to_string(&w.plan.steps).unwrap();
    assert_eq!(calculate(&w).label, "Matches builder");
    w.builder.as_mut().unwrap().arrangement.swap(0, 1);
    assert_eq!(serde_json::to_string(&w.plan.steps).unwrap(), steps);
    assert!(w.validate().is_err());
    w.refresh_builder().unwrap();
    assert_eq!(calculate(&w).label, "Matches builder");
}
#[test]
fn removing_builder_preserves_steps_and_workflow_only_can_be_authored_directly() {
    let mut w = design(true, true);
    w.plan.steps = w.generate().unwrap();
    let steps = serde_json::to_string(&w.plan.steps).unwrap();
    w.builder = None;
    let loaded = Workflow::decode(&w.encode().unwrap()).unwrap();
    assert_eq!(serde_json::to_string(&loaded.plan.steps).unwrap(), steps);
    let calculated = calculate(&loaded);
    assert_eq!(calculated.label, "Product calculated");
    assert_eq!(calculated.product.unwrap().topology, Topology::Circular);
    let mut manual = Workflow::new("Manual PCR".into());
    manual.builder = None;
    manual
        .capture(
            &source(731),
            "doc".into(),
            "event".into(),
            Some((25, 135)),
            false,
        )
        .unwrap();
    manual.plan.steps.push(
        manual
            .default_pcr(&manual.components[0].id, false, "", "")
            .unwrap(),
    );
    let product = calculate(&manual).product.unwrap();
    assert_eq!(
        product.sequence.as_str(),
        &source(731).sequence.as_str()[25..135]
    );
}
#[test]
fn invalid_inputs_and_unsupported_steps_cannot_be_loaded_or_checked() {
    let mut w = design(false, false);
    w.plan.steps = w.generate().unwrap();
    if let Operation::Pcr { template, .. } = &mut w.plan.steps[0] {
        *template = Source::Step(0);
    }
    assert!(w.request().is_err());
    assert!(w.encode().is_err());
    w.plan.steps = vec![Operation::Digest {
        template: Source::Input(w.components[0].id.clone()),
        enzymes: vec!["EcoRI".into()],
        fragment_index: 0,
    }];
    assert!(w.encode().is_err());
}

#[test]
fn spacers_are_added_by_native_pcr_tails_and_components_move_between_lists() {
    for circular in [false, true] {
        for mask in 0..4 {
            let mut w = design(circular, mask & 1 != 0);
            if let Placement::Component { reverse, .. } =
                &mut w.builder.as_mut().unwrap().arrangement[0]
            {
                *reverse = mask & 2 != 0;
            }
            let a = w.builder.as_ref().unwrap().arrangement[0].clone();
            let b = w.builder.as_ref().unwrap().arrangement[1].clone();
            w.builder.as_mut().unwrap().arrangement = vec![
                Placement::Spacer {
                    bases: "GAC".into(),
                },
                a,
                Placement::Spacer {
                    bases: "TATGGA".into(),
                },
                b,
                Placement::Spacer {
                    bases: "CCAT".into(),
                },
            ];
            let target = w.target().unwrap();
            assert!(target.sequence.as_str().starts_with("GAC"));
            assert!(target.sequence.as_str().ends_with("CCAT"));
            assert!(w.available_components().is_empty());
            w.plan.steps = w.generate().unwrap();
            assert_eq!(calculate(&w).label, "Matches builder");
            let loaded = Workflow::decode(&w.encode().unwrap()).unwrap();
            assert_eq!(loaded.target().unwrap().sequence, target.sequence);
            let id = w.components[0].id.clone();
            w.builder
                .as_mut()
                .unwrap()
                .arrangement
                .retain(|p| !matches!(p,Placement::Component {component,..} if component==&id));
            assert_eq!(w.available_components().len(), 1);
            w.place_component(&id).unwrap();
            assert!(w.available_components().is_empty());
        }
    }
}

#[test]
fn manual_edit_detaches_builder_and_failed_edits_preserve_it() {
    let mut w = design(false, false);
    w.refresh_builder().unwrap();
    let before = w.encode().unwrap();
    assert!(w.edit_steps(|_| Err("cancelled".into())).is_err());
    assert_eq!(w.encode().unwrap(), before);
    w.edit_steps(|w| {
        w.plan.steps.pop();
        Ok(())
    })
    .unwrap();
    assert!(!w.builder_enabled());
    assert_eq!(w.builder.as_ref().unwrap().arrangement.len(), 2);
    let decoded = Workflow::decode(&w.encode().unwrap()).unwrap();
    assert!(!decoded.builder_enabled());
    assert_eq!(decoded.builder.as_ref().unwrap().arrangement.len(), 2);
    assert_eq!(calculate(&w).label, "Product calculated");
}
#[test]
fn incomplete_builder_clears_steps_and_recovers_after_new_components() {
    let mut w = design(false, false);
    w.refresh_builder().unwrap();
    let placements = std::mem::take(&mut w.builder.as_mut().unwrap().arrangement);
    assert!(w.refresh_builder().is_err());
    assert!(w.plan.steps.is_empty());
    w.validate().unwrap();
    w.builder.as_mut().unwrap().arrangement = placements;
    w.refresh_builder().unwrap();
    assert_eq!(calculate(&w).label, "Matches builder");
}

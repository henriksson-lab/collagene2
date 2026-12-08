use super::*;
use crate::cloning::overlap::profiles::OverlapMethod;
use crate::{
    planning::plan::{Operation, Source},
    verification::engine::verify,
};
use collagene_model::{Molecule, Topology};
mod capture_admission;
mod component_removal;
mod reconstruction;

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
#[test]
fn generated_primer_labels_use_source_names_and_disambiguate_repeated_captures() {
    let source = Molecule::dna("pCG_demo", &"ACGT".repeat(100), Topology::Circular).unwrap();
    let mut workflow = Workflow::new("Construct".into());
    for event in ["first", "second"] {
        workflow
            .capture(
                &source,
                "source".into(),
                event.into(),
                Some((12, 255)),
                false,
            )
            .unwrap();
    }
    workflow.components[0].label = "Decorative source label that is not the plasmid name".into();
    let Operation::Pcr {
        forward, reverse, ..
    } = workflow.default_pcr("component-1", false, "", "").unwrap()
    else {
        panic!("PCR");
    };
    assert_eq!(forward.name, "pCG_demo_13–255f");
    assert_eq!(reverse.name, "pCG_demo_13–255r");
    let repeated = workflow.generated_primer_names("component-2").unwrap();
    assert_ne!(repeated[0], forward.name);
    assert!(repeated.iter().all(|name| name.chars().count() <= 25));
    workflow
        .capture(
            &source,
            "source".into(),
            "wrap".into(),
            Some((380, 420)),
            false,
        )
        .unwrap();
    assert_eq!(
        workflow.generated_primer_names("component-3").unwrap()[0],
        "pCG_demo_381–20f"
    );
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
        method: Some(BuilderMethod::Overlap(overlap::Settings::new(
            OverlapMethod::HiFi,
            20,
        ))),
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
    let report = match target.as_ref() {
        Some(target) => verify(&plan, target),
        None => crate::verification::engine::reconstruct(&plan),
    };
    report.validate_for_plan(&plan).unwrap();
    let assessment = w.assess(&plan, target.as_ref(), &report);
    if assessment.status == crate::planning::workflow::AssessmentStatus::CannotCheck {
        panic!("{}: {:?}", assessment.detail, report.findings);
    }
    assessment
}

/// A real saved PCR source consumed by both compilation and digest previews.
fn saved_pcr_digest() -> Workflow {
    use crate::{
        chemistry::Strand,
        documents::workspace::Workspace,
        material::{
            capsule,
            lineage::{EventBinding, InputEventBinding},
            outputs,
            run::{MaterialOrigin, Selection},
        },
    };
    let random = source(731);
    let bases = random.sequence.as_str();
    let original = Molecule::dna(
        "Original PCR template",
        &format!(
            "{}CCCGGG{}CCCGGG{}",
            &bases[..20],
            &bases[26..140],
            &bases[146..]
        ),
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna(
        "Independent PCR target",
        original.sequence.as_str(),
        Topology::Linear,
    )
    .unwrap();
    let plan = DesignPlan {
        name: "Retained PCR source".into(),
        standard: None,
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "template".into(),
            revision: original.revision(),
            molecule: original.clone(),
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("template".into()),
            forward: Primer::new("F", &original.sequence.as_str()[..20], "").unwrap(),
            reverse: Primer::new(
                "R",
                &reverse_complement(&original.sequence.as_str()[160..]).unwrap(),
                "",
            )
            .unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        }],
    };
    let workspace = Workspace::from_documents("Saved stock", vec![original, target], 0).unwrap();
    let binding = |index: usize| {
        let document = &workspace.documents[index];
        EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event.clone().unwrap(),
            revision: document.head.clone(),
        }
    };
    let committed = outputs::finalize(
        &workspace,
        &plan,
        binding(1),
        vec![InputEventBinding {
            input_id: "template".into(),
            event: binding(0),
        }],
        &outputs::Options {
            name: "Saved PCR stock".into(),
            save_primers: false,
            show_prepared: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let event = committed.receipt.construct.clone();
    let origin = capsule::capsule(
        &committed.workspace,
        &Selection {
            run_id: committed.receipt.run.run_id,
            step_index: 0,
            event: event.clone(),
        },
    )
    .unwrap();
    let saved = committed.workspace.revisions[&event.revision].clone();
    let mut workflow = Workflow::new("Digest retained PCR source".into());
    workflow
        .capture(
            &saved,
            event.document_id,
            event.event_id,
            Some((23, 143)),
            false,
        )
        .unwrap();
    workflow.components[0].material_origin = Some(MaterialOrigin::Run(origin));
    workflow.builder = Some(Builder {
        enabled: true,
        circular: false,
        arrangement: vec![Placement::Component {
            component: "component-1".into(),
            reverse: false,
        }],
        method: Some(BuilderMethod::RestrictionLigation(ligation::Settings {
            preparations: vec![preparation::ComponentPreparation {
                component: "component-1".into(),
                preparation: preparation::Preparation::Digest {
                    generation: None,
                    enzymes: vec!["smai".into()],
                    fragment_index: 1,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                },
            }],
            ..Default::default()
        })),
    });
    workflow
}

#[test]
fn resolution_shares_retained_source_replay_between_compilation_and_choices() {
    let workflow = saved_pcr_digest();
    let mut separate = workflow.clone();
    native_sources::take_replay_count();
    separate.refresh_builder().unwrap();
    let expected_choices = BuilderChoices::calculate_with_sources(
        &separate,
        &native_sources::NativeSources::frozen(&separate),
    );
    assert_eq!(
        native_sources::take_replay_count(),
        2,
        "Separate immutable phases each replay the saved source"
    );
    let expected_steps = postcard::to_allocvec(&separate.plan.steps).unwrap();
    let expected_choices = serde_json::to_value(expected_choices).unwrap();

    for _ in 0..2 {
        let resolved = resolve(workflow.clone()).unwrap();
        assert_eq!(
            native_sources::take_replay_count(),
            1,
            "One fresh source replay serves this resolution; no cache survives into the next call"
        );
        assert_eq!(
            postcard::to_allocvec(&resolved.workflow.plan.steps).unwrap(),
            expected_steps
        );
        assert_eq!(
            serde_json::to_value(&resolved.choices).unwrap(),
            expected_choices
        );
        assert!(
            resolved.assessment.ready(true),
            "{}",
            resolved.assessment.detail
        );
        assert_eq!(
            resolved.assessment.product.as_ref().unwrap().sequence.len(),
            120
        );
        resolved.validate_receipt().unwrap();
    }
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
    unsupported[11] = 3;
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
            assert_eq!(calculate(&w).label(), "Matches builder");
            if circular {
                let (plan, target) = w.request().unwrap();
                let target = target.unwrap();
                let report = verify(&plan, &target);
                let mut rotated = target.clone();
                let s = target.sequence.as_str();
                rotated.sequence =
                    collagene_model::Sequence::dna(&format!("{}{}", &s[17..], &s[..17])).unwrap();
                assert!(crate::verification::engine::plan_target_matches(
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
    assert_eq!(calculate(&w).label(), "Matches builder");
    w.builder.as_mut().unwrap().arrangement.swap(0, 1);
    assert_eq!(serde_json::to_string(&w.plan.steps).unwrap(), steps);
    assert!(w.validate().is_err());
    w.refresh_builder().unwrap();
    assert_eq!(calculate(&w).label(), "Matches builder");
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
    assert_eq!(calculated.label(), "Product calculated");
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
            assert_eq!(calculate(&w).label(), "Matches builder");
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
    assert_eq!(calculate(&w).label(), "Product calculated");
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
    assert_eq!(calculate(&w).label(), "Matches builder");
}

#[test]
fn overlap_profiles_use_native_preparations_and_preserve_explicit_intent() {
    for method in [
        OverlapMethod::HiFi,
        OverlapMethod::Gibson,
        OverlapMethod::InFusion,
    ] {
        let mut workflow = design(true, true);
        workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::Overlap(overlap::Settings::new(method, 18)));
        let result = resolve(workflow.clone()).unwrap();
        result.validate_for(&workflow).unwrap();
        let expected = workflow.target().unwrap();
        let product = result.assessment.product.as_ref().unwrap();
        assert!(crate::verification::engine::plan_target_matches(
            &result.workflow.plan,
            product,
            &expected
        ));
        assert_eq!(
            result
                .assessment
                .protocol_target
                .as_ref()
                .unwrap()
                .revision(),
            expected.revision()
        );
        if method == OverlapMethod::InFusion {
            assert_eq!(
                result.assessment.status,
                crate::planning::workflow::AssessmentStatus::SequenceMatches
            );
            assert!(matches!(
                result.workflow.plan.steps.last(),
                Some(Operation::HomologyAnnealing { .. })
            ));
        } else {
            assert_eq!(
                result.assessment.status,
                crate::planning::workflow::AssessmentStatus::MatchesBuilder
            );
            assert!(matches!(
                result.workflow.plan.steps.last(),
                Some(Operation::HomologyAssembly { .. })
            ));
        }
        let html =
            crate::verification::output::export_protocol_html(&result.workflow.plan, &expected);
        assert!(html.contains("Cloning steps"));
        let mut forged = result.clone();
        forged.assessment.protocol_target = Some(source(142));
        assert!(forged.validate_native().is_err());
    }
}

#[test]
fn wrapped_circular_component_retains_declared_source_coordinates() {
    let mut template = source(731);
    template.topology = Topology::Circular;
    let mut workflow = Workflow::new("Across origin".into());
    workflow
        .capture(
            &template,
            "doc".into(),
            "event".into(),
            Some((150, 210)),
            false,
        )
        .unwrap();
    let id = workflow.components[0].id.clone();
    let expected = format!(
        "{}{}",
        &template.sequence.as_str()[150..],
        &template.sequence.as_str()[..30]
    );
    assert_eq!(workflow.piece(&id, false).unwrap(), expected);
    assert_eq!(
        workflow.piece(&id, true).unwrap(),
        reverse_complement(&expected).unwrap()
    );
    workflow.place_component(&id).unwrap();
    workflow.builder.as_mut().unwrap().circular = false;
    workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
        overlap::Settings::new(OverlapMethod::HiFi, 20),
    ));
    workflow.refresh_builder().unwrap();
    assert_eq!(calculate(&workflow).label(), "Matches builder");
    let mut linear = template;
    linear.topology = Topology::Linear;
    assert!(
        Workflow::new("Invalid".into())
            .capture(
                &linear,
                "doc".into(),
                "event".into(),
                Some((150, 210)),
                false
            )
            .is_err()
    );
}

#[test]
fn one_reversed_linear_fragment_is_an_actual_bottom_frame_pcr() {
    let mut workflow = Workflow::new("Reverse amplicon".into());
    workflow
        .capture(
            &source(731),
            "doc".into(),
            "event".into(),
            Some((25, 135)),
            false,
        )
        .unwrap();
    workflow.builder.as_mut().unwrap().circular = false;
    workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
        overlap::Settings::new(OverlapMethod::HiFi, 20),
    ));
    workflow.builder.as_mut().unwrap().arrangement = vec![
        Placement::Spacer {
            bases: "GAC".into(),
        },
        Placement::Component {
            component: "component-1".into(),
            reverse: true,
        },
        Placement::Spacer {
            bases: "CCAT".into(),
        },
    ];
    workflow.refresh_builder().unwrap();
    assert!(matches!(
        workflow.plan.steps.as_slice(),
        [
            Operation::DeclareSourceModifications { .. },
            Operation::Pcr {
                template_strand: Strand::Bottom,
                template: Source::Step(0),
                ..
            }
        ]
    ));
    assert_eq!(calculate(&workflow).label(), "Matches builder");
}

#[test]
fn blunt_and_ta_presets_compile_declared_end_treatments_with_alternatives() {
    for reverse in [false, true] {
        for ta in [false, true] {
            let mut workflow = design(true, reverse);
            let ids = workflow
                .builder
                .as_ref()
                .unwrap()
                .arrangement
                .iter()
                .filter_map(|placement| match placement {
                    Placement::Component { component, .. } => Some(component.clone()),
                    _ => None,
                })
                .collect::<Vec<_>>();
            let mut method = if ta {
                BuilderMethod::TaCloning(Default::default())
            } else {
                BuilderMethod::BluntLigation(Default::default())
            };
            method.prepare_components(&ids);
            workflow.builder.as_mut().unwrap().method = Some(method);
            let result = resolve(workflow.clone()).unwrap();
            result.validate_for(&workflow).unwrap();
            assert_eq!(
                result.assessment.status,
                crate::planning::workflow::AssessmentStatus::MatchesBuilder,
                "{}",
                result.assessment.detail
            );
            let expected = workflow.target().unwrap();
            assert_eq!(expected.sequence.len(), 220 + usize::from(ta) * 2);
            let (plan, target) = result.workflow.request().unwrap();
            let target = target.unwrap();
            let report = verify(&plan, &target);
            report.validate_for_plan(&plan).unwrap();
            let alternatives = report
                .physical_processing_reports
                .iter()
                .find_map(|step| match &step.evidence {
                    crate::verification::evidence::PhysicalProcessingEvidence::LigationOutcomes(
                        evidence,
                    ) => Some(&evidence.report.alternatives),
                    _ => None,
                })
                .expect("native alternatives retained");
            assert!(!alternatives.is_empty());
            let protocol = crate::output::workflow_protocol::export(
                &result.workflow,
                crate::output::workflow_protocol::Format::Html,
                &result.workflow.fingerprint().unwrap(),
            )
            .unwrap();
            let text = String::from_utf8(protocol.bytes).unwrap();
            assert!(text.contains(": Intended</td>"));
            assert!(text.contains(": Alternative 1</td>"));
            let html = crate::verification::output::export_protocol_html(&plan, &target);
            assert!(html.contains("Cloning steps"));
            assert!(matches!(
                result.choices,
                Some(BuilderChoices::Preparations(_))
            ));
            let mut invalid = result.clone();
            invalid.choices = None;
            assert!(invalid.validate_receipt().is_err());
            let used = workflow.components[0].id.clone();
            let mut edited = result.workflow;
            edited.remove_component(&used).unwrap();
            assert!(edited.plan.steps.is_empty());
            assert!(
                edited
                    .builder
                    .as_ref()
                    .unwrap()
                    .method
                    .as_ref()
                    .unwrap()
                    .ligation_settings()
                    .unwrap()
                    .preparations
                    .iter()
                    .all(|entry| entry.component != used)
            );
        }
    }
}

#[test]
fn overlap_preparation_accepts_short_linear_amplicons_and_long_valid_homology() {
    for (length, overlap, circular) in [(24, 20, false), (33, 20, true), (100, 80, true)] {
        let mut workflow = design(circular, false);
        if !circular {
            workflow.builder.as_mut().unwrap().arrangement.truncate(1);
        }
        for component in &mut workflow.components {
            component.end = component.start + length;
        }
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
            overlap::Settings::new(OverlapMethod::HiFi, overlap),
        ));
        workflow.refresh_builder().unwrap();
        assert_eq!(calculate(&workflow).label(), "Matches builder");
    }
}

#[test]
fn digest_capture_seeds_preparation_after_placement_without_changing_source_geometry() {
    use crate::{
        cloning::restriction::{
            catalog,
            inspection::InspectionOptions,
            setups::{CleavageMode, Recipe},
        },
        material::{derivation::SourceOrigin, lineage::EventBinding},
        planning::workflow::{enzyme_selection::DigestCapture, preparation::Preparation},
    };
    let source = Molecule::dna(
        "Digest source",
        "AAAAAAGAATTCACGTCGATCGTAGCTAGCTACGATCGTACGATGAATTCTTTTTT",
        Topology::Linear,
    )
    .unwrap();
    let recipe = Recipe {
        source: EventBinding {
            document_id: "document-digest".into(),
            event_id: format!("event-{}", "1".repeat(64)),
            revision: source.revision(),
        },
        origin: SourceOrigin::OriginalReference,
        selection: catalog::select(&catalog::builtin_catalog().unwrap(), &["ecori".into()])
            .unwrap(),
        options: InspectionOptions::default(),
        cleavage_mode: CleavageMode::AssumedCompleteMethylationUnassessed,
        conditions: None,
    };
    let preview = recipe.inspect(&source).unwrap();
    let fragment = &preview.inspection.fragments[1];
    let (start, end) = (
        fragment.top_start,
        fragment.top_start + fragment.duplex.top_length,
    );
    let capture = DigestCapture {
        recipe,
        context_revision: preview.context_revision.clone(),
        fragment_index: fragment.index,
        top_start: fragment.top_start,
        top_length: fragment.duplex.top_length,
        bottom_start: fragment.bottom_start,
        bottom_length: fragment.duplex.bottom_length,
    };
    let mut workflow = Workflow::new("Digest capture clone".into());
    workflow
        .capture(
            &source,
            "document-digest".into(),
            format!("event-{}", "1".repeat(64)),
            Some((start, end)),
            false,
        )
        .unwrap();
    workflow.components[0].digest_capture = Some(capture);
    let id = workflow.components[0].id.clone();
    workflow.place_component(&id).unwrap();
    assert!(workflow.builder.as_ref().unwrap().method.is_none());
    workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
        overlap::Settings::new(OverlapMethod::HiFi, 20),
    ));
    workflow.ensure_preparations();
    let recipes = workflow
        .builder
        .as_ref()
        .unwrap()
        .method
        .as_ref()
        .unwrap()
        .preparations()
        .unwrap();
    assert!(
        matches!(&recipes[0].preparation,Preparation::Digest{enzymes,fragment_index,pcr:None,conditions:None,..}if enzymes==&["ecori".to_string()]&&*fragment_index==fragment.index)
    );
    assert_eq!(
        (workflow.components[0].start, workflow.components[0].end),
        (start, end)
    );
    assert_eq!(workflow.plan.inputs[0].molecule.sequence, source.sequence);
    let recipes = workflow
        .builder
        .as_mut()
        .unwrap()
        .method
        .as_mut()
        .unwrap()
        .preparations_mut()
        .unwrap();
    recipes[0].preparation = Preparation::Pcr {
        tail: None,
        phosphorylate: false,
        primers: None,
    };
    workflow.ensure_preparations();
    assert!(matches!(
        &workflow
            .builder
            .as_ref()
            .unwrap()
            .method
            .as_ref()
            .unwrap()
            .preparations()
            .unwrap()[0]
            .preparation,
        Preparation::Pcr { .. }
    ));
}

#[test]
fn failed_native_pcr_explains_the_actual_binding_failure() {
    let source = source(731);
    let binding = crate::documents::history::DocumentHistory::new("template", source.clone())
        .unwrap()
        .binding();
    let mut workflow = Workflow::new("Nonbinding PCR".into());
    workflow
        .capture(&source, binding.document_id, binding.event_id, None, false)
        .unwrap();
    workflow.builder = None;
    workflow.plan.steps.push(Operation::Pcr {
        binding: None,
        template: Source::Input(workflow.components[0].id.clone()),
        forward: crate::sequence::analysis::Primer::new("Forward", &"A".repeat(20), "").unwrap(),
        reverse: crate::sequence::analysis::Primer::new("Reverse", &"T".repeat(20), "").unwrap(),
        template_strand: crate::chemistry::Strand::Top,
        parental_template_treatment: None,
    });
    let (plan, target) = workflow.request().unwrap();
    assert!(target.is_none());
    let report = crate::verification::engine::reconstruct(&plan);
    let assessment = workflow.assess(&plan, None, &report);
    assert_eq!(
        assessment.status,
        crate::planning::workflow::AssessmentStatus::CannotCheck
    );
    assert!(
        assessment.detail.contains("no PCR product"),
        "{}",
        assessment.detail
    );
    assert!(
        report
            .findings
            .iter()
            .any(|finding| finding.message == assessment.detail)
    );
}

#[test]
fn generated_pcr_cleanup_attaches_treatment_without_changing_product() {
    use lab_settings::PcrCleanup;
    let mut workflow = design(true, false);
    let target = workflow.target().unwrap().sequence;
    workflow.lab_settings.pcr_cleanup = PcrCleanup::DpnI;
    let steps = workflow.generate().unwrap();
    let treatments = steps
        .iter()
        .filter_map(|operation| match operation {
            Operation::Pcr {
                parental_template_treatment,
                ..
            } => Some(parental_template_treatment),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(treatments.len(), 2);
    assert!(treatments.iter().all(|treatment| treatment.is_some()));
    assert_eq!(workflow.target().unwrap().sequence, target);
    workflow.lab_settings.pcr_cleanup = PcrCleanup::GelExtraction;
    assert!(workflow.apply_pcr_cleanup(&mut steps.clone()).is_err());
}

#[test]
fn appended_assemblies_keep_distinct_operand_backbones_across_local_namespaces() {
    use super::method_stage::{Outcome, Request, Task};
    let mut parent = design(true, false);
    if let Some(BuilderMethod::Overlap(settings)) = parent
        .builder
        .as_mut()
        .and_then(|builder| builder.method.as_mut())
    {
        settings.backbone = Some("component-1".into());
    }
    let parent = resolve(parent).unwrap().workflow;
    let first = parent.plan.steps.len() - 1;
    assert!(matches!(
        parent.plan.steps[first],
        Operation::HomologyAssembly {
            backbone_fragment: Some(0),
            ..
        }
    ));
    let prepared = Request {
        parent: parent.clone(),
        task: Task::Prepare {
            sources: vec![Source::Step(first), Source::Input("component-2".into())],
        },
    }
    .execute()
    .unwrap();
    let Outcome::Prepared(mut draft) = prepared.outcome else {
        panic!("stage draft")
    };
    // These local IDs are reused, but the second local operand is the new backbone.
    let mut settings = overlap::Settings::new(OverlapMethod::HiFi, 20);
    settings.backbone = Some("component-2".into());
    draft.workflow.builder = Some(Builder {
        enabled: true,
        method: Some(BuilderMethod::Overlap(settings)),
        arrangement: vec![
            Placement::Component {
                component: "component-1".into(),
                reverse: false,
            },
            Placement::Component {
                component: "component-2".into(),
                reverse: false,
            },
        ],
        circular: true,
    });
    let response = Request {
        parent: parent.clone(),
        task: Task::Append {
            draft,
            topo_projection: false,
        },
    }
    .execute()
    .unwrap();
    let Outcome::Appended { workflow, .. } = response.outcome else {
        panic!("appended stage")
    };
    assert!(!workflow.builder_enabled());
    assert_eq!(
        serde_json::to_value(&workflow.plan.steps[..=first]).unwrap(),
        serde_json::to_value(&parent.plan.steps).unwrap()
    );
    assert!(matches!(
        workflow.plan.steps.last(),
        Some(Operation::HomologyAssembly {
            backbone_fragment: Some(1),
            ..
        })
    ));
    let html = crate::output::workflow_protocol::export(
        &workflow,
        crate::output::workflow_protocol::Format::Html,
        &workflow.fingerprint().unwrap(),
    )
    .unwrap();
    let html = String::from_utf8(html.bytes).unwrap();
    assert_eq!(html.matches("Backbone:").count(), 2);
}

#[test]
fn invalid_backbone_operand_and_superseded_string_assessment_are_rejected() {
    let mut workflow = design(true, false);
    workflow.refresh_builder().unwrap();
    if let Some(Operation::HomologyAssembly {
        backbone_fragment, ..
    }) = workflow.plan.steps.last_mut()
    {
        *backbone_fragment = Some(2);
    }
    assert!(workflow.validate_structure().is_err());
    assert!(serde_json::from_value::<Assessment>(serde_json::json!({"label":"Matches builder","detail":"","product":null,"protocol_target":null})).is_err());
}

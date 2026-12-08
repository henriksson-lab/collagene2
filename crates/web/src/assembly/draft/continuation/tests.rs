use super::model::{Capture, Preparation, Settings};
use crate::{
    assembly::{
        draft::model::{self, Draft},
        library::assembly_saved_designs_model as designs,
    },
    cloning::preparation::cloning_methods_model::{Mode, OverlapPreparation},
    history::run_origin_model::PinnedOrigin,
};
use collagene_core::{
    documents::{
        history::DocumentHistory, reference_edit::Operation as ReferenceEdit, workspace::Workspace,
    },
    material::{
        lineage::{EventBinding, InputEventBinding},
        outputs, run,
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_model::{Molecule, Topology};
use std::sync::Arc;

fn fixture(circular: bool) -> (Workspace, EventBinding, PinnedOrigin, Draft) {
    // Independent target and exact primer sites; final output is renamed by the
    // existing native finalizer, so its presentation event is not guessed from
    // the public report product's original revision.
    let topology = if circular {
        Topology::Circular
    } else {
        Topology::Linear
    };
    let stock = Molecule::dna("Original template", "ACGACCCCGGGGTAAC", topology).unwrap();
    let target = Molecule::dna("Independent target", "ACGACCCCGGGGTAAC", topology).unwrap();
    let frame = Workspace::from_document_receipts(
        "Saved intermediate",
        vec![stock.clone(), target.clone()],
        0,
    )
    .unwrap();
    let event = |index: usize| {
        let document = &frame.documents[index];
        EventBinding {
            document_id: document.id.clone(),
            event_id: document.head_event.clone().unwrap(),
            revision: document.head.clone(),
        }
    };
    let plan = DesignPlan {
        standard: None,
        name: "Actual first PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "stock".into(),
            revision: stock.revision(),
            molecule: stock,
        }],
        steps: vec![if circular {
            Operation::DeclareSourceModifications {
                template: Source::Input("stock".into()),
                assumptions: collagene_core::chemistry::tracked_duplex::GenerationAssumptions {
                    host: None,
                    dam: collagene_core::chemistry::methylation::MethylationState::Unmodified,
                    dcm: collagene_core::chemistry::methylation::MethylationState::Unmodified,
                    cpg: collagene_core::chemistry::methylation::MethylationState::Unmodified,
                },
            }
        } else {
            Operation::Pcr {
                binding: None,
                template: Source::Input("stock".into()),
                template_strand: collagene_core::chemistry::Strand::Top,
                forward: Primer::new("Actual forward", "ACGACCCC", "").unwrap(),
                reverse: Primer::new("Actual reverse", "GTTACCCC", "").unwrap(),
                parental_template_treatment: None,
            }
        }],
    };
    let commit = outputs::finalize(
        &frame,
        &plan,
        event(1),
        vec![InputEventBinding {
            input_id: "stock".into(),
            event: event(0),
        }],
        &outputs::Options {
            name: "Renamed retained PCR".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let event = commit.receipt.construct;
    let selection = run::MaterialSelection::Run(run::Selection {
        run_id: commit.receipt.run.run_id,
        step_index: 0,
        event: event.clone(),
    });
    let inspected = run::inspect_material(&commit.workspace, &event, &Some(selection)).unwrap();
    let pin = PinnedOrigin::from_material(inspected.selected.unwrap()).unwrap();
    let mut old = Draft::default();
    old.name = "Unfinished raw design".into();
    old.methods.overlaps = "not a number yet".into();
    old.methods.rows[0].forward = "not a primer yet".into();
    old.methods.rows[1].fragment = "unfinished fragment".into();
    old.validate().unwrap();
    (commit.workspace, event, pin, old)
}
fn settings() -> Settings {
    Settings {
        recovery_name: "Exact unfinished design".into(),
        next_name: "Independent next reaction".into(),
        method: Some(Mode::Ligation),
        preparation: Some(Preparation::WholeSavedMaterial),
    }
}
fn active(frame: &Workspace) -> Draft {
    let records = frame
        .attachments
        .values()
        .filter(|value| value.kind == model::ATTACHMENT_KIND)
        .collect::<Vec<_>>();
    assert_eq!(records.len(), 1);
    model::decode(&records[0].bytes).unwrap()
}
#[test]
fn saved_product_handoff_preserves_arbitrary_raw_work_and_exact_native_origin_in_one_staged_frame()
{
    let (frame, event, pin, old) = fixture(false);
    let before = serde_json::to_value(&frame).unwrap();
    let raw = model::encode_raw(&old).unwrap();
    let capture = Arc::new(Capture::new(&frame, old.clone(), &event, 7).unwrap());
    assert_eq!(serde_json::to_value(&frame).unwrap(), before); // opening/cancelling does not save
    let handoff = capture.prepare(pin.clone(), settings()).unwrap();
    assert!(designs::list(&frame).unwrap().is_empty()); // private preparation still does not save
    let staged = handoff.stage(&frame, &old, 7).unwrap();
    let recovered = designs::load(&staged.workspace, &staged.recovery.id).unwrap();
    assert_eq!(model::encode_raw(&recovered).unwrap(), raw);
    let next = active(&staged.workspace);
    assert_eq!(next.name, "Independent next reaction");
    assert!(next.methods.mode == Mode::Ligation);
    assert_eq!(
        next.slots[0].captured.as_ref().unwrap().source.binding,
        event
    );
    assert!(next.slots[0].material_origin.as_ref() == Some(&pin));
    assert!(next.methods.rows[0].run_origin.as_ref() == Some(&pin));
    assert!(next.methods.rows[0].source_generation.is_none());
    assert!(next.methods.rows[0].preparation == OverlapPreparation::WholeLinear);
    assert!(next.slots[1].captured.is_none());
    assert!(next.edits.is_empty());
    assert!(next.junction_edits.is_empty());
    assert_eq!(
        serde_json::to_value(&staged.workspace.documents).unwrap(),
        serde_json::to_value(&frame.documents).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&staged.workspace.history).unwrap(),
        serde_json::to_value(&frame.history).unwrap()
    );
    assert_eq!(serde_json::to_value(&frame).unwrap(), before);
    let roundtrip = collagene_core::documents::workspace::load_workspace(
        &collagene_core::documents::workspace::save_workspace(&staged.workspace).unwrap(),
    )
    .unwrap();
    assert_eq!(
        model::encode_raw(&active(&roundtrip)).unwrap(),
        model::encode_raw(&next).unwrap()
    );
    assert_eq!(
        model::encode_raw(&designs::load(&roundtrip, &staged.recovery.id).unwrap()).unwrap(),
        raw
    );
}
#[test]
fn continuation_refuses_stale_source_raw_settings_epoch_and_named_save_collision_without_partial_install()
 {
    let (frame, event, pin, old) = fixture(false);
    let capture = Arc::new(Capture::new(&frame, old.clone(), &event, 3).unwrap());
    let handoff = capture.prepare(pin.clone(), settings()).unwrap();
    assert!(handoff.stage(&frame, &old, 4).is_err());
    let mut changed = old.clone();
    changed.methods.rows[0].forward_tail = "AAAA".into();
    assert!(handoff.stage(&frame, &changed, 3).is_err());
    let mut changed = frame.clone();
    changed.name = "Another workspace state".into();
    assert!(handoff.stage(&changed, &old, 3).is_err());
    let mut invalid = settings();
    invalid.method = None;
    assert!(capture.prepare(pin.clone(), invalid).is_err());
    let mut invalid = settings();
    invalid.preparation = None;
    assert!(capture.prepare(pin.clone(), invalid).is_err());
    let (with_name, _) = designs::save(&frame, &settings().recovery_name, &old).unwrap();
    let recaptured = Arc::new(Capture::new(&with_name, old.clone(), &event, 3).unwrap());
    let before = serde_json::to_value(&with_name).unwrap();
    assert!(
        recaptured
            .prepare(pin, settings())
            .unwrap()
            .stage(&with_name, &old, 3)
            .is_err()
    );
    assert_eq!(serde_json::to_value(&with_name).unwrap(), before);
}
#[test]
fn equal_dna_other_event_cannot_receive_the_saved_origin_and_old_exact_event_survives_head_movement()
 {
    let (frame, event, pin, old) = fixture(false);
    let stock = &frame.documents[0];
    let stock_event = EventBinding {
        document_id: stock.id.clone(),
        event_id: stock.head_event.clone().unwrap(),
        revision: stock.head.clone(),
    };
    assert_eq!(
        frame.revisions[&stock_event.revision].sequence,
        frame.revisions[&event.revision].sequence
    );
    let unrelated = Arc::new(Capture::new(&frame, old.clone(), &stock_event, 0).unwrap());
    assert!(unrelated.prepare(pin.clone(), settings()).is_err());
    let mut histories = DocumentHistory::restore_receipts(&frame).unwrap();
    histories
        .iter_mut()
        .find(|history| history.id == event.document_id)
        .unwrap()
        .commit(
            vec![ReferenceEdit::Rename {
                name: "Later presentation head".into(),
            }],
            "Explicit later rename",
        )
        .unwrap();
    let mut moved = frame.clone();
    moved.documents.clear();
    moved.history.clear();
    for history in histories {
        history.contribute(&mut moved).unwrap();
    }
    let capture = Arc::new(Capture::new(&moved, old.clone(), &event, 1).unwrap());
    let inspected = run::inspect_material(&moved, &event, &Some(pin.selection())).unwrap();
    let pin = PinnedOrigin::from_material(inspected.selected.unwrap()).unwrap();
    let staged = capture
        .prepare(pin, settings())
        .unwrap()
        .stage(&moved, &old, 1)
        .unwrap();
    assert_eq!(
        active(&staged.workspace).slots[0]
            .captured
            .as_ref()
            .unwrap()
            .source
            .binding,
        event
    );
    assert_ne!(
        staged
            .workspace
            .documents
            .iter()
            .find(|document| document.id == event.document_id)
            .unwrap()
            .head_event
            .as_deref(),
        Some(event.event_id.as_str())
    );
}

#[test]
fn circular_saved_product_requires_explicit_preparation_without_inferred_linearization() {
    let (frame, event, pin, old) = fixture(true);
    let capture = Arc::new(Capture::new(&frame, old.clone(), &event, 0).unwrap());
    assert!(capture.prepare(pin.clone(), settings()).is_err());
    for preparation in [Preparation::ExactPcr, Preparation::CatalogDigest] {
        let mut explicit = settings();
        explicit.preparation = Some(preparation);
        let staged = capture
            .prepare(pin.clone(), explicit)
            .unwrap()
            .stage(&frame, &old, 0)
            .unwrap();
        let next = active(&staged.workspace);
        assert_eq!(
            next.slots[0].captured.as_ref().unwrap().molecule.topology,
            Topology::Circular
        );
        assert!(next.slots[0].material_origin.as_ref() == Some(&pin));
        assert!(next.methods.rows[0].forward.is_empty());
        assert!(next.methods.rows[0].catalog_selection.is_none());
        assert!(next.methods.rows[0].enzymes.is_empty());
        assert!(next.methods.rows[0].fragment.is_empty());
        assert!(next.methods.rows[0].source_generation.is_none());
    }
}

#[test]
fn saved_review_entry_binds_actual_indexed_product_role_before_native_origin_selection() {
    use crate::history::run_event_model::{Request, Role};
    let (frame, _, pin, old) = fixture(false);
    let run::MaterialSelection::Run(selection) = pin.selection() else {
        panic!("literal native run fixture");
    };
    let record = collagene_core::material::lineage::load_run(&frame, &selection.run_id).unwrap();
    let product = &record.products[0];
    let request = Request {
        run_id: selection.run_id.clone(),
        binding: EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        },
        epoch: 12,
        role: Role::Product {
            step_index: product.step_index,
        },
    };
    let event = request.retained_product(&frame, 12).unwrap().clone();
    let capture = Arc::new(Capture::new(&frame, old.clone(), &event, 12).unwrap());
    let inspection = run::inspect_material(
        &frame,
        &event,
        &Some(run::MaterialSelection::Run(run::Selection {
            run_id: selection.run_id,
            step_index: product.step_index,
            event: event.clone(),
        })),
    )
    .unwrap();
    let selected = PinnedOrigin::from_material(inspection.selected.unwrap()).unwrap();
    let staged = capture
        .prepare(selected, settings())
        .unwrap()
        .stage(&frame, &old, 12)
        .unwrap();
    assert_eq!(
        active(&staged.workspace).slots[0]
            .captured
            .as_ref()
            .unwrap()
            .source
            .binding,
        event
    );
    assert!(request.retained_product(&frame, 13).is_err());
    let mut forged = request.clone();
    forged.binding = record.inputs[0].event.clone(); // Same DNA, wrong product event.
    assert_eq!(
        frame.revisions[&forged.binding.revision].sequence,
        frame.revisions[&event.revision].sequence
    );
    assert!(forged.retained_product(&frame, 12).is_err());
    let mut wrong_step = request.clone();
    wrong_step.role = Role::Product { step_index: 999 };
    assert!(wrong_step.retained_product(&frame, 12).is_err());
    let mut target = request;
    target.binding = record.target;
    target.role = Role::Target;
    assert!(target.retained_product(&frame, 12).is_err());
}

#[test]
fn circular_bp_lr_continuation_retains_whole_parent_and_requires_explicit_execution_review() {
    let (frame, event, pin, old) = fixture(true);
    let capture = Arc::new(Capture::new(&frame, old.clone(), &event, 0).unwrap());
    let mut declared = settings();
    declared.method = Some(Mode::Recombination);
    let staged = capture
        .prepare(pin.clone(), declared)
        .unwrap()
        .stage(&frame, &old, 0)
        .unwrap();
    let next = active(&staged.workspace);
    assert!(next.methods.rows[0].preparation == OverlapPreparation::WholeParent);
    assert!(next.methods.rows[0].run_origin.as_ref() == Some(&pin));
    assert_eq!(
        next.slots[0].captured.as_ref().unwrap().molecule.topology,
        Topology::Circular
    );
    assert!(
        !next
            .methods
            .multisite
            .as_ref()
            .unwrap()
            .execution
            .physical()
    );
    assert!(next.methods.rows[0].source_generation.is_none());
}

#[test]
fn physical_parent_handoff_uses_same_native_saved_origin_prefix_and_refuses_wrong_source_choice() {
    use crate::cloning::methods::recombination_execution::parents::Choice;
    use crate::sources::identity::SourceInfo;
    let (frame, event, pin, _) = fixture(false);
    let original = &frame.documents[0];
    let other = EventBinding {
        document_id: original.id.clone(),
        event_id: original.head_event.clone().unwrap(),
        revision: original.head.clone(),
    };
    let events = [event.clone(), other];
    let mut sources = Vec::new();
    let mut inputs = Vec::new();
    for (index, event) in events.iter().enumerate() {
        let molecule =
            collagene_core::planning::combinatorial::resolve_event(&frame, event).unwrap();
        sources.push(SourceInfo {
            binding: event.clone(),
            name: molecule.name.clone(),
            length: molecule.sequence.len(),
            alphabet: molecule.sequence.alphabet(),
            topology: molecule.topology,
        });
        inputs.push(PlanInput {
            id: format!("parent-{index}"),
            revision: molecule.revision(),
            molecule: molecule.clone(),
        });
    }
    let roles = vec!["donor".into(), "acceptor".into()];
    let choices = vec![
        Choice {
            event: event.clone(),
            origin: Some(pin.clone()),
            epoch: 5,
        },
        Choice {
            event: events[1].clone(),
            origin: None,
            epoch: 5,
        },
    ];
    let (steps, parents) = Choice::prepare_sources(&inputs, &sources, &roles, &choices, 5).unwrap();
    assert_eq!(steps.len(), 1);
    let Operation::ReconstructRunProduct { template, origin } = &steps[0] else {
        panic!("native saved prefix")
    };
    assert_eq!(template, &Source::Input("parent-0".into()));
    assert_eq!(&origin.selection.event, &event);
    assert_eq!(parents[0].source, Source::Step(0));
    assert_eq!(parents[1].source, Source::Input("parent-1".into()));
    assert!(Choice::prepare_sources(&inputs, &sources, &roles, &choices, 6).is_err());
    assert!(Choice::prepare_sources(&inputs, &sources, &roles, &choices[..1], 5).is_err());
    let mut wrong = choices;
    wrong[1].origin = Some(pin);
    assert!(Choice::prepare_sources(&inputs, &sources, &roles, &wrong, 5).is_err());
}

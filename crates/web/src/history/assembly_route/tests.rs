use super::model::{self, Capture};
use collagene_core::{
    documents::workspace::Workspace,
    material::{
        lineage::{EventBinding, InputEventBinding},
        outputs, route,
        run::{MaterialSelection, Selection},
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_model::{Molecule, Topology};

fn fixture() -> (Workspace, MaterialSelection, EventBinding) {
    let stock = Molecule::dna("Original template", "ACGACCCCGGGGTAAC", Topology::Linear).unwrap();
    let target = Molecule::dna("Independent target", "ACGACCCCGGGGTAAC", Topology::Linear).unwrap();
    let frame = Workspace::from_documents(
        "Documentary route fixture",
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
    let original = event(0);
    let target_event = event(1);
    let plan = DesignPlan {
        standard: None,
        name: "Native saved PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "stock".into(),
            revision: stock.revision(),
            molecule: stock,
        }],
        steps: vec![Operation::Pcr {
            template: Source::Input("stock".into()),
            template_strand: collagene_core::chemistry::Strand::Top,
            forward: Primer::new("Forward", "ACGACCCC", "").unwrap(),
            reverse: Primer::new("Reverse", "GTTACCCC", "").unwrap(),
            parental_template_treatment: None,
        }],
    };
    let commit = outputs::finalize(
        &frame,
        &plan,
        target_event,
        vec![InputEventBinding {
            input_id: "stock".into(),
            event: original.clone(),
        }],
        &outputs::Options {
            name: "Retained actual PCR".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let root = MaterialSelection::Run(Selection {
        run_id: commit.receipt.run.run_id,
        step_index: 0,
        event: commit.receipt.construct,
    });
    (commit.workspace, root, original)
}
#[test]
fn route_response_and_export_remain_bound_to_exact_selected_event_workspace_and_epoch() {
    let (frame, root, original) = fixture();
    let before = serde_json::to_value(&frame).unwrap();
    let capture = Capture::new(&frame, root.clone(), 6).unwrap();
    let report = route::project(&frame, &capture.request).unwrap();
    capture.validate_report(&report).unwrap();
    capture.current(&frame, Some(&root), 6).unwrap();
    assert!(!report.fresh_assessment_performed);
    assert!(capture.current(&frame, Some(&root), 7).is_err());
    let mut other = root.clone();
    let MaterialSelection::Run(selection) = &mut other else {
        panic!("native fixture")
    };
    selection.event = original;
    assert!(capture.selected(Some(&other), 6).is_err());
    let mut changed = frame.clone();
    changed.name = "Another workspace".into();
    assert!(capture.current(&changed, Some(&root), 6).is_err());
    let mut invented = report.clone();
    invented.fresh_assessment_performed = true;
    assert!(capture.validate_report(&invented).is_err());
    assert!(model::export_json(&invented).is_err());
    let bytes = model::export_json(&report).unwrap();
    let reopened: route::Report = serde_json::from_slice(&bytes).unwrap();
    capture.validate_report(&reopened).unwrap();
    assert_eq!(reopened.edges.len(), report.edges.len());
    for (a, b) in reopened.edges.iter().zip(&report.edges) {
        assert_eq!(
            (a.occurrence, a.child, a.parent),
            (b.occurrence, b.child, b.parent)
        );
    }
    assert_eq!(serde_json::to_value(&frame).unwrap(), before);
}
#[test]
fn limited_route_keeps_explicit_frontier_and_recorded_status_is_not_current_material_status() {
    let (frame, root, _) = fixture();
    let mut capture = Capture::new(&frame, root, 0).unwrap();
    capture.request.limits.max_nodes = 1;
    capture.context = route::revision(&frame, &capture.request).unwrap();
    let report = route::project(&frame, &capture.request).unwrap();
    capture.validate_report(&report).unwrap();
    assert!(!report.complete);
    assert!(!report.boundaries.is_empty());
    assert!(!report.fresh_assessment_performed);
    assert!(
        report
            .boundaries
            .iter()
            .all(|boundary| boundary.omitted_direct_occurrences > 0)
    );
    let restored: route::Report =
        serde_json::from_slice(&model::export_json(&report).unwrap()).unwrap();
    assert_eq!(restored.boundaries.len(), report.boundaries.len());
    assert!(!restored.complete);
    let label = model::recorded_label(Some(&route::Recorded::Run {
        engine_version: "recorded-engine".into(),
        status: collagene_core::verification::evidence::Status::Incomplete,
    }));
    assert!(label.starts_with("Recorded overall run status:"));
    assert!(!label.contains("available"));
    let first = model::relation_label(&route::Relation::RunOperand {
        step_index: 2,
        operand_index: 0,
        role: Some("same saved source first use".into()),
    });
    let second = model::relation_label(&route::Relation::RunOperand {
        step_index: 2,
        operand_index: 1,
        role: Some("same saved source second use".into()),
    });
    assert_ne!(first, second);
    assert!(first.contains("operand 1"));
    assert!(second.contains("operand 2"));
}

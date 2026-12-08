//! Genuine retained native runs, independent targets and actual source occurrences.
use super::*;
use crate::{
    chemistry::{EndTreatment, Strand, Terminus},
    documents::{history::DocumentHistory, workspace},
    material::{lineage::InputEventBinding, outputs, run::Selection},
    planning::plan::{DesignPlan, Operation, OrientedSource, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_model::{Molecule, Topology};
const DNA: &str = "ACGACCCCGGGGTAAC";
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn pcr(template: Source) -> Operation {
    Operation::Pcr {
        binding: None,
        template,
        template_strand: Strand::Top,
        forward: Primer::new("F", "ACGACCCC", "").unwrap(),
        reverse: Primer::new("R", "GTTACCCC", "").unwrap(),
        parental_template_treatment: None,
    }
}
fn options(name: &str) -> outputs::Options {
    outputs::Options {
        name: name.into(),
        show_prepared: false,
        save_primers: false,
        allow_incomplete: false,
    }
}
fn first() -> outputs::Commit {
    let original = Molecule::dna("Actual original source", DNA, Topology::Linear).unwrap();
    let target = Molecule::dna("Independent first target", DNA, Topology::Linear).unwrap();
    let workspace = Workspace::from_documents(
        "First native stage",
        vec![original.clone(), target.clone()],
        1,
    )
    .unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "First PCR plus actual phosphorylation".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "original".into(),
            revision: original.revision(),
            molecule: original,
        }],
        steps: vec![
            pcr(Source::Input("original".into())),
            Operation::TreatEnds {
                template: Source::Step(0),
                treatment: EndTreatment::Phosphorylate,
            },
        ],
    };
    outputs::finalize(
        &workspace,
        &plan,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "original".into(),
            event: event(&workspace, 0),
        }],
        &options("Retained first-stage material"),
    )
    .unwrap()
}
fn selection(commit: &outputs::Commit, step: usize) -> Selection {
    Selection {
        run_id: commit.receipt.run.run_id.clone(),
        step_index: step,
        event: commit.receipt.construct.clone(),
    }
}
fn two_stage() -> (Workspace, MaterialSelection, String, String) {
    let first = first();
    let selected = selection(&first, 1);
    let origin = capsule::capsule(&first.workspace, &selected).unwrap();
    let saved = first.workspace.revisions[&selected.event.revision].clone();
    let original = first.workspace.revisions[&event(&first.workspace, 0).revision].clone();
    let target = Molecule::dna(
        "Independent repeated-material target",
        &format!("{DNA}{DNA}"),
        Topology::Linear,
    )
    .unwrap();
    let mut workspace = first.workspace.clone();
    DocumentHistory::new("independent-second-target", target.clone())
        .unwrap()
        .contribute(&mut workspace)
        .unwrap();
    let target_event = event(&workspace, workspace.documents.len() - 1);
    let plan = DesignPlan {
        standard: None,
        name: "Two actual occurrences of one retained product".into(),
        target_revision: target.revision(),
        inputs: vec![
            PlanInput {
                id: "first-occurrence".into(),
                revision: saved.revision(),
                molecule: saved.clone(),
            },
            PlanInput {
                id: "second-occurrence".into(),
                revision: saved.revision(),
                molecule: saved,
            },
            PlanInput {
                id: "unrelated-branch".into(),
                revision: original.revision(),
                molecule: original,
            },
        ],
        steps: vec![
            Operation::ReconstructRunProduct {
                template: Source::Input("first-occurrence".into()),
                origin: origin.clone(),
            },
            Operation::ReconstructRunProduct {
                template: Source::Input("second-occurrence".into()),
                origin,
            },
            pcr(Source::Input("unrelated-branch".into())),
            Operation::Ligate {
                fragments: vec![
                    OrientedSource {
                        source: Source::Step(0),
                        reverse: false,
                    },
                    OrientedSource {
                        source: Source::Step(1),
                        reverse: false,
                    },
                ],
                circular: false,
                allow_nicked: false,
                options: Default::default(),
            },
        ],
    };
    let second = outputs::finalize(
        &workspace,
        &plan,
        target_event,
        vec![
            InputEventBinding {
                input_id: "first-occurrence".into(),
                event: selected.event.clone(),
            },
            InputEventBinding {
                input_id: "second-occurrence".into(),
                event: selected.event,
            },
            InputEventBinding {
                input_id: "unrelated-branch".into(),
                event: event(&workspace, 0),
            },
        ],
        &options("Retained second-stage product"),
    )
    .unwrap();
    let root = MaterialSelection::Run(selection(&second, 3));
    let reopened =
        workspace::load_workspace(&workspace::save_workspace(&second.workspace).unwrap()).unwrap();
    (
        reopened,
        root,
        first.receipt.run.run_id,
        second.receipt.run.run_id,
    )
}
#[test]
fn two_stage_repeated_sources_keep_occurrence_edges_and_exclude_disconnected_plan_branch() {
    let (workspace, root, first_run, second_run) = two_stage();
    let request = Request {
        root,
        limits: Default::default(),
    };
    let report = project(&workspace, &request).unwrap();
    report.validate_request(&workspace, &request).unwrap();
    assert!(report.complete);
    assert!(!report.fresh_assessment_performed);
    assert_eq!(
        report
            .nodes
            .iter()
            .filter(
                |node| matches!(&node.identity,Identity::RunStep{run_id,..}if *run_id==first_run)
            )
            .count(),
        2,
        "shared recorded native steps are represented once"
    );
    assert!(!report.nodes.iter().any(|node|matches!(&node.identity,Identity::RunStep{run_id,step_index:2,..}if *run_id==second_run)),
        "a disconnected earlier native product is not an ancestor");
    let selected=report.nodes.iter().find(|node|matches!(&node.identity,Identity::SelectedMaterial{selection:MaterialSelection::Run(selection)}if selection.run_id==first_run)).unwrap();
    let uses = report
        .edges
        .iter()
        .filter(|edge| edge.parent == selected.id)
        .collect::<Vec<_>>();
    assert_eq!(uses.len(), 2);
    assert_ne!(uses[0].child, uses[1].child);
    assert!(uses.iter().any(|edge|matches!(&edge.relation,Relation::RunOperand{role:Some(role),..}if role=="first-occurrence")));
    assert!(uses.iter().any(|edge|matches!(&edge.relation,Relation::RunOperand{role:Some(role),..}if role=="second-occurrence")));
    assert!(
        report
            .nodes
            .iter()
            .any(|node| matches!(&node.recorded, Some(Recorded::Run { .. })))
    );
}
#[test]
fn equal_dna_under_distinct_events_remains_distinct_original_operands() {
    let a = Molecule::dna("Original A", DNA, Topology::Linear).unwrap();
    let b = Molecule::dna("Original B", DNA, Topology::Linear).unwrap();
    let target = Molecule::dna(
        "Independent equal-source ligation",
        &format!("{DNA}{DNA}"),
        Topology::Linear,
    )
    .unwrap();
    let workspace = Workspace::from_documents(
        "Distinct exact owners",
        vec![a.clone(), b.clone(), target.clone()],
        2,
    )
    .unwrap();
    let source_a = event(&workspace, 0);
    let source_b = event(&workspace, 1);
    assert_ne!(source_a, source_b);
    let plan = DesignPlan {
        standard: None,
        name: "Distinct equal-DNA sources".into(),
        target_revision: target.revision(),
        inputs: vec![
            PlanInput {
                id: "a".into(),
                revision: a.revision(),
                molecule: a,
            },
            PlanInput {
                id: "b".into(),
                revision: b.revision(),
                molecule: b,
            },
        ],
        steps: vec![
            Operation::DeclareSourceTermini {
                generation: None,
                template: Source::Input("a".into()),
                left: Terminus::CLEAVED,
                right: Terminus::CLEAVED,
            },
            Operation::DeclareSourceTermini {
                generation: None,
                template: Source::Input("b".into()),
                left: Terminus::CLEAVED,
                right: Terminus::CLEAVED,
            },
            Operation::Ligate {
                fragments: vec![
                    OrientedSource {
                        source: Source::Step(0),
                        reverse: false,
                    },
                    OrientedSource {
                        source: Source::Step(1),
                        reverse: false,
                    },
                ],
                circular: false,
                allow_nicked: false,
                options: Default::default(),
            },
        ],
    };
    let commit = outputs::finalize(
        &workspace,
        &plan,
        event(&workspace, 2),
        vec![
            InputEventBinding {
                input_id: "a".into(),
                event: source_a.clone(),
            },
            InputEventBinding {
                input_id: "b".into(),
                event: source_b.clone(),
            },
        ],
        &options("Retained equal-source construct"),
    )
    .unwrap();
    let report = project(
        &commit.workspace,
        &Request {
            root: MaterialSelection::Run(selection(&commit, 2)),
            limits: Default::default(),
        },
    )
    .unwrap();
    let originals = report
        .nodes
        .iter()
        .filter_map(|node| match &node.identity {
            Identity::OriginalOperand { event } => Some(event.clone()),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(originals.len(), 2);
    assert!(originals.contains(&source_a) && originals.contains(&source_b));
}
#[test]
fn bounded_frontier_and_stale_documentary_bindings_never_claim_absent_ancestors() {
    let (workspace, root, _, _) = two_stage();
    let request = Request {
        root,
        limits: Limits {
            max_nodes: 2,
            max_edges: 1,
            max_depth: 1,
            max_display_bytes: 0,
            max_report_bytes: 4096,
        },
    };
    let report = project(&workspace, &request).unwrap();
    assert!(!report.complete);
    assert!(report.limits_hit.contains(&LimitKind::Depth));
    assert!(report.limits_hit.contains(&LimitKind::DisplayText));
    assert!(!report.boundaries.is_empty());
    assert!(report.nodes.len() <= 2 && report.edges.len() <= 1);
    assert!(report.nodes.iter().all(|node| node.title.value.is_empty()));
    let mut changed = request.clone();
    changed.limits.max_depth = 2;
    assert!(report.validate_request(&workspace, &changed).is_err());
    let mut tampered = report;
    tampered.complete = true;
    assert!(
        tampered
            .validate_binding(&tampered.context_revision)
            .is_err()
    );
}

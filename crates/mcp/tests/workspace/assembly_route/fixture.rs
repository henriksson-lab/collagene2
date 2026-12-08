//! Native retained stages with an independently authored doubled sequence target.
use collagene_core::{
    chemistry::{EndTreatment, Strand},
    documents::{
        history::DocumentHistory,
        workspace::{self, Workspace},
    },
    material::{
        capsule,
        lineage::{EventBinding, InputEventBinding},
        outputs,
        run::{MaterialSelection, Selection},
    },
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
pub(super) fn two_stage() -> (Workspace, MaterialSelection, String, String) {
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

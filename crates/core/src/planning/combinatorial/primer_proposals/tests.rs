use super::*;
use crate::{
    cloning::assembly::recipe::{FragmentSpec, Preparation},
    sequence::analysis::Primer,
};
use collagene_model::{Molecule, Topology};

#[test]
fn shared_reservation_refusal_preserves_spent_work_and_allows_a_later_smaller_row() {
    let mut budget = extension::Budget {
        used: 0,
        limit: 10,
        materialized: 0,
        material_limit: 8,
        design_bytes: 0,
        work_refusals: 0,
        material_refusals: 0,
    };
    assert!(budget.reserve(6));
    assert!(!budget.reserve(5));
    assert_eq!((budget.used, budget.work_refusals), (6, 1));
    assert!(budget.reserve(4));
    assert!(budget.reserve_material(5));
    assert!(!budget.reserve_material(4));
    assert_eq!((budget.materialized, budget.material_refusals), (5, 1));
    assert!(budget.reserve_material(3));
    assert_eq!((budget.used, budget.materialized), (10, 8));
    use crate::cloning::pcr::primers::design::WorkBudget;
    assert!(WorkBudget::reserve_material(&mut budget, (16 << 20) - 3));
    assert!(!WorkBudget::reserve_material(&mut budget, 4));
    assert!(WorkBudget::reserve_material(&mut budget, 3));
    assert_eq!(budget.design_bytes, 16 << 20);
    assert_eq!((budget.used, budget.materialized), (10, 8));
}

#[test]
fn native_application_whitelist_preserves_nonempty_tail_and_rejects_role_reinterpretation() {
    let fragment = |tail: &str| FragmentSpec {
        role: "literal-role".into(),
        input_id: "exact-input".into(),
        generation: None,
        reverse: false,
        preparation: Preparation::ExactPcr {
            template_strand: crate::chemistry::Strand::Top,
            forward: Primer::new("forward", "ACGT", tail).unwrap(),
            reverse: Primer::new("reverse", "TCGA", "").unwrap(),
        },
    };
    let declared = fragment("GG");
    assert!(native::proposed_fragment(&declared, &fragment("TT")).is_err());
    let mut changed = fragment("GG");
    changed.input_id = "equal-dna-other-input".into();
    assert!(native::proposed_fragment(&declared, &changed).is_err());
    assert!(native::proposed_fragment(&declared, &fragment("GG")).is_ok());
}

fn draft_errors() -> (Workspace, Request) {
    let workspace = Workspace::from_documents(
        "unchanged source",
        vec![Molecule::dna("source", "ACGT", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let request = Request {
        matrix: batch::Request {
            design: None,
            rows: vec![
                batch::RowRequest::DraftError {
                    id: "first".into(),
                    name: "First".into(),
                    choices: vec![],
                    message: "unfinished primer text".into(),
                },
                batch::RowRequest::DraftError {
                    id: "second".into(),
                    name: "Second".into(),
                    choices: vec![],
                    message: "unfinished source selection".into(),
                },
            ],
        },
        options: extension::Options::default(),
        limits: Limits::default(),
    };
    (workspace, request)
}

#[test]
fn explicit_all_skip_retains_indexed_failures_and_late_bad_decision_is_atomic() {
    let (workspace, request) = draft_errors();
    let mut session = Session::begin(workspace.clone(), request.clone()).unwrap();
    let context = session.summary().context_revision;
    session.advance(&context, 0).unwrap();
    session.advance(&context, 1).unwrap();
    let mut decisions = (0..2)
        .map(|index| {
            let inspected = session.inspect(&context, index).unwrap();
            assert_eq!(inspected.row.index, index);
            assert_eq!(inspected.row.state, State::DraftError);
            Decision {
                construct_id: inspected.row.construct_id,
                row_revision: inspected.row.row_revision,
                action: Action::Skip,
            }
        })
        .collect::<Vec<_>>();
    let before = bounded_json::hash(&request.matrix).unwrap();
    let applied = session
        .apply(&workspace, &request, &context, &decisions)
        .unwrap();
    assert_eq!(bounded_json::hash(&applied.matrix).unwrap(), before);
    decisions[1].action = Action::Accept {
        acknowledge_incomplete: true,
    };
    assert!(
        session
            .apply(&workspace, &request, &context, &decisions)
            .is_err()
    );
    assert_eq!(
        bounded_json::hash(&session.request().matrix).unwrap(),
        before
    );
    assert_eq!(
        workspace_receipt_fingerprint(&workspace).unwrap(),
        workspace_receipt_fingerprint(&session.workspace).unwrap()
    );
}

#[test]
fn explicit_bottom_template_strands_cannot_be_reinterpreted_by_primer_application() {
    use crate::chemistry::Strand;
    let exact = |strand| FragmentSpec {
        role: "source".into(),
        input_id: "input".into(),
        reverse: false,
        generation: None,
        preparation: Preparation::ExactPcr {
            template_strand: strand,
            forward: Primer::new("forward", "ACGT", "").unwrap(),
            reverse: Primer::new("reverse", "TCGA", "").unwrap(),
        },
    };
    assert!(native::proposed_fragment(&exact(Strand::Bottom), &exact(Strand::Top)).is_err());
    assert!(native::proposed_fragment(&exact(Strand::Bottom), &exact(Strand::Bottom)).is_ok());
    let pair = |strand| crate::cloning::overlap::extension::pcr::PrimerPair {
        template_strand: strand,
        forward: Primer::new("forward", "ACGT", "").unwrap(),
        reverse: Primer::new("reverse", "TCGA", "").unwrap(),
    };
    let oe = |left, right, outer| FragmentSpec {
        role: "source".into(),
        input_id: "input".into(),
        reverse: false,
        generation: None,
        preparation: Preparation::OverlapExtensionPcr {
            request: crate::cloning::overlap::extension::pcr::Request {
                left: pair(left),
                right: pair(right),
                outer: pair(outer),
                extension: crate::cloning::overlap::extension::Options {
                    overlap: 4,
                    min_paired_bases: 4,
                    max_comparisons: 1000,
                    max_candidates: 10,
                },
            },
        },
    };
    let original = oe(Strand::Bottom, Strand::Bottom, Strand::Top);
    assert!(
        native::proposed_fragment(&original, &oe(Strand::Top, Strand::Top, Strand::Top)).is_err()
    );
    assert!(
        native::proposed_fragment(
            &original,
            &oe(Strand::Bottom, Strand::Bottom, Strand::Bottom)
        )
        .is_err()
    );
    assert!(
        native::proposed_fragment(&original, &oe(Strand::Bottom, Strand::Bottom, Strand::Top))
            .is_ok()
    );
}

//! Independent row-specific primer intent and private session application.
use collagene_core::{
    chemistry::EndTreatment,
    cloning::{
        assembly::{
            intent::Selector,
            junction_edit::Edit,
            recipe::{OverlapFinishing, Preparation},
        },
        overlap::{extension::primers::Options, profiles::ProfileOptions},
    },
    documents::{
        history::DocumentHistory, reference_edit::Operation as EditOperation, workspace::Workspace,
    },
    material::lineage::EventBinding,
    planning::combinatorial::{
        self as design, Bin, Choice, ChoiceSelection, Design, Method, SelectedConstruct,
        TargetDeclaration,
        batch::{self, RowRequest},
        primer_proposals::{Action, Decision, Request, Session, State},
    },
    verification::evidence::Status,
};
use collagene_model::{Molecule, Topology};
const LEFT: &str = "CACGTTCGTAGGACCA";
const RIGHT: &str = "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA";
fn event(w: &Workspace, index: usize) -> EventBinding {
    let d = &w.documents[index];
    EventBinding {
        document_id: d.id.clone(),
        event_id: d.head_event.clone().unwrap(),
        revision: d.head.clone(),
    }
}
fn options() -> Options {
    let mut options = Options {
        homology_flank: 8,
        ..Default::default()
    };
    options.primer_options.min_length = 8;
    options.primer_options.max_length = 8;
    options.primer_options.criteria.min_gc_fraction = 0.;
    options.primer_options.criteria.max_gc_fraction = 1.;
    options.primer_options.criteria.max_tm_difference_c = 100.;
    options.primer_options.criteria.max_homopolymer = 200;
    options
        .primer_options
        .criteria
        .max_three_prime_complementarity = 200;
    options
}
pub(super) fn fixture() -> (Workspace, Request) {
    let workspace = Workspace::from_documents(
        "Independent library primer sources",
        vec![
            Molecule::dna("left", LEFT, Topology::Linear).unwrap(),
            Molecule::dna("right", RIGHT, Topology::Linear).unwrap(),
            Molecule::dna(
                "too short for declared eight-base primers",
                "ACGTAC",
                Topology::Linear,
            )
            .unwrap(),
        ],
        0,
    )
    .unwrap();
    let bins = [
        ("left-bin", "left-choice", 0, LEFT.len()),
        ("right-bin", "right-choice", 1, RIGHT.len()),
    ]
    .into_iter()
    .map(|(bin, choice, index, end)| Bin {
        id: bin.into(),
        label: bin.into(),
        choices: vec![Choice {
            id: choice.into(),
            label: choice.into(),
            source: event(&workspace, index),
            anneal_bottom: None,
            selector: Selector::ReferenceRange {
                start: 0,
                end,
                reverse: false,
            },
            preparation_reverse: false,
            preparation: Some(Preparation::WholeLinear),
            treatment: None,
            generation: None,
        }],
    })
    .collect();
    let design = Design {
        id: "primer-library".into(),
        name: "Two independent junction insertions".into(),
        circular: false,
        bins,
        material_bindings: vec![],
        method: Method::Overlap {
            overlaps: vec![8],
            options: ProfileOptions::default(),
            finishing: OverlapFinishing::ReferenceOnly,
        },
    };
    let rows = [("construct-a", "CC"), ("construct-b", "GG")]
        .into_iter()
        .map(|(id, insert)| {
            RowRequest::Ready(SelectedConstruct {
                id: id.into(),
                name: id.into(),
                standard: None,
                choices: vec![
                    ChoiceSelection {
                        bin_id: "left-bin".into(),
                        choice_id: "left-choice".into(),
                    },
                    ChoiceSelection {
                        bin_id: "right-bin".into(),
                        choice_id: "right-choice".into(),
                    },
                ],
                target: TargetDeclaration::OriginalRegions {
                    junction_edits: vec![Edit {
                        junction: 0,
                        remove_left: 0,
                        remove_right: 0,
                        inserted: insert.into(),
                    }],
                    substitutions: vec![],
                    edits: vec![],
                },
                overrides: None,
            })
        })
        .collect();
    (
        workspace,
        Request {
            matrix: batch::Request {
                design: Some(design),
                rows,
            },
            options: options(),
            limits: Default::default(),
        },
    )
}
pub(super) fn finished(w: &Workspace, r: &Request) -> Session {
    let mut session = Session::begin(w.clone(), r.clone()).unwrap();
    let context = session.summary().context_revision;
    for index in 0..r.matrix.rows.len() {
        session.advance(&context, index).unwrap();
    }
    session
}
pub(super) fn decisions(session: &Session) -> Vec<Decision> {
    let summary = session.summary();
    (0..summary.total_rows)
        .map(|index| {
            let row = session
                .inspect(&summary.context_revision, index)
                .unwrap()
                .row;
            Decision {
                construct_id: row.construct_id,
                row_revision: row.row_revision,
                action: if index == 0 {
                    Action::Accept {
                        acknowledge_incomplete: false,
                    }
                } else {
                    Action::Skip
                },
            }
        })
        .collect()
}

#[test]
fn shared_sources_get_distinct_junction_tails_and_accept_skip_preserves_other_construct() {
    let (w, request) = fixture();
    let before = serde_json::to_value(&request).unwrap();
    let session = finished(&w, &request);
    let context = session.summary().context_revision;
    let first = session.inspect(&context, 0).unwrap();
    let second = session.inspect(&context, 1).unwrap();
    assert_eq!(first.row.state, State::Proposed);
    assert_eq!(second.row.state, State::Proposed);
    let left = first.proposal.as_ref().unwrap();
    let right = second.proposal.as_ref().unwrap();
    assert_eq!(
        left.intent.target.sequence.as_str(),
        format!("{LEFT}CC{RIGHT}")
    );
    assert_eq!(
        right.intent.target.sequence.as_str(),
        format!("{LEFT}GG{RIGHT}")
    );
    assert_eq!(left.tails[0].outgoing_insert, "CC");
    assert_eq!(right.tails[0].outgoing_insert, "GG");
    assert_ne!(left.tails[0].reverse_tail, right.tails[0].reverse_tail);
    let applied = session
        .apply(&w, &request, &context, &decisions(&session))
        .unwrap();
    applied.validate_binding(&context).unwrap();
    assert_eq!(
        serde_json::to_value(&applied.matrix.design).unwrap(),
        serde_json::to_value(&request.matrix.design).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&applied.matrix.rows[1]).unwrap(),
        serde_json::to_value(&request.matrix.rows[1]).unwrap()
    );
    let RowRequest::Ready(changed) = &applied.matrix.rows[0] else {
        panic!("ready construct")
    };
    let RowRequest::Ready(original) = &request.matrix.rows[0] else {
        panic!("ready construct")
    };
    assert_eq!(
        serde_json::to_value(&changed.target).unwrap(),
        serde_json::to_value(&original.target).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&changed.choices).unwrap(),
        serde_json::to_value(&original.choices).unwrap()
    );
    assert!(
        changed
            .overrides
            .as_ref()
            .is_some_and(|o| o.preparations.len() == 2)
    );
    let evaluated = design::evaluate(applied.matrix.design.as_ref().unwrap(), changed, &w).unwrap();
    assert_eq!(
        evaluated.verification().status,
        Status::ConsistentUnderAssumptions
    );
    assert_eq!(
        evaluated
            .verification()
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        format!("{LEFT}CC{RIGHT}")
    );
    assert_eq!(serde_json::to_value(&request).unwrap(), before);
}

#[test]
fn changed_sources_targets_order_and_treatment_refuse_without_partial_application() {
    let (w, request) = fixture();
    let session = finished(&w, &request);
    let context = session.summary().context_revision;
    let choices = decisions(&session);
    for kind in ["source", "target", "order", "treatment"] {
        let mut changed = request.clone();
        match kind {
            "source" => {
                changed.matrix.design.as_mut().unwrap().bins[0].choices[0]
                    .source
                    .revision = "0".repeat(64)
            }
            "target" => {
                let RowRequest::Ready(row) = &mut changed.matrix.rows[0] else {
                    panic!()
                };
                let TargetDeclaration::OriginalRegions { junction_edits, .. } = &mut row.target
                else {
                    panic!()
                };
                junction_edits[0].inserted = "TT".into();
            }
            "order" => changed.matrix.rows.swap(0, 1),
            _ => {
                changed.matrix.design.as_mut().unwrap().bins[0].choices[0].treatment =
                    Some(EndTreatment::Phosphorylate)
            }
        }
        assert!(
            session.apply(&w, &changed, &context, &choices).is_err(),
            "{kind}"
        );
    }
    let mut histories = DocumentHistory::restore_all(&w).unwrap();
    histories[0]
        .commit(
            vec![EditOperation::ReplaceSequence {
                start: 0,
                end: 1,
                replacement: "T".into(),
            }],
            "Actual changed source event",
        )
        .unwrap();
    let mut changed = w.clone();
    changed.documents.clear();
    changed.history.clear();
    for history in histories {
        history.contribute(&mut changed).unwrap();
    }
    assert!(
        session
            .apply(&changed, &request, &context, &choices)
            .is_err()
    );
    let mut missing = choices.clone();
    missing.pop();
    assert!(session.apply(&w, &request, &context, &missing).is_err());
    let mut wrong = choices.clone();
    wrong[0].row_revision = "0".repeat(64);
    assert!(session.apply(&w, &request, &context, &wrong).is_err());
    assert!(session.apply(&w, &request, &context, &choices).is_ok());
}

#[test]
fn draft_error_unsupported_and_no_pair_rows_keep_indices_and_do_not_erase_later_rows() {
    let (w, mut request) = fixture();
    let original = request.matrix.rows[0].clone();
    let RowRequest::Ready(mut unsupported) = original.clone() else {
        panic!()
    };
    unsupported.id = "unsupported".into();
    unsupported.overrides = Some(design::ConstructOverrides {
        preparations: vec![],
        method: Some(Method::Ligation {
            allow_nicked: false,
        }),
        circular: None,
    });
    let RowRequest::Ready(mut short) = original.clone() else {
        panic!()
    };
    short.id = "no-pair".into();
    short.choices[0].choice_id = "short".into();
    let mut short_choice = request.matrix.design.as_ref().unwrap().bins[0].choices[0].clone();
    short_choice.id = "short".into();
    short_choice.source = event(&w, 2);
    short_choice.selector = Selector::ReferenceRange {
        start: 0,
        end: 6,
        reverse: false,
    };
    request.matrix.design.as_mut().unwrap().bins[0]
        .choices
        .push(short_choice);
    request.matrix.rows = vec![
        RowRequest::DraftError {
            id: "raw-row".into(),
            name: "Unparsed fields".into(),
            choices: vec![],
            message: "Unparsed operator entry retained".into(),
        },
        RowRequest::Ready(unsupported),
        RowRequest::Ready(short),
        original,
    ];
    let session = finished(&w, &request);
    let context = session.summary().context_revision;
    for (index, state) in [
        (0, State::DraftError),
        (1, State::Unsupported),
        (3, State::Proposed),
    ] {
        let inspected = session.inspect(&context, index).unwrap();
        assert_eq!(inspected.row.index, index);
        assert_eq!(inspected.row.state, state);
    }
    let no_pair = session.inspect(&context, 2).unwrap();
    assert_eq!(no_pair.row.index, 2);
    assert!(no_pair.proposal.is_none());
    let choices = (0..4)
        .map(|index| {
            let row = session.inspect(&context, index).unwrap().row;
            Decision {
                construct_id: row.construct_id,
                row_revision: row.row_revision,
                action: Action::Skip,
            }
        })
        .collect::<Vec<_>>();
    let applied = session.apply(&w, &request, &context, &choices).unwrap();
    assert_eq!(
        serde_json::to_value(applied.matrix).unwrap(),
        serde_json::to_value(request.matrix).unwrap()
    );
}

#[test]
fn aggregate_search_and_retention_limits_stay_explicit_without_accepted_partial_rows() {
    let (w, request) = fixture();
    for limited_by in ["work", "material", "reports"] {
        let mut limited = request.clone();
        match limited_by {
            "work" => limited.limits.max_work = 1,
            "material" => limited.limits.max_materialized_bases = 1,
            _ => limited.limits.max_report_bytes = 4096,
        }
        let session = finished(&w, &limited);
        let p = session.summary();
        assert!(p.finished);
        assert!(p.work_used <= limited.limits.max_work);
        assert!(p.materialized_bases <= limited.limits.max_materialized_bases);
        assert!(p.retained_report_bytes <= limited.limits.max_report_bytes);
        assert_eq!(
            session.inspect(&p.context_revision, 0).unwrap().row.state,
            State::NotEvaluatedLimit
        );
        assert!(
            session
                .apply(&w, &limited, &p.context_revision, &decisions(&session))
                .is_err()
        );
    }
}

#[test]
fn actual_unsealed_annealing_proposal_requires_explicit_incomplete_acknowledgement() {
    use collagene_core::cloning::overlap::{annealing, resection::Cuts};
    let (w, mut request) = fixture();
    request.matrix.rows.truncate(1);
    let Method::Overlap { finishing, .. } = &mut request.matrix.design.as_mut().unwrap().method
    else {
        panic!()
    };
    *finishing = OverlapFinishing::HomologyAnnealing {
        policy: annealing::Options {
            overlaps: vec![8],
            topology: Topology::Linear,
            cuts: vec![Cuts { left: 0, right: 8 }, Cuts { left: 8, right: 0 }],
            min_paired_bases: 4,
            max_comparisons: 100_000,
            max_candidates: 20,
            planned_rescue: None,
        },
    };
    let session = finished(&w, &request);
    let context = session.summary().context_revision;
    let inspected = session.inspect(&context, 0).unwrap();
    assert_eq!(inspected.row.state, State::Proposed);
    assert_eq!(inspected.row.status, Some(Status::Incomplete));
    let mut choices = decisions(&session);
    assert!(session.apply(&w, &request, &context, &choices).is_err());
    choices[0].action = Action::Accept {
        acknowledge_incomplete: true,
    };
    let applied = session.apply(&w, &request, &context, &choices).unwrap();
    let RowRequest::Ready(row) = &applied.matrix.rows[0] else {
        panic!()
    };
    let actual = design::evaluate(applied.matrix.design.as_ref().unwrap(), row, &w).unwrap();
    assert_eq!(actual.verification().status, Status::Incomplete);
    let Method::Overlap { finishing, .. } = &applied.matrix.design.as_ref().unwrap().method else {
        panic!()
    };
    assert!(matches!(
        finishing,
        OverlapFinishing::HomologyAnnealing { .. }
    ));
}

#[test]
fn retained_pcr_bottom_axis_is_preserved_in_proposed_preparation_and_normal_compilation() {
    use collagene_core::{
        chemistry::Strand,
        cloning::assembly::recipe::RunPreparation,
        material::{derivation as material, run::MaterialOrigin},
        sequence::analysis::Primer,
        verification,
    };
    let (mut workspace, mut request) = fixture();
    let parent = event(&workspace, 0);
    let forward = Primer::new("Source F", "CACGTTCG", "").unwrap();
    let reverse = Primer::new("Source R", "TGGTCCTA", "").unwrap();
    let previews = verification::pcr::simulate_pcr_documents(
        &workspace.revisions[&parent.revision],
        &forward,
        &reverse,
        Strand::Top,
    )
    .unwrap();
    assert_eq!(previews.len(), 1);
    let installed = material::prepare_install(
        &workspace,
        &material::Request {
            sources: vec![material::BoundSource {
                role: material::SourceRole::Template,
                event: parent,
                origin: material::SourceOrigin::OriginalReference,
            }],
            derivation: material::Derivation::ExactPcr {
                forward,
                reverse,
                template_strand: Strand::Top,
                selection: material::PcrSelection {
                    selected_index: 0,
                    expected_preview_revision: previews[0].molecule.revision(),
                    geometry: previews[0].geometry.clone(),
                },
            },
            name: "Retained real PCR template".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let saved = installed.receipt.product;
    workspace = installed.workspace;
    let capsule = material::capsule(&workspace, &saved).unwrap();
    let origin = MaterialOrigin::Derived(capsule.clone());
    let fresh = origin
        .replay(&workspace.revisions[&saved.revision])
        .unwrap();
    let state_revision = fresh.tracked().summary().unwrap().state_revision;
    let design = request.matrix.design.as_mut().unwrap();
    design
        .material_bindings
        .push(design::LibraryMaterialBinding {
            event: saved.clone(),
            origin,
        });
    let choice = &mut design.bins[0].choices[0];
    choice.source = saved;
    choice.selector = Selector::MaterialStrandRange {
        strand: Strand::Bottom,
        start: 0,
        end: 16,
        expected_state_revision: state_revision,
    };
    choice.preparation = Some(Preparation::FromDerived {
        origin: capsule,
        preparation: RunPreparation::WholeLinear,
    });
    request.matrix.rows.truncate(1);
    let session = finished(&workspace, &request);
    let context = session.summary().context_revision;
    let inspected = session.inspect(&context, 0).unwrap();
    assert_eq!(inspected.row.state, State::Proposed);
    let expected = format!("TGGTCCTACGAACGTGCC{RIGHT}");
    assert_eq!(
        inspected
            .proposal
            .as_ref()
            .unwrap()
            .intent
            .target
            .sequence
            .as_str(),
        expected
    );
    let applied = session
        .apply(&workspace, &request, &context, &decisions(&session))
        .unwrap();
    let RowRequest::Ready(row) = &applied.matrix.rows[0] else {
        panic!("ready construct")
    };
    let proposed = &row.overrides.as_ref().unwrap().preparations[0];
    let Some(Preparation::FromDerived { preparation, .. }) = &proposed.preparation else {
        panic!("retained material remains explicitly derived")
    };
    let RunPreparation::ExactPcr {
        template_strand, ..
    } = preparation
    else {
        panic!("accepted proposal installs an exact PCR preparation")
    };
    assert_eq!(*template_strand, Strand::Bottom);
    let evaluated =
        design::evaluate(applied.matrix.design.as_ref().unwrap(), row, &workspace).unwrap();
    assert_eq!(
        evaluated.verification().status,
        Status::ConsistentUnderAssumptions
    );
    assert_eq!(
        evaluated
            .verification()
            .final_product()
            .unwrap()
            .sequence
            .as_str(),
        expected
    );
    assert_eq!(
        serde_json::to_value(&applied.matrix.design).unwrap(),
        serde_json::to_value(&request.matrix.design).unwrap()
    );
}

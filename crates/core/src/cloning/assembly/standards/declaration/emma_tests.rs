//! Actual two-stage native Golden Gate with independently specified EMMA target.
//! Synthetic structural stocks are not deposited vectors or experimental truth.
use super::*;
use crate::{
    chemistry::{methylation::MethylationState, tracked_duplex::GenerationAssumptions},
    cloning::golden_gate::{GoldenGateEnzyme, GoldenGateOptions},
    planning::plan::{Operation, PlanInput},
    verification::engine,
};
use collagene_assembly_standards::profile::{
    EMMA_2017_ENTRY_BOUNDARIES_ID, EMMA_2017_ENTRY_TU_A_UPSTREAM_ID,
    EMMA_2017_EXPRESSION_RECEIVER_ID, EMMA_2017_FIRST_CASSETTE_ID, EMMA_2017_SECOND_CASSETTE_ID,
    EMMA_2017_TWO_CASSETTE_ID,
};
use collagene_model::Molecule;

fn special(
    length: usize,
    left: &str,
    right: &str,
    site: usize,
    motif: &str,
    cut: usize,
    label: &str,
) -> String {
    let mut bytes = vec![b'A'; length];
    for (at, dna) in [
        (0, "CGTCTC"),
        (7, left),
        (length - 11, right),
        (length - 6, "GAGACG"),
        (site, motif),
        (cut, label),
    ] {
        bytes[at..at + dna.len()].copy_from_slice(dna.as_bytes());
    }
    String::from_utf8(bytes).unwrap()
}
fn root(plan: &DesignPlan, id: &str) -> InputAnchor {
    let input = plan.inputs.iter().find(|input| input.id == id).unwrap();
    InputAnchor {
        input_id: id.into(),
        source_revision: input.revision.clone(),
    }
}
fn profile(id: &str) -> ProfileRef {
    let catalog = crate::cloning::restriction::catalog::builtin_catalog().unwrap();
    let profile = Profile::builtin(id, &catalog).unwrap();
    ProfileRef {
        profile_id: id.into(),
        profile_identity: profile.identity().into(),
    }
}
fn item(id: &str, slot: &str, start: usize, length: usize) -> DeclaredItem {
    DeclaredItem {
        id: id.into(),
        slot: slot.into(),
        view_id: "axis".into(),
        interval: PartInterval::Range { start, length },
        reverse: false,
        body_start: 0,
        body_end: length,
    }
}
fn context(id: &str, start: usize, length: usize, members: &[&str]) -> DeclaredContext {
    DeclaredContext {
        class_id: id.into(),
        view_id: "axis".into(),
        interval: PartInterval::Range { start, length },
        reverse: false,
        members: members.iter().map(|id| (*id).into()).collect(),
    }
}
fn prior(id: &str, consumer: &str, producer: &str) -> PriorBinding {
    PriorBinding {
        producer_index: 0,
        requirement_id: id.into(),
        consumer_item_id: consumer.into(),
        producer: ProducerBinding::Review {
            review_id: producer.into(),
        },
    }
}
fn review(
    plan: &DesignPlan,
    id: &str,
    profile_id: &str,
    phase: &str,
    roots: &[&str],
    step: Option<usize>,
    items: Vec<DeclaredItem>,
    contexts: Vec<DeclaredContext>,
    priors: Vec<PriorBinding>,
) -> ReviewDeclaration {
    ReviewDeclaration {
        id: id.into(),
        profile: profile(profile_id),
        phase_id: phase.into(),
        views: vec![ViewDeclaration {
            id: "axis".into(),
            role: if id == "level-ii" {
                ViewRole::FinalProduct
            } else {
                ViewRole::Part(id.into())
            },
            roots: roots.iter().map(|id| root(plan, id)).collect(),
            axis: if step.is_some() {
                PartAxis::PreparedTop
            } else {
                PartAxis::OriginalReference
            },
            prepared_source: step.map(Source::Step),
        }],
        items,
        contexts,
        prior_bindings: priors,
    }
}
fn options(enzyme: GoldenGateEnzyme, count: usize) -> GoldenGateOptions {
    GoldenGateOptions {
        enzyme,
        circular: true,
        both_orientations: false,
        min_fragments: count,
        // Each supplied circular source has exactly two admitted cut sites.
        // Search up to its complete one-copy fragment pool, including waste;
        // stopping at the intended path length would hide extendable products.
        max_fragments: count * 2,
        max_products: 128,
        max_states: 50_000,
    }
}
/// Preview only to resolve the independently declared physical path's exact keys.
/// Final verification reconstructs this selection afresh; no preview supplies state.
fn append_selected_path(
    plan: &mut DesignPlan,
    target: &Molecule,
    templates: Vec<Source>,
    options: GoldenGateOptions,
    expected: &[(usize, usize, bool)],
) {
    let mut probe = plan.clone();
    probe.steps.push(Operation::GoldenGate {
        templates: templates.clone(),
        options: options.clone(),
        candidate_index: usize::MAX,
    });
    let preview = engine::verify_with_tracked(&probe, target);
    let pool = preview.golden_gate.as_ref().unwrap_or_else(|| {
        panic!(
            "Explicit-path native preview unavailable: {:?}",
            preview.report
        )
    });
    assert!(pool.enumeration_complete, "{:?}", pool.truncation_reasons);
    let matches = pool
        .candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| {
            candidate
                .path
                .iter()
                .map(|placement| {
                    let fragment = &pool.fragments[placement.fragment];
                    (
                        fragment.source_index,
                        fragment.fragment_index,
                        placement.reverse,
                    )
                })
                .eq(expected.iter().copied())
        })
        .collect::<Vec<_>>();
    assert_eq!(
        matches.len(),
        1,
        "The explicit physical path must be unique"
    );
    let (candidate_index, candidate) = matches[0];
    plan.steps.push(Operation::SelectedGoldenGate {
        templates,
        options,
        candidate_index,
        directed_sequence_key: candidate.directed_sequence_key.clone(),
        physical_sequence_key: candidate.physical_sequence_key.clone(),
    });
}

fn fixture() -> (DesignPlan, Molecule) {
    // Exact functional offsets from original supplied source diagrams; every
    // filler is independently authored A. No upstream sequence collection.
    let modules = [
        ("x", special(114, "TAGG", "ATGG", 34, "GGTCTC", 41, "GGAC")),
        (
            "one-right",
            special(114, "ACTG", "ACGA", 65, "GAGACC", 60, "ATCC"),
        ),
        (
            "one-left",
            special(132, "TAGG", "ATGG", 65, "GGTCTC", 72, "ATCC"),
        ),
        ("y", special(114, "ACTG", "ACGA", 51, "GAGACC", 46, "TCCG")),
        ("b-l", "CGTCTCAATGGCCCCCGTCAGAGACG".into()),
        ("l-y", "CGTCTCACGTCTTTTACTGAGAGACG".into()),
        ("receiver-i", "TAGGAGAGACGCCCCCGTCTCAACGA".into()),
        (
            "receiver-ii",
            "CGTCTCAGGACAGAGACCAAAAAAGGTCTCATCCGAGAGACG".into(),
        ),
    ];
    let inputs = modules
        .into_iter()
        .map(|(id, module)| {
            let molecule =
                Molecule::dna(id, &format!("{module}AAAAAAAAAAAA"), Topology::Circular).unwrap();
            PlanInput {
                id: id.into(),
                revision: molecule.revision(),
                molecule,
            }
        })
        .collect::<Vec<_>>();
    // Independent source-cut arithmetic, NOT actual result/target matching:
    // first release begins original x41 and ends original one-right60;
    // second begins original one-left72 and ends original y46.
    let first = format!(
        "GGAC{}ATGGCCCCCGTCTTTTACTG{}",
        "A".repeat(58),
        "A".repeat(49)
    );
    let second = format!(
        "ATCC{}ATGGCCCCCGTCTTTTACTG{}",
        "A".repeat(45),
        "A".repeat(35)
    );
    let receiver_backbone = "TCCGAGAGACGAAAAAAAAAAAACGTCTCA";
    assert_eq!(
        (first.len(), second.len(), receiver_backbone.len()),
        (131, 104, 30)
    );
    let target = Molecule::dna(
        "Independent EMMA two-cassette intended DNA",
        &format!("{first}{second}{receiver_backbone}"),
        Topology::Circular,
    )
    .unwrap();
    let mut plan = DesignPlan {
        name: "Actual two-stage EMMA".into(),
        target_revision: target.revision(),
        inputs,
        steps: Vec::new(),
        standard: None,
    };
    // This is an explicit operator generation hypothesis, never inferred from metadata.
    let unmodified = GenerationAssumptions {
        host: None,
        dam: MethylationState::Unmodified,
        dcm: MethylationState::Unmodified,
        cpg: MethylationState::Unmodified,
    };
    for input in &plan.inputs {
        plan.steps.push(Operation::DeclareSourceModifications {
            template: Source::Input(input.id.clone()),
            assumptions: unmodified.clone(),
        });
    }
    // Explicit physical paths are independent of candidate ordering or target DNA.
    // Full one-copy pools include waste paths, which can be enumerated first.
    append_selected_path(
        &mut plan,
        &target,
        [0, 4, 5, 1, 6].map(Source::Step).to_vec(),
        options(GoldenGateEnzyme::BsmBI, 5),
        &[
            (0, 0, false),
            (1, 0, false),
            (2, 0, false),
            (3, 0, false),
            (4, 1, false),
        ],
    );
    append_selected_path(
        &mut plan,
        &target,
        [2, 4, 5, 3, 6].map(Source::Step).to_vec(),
        options(GoldenGateEnzyme::BsmBI, 5),
        &[
            (0, 0, false),
            (1, 0, false),
            (2, 0, false),
            (3, 0, false),
            (4, 1, false),
        ],
    );
    append_selected_path(
        &mut plan,
        &target,
        [8, 9, 7].map(Source::Step).to_vec(),
        options(GoldenGateEnzyme::BsaI, 3),
        &[(0, 0, false), (1, 0, false), (2, 1, false)],
    );

    let mut reviews = Vec::new();
    for (id, n) in [
        ("x", 114),
        ("one-right", 114),
        ("one-left", 132),
        ("y", 114),
    ] {
        reviews.push(review(
            &plan,
            &format!("source-{id}"),
            EMMA_2017_ENTRY_BOUNDARIES_ID,
            &format!("part-hierarchy-{id}-source"),
            &[id],
            None,
            vec![
                item("module", "module", 0, n),
                item("backbone", "backbone", n, 12),
            ],
            vec![
                context("vector", 0, n + 12, &["module", "backbone"]),
                context("part-output", 7, n - 18, &[]),
            ],
            vec![],
        ));
    }
    // Receiver stuffer22 + retained backbone16; BsmBI source sites5 and15.
    reviews.push(review(
        &plan,
        "receiver-i",
        EMMA_2017_EXPRESSION_RECEIVER_ID,
        "expression-receiver",
        &["receiver-i"],
        None,
        vec![
            item("stuffer", "stuffer", 0, 22),
            item("backbone", "backbone", 22, 16),
        ],
        vec![
            context("vector", 0, 38, &["stuffer", "backbone"]),
            context("backbone-output", 22, 16, &[]),
        ],
        vec![],
    ));
    for (id, pid, phase, step, left_id, right_id, left_len, out_start, right_cut) in [
        (
            "first",
            EMMA_2017_FIRST_CASSETTE_ID,
            "level-i-first-cassette",
            8,
            "x",
            "one-right",
            96,
            34,
            53,
        ),
        (
            "second",
            EMMA_2017_SECOND_CASSETTE_ID,
            "level-i-second-cassette",
            9,
            "one-left",
            "y",
            114,
            65,
            39,
        ),
    ] {
        let right_start = left_len + 16;
        let n = right_start + 96 + 16;
        reviews.push(review(
            &plan,
            id,
            pid,
            phase,
            &[left_id, "b-l", "l-y", right_id, "receiver-i"],
            Some(step),
            vec![
                item("left", &format!("hierarchy-{left_id}"), 0, left_len),
                item("b-l", "connector-B-L", left_len, 8),
                item("l-y", "connector-L-Y", left_len + 8, 8),
                item("right", &format!("hierarchy-{right_id}"), right_start, 96),
                item("backbone", "backbone", right_start + 96, 16),
            ],
            vec![
                context("vector", 0, n, &["left", "b-l", "l-y", "right", "backbone"]),
                context(
                    "cassette-output",
                    out_start,
                    right_start + right_cut - out_start,
                    &[],
                ),
            ],
            vec![
                prior(
                    &format!("source-hierarchy-{left_id}"),
                    "left",
                    &format!("source-{left_id}"),
                ),
                prior(
                    &format!("source-hierarchy-{right_id}"),
                    "right",
                    &format!("source-{right_id}"),
                ),
                prior("receiver-backbone", "backbone", "receiver-i"),
            ],
        ));
    }
    // The actual p4 source module has length42; carrier12. Its BsaI cuts7/31
    // retain Top31..54 then0..7, including the OUTER BsmBI pair.
    reviews.push(review(
        &plan,
        "receiver-ii",
        EMMA_2017_ENTRY_TU_A_UPSTREAM_ID,
        "part-4-receiver",
        &["receiver-ii"],
        None,
        vec![
            item("module", "module", 0, 42),
            item("backbone", "backbone", 42, 12),
        ],
        vec![
            context("vector", 0, 54, &["module", "backbone"]),
            context("part-output", 7, 24, &[]),
            context("receiver-backbone-output", 31, 30, &[]),
        ],
        vec![],
    ));
    reviews.push(review(
        &plan,
        "level-ii",
        EMMA_2017_TWO_CASSETTE_ID,
        "level-ii-two-cassette",
        &[
            "x",
            "one-right",
            "one-left",
            "y",
            "b-l",
            "l-y",
            "receiver-i",
            "receiver-ii",
        ],
        Some(10),
        vec![
            item("first", "first-cassette", 0, 131),
            item("second", "second-cassette", 131, 104),
            item("backbone", "backbone", 235, 30),
        ],
        vec![
            context("vector", 0, 265, &["first", "second", "backbone"]),
            context("combined-cassette-output", 0, 235, &[]),
        ],
        vec![
            prior("first-cassette-producer", "first", "first"),
            prior("second-cassette-producer", "second", "second"),
            prior("receiver-backbone-producer", "backbone", "receiver-ii"),
        ],
    ));
    plan.standard = Some(Declaration {
        reviews,
        limits: DeclarationLimits::default(),
    });
    (plan, target)
}

#[test]
fn actual_emma_bsm_bi_then_bsa_i_products_discharge_exact_two_cassette_native_priors() {
    let (plan, target) = fixture();
    plan.standard.as_ref().unwrap().validate().unwrap();
    let evaluation = engine::verify_with_ancestry(&plan, &target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence,
        target.sequence
    );
    // Independent full intermediate references also anchor each declared source
    // origin; a rotated/artifact-order substitute cannot satisfy these assertions.
    let first_circle = format!(
        "TAGG{}GGTCTCAGGAC{}ATGGCCCCCGTCTTTTACTG{}ATCCAGAGACC{}ACGA{}",
        "A".repeat(23),
        "A".repeat(58),
        "A".repeat(49),
        "A".repeat(32),
        "A".repeat(12),
    );
    let second_circle = format!(
        "TAGG{}GGTCTCAATCC{}ATGGCCCCCGTCTTTTACTG{}TCCGAGAGACC{}ACGA{}",
        "A".repeat(54),
        "A".repeat(45),
        "A".repeat(35),
        "A".repeat(46),
        "A".repeat(12),
    );
    assert_eq!(
        evaluation.report.steps[8]
            .product
            .as_ref()
            .unwrap()
            .sequence
            .as_str(),
        first_circle
    );
    assert_eq!(
        evaluation.report.steps[9]
            .product
            .as_ref()
            .unwrap()
            .sequence
            .as_str(),
        second_circle
    );
    assert!(evaluation.trace.as_ref().unwrap().is_ok());
    let standard = evaluation.report.standard_review.as_ref().unwrap();
    assert_eq!(standard.reviews.len(), 9);
    for row in &standard.reviews {
        assert_eq!(
            row.outcome,
            ReviewOutcome::Conforms,
            "{}: {:?}",
            row.id,
            row
        );
        for proof in &row.priors {
            assert_eq!(proof.verdict, PriorVerdict::Satisfied);
        }
        if let DeclaredReviewState::Assessed(payload) = &row.state {
            payload
                .validate_binding(
                    &payload.context_revision,
                    standard.profile_for(payload).unwrap(),
                )
                .unwrap();
        }
    }
    // Same actual final enumeration, no sequence/target-derived candidate lookup.
    let pool = evaluation.golden_gate.as_ref().unwrap();
    assert!(pool.enumeration_complete, "{:?}", pool.truncation_reasons);
    assert!(!pool.exhaustive_mixture_search);
    let Operation::SelectedGoldenGate {
        candidate_index, ..
    } = &plan.steps[10]
    else {
        panic!("Final operation must retain its explicit physical path selection")
    };
    let path = pool.candidates[*candidate_index]
        .path
        .iter()
        .map(|p| {
            let fragment = &pool.fragments[p.fragment];
            (fragment.source_index, fragment.fragment_index, p.reverse)
        })
        .collect::<Vec<_>>();
    assert_eq!(path, vec![(0, 0, false), (1, 0, false), (2, 1, false)]);
}

#[test]
fn equal_dna_unrelated_source_and_shortened_cassette_context_cannot_mint_emma_priors() {
    let (plan, target) = fixture();
    let baseline = engine::verify_with_ancestry(&plan, &target);
    for decoy in [false, true] {
        let mut changed = plan.clone();
        if decoy {
            let mut copy = changed
                .inputs
                .iter()
                .find(|input| input.id == "x")
                .unwrap()
                .clone();
            copy.id = "equal-dna-independent-input".into();
            // Same full molecule revision; its actual declared input occurrence differs.
            changed.inputs.push(copy.clone());
            let declaration = changed.standard.as_mut().unwrap();
            let mut source = declaration
                .reviews
                .iter()
                .find(|row| row.id == "source-x")
                .unwrap()
                .clone();
            source.id = "source-x-decoy".into();
            source.views[0].role = ViewRole::Part(copy.id.clone());
            source.views[0].roots[0].input_id = copy.id;
            declaration.reviews.push(source);
            let first = declaration
                .reviews
                .iter_mut()
                .find(|row| row.id == "first")
                .unwrap();
            first.prior_bindings[0].producer = ProducerBinding::Review {
                review_id: "source-x-decoy".into(),
            };
        } else {
            let first = changed
                .standard
                .as_mut()
                .unwrap()
                .reviews
                .iter_mut()
                .find(|row| row.id == "first")
                .unwrap();
            first
                .contexts
                .iter_mut()
                .find(|context| context.class_id == "cassette-output")
                .unwrap()
                .interval = PartInterval::Range {
                start: 35,
                length: 130,
            };
        }
        changed.standard.as_ref().unwrap().validate().unwrap();
        let evaluation = engine::verify_with_ancestry(&changed, &target);
        assert_eq!(evaluation.report.status, baseline.report.status);
        assert_eq!(
            evaluation.report.final_product().unwrap().sequence,
            target.sequence
        );
        let standard = evaluation.report.standard_review.as_ref().unwrap();
        let final_row = standard
            .reviews
            .iter()
            .find(|row| row.id == "level-ii")
            .unwrap();
        assert_ne!(final_row.outcome, ReviewOutcome::Conforms);
        assert_ne!(
            final_row
                .priors
                .iter()
                .find(|proof| proof.requirement_id == "first-cassette-producer")
                .unwrap()
                .verdict,
            PriorVerdict::Satisfied
        );
    }
}

#[test]
fn live_reaction_editor_inspects_and_selects_exact_native_step_paths() {
    use crate::{
        cloning::golden_gate::{plan_reaction, prepared::Selection},
        protocol::{
            execution::process_request,
            request::Request as WorkerRequest,
            response::Response,
            schema::{AnalysisJob, AnalysisResult},
        },
    };
    let (plan, target) = fixture();
    let Operation::SelectedGoldenGate {
        candidate_index,
        directed_sequence_key,
        physical_sequence_key,
        ..
    } = &plan.steps[10]
    else {
        panic!("Independently selected final path")
    };
    let request = plan_reaction::Request {
        plan: plan.clone(),
        step_index: 10,
    };
    let context = request.revision(&target).unwrap();
    let inspect_job = WorkerRequest {
        id: 91,
        revision: context.clone(),
        job: AnalysisJob::InspectLiveGoldenGate {
            target: target.clone(),
            request: request.clone(),
        },
    };
    let inspection_bytes = process_request(&inspect_job.encode().unwrap()).unwrap();
    let inspection_response = Response::decode(&inspection_bytes).unwrap();
    assert_eq!(inspection_response.id, 91);
    let AnalysisResult::LiveGoldenGate(inspection) = inspection_response.result else {
        panic!("Expected a current binary reaction inspection")
    };
    inspection.validate_binding(&context).unwrap();
    assert_eq!(
        inspection.templates,
        [Source::Step(8), Source::Step(9), Source::Step(7)]
    );
    assert_eq!(inspection.upstream_states.len(), 10);
    assert!(inspection.pool.as_ref().unwrap().enumeration_complete);
    assert_eq!(inspection.pool.as_ref().unwrap().fragments.len(), 6);
    assert!(
        !inspection
            .diagnostics
            .iter()
            .any(|finding| finding.rule == crate::verification::checks::RuleId::TargetAgreement)
    );
    let selection = Selection {
        context_revision: context.clone(),
        candidate_index: *candidate_index,
        directed_sequence_key: directed_sequence_key.clone(),
        physical_sequence_key: physical_sequence_key.clone(),
    };
    let selected_revision = request.selection_revision(&target, &selection).unwrap();
    let select_job = WorkerRequest {
        id: 92,
        revision: selected_revision,
        job: AnalysisJob::SelectLiveGoldenGate {
            target: target.clone(),
            request: request.clone(),
            selection: selection.clone(),
        },
    };
    let selected_bytes = process_request(&select_job.encode().unwrap()).unwrap();
    let selected_response = Response::decode(&selected_bytes).unwrap();
    assert_eq!(selected_response.id, 92);
    let AnalysisResult::LiveGoldenGateSelected(selected) = selected_response.result else {
        panic!("Expected a current binary reaction selection")
    };
    selected
        .validate_binding(&request.selection_revision(&target, &selection).unwrap())
        .unwrap();
    assert_eq!(selected.plan.inputs.len(), plan.inputs.len());
    assert!(
        selected.plan.standard.is_some(),
        "Authored phase intent must not be erased"
    );
    let verified = engine::verify(&selected.plan, &target);
    assert_eq!(verified.final_product().unwrap().sequence, target.sequence);
    let mut changed_response = selected.clone();
    changed_response.plan.name.push_str(" altered");
    assert!(
        changed_response
            .validate_binding(&selected.context_revision)
            .is_err()
    );
    // Owned malformed trees must fail the nonrecursive model guard before
    // report hashing or serialization can inspect them recursively.
    let mut deep = collagene_model::Location::range(0, 1);
    for _ in 0..=collagene_model::bounds::MAX_DEPTH {
        deep = collagene_model::Location::Complement(Box::new(deep));
    }
    let mut malformed_report = inspection.clone();
    malformed_report.diagnostics.push(
        crate::verification::checks::CheckFinding::new(
            crate::verification::checks::RuleId::Admission,
            crate::verification::checks::CheckVerdict::Indeterminate,
            crate::verification::checks::CheckScope::Step { step_index: 0 },
            "Untrusted nested diagnostic coordinates",
        )
        .with_coordinates(vec![deep.clone()]),
    );
    assert!(matches!(
        malformed_report.validate_binding(&context),
        Err(collagene_model::Error::TooLarge)
    ));
    let mut malformed_selection = selected.clone();
    malformed_selection.plan.inputs[0]
        .molecule
        .features
        .push(collagene_model::Feature {
            kind: "misc_feature".into(),
            location: deep,
            qualifiers: vec![],
            needs_review: false,
        });
    assert!(matches!(
        malformed_selection.validate_binding(&selected.context_revision),
        Err(collagene_model::Error::TooLarge)
    ));
    let mut stale = request.clone();
    stale.plan.name.push_str(" changed");
    assert!(stale.select(&target, &selection).is_err());
    let mut other_target = target.clone();
    other_target.name.push_str(" another exact event");
    assert!(request.revision(&other_target).is_err());
    let mut forged_keys = selection;
    forged_keys.directed_sequence_key = "0".repeat(64);
    assert!(request.select(&target, &forged_keys).is_err());
    // A reference-only earlier output cannot be substituted with sequence data
    // to hydrate a native Golden Gate substrate or an available-source subset.
    let mut unavailable = request;
    unavailable.plan.steps[8] = Operation::Overlap {
        fragments: vec![Source::Input("x".into())],
        overlaps: vec![],
        circular: false,
    };
    let withheld = unavailable.inspect(&target).unwrap();
    assert!(withheld.pool.is_none());
    assert!(!withheld.diagnostics.is_empty());
}

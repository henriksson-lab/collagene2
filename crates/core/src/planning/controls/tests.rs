use super::*;
use crate::{chemistry::Strand, planning::plan::PlanInput, sequence::analysis::Primer};
const TEMPLATE: &str = "ACGTTGCAAGTCGATCGTACCTGA";

fn fixture() -> (Candidate, Molecule) {
    let input = Molecule::dna("<script>parent</script>", TEMPLATE, Topology::Linear).unwrap();
    let pcr = |template, annealing: &str, tail: &str| Operation::Pcr {
        binding: None,
        template,
        forward: Primer::new("forward", annealing, tail).unwrap(),
        reverse: Primer::new("reverse", "TCAGGTACGATC", "").unwrap(),
        template_strand: Strand::Top,
        parental_template_treatment: None,
    };
    let target = Molecule::dna(
        "Independent two-round expected sequence",
        &format!("CCCGGG{TEMPLATE}"),
        Topology::Linear,
    )
    .unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Two actual template states".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "template".into(),
            revision: input.revision(),
            molecule: input,
        }],
        steps: vec![
            pcr(Source::Input("template".into()), "ACGTTGCAAGTC", "GGG"),
            pcr(Source::Step(0), "GGGACGTTGCAAGTC", "CCC"),
        ],
    };
    (Candidate::new(plan), target)
}
fn request(candidate: &Candidate, comparisons: Vec<Comparison>) -> Request {
    Request {
        expected_plan_revision: candidate.plan_revision.clone(),
        comparisons,
    }
}
fn row(id: &str, purpose: Purpose) -> Comparison {
    Comparison {
        id: id.into(),
        purpose,
    }
}

#[test]
fn requested_templates_keep_actual_intermediates_and_only_deduplicate_the_same_source() {
    let (candidate, target) = fixture();
    let request = request(
        &candidate,
        vec![
            row("original", Purpose::UnmodifiedPcrTemplate { step_index: 0 }),
            row(
                "second-round-template",
                Purpose::UnmodifiedPcrTemplate { step_index: 1 },
            ),
            row(
                "background",
                Purpose::AssemblyInputBackground {
                    input_id: "template".into(),
                },
            ),
            row(
                "same-output",
                Purpose::DeclaredReference {
                    source: Source::Step(1),
                    rationale: "Explicit equal-reference check".into(),
                },
            ),
        ],
    );
    let report = inspect(&candidate, &target, &request, &mut || false).unwrap();
    assert_eq!(report.intended_status, Status::ConsistentUnderAssumptions);
    assert_eq!(report.controls.len(), 2);
    assert_eq!(report.controls[0].source, Source::Input("template".into()));
    assert_eq!(report.controls[0].molecule.sequence.as_str(), TEMPLATE);
    assert_eq!(
        report.controls[0].comparison_ids,
        ["original", "background"]
    );
    assert_eq!(report.controls[1].source, Source::Step(0));
    assert_eq!(
        report.controls[1].molecule.sequence.as_str(),
        format!("GGG{TEMPLATE}")
    );
    assert!(matches!(
        report.outcomes[3].outcome,
        Outcome::EquivalentReference { .. }
    ));
    assert_eq!(report.outcomes.len(), 4);
    report.validate_binding(&report.context_revision).unwrap();
    let mut altered = report.clone();
    altered.controls[1].molecule.sequence = collagene_model::Sequence::dna("ACGT").unwrap();
    assert!(altered.validate_binding(&report.context_revision).is_err());
    assert!(inspect(&candidate, &target, &request, &mut || true).is_err());
}

#[test]
fn unavailable_sources_failed_routes_and_literal_equivalence_do_not_invent_controls() {
    let (mut candidate, target) = fixture();
    candidate.plan.inputs.push(PlanInput {
        id: "unused".into(),
        revision: target.revision(),
        molecule: target.clone(),
    });
    // A deliberately failed later operation leaves the real first PCR product.
    candidate.plan.steps[1] = Operation::Pcr {
        binding: None,
        template: Source::Step(0),
        forward: Primer::new("missing", "AAAAAAAAAAAA", "").unwrap(),
        reverse: Primer::new("reverse", "TCAGGTACGATC", "").unwrap(),
        template_strand: Strand::Top,
        parental_template_treatment: None,
    };
    candidate = Candidate::new(candidate.plan);
    let request = request(
        &candidate,
        vec![
            row(
                "retained-parent",
                Purpose::UnmodifiedPcrTemplate { step_index: 1 },
            ),
            row(
                "missing",
                Purpose::DeclaredReference {
                    source: Source::Step(1),
                    rationale: "Requested failed product".into(),
                },
            ),
            row(
                "not-contributing",
                Purpose::AssemblyInputBackground {
                    input_id: "unused".into(),
                },
            ),
        ],
    );
    let report = inspect(&candidate, &target, &request, &mut || false).unwrap();
    assert_ne!(report.intended_status, Status::ConsistentUnderAssumptions);
    assert_eq!(report.controls.len(), 1);
    assert_eq!(report.controls[0].source, Source::Step(0));
    assert!(matches!(
        report.outcomes[1].outcome,
        Outcome::Unavailable { .. }
    ));
    assert!(matches!(
        report.outcomes[2].outcome,
        Outcome::Unavailable { .. }
    ));
    let a = Molecule::dna("a", "ACGTTG", Topology::Circular).unwrap();
    let b = Molecule::dna("b", "TTGACG", Topology::Circular).unwrap();
    assert!(reference_equivalent(&a, &b));
    let c = Molecule::dna("c", "CAACGT", Topology::Circular).unwrap();
    assert!(reference_equivalent(&a, &c));
    let mut different_topology = b;
    different_topology.topology = Topology::Linear;
    assert!(!reference_equivalent(&a, &different_topology));
}

#[test]
fn comparisons_are_opt_in_bounded_and_bound_to_actual_plan_and_target() {
    let (candidate, mut target) = fixture();
    assert!(request(&candidate, vec![]).validate().is_err());
    let comparisons = (0..17)
        .map(|i| {
            row(
                &format!("c{i}"),
                Purpose::UnmodifiedPcrTemplate { step_index: 0 },
            )
        })
        .collect::<Vec<_>>();
    let oversized = request(&candidate, comparisons);
    assert!(oversized.validate().is_err());
    assert!(serde_json::from_value::<Request>(serde_json::to_value(oversized).unwrap()).is_err());
    let mut request = request(
        &candidate,
        vec![row(
            "parent",
            Purpose::UnmodifiedPcrTemplate { step_index: 0 },
        )],
    );
    let before = request.revision(&candidate, &target).unwrap();
    request.expected_plan_revision = "0".repeat(64);
    assert!(request.revision(&candidate, &target).is_err());
    request.expected_plan_revision = candidate.plan_revision.clone();
    target.name.push_str(" changed");
    assert!(request.revision(&candidate, &target).is_err());
    assert_ne!(before, "0".repeat(64));
}

#[test]
fn resealed_documentary_controls_cannot_change_declared_sources_or_split_one_source() {
    let (candidate, target) = fixture();
    let reference = || Purpose::DeclaredReference {
        source: Source::Input("template".into()),
        rationale: "Explicit baseline".into(),
    };
    let request = request(
        &candidate,
        vec![row("first", reference()), row("second", reference())],
    );
    let report = inspect(&candidate, &target, &request, &mut || false).unwrap();
    assert_eq!(report.controls.len(), 1);
    let mut wrong = report.clone();
    wrong.controls[0].source = Source::Input("different".into());
    wrong.controls[0].id = control_id(
        &wrong.context_revision,
        &wrong.controls[0].source,
        &wrong.controls[0].source_revision,
    )
    .unwrap();
    for outcome in &mut wrong.outcomes {
        outcome.outcome = Outcome::Proposed {
            control_id: wrong.controls[0].id.clone(),
        };
    }
    wrong.report_revision = wrong.seal().unwrap();
    assert!(wrong.validate_binding(&report.context_revision).is_err());
    let mut wrong = report.clone();
    let mut duplicate = wrong.controls[0].clone();
    duplicate
        .molecule
        .name
        .push_str(" different immutable source claim");
    duplicate.source_revision = duplicate.molecule.revision();
    duplicate.id = control_id(
        &wrong.context_revision,
        &duplicate.source,
        &duplicate.source_revision,
    )
    .unwrap();
    duplicate.comparison_ids = vec!["second".into()];
    wrong.controls[0].comparison_ids = vec!["first".into()];
    wrong.outcomes[1].outcome = Outcome::Proposed {
        control_id: duplicate.id.clone(),
    };
    wrong.controls.push(duplicate);
    wrong.report_revision = wrong.seal().unwrap();
    assert!(wrong.validate_binding(&report.context_revision).is_err());
}

#[test]
fn native_control_exports_keep_sources_escape_html_and_refuse_stale_selection() {
    use super::export::{ReviewFormat, Selection, SequenceFormat};
    let (candidate, target) = fixture();
    let proposal = request(
        &candidate,
        vec![row(
            "<script>comparison</script>",
            Purpose::UnmodifiedPcrTemplate { step_index: 0 },
        )],
    );
    let report = inspect(&candidate, &target, &proposal, &mut || false).unwrap();
    for format in [
        ReviewFormat::Json,
        ReviewFormat::Tsv,
        ReviewFormat::Html,
        ReviewFormat::Pdf,
    ] {
        let request = export::Request {
            expected_report_revision: report.report_revision.clone(),
            selection: Selection::Review { format },
        };
        let output =
            export::prepare(&candidate, &target, &proposal, &request, &mut || false).unwrap();
        output
            .validate_binding(&request.revision(&candidate, &target, &proposal).unwrap())
            .unwrap();
        if format == ReviewFormat::Html {
            let text = String::from_utf8(output.bytes).unwrap();
            assert!(!text.contains("<script>"));
            assert!(text.contains("&lt;script&gt;"));
        }
    }
    let mut request = export::Request {
        expected_report_revision: report.report_revision.clone(),
        selection: Selection::ControlSequence {
            control_id: report.controls[0].id.clone(),
            format: SequenceFormat::Genbank,
        },
    };
    let bytes = export::prepare(&candidate, &target, &proposal, &request, &mut || false)
        .unwrap()
        .bytes;
    let imported = crate::formats::sequence::import_bytes(&bytes).unwrap();
    assert_eq!(imported.molecules[0].sequence.as_str(), TEMPLATE);
    request.expected_report_revision = "0".repeat(64);
    assert!(export::prepare(&candidate, &target, &proposal, &request, &mut || false).is_err());
}

#[test]
fn current_control_worker_selectors_reconstruct_and_refuse_raw_stale_requests() {
    use crate::protocol::{
        execution::process_request,
        request::Request as Packet,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
    };
    let (candidate, target) = fixture();
    let proposal = request(
        &candidate,
        vec![row(
            "parent",
            Purpose::UnmodifiedPcrTemplate { step_index: 1 },
        )],
    );
    let revision = proposal.revision(&candidate, &target).unwrap();
    let packet = Packet {
        id: 7,
        revision: revision.clone(),
        job: AnalysisJob::ProposeControlConstructs {
            candidate: candidate.clone(),
            target: target.clone(),
            request: proposal.clone(),
        },
    };
    let bytes = packet.encode().unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
    assert_eq!(selector, 240);
    assert_eq!(&bytes[4..6], &WORKER_SCHEMA_VERSION.to_le_bytes());
    let response_bytes = process_request(&bytes).unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&response_bytes[42..]).unwrap();
    assert_eq!(selector, 227);
    let response = Response::decode(&response_bytes).unwrap();
    let AnalysisResult::ControlConstructs(report) = response.result else {
        panic!("wrong control response");
    };
    assert_eq!(
        report.controls[0].molecule.sequence.as_str(),
        format!("GGG{TEMPLATE}")
    );
    let export = export::Request {
        expected_report_revision: report.report_revision,
        selection: export::Selection::Review {
            format: export::ReviewFormat::Html,
        },
    };
    let packet = Packet {
        id: 8,
        revision: export.revision(&candidate, &target, &proposal).unwrap(),
        job: AnalysisJob::ExportControlConstructs {
            candidate,
            target,
            proposal,
            request: export,
        },
    };
    let bytes = packet.encode().unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
    assert_eq!(selector, 241);
    let reply = process_request(&bytes).unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&reply[42..]).unwrap();
    assert_eq!(selector, 228);
    assert!(matches!(
        Response::decode(&reply).unwrap().result,
        AnalysisResult::ControlConstructsExport(_)
    ));
    let mut stale = packet;
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
    let body = postcard::to_allocvec(&stale).unwrap();
    let mut wire = b"CGQ\0".to_vec();
    wire.extend_from_slice(&WORKER_SCHEMA_VERSION.to_le_bytes());
    wire.extend_from_slice(&u32::try_from(body.len()).unwrap().to_le_bytes());
    wire.extend_from_slice(blake3::hash(&body).as_bytes());
    wire.extend_from_slice(&body);
    assert!(
        process_request(&wire).is_err(),
        "native routing must refuse a checksummed stale export"
    );
}

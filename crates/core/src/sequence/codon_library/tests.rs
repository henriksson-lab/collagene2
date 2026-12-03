use super::*;
use collagene_model::{Location, Molecule, Topology};
const ALL: &str = "ACDEFGHIKLMNPQRSTVWY";
fn fixture(scheme: Scheme, sites: usize) -> (Molecule, Request) {
    let source = Molecule::dna("literal source", &"GCT".repeat(sites), Topology::Linear).unwrap();
    let request = Request {
        source_revision: source.revision(),
        genetic_code: 1,
        coding: Location::range(0, source.sequence.len()),
        frame: 0,
        positions: (0..sites)
            .map(|codon_index| Position {
                codon_index,
                target_residues: ALL.into(),
                scheme: scheme.clone(),
            })
            .collect(),
        oligo_window: Window {
            start: 0,
            end: source.sequence.len(),
            reverse: false,
        },
        limits: Limits::default(),
    };
    (source, request)
}
#[test]
fn literal_nnk_nns_and_22c_sets_separate_stops_redundancy_and_targets() {
    for scheme in [Scheme::Nnk, Scheme::Nns] {
        let (source, request) = fixture(scheme, 1);
        let report = assess(&source, &request).unwrap();
        let row = &report.positions[0];
        assert_eq!(row.coverage.codons.len(), 32);
        assert_eq!(row.coverage.residues.len(), 21);
        assert_eq!(row.coverage.stop_codons, 1);
        assert!(row.coverage.codons.contains(&"TAG".into()));
        assert_eq!(row.coverage.missing_targets, "");
        assert_eq!(row.coverage.extra_residues, "*");
        assert_eq!(report.totals.selected_target_dna, Count(31));
        assert_eq!(report.totals.selected_off_target_dna, Count(1));
        assert_eq!(report.totals.selected_stop_containing_dna, Count(1));
        assert!(report.alternatives_complete);
        assert_eq!(row.alternatives_examined, 3375);
        report.validate_for(&source, &request).unwrap();
    }
    let (source, request) = fixture(Scheme::TwentyTwoC, 1);
    let report = assess(&source, &request).unwrap();
    let row = &report.positions[0];
    assert_eq!(row.patterns, vec!["NDT", "VHG", "TGG"]);
    assert_eq!(row.coverage.codons.len(), 22);
    assert_eq!(row.coverage.residues.len(), 20);
    assert_eq!(row.coverage.stop_codons, 0);
    assert_eq!(row.coverage.duplicate_pool_memberships, 0);
    let counts = row
        .coverage
        .residues
        .iter()
        .map(|residue| (residue.residue.as_str(), residue.concrete_codons))
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(counts["L"], 2);
    assert_eq!(counts["V"], 2);
    for (residue, count) in &counts {
        if !matches!(*residue, "L" | "V") {
            assert_eq!(*count, 1);
        }
    }
    let OligoOutput::Available { oligos } = &report.output else {
        panic!("three template oligos");
    };
    assert_eq!(
        oligos
            .iter()
            .map(|oligo| oligo.ordered_sequence.as_str())
            .collect::<Vec<_>>(),
        vec!["NDT", "VHG", "TGG"]
    );
}
#[test]
fn overlapping_pools_count_union_once_across_positions_without_frequency_claims() {
    let (source, mut request) = fixture(
        Scheme::Explicit {
            patterns: vec!["NNK".into(), "TGG".into()],
        },
        2,
    );
    for position in &mut request.positions {
        position.target_residues = "W".into();
    }
    let report = assess(&source, &request).unwrap();
    assert_eq!(report.positions[0].coverage.summed_pool_memberships, 33);
    assert_eq!(report.positions[0].coverage.duplicate_pool_memberships, 1);
    assert_eq!(report.totals.distinct_dna, Count(1024));
    assert_eq!(report.totals.requested_expansion_memberships, Count(1089));
    assert_eq!(
        report.totals.duplicate_requested_expansion_memberships,
        Count(65)
    );
    assert_eq!(report.totals.selected_stop_containing_dna, Count(63));
    assert_eq!(report.totals.selected_target_dna, Count(1));
    assert_eq!(report.totals.selected_off_target_dna, Count(1023));
    assert_eq!(report.totals.selected_residue_signatures, Count(441));
    assert_eq!(report.totals.covered_target_signatures, Count(1));
    assert_eq!(report.totals.requested_template_occurrences, Count(4));
    request.limits.max_oligos = 3;
    let bounded = assess(&source, &request).unwrap();
    assert_eq!(bounded.totals, report.totals);
    assert!(matches!(
        bounded.output,
        OligoOutput::Refused {
            required: Count(4),
            limit: 3
        }
    ));
    assert!(export(&source, &request, ExportFormat::Csv).is_err());
}
#[test]
fn twenty_site_unique_counts_survive_json_exactly_and_raw_membership_overflow_refuses() {
    let (source, request) = fixture(
        Scheme::Explicit {
            patterns: vec!["NNN".into()],
        },
        20,
    );
    let report = assess(&source, &request).unwrap();
    let json = serde_json::to_value(&report).unwrap();
    assert_eq!(
        json["totals"]["distinct_dna"],
        "1329227995784915872903807060280344576"
    );
    assert_eq!(report.totals.distinct_dna.0, 1u128 << 120);
    assert_eq!(serde_json::from_value::<Report>(json).unwrap(), report);
    let (source, request) = fixture(
        Scheme::Explicit {
            patterns: vec!["NNN".into(); 4],
        },
        20,
    );
    assert!(matches!(
        assess(&source, &request),
        Err(collagene_model::Error::TooLarge)
    ));
    assert!(serde_json::from_str::<Count>("\"01\"").is_err());
    assert!(serde_json::from_str::<Count>("1").is_err());
}
#[test]
fn actual_genetic_code_and_context_dependent_stop_boundaries_are_explicit() {
    let (source, mut request) = fixture(Scheme::Nnk, 1);
    request.genetic_code = 2;
    let report = assess(&source, &request).unwrap();
    assert_eq!(report.code.descriptor.id, 2);
    assert_eq!(
        report.positions[0].coverage.stop_codons, 2,
        "TAG and AGG are both included; no standard-code reuse"
    );
    request.genetic_code = 28;
    assert!(matches!(
        assess(&source, &request),
        Err(collagene_model::Error::Unsupported(_))
    ));
}
#[test]
fn joined_reverse_and_circular_source_calls_define_actual_oligo_orientation() {
    let source = Molecule::dna("literal joined source", "AAACCCCAT", Topology::Circular).unwrap();
    let (_, mut request) = fixture(
        Scheme::Explicit {
            patterns: vec!["TGG".into()],
        },
        1,
    );
    request.source_revision = source.revision();
    request.coding = Location::Complement(Box::new(Location::Join(vec![
        Location::range(0, 3),
        Location::range(6, 9),
    ])));
    request.positions[0].target_residues = "W".into();
    request.oligo_window = Window {
        start: 0,
        end: 6,
        reverse: true,
    };
    let report = assess(&source, &request).unwrap();
    assert_eq!(report.positions[0].original_codon, "ATG");
    assert_eq!(
        report.positions[0]
            .source_calls
            .iter()
            .map(|call| (call.position, call.reverse))
            .collect::<Vec<_>>(),
        vec![(8, true), (7, true), (6, true)]
    );
    let OligoOutput::Available { oligos } = &report.output else {
        panic!("one oligo");
    };
    assert_eq!(oligos[0].ordered_sequence, "AAACCA");
    assert_eq!(
        report
            .output_calls
            .iter()
            .map(|call| (call.position, call.reverse))
            .collect::<Vec<_>>(),
        vec![
            (0, false),
            (1, false),
            (2, false),
            (6, false),
            (7, false),
            (8, false)
        ]
    );
    report.validate_request(&source, &request).unwrap();
    request.coding = Location::Join(vec![Location::range(6, 9), Location::range(0, 3)]);
    request.oligo_window.reverse = false;
    let report = assess(&source, &request).unwrap();
    let OligoOutput::Available { oligos } = &report.output else {
        panic!("one oligo");
    };
    assert_eq!(oligos[0].ordered_sequence, "TGGAAA");
    assert_eq!(
        report
            .output_calls
            .iter()
            .map(|call| call.position)
            .collect::<Vec<_>>(),
        vec![6, 7, 8, 0, 1, 2]
    );
}
#[test]
fn frame_source_pins_concrete_window_and_incomplete_alternatives_are_independent() {
    let source = Molecule::dna("outside ambiguity", "NATG", Topology::Linear).unwrap();
    let (_, mut request) = fixture(Scheme::Nnk, 1);
    request.source_revision = source.revision();
    request.coding = Location::range(0, 4);
    request.frame = 1;
    request.oligo_window = Window {
        start: 1,
        end: 4,
        reverse: false,
    };
    request.limits.max_work = 100;
    let report = assess(&source, &request).unwrap();
    assert_eq!(report.positions[0].original_codon, "ATG");
    assert_eq!(report.totals.distinct_dna, Count(32));
    assert!(!report.alternatives_complete);
    assert_eq!(report.work_used, 100);
    report.validate_request(&source, &request).unwrap();
    request.oligo_window.start = 0;
    assert!(
        assess(&source, &request).is_err(),
        "untouched N cannot disappear from whole-oligo diversity"
    );
    request.oligo_window.start = 2;
    assert!(
        assess(&source, &request).is_err(),
        "window must cover all3 selected calls"
    );
    request.oligo_window.start = 1;
    request.source_revision = "0".repeat(64);
    assert!(assess(&source, &request).is_err());
}
#[test]
fn export_keeps_actual_mixture_oligos_without_inventing_annealing_domains() {
    let (source, request) = fixture(Scheme::TwentyTwoC, 1);
    let report = assess(&source, &request).unwrap();
    let exported = report.export(&source, &request, ExportFormat::Csv).unwrap();
    exported
        .validate_binding(&export_revision(&source, &request, ExportFormat::Csv).unwrap())
        .unwrap();
    let mut reader = csv::Reader::from_reader(exported.text.as_bytes());
    let rows = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(rows.len(), 3);
    assert_eq!(&rows[0][1], "NDT");
    assert_eq!(&rows[1][1], "VHG");
    assert_eq!(&rows[2][1], "TGG");
    assert!(
        rows.iter()
            .all(|row| row[2].is_empty() && row[3].is_empty())
    );
    assert!(rows.iter().all(|row| row[9].contains("Sequence design")));
    assert!(
        crate::sequence::analysis::simulate_pcr(
            &source,
            &crate::sequence::analysis::Primer::new("mixed", "NDT", "").unwrap(),
            &crate::sequence::analysis::Primer::new("reverse", "AGC", "").unwrap()
        )
        .is_err()
    );
}
#[test]
fn independently_rehashed_wrong_count_and_source_oligo_are_refused() {
    let (source, request) = fixture(Scheme::Nnk, 1);
    let original = assess(&source, &request).unwrap();
    let mut altered = original.clone();
    altered.totals.distinct_dna = Count(1);
    altered.report_revision.clear();
    altered.report_revision = crate::encoding::bounded_json::hash(&altered).unwrap();
    assert!(
        altered
            .validate_binding(&original.context_revision)
            .is_err()
    );
    let mut altered = original;
    let OligoOutput::Available { oligos } = &mut altered.output else {
        panic!("one oligo");
    };
    oligos[0].ordered_sequence = "AAA".into();
    altered.report_revision.clear();
    altered.report_revision = crate::encoding::bounded_json::hash(&altered).unwrap();
    assert!(altered.validate_request(&source, &request).is_err());
}

#[test]
fn identical_pattern_occurrences_retain_memberships_but_export_one_actual_oligo() {
    let (source, request) = fixture(
        Scheme::Explicit {
            patterns: vec!["NNK".into(), "NNK".into()],
        },
        1,
    );
    let report = assess(&source, &request).unwrap();
    assert_eq!(report.totals.distinct_dna, Count(32));
    assert_eq!(report.totals.requested_template_occurrences, Count(2));
    assert_eq!(report.totals.distinct_oligo_templates, Count(1));
    assert_eq!(report.totals.duplicate_template_occurrences, Count(1));
    let OligoOutput::Available { oligos } = &report.output else {
        panic!("one unique oligo");
    };
    assert_eq!(oligos.len(), 1);
    assert_eq!(oligos[0].ordered_sequence, "NNK");
    assert_eq!(oligos[0].pools[0].pattern_indices, vec![0, 1]);
    report.validate_request(&source, &request).unwrap();
}

#[test]
fn worker_codon_library_and_export_keep_exact_counts_and_reject_wrong_context() {
    use crate::protocol::{
        request::Request as WorkerRequest,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    };
    let (source, request) = fixture(Scheme::TwentyTwoC, 1);
    let context = revision(&source, &request).unwrap();
    let message = WorkerRequest {
        id: 7,
        revision: context.clone(),
        job: AnalysisJob::AssessCodonLibrary {
            molecule: source.clone(),
            request: request.clone(),
        },
    };
    let bytes = crate::protocol::execution::process_request(&message.encode().unwrap()).unwrap();
    let response = Response::decode(&bytes).unwrap();
    let AnalysisResult::CodonLibrary(report) = response.result else {
        panic!("typed codon library");
    };
    assert_eq!(report.totals.distinct_dna, Count(22));
    report.validate_request(&source, &request).unwrap();
    let mut altered = WorkerRequest {
        id: 8,
        revision: "0".repeat(64),
        job: AnalysisJob::AssessCodonLibrary {
            molecule: source.clone(),
            request: request.clone(),
        },
    };
    assert!(
        altered
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
    altered.revision = context;
    assert!(altered.encode().is_ok());
    let message = WorkerRequest {
        id: 9,
        revision: export_revision(&source, &request, ExportFormat::Tsv).unwrap(),
        job: AnalysisJob::ExportCodonLibrary {
            molecule: source,
            request,
            format: ExportFormat::Tsv,
        },
    };
    let bytes = crate::protocol::execution::process_request(&message.encode().unwrap()).unwrap();
    let response = Response::decode(&bytes).unwrap();
    let AnalysisResult::CodonLibraryExport(exported) = response.result else {
        panic!("typed codon export");
    };
    assert_eq!(exported.oligo_count, 3);
    assert!(exported.text.contains("NDT"));
    assert!(exported.text.contains("Sequence design"));
}

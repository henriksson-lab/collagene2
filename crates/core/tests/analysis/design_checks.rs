use collagene_core::cloning::pcr::primers::thermodynamics::SaltModel;
use collagene_core::{
    cloning::{
        assembly::standards,
        pcr::{collection_binding, primers::ThermoConditions},
    },
    construct_qc,
    protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
    },
};
use collagene_model::{Feature, Location, Molecule, Sequence, Topology};
use collagene_oligo_binding::{BudgetLimits, Collection, Oligo, Options};

#[test]
fn public_perfect_duplex_model_rejects_non_dna_before_dinucleotide_lookup() {
    let conditions = ThermoConditions::default();
    for sequence in ["AU", "ACGU", "NN", "acgt", "é", "A"] {
        assert!(
            conditions.perfect_duplex_tm(sequence).is_err(),
            "{sequence}"
        );
    }
    assert!(conditions.perfect_duplex_tm(&"A".repeat(201)).is_err());
    let estimate = conditions.perfect_duplex_tm("ACGTACGT").unwrap();
    estimate.validate_for_conditions(&conditions).unwrap();
    let mut changed = conditions;
    changed.model = SaltModel::SodiumEntropy1998 { sodium_molar: 0.1 };
    assert!(estimate.validate_for_conditions(&changed).is_err());
}

fn roundtrip(revision: String, job: AnalysisJob) -> Response {
    let request = Request {
        id: 91,
        revision: revision.clone(),
        job,
    };
    let bytes = request.encode().unwrap();
    assert_eq!(
        u16::from_le_bytes([bytes[4], bytes[5]]),
        collagene_core::protocol::schema::WORKER_SCHEMA_VERSION
    );
    let output = process_request(&bytes).unwrap();
    assert_eq!(
        Response::admitted_frame_limit(&output, output.len()).unwrap(),
        collagene_core::formats::sequence::MAX_IMPORT_BYTES
    );
    let response = Response::decode(&output).unwrap();
    assert_eq!(response.id, 91);
    assert_eq!(response.revision, revision);
    let mut old = bytes;
    old[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(process_request(&old).is_err());
    response
}
#[test]
fn qc_worker_retains_declared_annotation_scope_and_independent_rule_results() {
    let mut m = Molecule::dna("coding", "ATGAAATAA", Topology::Linear).unwrap();
    m.features.push(Feature {
        kind: "CDS".into(),
        location: Location::range(0, 9),
        qualifiers: vec![],
        needs_review: false,
    });
    let mut options = construct_qc::Options::default();
    let unreviewed = construct_qc::assess(&m, &options).unwrap();
    assert!(
        unreviewed
            .findings
            .iter()
            .any(|f| f.rule == construct_qc::Rule::AnnotationBasis
                && f.verdict == construct_qc::Verdict::Indeterminate)
    );
    options
        .annotations
        .push(construct_qc::AnnotationAssumption {
            feature_index: 0,
            source_revision: m.revision(),
            annotation_revision: construct_qc::annotation_revision(&m.features[0]).unwrap(),
            rationale: "Declared CDS coordinates, not a biological identity assertion".into(),
        });
    let revision = construct_qc::revision(&m, &options).unwrap();
    let response = roundtrip(
        revision.clone(),
        AnalysisJob::AnalyzeConstructQc {
            molecule: m.clone(),
            options: options.clone(),
        },
    );
    let AnalysisResult::ConstructQc(report) = response.result else {
        panic!("QC report")
    };
    report.validate_for(&m, &options).unwrap();
    assert_eq!(report.statement, construct_qc::STATEMENT);
    assert!(report.findings.iter().any(
        |f| f.rule == construct_qc::Rule::CdsFrame && f.verdict == construct_qc::Verdict::Pass
    ));
    let mut other = options;
    other.genetic_code = 2;
    assert!(report.validate_for(&m, &other).is_err());
    assert!(
        Request {
            id: 1,
            revision: "0".repeat(64),
            job: AnalysisJob::AnalyzeConstructQc {
                molecule: m,
                options: other
            }
        }
        .encode()
        .and_then(|bytes| process_request(&bytes))
        .is_err()
    );
}
fn standard() -> standards::Request {
    let profile = standards::catalogue().unwrap().remove(0);
    let phase = profile
        .definition
        .phases
        .iter()
        .find(|phase| phase.id == "declared-parts")
        .unwrap();
    let slot = phase.grammar.slot("noncoding").unwrap();
    let sequence = format!("{}AACCGGTT{}", slot.left_addition, slot.right_addition);
    standards::Request {
        profile_id: profile.profile_id,
        profile_identity: profile.profile_identity,
        phase_id: "declared-parts".into(),
        axes: vec![standards::SourceAxis {
            id: "source".into(),
            molecule: Molecule::dna("part", &sequence, Topology::Linear).unwrap(),
        }],
        items: vec![collagene_assembly_standards::input::Item {
            id: "part".into(),
            slot: "noncoding".into(),
            axis_id: "source".into(),
            interval: collagene_assembly_standards::input::Span {
                start: 0,
                length: sequence.len(),
            },
            reverse: false,
            body_start: 22,
            body_end: 30,
        }],
        contexts: vec![],
        limits: Default::default(),
    }
}
#[test]
fn standard_worker_pins_profile_source_crop_and_full_part_format_without_assembly_claim() {
    let request = standard();
    let revision = standards::revision(&request).unwrap();
    let response = roundtrip(
        revision,
        AnalysisJob::InspectAssemblyStandard {
            request: request.clone(),
        },
    );
    let AnalysisResult::AssemblyStandard(report) = response.result else {
        panic!("standard report")
    };
    report.validate_for(&request).unwrap();
    assert!(report.evaluation.assessment.complete);
    assert_eq!(
        report.evaluation.assessment.outcome,
        collagene_assembly_standards::assessment::Outcome::Conforms
    );
    assert_eq!(report.map_interval(0, 22, 30).unwrap(), vec![(22, 30)]);
    let mut stale = request;
    stale.profile_identity = "0".repeat(64);
    assert!(standards::assess(&stale).is_err());
    let mut wrapped = standard();
    wrapped.axes[0].molecule = Molecule::dna("wrapped", "AACCGGTTAA", Topology::Circular).unwrap();
    wrapped.items[0].interval = collagene_assembly_standards::input::Span {
        start: 8,
        length: 5,
    };
    wrapped.items[0].reverse = true;
    wrapped.items[0].body_start = 0;
    wrapped.items[0].body_end = 5;
    let wrapped = standards::assess(&wrapped).unwrap();
    assert_eq!(
        wrapped.map_interval(0, 0, 4).unwrap(),
        vec![(9, 10), (0, 3)]
    );
    let mut malformed = standard();
    malformed.axes[0].molecule.features.push(Feature {
        kind: "CDS".into(),
        location: Location::range(0, usize::MAX),
        qualifiers: vec![],
        needs_review: false,
    });
    assert!(standards::assess(&malformed).is_err());
}
fn binding() -> collection_binding::Request {
    collection_binding::Request {
        source: Molecule::dna("template", "ACGTACGTACGTACGT", Topology::Circular).unwrap(),
        collection: Collection {
            oligos: vec![Oligo {
                id: "p".into(),
                name: "primer".into(),
                ordered: Sequence::dna("GGACGTACGT").unwrap(),
                declared_tail_length: 2,
            }],
        },
        options: Options {
            minimum_annealing_length: 8,
            maximum_extra_unpaired: 0,
            maximum_mismatches: 0,
            minimum_score: 0,
            ..Default::default()
        },
        budget: BudgetLimits::default(),
        conditions: ThermoConditions::default(),
    }
}
#[test]
fn collection_worker_keeps_distinct_footprint_and_hypothetical_whole_oligo_tm() {
    let request = binding();
    let revision = collection_binding::revision(&request).unwrap();
    let response = roundtrip(
        revision,
        AnalysisJob::SearchOligoCollection {
            request: request.clone(),
        },
    );
    let AnalysisResult::OligoCollectionBinding(report) = response.result else {
        panic!("collection report")
    };
    report.validate_for(&request).unwrap();
    assert!(!report.search.hits.is_empty());
    let row = &report.thermodynamics[0];
    let collection_binding::TmValue::Available(a) = &row.annealing else {
        panic!("perfect footprint Tm")
    };
    let collection_binding::TmValue::Available(b) = &row.whole_oligo else {
        panic!("hypothetical whole oligo Tm")
    };
    assert!((a.tm_c - b.tm_c).abs() > 0.01);
    let mut no_work = request.clone();
    no_work.budget.work = 0;
    assert!(collection_binding::assess(&no_work).is_err());
    no_work.budget.work = collagene_oligo_binding::Budget::admission_cost(
        &no_work.source.sequence,
        &no_work.collection,
    )
    .unwrap()
    .work;
    let absent = collection_binding::assess(&no_work).unwrap();
    assert!(absent.search.hits.is_empty());
    assert!(absent.search.oligos.iter().all(|p| p.status
        != collagene_oligo_binding::Status::Complete
        && p.endpoints_examined == 0));
    assert_eq!(
        absent.search.oligos[0].status,
        collagene_oligo_binding::Status::Limited(collagene_oligo_binding::Limit::Work)
    );
    assert!(report.validate_for(&no_work).is_err());
    let mut mismatched = request;
    mismatched.collection.oligos[0].ordered = Sequence::dna("GGACGAACGT").unwrap();
    mismatched.options.maximum_mismatches = 1;
    let uncertain = collection_binding::assess(&mismatched).unwrap();
    assert!(!uncertain.search.hits.is_empty());
    assert!(uncertain.thermodynamics.iter().all(|t| matches!(
        &t.annealing,
        collection_binding::TmValue::MismatchAvailable(_)
    )));
    let collection_binding::TmValue::MismatchAvailable(value) =
        &uncertain.thermodynamics[0].annealing
    else {
        panic!("single internal mismatch estimate")
    };
    // Independently sum canonical AC/CG/GA/AA/AC/CG/GT plus A/T ends,
    // then replace GA/CA and rotated TA/AA using the published table facts.
    assert!((value.estimate.delta_h_kcal_per_mol - -40.0).abs() < 1e-10);
    assert!((value.estimate.delta_s_cal_per_mol_kelvin_at_1m - -110.3).abs() < 1e-10);
    let salt_s = -110.3 + 0.368 * 7.0 * 0.05_f64.ln();
    let expected = -40_000.0 / (salt_s + 1.987 * (500e-9_f64 / 4.0).ln()) - 273.15;
    assert!((value.estimate.tm_c - expected).abs() < 1e-10);
    assert!(!value.estimate.self_complementary);
    uncertain.validate_for(&mismatched).unwrap();
    let mut forged = uncertain;
    forged.thermodynamics[0].annealing = collection_binding::TmValue::Available(a.clone());
    assert!(forged.validate_binding(&forged.context_revision).is_err());
}

#[test]
fn collection_mixed_ions_keep_perfect_hits_but_do_not_relabel_mismatch_parameters() {
    use collagene_core::cloning::pcr::primers::thermodynamics::Magnesium;
    let mut request = binding();
    request.source = Molecule::dna(
        "literal perfect and one mismatch",
        "AAGGCGAGTCAGGCTCAGTG",
        Topology::Linear,
    )
    .unwrap();
    request.collection.oligos = ["AAGGCGAGTCAGGCTCAGTG", "AAGGCGAGTAAGGCTCAGTG"]
        .into_iter()
        .enumerate()
        .map(|(index, s)| Oligo {
            id: format!("literal-{index}"),
            name: format!("literal {index}"),
            ordered: Sequence::dna(s).unwrap(),
            declared_tail_length: 0,
        })
        .collect();
    request.options.minimum_annealing_length = 20;
    request.options.maximum_mismatches = 1;
    request.conditions.model = SaltModel::Owczarzy2008 {
        sodium_molar: 0.0,
        potassium_molar: 0.05,
        protonated_tris_molar: 0.005,
        magnesium: Magnesium::Free { molar: 0.0015 },
    };
    let report = collection_binding::assess(&request).unwrap();
    report
        .validate_binding(&collection_binding::revision(&request).unwrap())
        .unwrap();
    let exact = report
        .search
        .hits
        .iter()
        .position(|hit| hit.oligo_index == 0 && hit.maximum_mismatches == 0)
        .unwrap();
    assert!(matches!(
        report.thermodynamics[exact].annealing,
        collection_binding::TmValue::Available(_)
    ));
    let mismatch = report
        .search
        .hits
        .iter()
        .position(|hit| hit.oligo_index == 1 && hit.maximum_mismatches == 1)
        .unwrap();
    assert!(
        matches!(&report.thermodynamics[mismatch].annealing,collection_binding::TmValue::Unavailable(reason) if reason.contains("Mixed-ion mismatch"))
    );
    assert!(matches!(
        report.thermodynamics[mismatch].whole_oligo,
        collection_binding::TmValue::Available(_)
    ));
    request.conditions = ThermoConditions::default();
    let sodium = collection_binding::assess(&request).unwrap();
    let mismatch = sodium
        .search
        .hits
        .iter()
        .position(|hit| hit.oligo_index == 1 && hit.maximum_mismatches == 1)
        .unwrap();
    assert!(matches!(
        sodium.thermodynamics[mismatch].annealing,
        collection_binding::TmValue::MismatchAvailable(_)
    ));
}

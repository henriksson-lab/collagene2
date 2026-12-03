use super::*;
use crate::{
    cloning::pcr::primers::ThermoConditions, documents::workspace::Workspace,
    material::lineage::EventBinding,
};
use collagene_model::{Molecule, Sequence, Topology};
use collagene_oligo_binding::{Collection, Oligo, Options};

fn fixture(circular: bool, duplicate_reference: bool) -> (Workspace, Request) {
    let source = Molecule::dna(
        "selected reference",
        if circular {
            "GGGGAAAACCCC"
        } else {
            "AAAACCCCGGGG"
        },
        if circular {
            Topology::Circular
        } else {
            Topology::Linear
        },
    )
    .unwrap();
    let mut documents = vec![source.clone()];
    if duplicate_reference {
        documents.push(source);
    }
    let workspace = Workspace::from_documents("pool references", documents, 0).unwrap();
    let references = workspace
        .documents
        .iter()
        .enumerate()
        .map(|(i, d)| Reference {
            id: format!("reference-{}", i + 1),
            event: EventBinding {
                document_id: d.id.clone(),
                event_id: d.head_event.clone().unwrap(),
                revision: d.head.clone(),
            },
        })
        .collect();
    let request = Request {
        collection: Collection {
            oligos: vec![
                Oligo {
                    id: "F".into(),
                    name: "tailed forward".into(),
                    ordered: Sequence::dna("GGAAAA").unwrap(),
                    declared_tail_length: 2,
                },
                Oligo {
                    id: "R".into(),
                    name: "tailed reverse".into(),
                    ordered: Sequence::dna("TTCCCC").unwrap(),
                    declared_tail_length: 2,
                },
            ],
        },
        references,
        intended: vec![IntendedAmplicon {
            pair_id: "intended".into(),
            forward_id: "F".into(),
            reverse_id: "R".into(),
            reference_id: "reference-1".into(),
            template_start: if circular { 4 } else { 0 },
            template_length: 12,
        }],
        conditions: ThermoConditions::default(),
        structures: None,
        binding_options: Options {
            minimum_annealing_length: 4,
            maximum_extra_unpaired: 0,
            maximum_mismatches: 0,
            minimum_three_prime_pairing: 4,
            minimum_score: 8,
            ..Options::default()
        },
        limits: Limits {
            max_hits: 64,
            ..Limits::default()
        },
    };
    (workspace, request)
}
#[test]
fn tailed_pool_keeps_equal_dna_reference_occurrences_and_explicit_intent() {
    let (workspace, request) = fixture(false, true);
    let before = crate::material::lineage::workspace_fingerprint(&workspace).unwrap();
    let report = assess(&workspace, &request).unwrap();
    report.validate_request(&workspace, &request).unwrap();
    assert!(report.complete);
    assert_eq!(report.interactions.len(), 3);
    assert_eq!(report.scans.len(), 6);
    for reference in 0..2 {
        let product = report
            .amplicons
            .iter()
            .find(|a| {
                a.roles
                    .iter()
                    .any(|r| r.forward_index == 0 && r.reverse_index == 1)
                    && a.reference_index == reference
            })
            .unwrap();
        assert_eq!(product.sequence.as_str(), "GGAAAACCCCGGGGAA");
        assert_eq!(
            (
                product.forward_start,
                product.reverse_start,
                product.template_length
            ),
            (0, 8, 12)
        );
        assert_eq!(
            product.intended_indices,
            if reference == 0 { vec![0] } else { vec![] }
        );
    }
    assert_eq!(
        before,
        crate::material::lineage::workspace_fingerprint(&workspace).unwrap()
    );
    assert!(report.usage.matching_actual > 0);
    assert!(report.usage.total_work_charge <= request.limits.max_work);
}
#[test]
fn circular_pool_retains_one_turn_template_geometry_before_tails() {
    let (workspace, request) = fixture(true, false);
    let report = assess(&workspace, &request).unwrap();
    let (index, product) = report
        .amplicons
        .iter()
        .enumerate()
        .find(|(_, a)| a.intended_indices == [0])
        .unwrap();
    assert_eq!(
        (
            product.forward_start,
            product.reverse_start,
            product.template_length
        ),
        (4, 0, 12)
    );
    assert!(product.crosses_origin);
    assert_eq!(product.sequence.as_str(), "GGAAAACCCCGGGGAA");
    assert!(
        report
            .amplicon_fasta(index)
            .unwrap()
            .ends_with("GGAAAACCCCGGGGAA\n")
    );
    report.validate_request(&workspace, &request).unwrap();
}
#[test]
fn limited_pool_keeps_unassessed_roster_and_refuses_stale_or_forged_context() {
    let (workspace, mut request) = fixture(false, false);
    request.limits.max_work = 1;
    let report = assess(&workspace, &request).unwrap();
    assert!(!report.complete);
    assert_eq!(report.singles.len(), 2);
    assert_eq!(report.scans.len(), 3);
    assert!(report.amplicons.is_empty());
    assert!(report.scans.iter().all(|s| s.state == State::LimitedWork));
    assert!(report.usage.total_work_charge <= 1);
    let mut forged = report.clone();
    forged.complete = true;
    forged.report_revision = forged.content_revision().unwrap();
    assert!(forged.validate_binding(&report.context_revision).is_err());
    request.references[0].event.revision = "0".repeat(64);
    assert!(report.validate_request(&workspace, &request).is_err());
}
#[test]
fn retained_product_geometry_and_intended_labels_are_bound_to_actual_sources() {
    let (workspace, request) = fixture(false, false);
    let mut report = assess(&workspace, &request).unwrap();
    let a = report
        .amplicons
        .iter_mut()
        .find(|a| a.intended_indices == [0])
        .unwrap();
    a.sequence = Sequence::dna("GGAAAACCCCGGGGAT").unwrap();
    report.report_revision = report.content_revision().unwrap();
    assert!(report.validate_request(&workspace, &request).is_err());
    let mut request = request;
    request.intended[0].template_length = 13;
    assert!(request.preflight(&workspace).is_err());
}
#[test]
fn equal_ordered_primers_keep_distinct_intended_role_witnesses_without_product_copies() {
    let (workspace, mut request) = fixture(false, false);
    let mut duplicate = request.collection.oligos[0].clone();
    duplicate.id = "F2".into();
    duplicate.name = "independent forward occurrence".into();
    request.collection.oligos.push(duplicate);
    let mut intended = request.intended[0].clone();
    intended.pair_id = "alternative".into();
    intended.forward_id = "F2".into();
    request.intended.push(intended);
    let report = assess(&workspace, &request).unwrap();
    report.validate_request(&workspace, &request).unwrap();
    for (f, intent) in [(0, 0), (2, 1)] {
        assert!(
            report
                .amplicons
                .iter()
                .any(|a| a.roles.iter().any(|r| r.forward_index == f
                    && r.reverse_index == 1
                    && r.intended_indices == [intent]))
        );
    }
    assert_eq!(
        report
            .amplicons
            .iter()
            .filter(|a| a.sequence.as_str() == "GGAAAACCCCGGGGAA")
            .count(),
        1
    );
    // The same kernel keeps both supplied argument occurrences in one product.
    let p = crate::sequence::analysis::Primer::new("first", "AAAA", "GG").unwrap();
    let q = crate::sequence::analysis::Primer::new("second", "AAAA", "GG").unwrap();
    let source = Molecule::dna("self domain", "AAAACCCCTTTT", Topology::Linear).unwrap();
    let products = crate::sequence::analysis::simulate_pcr(&source, &p, &q).unwrap();
    assert_eq!(products.len(), 1);
    assert_eq!(products[0].primer_witnesses.len(), 4);
    assert_eq!(products[0].sequence.as_str(), "GGAAAACCCCTTTTCC");
    let q = crate::sequence::analysis::Primer::new("different tail", "AAAA", "TT").unwrap();
    let products = crate::sequence::analysis::simulate_pcr(&source, &p, &q).unwrap();
    assert_eq!(products.len(), 4);
    assert!(products.iter().all(|p| p.primer_witnesses.len() == 1));
}
#[test]
fn pool_binary_stateless_and_session_dispatch_bind_literal_selectors_and_sources() {
    use crate::protocol::{
        execution, request, response,
        schema::{AnalysisJob, AnalysisResult},
        session::AnalysisSession,
    };
    let (workspace, pool) = fixture(false, false);
    let context = revision(&workspace, &pool).unwrap();
    let request = request::Request {
        id: 249,
        revision: context.clone(),
        job: AnalysisJob::AnalyzePrimerPool {
            workspace: workspace.clone(),
            request: pool.clone(),
        },
    };
    assert_eq!(
        &postcard::to_allocvec(&request.job).unwrap()[..2],
        &[249, 1]
    );
    let bytes = request.encode().unwrap();
    let mut session = AnalysisSession::default();
    for encoded in [
        execution::process_request(&bytes).unwrap(),
        session.process_request(&bytes).unwrap(),
    ] {
        let response = response::Response::decode(&encoded).unwrap();
        assert_eq!(response.revision, context);
        assert_eq!(
            &postcard::to_allocvec(&response.result).unwrap()[..2],
            &[235, 1]
        );
        let AnalysisResult::PrimerPoolAnalysis(report) = response.result else {
            panic!("pool reply")
        };
        report.validate_request(&workspace, &pool).unwrap();
    }
    let mut forged = request;
    forged.revision = "0".repeat(64);
    assert!(
        forged
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
}

fn short_energy_pool() -> (Workspace, Request) {
    use crate::cloning::pcr::primers::thermodynamics::structure::EndConstraint;
    let (workspace, mut request) = fixture(false, false);
    request.intended.clear();
    request.collection.oligos = vec![
        Oligo {
            id: "first-role".into(),
            name: "first role".into(),
            ordered: Sequence::dna("GC").unwrap(),
            declared_tail_length: 0,
        },
        Oligo {
            id: "equal-DNA-role".into(),
            name: "second role".into(),
            ordered: Sequence::dna("GC").unwrap(),
            declared_tail_length: 1,
        },
    ];
    let mut settings = StructureSettings::default();
    settings.dimer_ends = EndConstraint::BothThreePrime;
    request.structures = Some(settings);
    (workspace, request)
}
#[test]
fn reference_energies_keep_actual_occurrence_roster_tails_and_shared_budget() {
    use crate::cloning::pcr::primers::thermodynamics::structure::RowState;
    let (workspace, mut request) = short_energy_pool();
    let full = assess(&workspace, &request).unwrap();
    full.validate_request(&workspace, &request).unwrap();
    let review = full.structures.as_ref().unwrap();
    assert_eq!(review.edge_count, 5); // two hairpins, then self/cross/self
    let StructureResult::Assessed {
        eligible_edges,
        batch,
    } = &review.result
    else {
        panic!("actual energy batch")
    };
    assert_eq!(eligible_edges, &[0, 1, 2, 3, 4]);
    assert_eq!(review.usage.evaluations, 3);
    for index in 2..5 {
        let StructureEdgeState::Native(row) = review.edge(&request, index).unwrap() else {
            panic!("dimer occurrence")
        };
        let value = row.report.as_ref().unwrap();
        assert!(value.request.same_species());
        assert_eq!(value.best_evaluated_energy_microkcal_per_mol, Some(150_000));
    }
    assert_eq!(
        batch.rows[3].report.as_ref().unwrap().request.strands[1].declared_tail_length,
        1
    );
    assert_eq!(full.request.collection.oligos[1].id, "equal-DNA-role");

    request.structures.as_mut().unwrap().limits.max_evaluations = 1;
    let limited = assess(&workspace, &request).unwrap();
    let review = limited.structures.as_ref().unwrap();
    assert_eq!(review.usage.evaluations, 1);
    let StructureEdgeState::Native(cross) = review.edge(&request, 3).unwrap() else {
        panic!("cross index")
    };
    assert_eq!(cross.state, RowState::NotEvaluatedLimit);
    let StructureEdgeState::Native(last) = review.edge(&request, 4).unwrap() else {
        panic!("last self index")
    };
    assert_eq!(last.state, RowState::NotEvaluatedLimit);
    limited.validate_request(&workspace, &request).unwrap();
}
#[test]
fn mixed_energy_coverage_preserves_indices_and_rejects_occurrence_retargeting() {
    let (workspace, mut request) = short_energy_pool();
    request.collection.oligos.push(Oligo {
        id: "uncertain".into(),
        name: "uncertain oligo".into(),
        ordered: Sequence::dna("GCN").unwrap(),
        declared_tail_length: 0,
    });
    let mut report = assess(&workspace, &request).unwrap();
    report.validate_request(&workspace, &request).unwrap();
    let review = report.structures.as_ref().unwrap();
    assert_eq!(review.edge_count, 9);
    let StructureResult::Assessed { eligible_edges, .. } = &review.result else {
        panic!("supported subset")
    };
    assert_eq!(eligible_edges, &[0, 1, 3, 4, 6]);
    assert!(matches!(
        review.edge(&request, 4).unwrap(),
        StructureEdgeState::Native(_)
    ));
    assert!(matches!(
        review.edge(&request, 5).unwrap(),
        StructureEdgeState::Unsupported(StructureUnsupported::AmbiguousCalls)
    ));
    assert!(!review.search_complete());
    let StructureResult::Assessed { eligible_edges, .. } =
        &mut report.structures.as_mut().unwrap().result
    else {
        unreachable!()
    };
    eligible_edges.swap(2, 3);
    report.report_revision = report.content_revision().unwrap();
    assert!(report.validate_binding(&report.context_revision).is_err());
}
#[test]
fn reference_energy_omission_never_changes_native_amplicons_and_missing_is_not_zero() {
    let (workspace, mut request) = fixture(false, false);
    let baseline = assess(&workspace, &request).unwrap();
    let mut settings = StructureSettings::default();
    settings.limits.max_trace_bytes = 0;
    request.structures = Some(settings);
    let unavailable = assess(&workspace, &request).unwrap();
    assert_eq!(
        serde_json::to_value(&baseline.amplicons).unwrap(),
        serde_json::to_value(&unavailable.amplicons).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&baseline.scans).unwrap(),
        serde_json::to_value(&unavailable.scans).unwrap()
    );
    let review = unavailable.structures.as_ref().unwrap();
    assert!(matches!(review.result, StructureResult::Unavailable { .. }));
    for index in 0..5 {
        assert!(matches!(
            review.edge(&request, index).unwrap(),
            StructureEdgeState::Unavailable(_)
        ));
    }
    assert!(!unavailable.complete);
    unavailable.validate_request(&workspace, &request).unwrap();
    // Concrete GT contact coverage stays unknown, never a zero-energy result.
    let (gt_workspace, mut gt) = short_energy_pool();
    gt.collection.oligos[0].ordered = Sequence::dna("G").unwrap();
    gt.collection.oligos[1].ordered = Sequence::dna("T").unwrap();
    gt.collection.oligos[1].declared_tail_length = 0;
    let unknown = assess(&gt_workspace, &gt).unwrap();
    let StructureEdgeState::Native(cross) =
        unknown.structures.as_ref().unwrap().edge(&gt, 3).unwrap()
    else {
        panic!("GT cross occurrence")
    };
    let energy = cross.report.as_ref().unwrap();
    assert!(energy.best_evaluated_energy_microkcal_per_mol.is_none());
    assert!(!energy.parameter_coverage_complete);
    assert!(energy.counts.pruned_unknown_prefixes > 0);
    assert!(!energy.missing_examples.is_empty());

    request
        .structures
        .as_mut()
        .unwrap()
        .conditions
        .temperature_milli_c = 60000;
    assert!(request.validate().is_err());
    let mut legacy = serde_json::to_value(&request).unwrap();
    legacy.as_object_mut().unwrap().remove("structures");
    assert!(serde_json::from_value::<Request>(legacy).is_err());
}

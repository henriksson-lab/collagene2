use super::*;
use crate::review::variants::reference::exchange;
use collagene_model::{Molecule, Topology};

const DNA: &str = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTT";
fn collection(rows: &str) -> exchange::Collection {
    let text = format!(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=32>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n{rows}"
    );
    exchange::Collection::import(
        text.as_bytes(),
        exchange::Format::Vcf,
        &exchange::Limits::default(),
    )
    .unwrap()
}
fn pair() -> exchange::Collection {
    collection(
        "chr1\t5\t.\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:7\nchr1\t9\t.\tG\tA\t.\tPASS\t.\tGT:PS\t0|1:7\n",
    )
}
fn inputs(c: &exchange::Collection) -> (Vec<crispr::ReferenceInput>, Request) {
    let molecule = Molecule::dna("Independent supplied reference", DNA, Topology::Linear).unwrap();
    let mapping = Mapping {
        id: "selected-reference".into(),
        reference_name: "chr1".into(),
        expected_reference_revision: molecule.revision(),
        source_start: 0,
    };
    let references = vec![crispr::ReferenceInput {
        id: mapping.id.clone(),
        molecule,
        build: Some("Declared test build".into()),
        accession: None,
    }];
    let request = Request {
        source_blake3: c.source_blake3().into(),
        mappings: vec![mapping],
        contexts: vec![ContextRequest::Phased {
            mapping_id: "selected-reference".into(),
            sample: "sample".into(),
            record_indices: vec![0, 1],
            policy: PhasePolicy::ExplicitPhaseSet,
        }],
        flank_bases: 32,
        guide: crispr::GuideOptions::default(),
        screening: crispr::OffTargetOptions::default(),
        limits: Limits::default(),
    };
    (references, request)
}
#[test]
fn two_phased_snvs_construct_each_declared_haplotype_once() {
    let c = pair();
    let (references, request) = inputs(&c);
    let report = assess(&c, &references, &request).unwrap();
    assert!(report.complete);
    assert!(report.work.queries_attempted > 0);
    assert_eq!(report.context_counts, [2]);
    assert_eq!(report.contexts[0].sequence, DNA);
    assert_eq!(
        report.contexts[1].sequence,
        "AAAATCCCAGGGTTTTAAAACCCCGGGGTTTT"
    );
    assert_eq!(
        report.contexts[1]
            .calls
            .iter()
            .map(|c| c.allele_index)
            .collect::<Vec<_>>(),
        [1, 1]
    );
    assert_eq!(report.contexts[1].replaced_reference[0].start, 4);
    assert_eq!(report.contexts[1].replaced_reference[1].start, 8);
    assert!(
        report.contexts[0]
            .segments
            .iter()
            .all(|s| matches!(s.origin, Origin::Reference { .. }))
    );
    report.validate_request(&references, &request).unwrap();
    assert!(!export(&report).unwrap().bytes.is_empty());
}
#[test]
fn missing_unphased_mixed_phase_and_unequal_ploidy_never_create_reference_calls() {
    for gt in ["0|.:7", "0/1:7", "0|1:8", "0:7"] {
        let c = collection(&format!(
            "chr1\t5\t.\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:7\nchr1\t9\t.\tG\tA\t.\tPASS\t.\tGT:PS\t{gt}\n"
        ));
        let (references, request) = inputs(&c);
        let report = assess(&c, &references, &request).unwrap();
        assert!(!report.complete);
        assert_eq!(report.unsupported_contexts, 1);
        assert!(report.contexts[0].sequence.is_empty());
        assert!(report.contexts[0].calls.is_empty());
    }
}
#[test]
fn implicit_phase_is_contig_local_and_requires_explicit_selected_policy() {
    let c = collection(
        "chr1\t5\t.\tC\tT\t.\tPASS\t.\tGT\t0|1\nchr1\t9\t.\tG\tA\t.\tPASS\t.\tGT\t0|1\n",
    );
    let (references, mut request) = inputs(&c);
    assert_eq!(
        assess(&c, &references, &request)
            .unwrap()
            .unsupported_contexts,
        1
    );
    if let ContextRequest::Phased { policy, .. } = &mut request.contexts[0] {
        *policy = PhasePolicy::AllowImplicitContigPhaseSet;
    }
    let report = assess(&c, &references, &request).unwrap();
    assert_eq!(report.assessed_contexts, 2);
    assert!(
        matches!(&report.contexts[1].phase, Some(PhaseIdentity::Implicit { contig, .. }) if contig == "chr1")
    );
}
#[test]
fn explicit_indel_replacement_does_not_invent_reference_coordinates() {
    let c = collection(
        "chr1\t5\t.\tCC\tC\t.\tPASS\t.\tGT:PS\t0|1:7\nchr1\t9\t.\tG\tGAT\t.\tPASS\t.\tGT:PS\t0|1:7\n",
    );
    let (references, request) = inputs(&c);
    let report = assess(&c, &references, &request).unwrap();
    let context = &report.contexts[1];
    assert_eq!(context.sequence, "AAAACCCGATGGGTTTTAAAACCCCGGGGTTTT");
    assert_eq!(
        context.replaced_reference[0],
        ReplacedReferenceSpan {
            record_index: 0,
            start: 4,
            end: 6,
            alternative_length: 1
        }
    );
    let inserted = context
        .segments
        .iter()
        .find(|s| {
            matches!(
                s.origin,
                Origin::Replacement {
                    record_index: 1,
                    ..
                }
            )
        })
        .unwrap();
    assert_eq!(&context.sequence[inserted.start..inserted.end], "GAT");
    // The shared VCF anchor remains literal ALT coordinates, not claimed ancestry.
    assert_eq!(inserted.end - inserted.start, 3);
}
#[test]
fn actual_comparison_allowance_is_shared_across_contexts() {
    let c = pair();
    let (references, mut request) = inputs(&c);
    request.limits.max_comparisons = 1;
    let report = assess(&c, &references, &request).unwrap();
    assert!(!report.complete);
    assert_eq!(
        report.work.actual_comparisons + report.work.error_reserved_comparisons,
        1
    );
    assert!(matches!(
        report.contexts[1].state,
        ContextState::Limited { .. }
    ));
    let mut forged = report.clone();
    forged.work.actual_comparisons += 1;
    forged.seal().unwrap();
    assert!(forged.validate_binding(&report.context_revision).is_err());
}
#[test]
fn source_identity_and_retained_completeness_cannot_be_silently_relabeled() {
    let c = pair();
    let (references, request) = inputs(&c);
    let report = assess(&c, &references, &request).unwrap();
    let mut changed = references.clone();
    changed[0].molecule.name = "A distinct supplied document".into();
    assert!(report.validate_request(&changed, &request).is_err());
    let mut forged = report.clone();
    forged.screenings.clear();
    forged.complete = true;
    forged.limits.clear();
    forged.seal().unwrap();
    assert!(report.work.queries_attempted > 0);
    assert!(forged.validate_binding(&report.context_revision).is_err());
    let mut narrowed = report.clone();
    narrowed.request.flank_bases = 0;
    narrowed.context_revision =
        hash(&(ENGINE_VERSION, &narrowed.sources, &narrowed.request)).unwrap();
    narrowed.seal().unwrap();
    assert!(
        narrowed
            .validate_binding(&narrowed.context_revision)
            .is_err()
    );
}
#[test]
fn binary_private_collection_assessment_and_export_preserve_exact_binding() {
    use crate::protocol::{
        request::Request as WireRequest,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
        session::AnalysisSession,
    };
    use crate::review::variants::session::{self, FileFormat};
    let c = pair();
    let (references, request) = inputs(&c);
    let bytes = c.original_bytes().to_vec();
    let mut session = AnalysisSession::default();
    let prepare = WireRequest {
        id: 1,
        revision: session::prepare_revision(&bytes, FileFormat::Vcf).unwrap(),
        job: AnalysisJob::PrepareVariants {
            bytes,
            format: FileFormat::Vcf,
        },
    };
    let prepared = session.process_request(&prepare.encode().unwrap()).unwrap();
    assert!(matches!(
        Response::decode(&prepared).unwrap().result,
        AnalysisResult::VariantsPrepared(_)
    ));
    let context = revision(&references, &request).unwrap();
    let wire = WireRequest {
        id: 2,
        revision: context,
        job: AnalysisJob::AssessVariantGuideBatch {
            references: references.clone(),
            request: request.clone(),
        },
    };
    let encoded = wire.encode().unwrap();
    assert!(crate::protocol::execution::process_request(&encoded).is_err());
    let response = Response::decode(&session.process_request(&encoded).unwrap()).unwrap();
    let AnalysisResult::VariantGuideBatch(report) = response.result else {
        panic!("wrong typed result")
    };
    report.validate_request(&references, &request).unwrap();
    let output = WireRequest {
        id: 3,
        revision: export_revision(&report).unwrap(),
        job: AnalysisJob::ExportVariantGuideBatch { report },
    };
    let response =
        Response::decode(&session.process_request(&output.encode().unwrap()).unwrap()).unwrap();
    let AnalysisResult::VariantGuideBatchExport(exported) = response.result else {
        panic!("wrong export result")
    };
    exported.validate_binding(&output.revision).unwrap();
    let mut stale = wire;
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
}
#[test]
fn occurrence_cap_retains_exact_omission_count_and_never_claims_completeness() {
    let c = pair();
    let (references, mut request) = inputs(&c);
    request.limits.max_contexts = 1;
    let report = assess(&c, &references, &request).unwrap();
    assert_eq!(report.expected_context_occurrences, 2);
    assert_eq!(report.emitted_contexts, 1);
    assert_eq!(report.omitted_context_occurrences, 1);
    assert!(!report.complete);
    report.validate_request(&references, &request).unwrap();
}
#[test]
fn explicit_supplied_window_origin_preserves_global_coordinates_without_padding() {
    let c = pair();
    let text = std::str::from_utf8(c.original_bytes())
        .unwrap()
        .replace("length=32", "length=200")
        .replace("chr1\t5\t", "chr1\t105\t")
        .replace("chr1\t9\t", "chr1\t109\t");
    let c = exchange::Collection::import(
        text.as_bytes(),
        exchange::Format::Vcf,
        &exchange::Limits::default(),
    )
    .unwrap();
    let (references, mut request) = inputs(&c);
    request.mappings[0].source_start = 100;
    let report = assess(&c, &references, &request).unwrap();
    assert_eq!(
        report.contexts[1].sequence,
        "AAAATCCCAGGGTTTTAAAACCCCGGGGTTTT"
    );
    assert_eq!(report.contexts[1].reference_start, Some(100));
    assert_eq!(report.contexts[1].reference_end, Some(132));
    assert_eq!(report.contexts[1].replaced_reference[0].start, 104);
    request.mappings[0].source_start = 96;
    assert_eq!(
        assess(&c, &references, &request)
            .unwrap()
            .unsupported_contexts,
        1
    );
}
#[test]
fn symbolic_and_overlapping_records_are_typed_unsupported_not_phantom_haplotypes() {
    for rows in [
        "chr1\t5\t.\tC\t*\t.\tPASS\t.\tGT:PS\t0|1:7\nchr1\t9\t.\tG\tA\t.\tPASS\t.\tGT:PS\t0|1:7\n",
        "chr1\t5\t.\tCC\tT\t.\tPASS\t.\tGT:PS\t0|1:7\nchr1\t6\t.\tC\tA\t.\tPASS\t.\tGT:PS\t0|1:7\n",
    ] {
        let c = collection(rows);
        let (references, request) = inputs(&c);
        let report = assess(&c, &references, &request).unwrap();
        assert_eq!(report.unsupported_contexts, 1);
        assert!(!report.complete);
        assert!(report.contexts[0].sequence.is_empty());
    }
}
#[test]
fn repeated_record_lookup_and_total_base_admission_are_separate_from_comparisons() {
    let c = pair();
    let (references, mut request) = inputs(&c);
    request.limits.max_record_admission_bytes = c.record_byte_limit() - 1;
    let report = assess(&c, &references, &request).unwrap();
    assert!(!report.complete);
    assert_eq!(report.limited_contexts, 1);
    assert_eq!(report.work.actual_comparisons, 0);
    assert_eq!(report.work.allele_base_admission, 0);
    assert_eq!(report.work.record_admission_bytes, 0);
    request.limits.max_record_admission_bytes = 64 << 20;
    request.limits.max_total_bases = 70;
    let report = assess(&c, &references, &request).unwrap();
    assert!(
        report.work.constructed_bases
            + report.work.allele_base_admission
            + report.work.screening_reference_bases
            <= 70
    );
    report.validate_request(&references, &request).unwrap();
}

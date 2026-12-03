use super::*;
use crate::documents::history::{
    DocumentHistory,
    transition::{AnalysisOrigin, AnalysisProducer},
};
use collagene_model::Topology;

fn fixture(
    dna: &str,
    topology: Topology,
    location: Location,
    options: TranslationOptions,
) -> (Workspace, Request) {
    let molecule = Molecule::dna("template", dna, topology).unwrap();
    fixture_selection(
        molecule,
        super::super::Selection::Region { location, options },
    )
}
fn fixture_selection(
    molecule: Molecule,
    selection: super::super::Selection,
) -> (Workspace, Request) {
    let source = DocumentHistory::new("dna", molecule.clone()).unwrap();
    let binding = EventBinding {
        document_id: source.id.clone(),
        event_id: source.head_event().into(),
        revision: source.head_revision().into(),
    };
    let outputs = super::super::prepare(
        &super::super::Request {
            source: molecule.clone(),
            selection,
        },
        "translated",
    )
    .unwrap();
    let protein = retain_origin(&outputs, &binding).unwrap();
    let product = source
        .derive_event(
            &binding.event_id,
            "protein",
            protein.clone(),
            "Computed translation",
            AnalysisOrigin::preview(AnalysisProducer::Translation, protein.revision()),
        )
        .unwrap();
    let protein_binding = EventBinding {
        document_id: product.id.clone(),
        event_id: product.head_event().into(),
        revision: product.head_revision().into(),
    };
    let mut workspace = Workspace::from_documents("linked", vec![molecule], 0).unwrap();
    workspace.documents.clear();
    workspace.revisions.clear();
    workspace.history.clear();
    workspace.active_document = "protein".into();
    source.contribute(&mut workspace).unwrap();
    product.contribute(&mut workspace).unwrap();
    let request = Request {
        protein: protein_binding,
        intervals: vec![ProteinInterval {
            start: 0,
            end: protein.sequence.len(),
        }],
        limits: Limits::default(),
    };
    (workspace, request)
}

#[test]
fn forward_frame_and_export_follow_actual_retained_codons() {
    let options = TranslationOptions {
        frame: 1,
        ..Default::default()
    };
    let (workspace, request) =
        fixture("CATGGCTT", Topology::Linear, Location::range(0, 8), options);
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(
        report.intervals[0]
            .codons
            .iter()
            .map(|row| row.amino_acid)
            .collect::<String>(),
        "MA"
    );
    assert_eq!(
        report.intervals[0].codons[0]
            .calls
            .iter()
            .map(|call| call.source_index)
            .collect::<Vec<_>>(),
        [1, 2, 3]
    );
    assert_eq!(report.trailing_bases, 1);
    assert_eq!(report.source_spans().unwrap(), vec![(1, 7)]);
    report.validate_request(&workspace, &request).unwrap();
    let fasta = export(&workspace, &request, Format::NucleotideFasta).unwrap();
    let text = std::str::from_utf8(&fasta.bytes).unwrap();
    assert!(text.starts_with('>'));
    assert!(text.ends_with("ATGGCT\n"));
    fasta
        .validate_request(&workspace, &request, Format::NucleotideFasta)
        .unwrap();
}

#[test]
fn reverse_join_and_origin_paths_preserve_literal_source_coordinates() {
    let (workspace, request) = fixture(
        "AGCCAT",
        Topology::Linear,
        Location::Complement(Box::new(Location::Join(vec![
            Location::range(0, 3),
            Location::range(3, 6),
        ]))),
        TranslationOptions::default(),
    );
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(
        report.intervals[0]
            .codons
            .iter()
            .map(|row| row.amino_acid)
            .collect::<String>(),
        "MA"
    );
    assert_eq!(report.intervals[0].codons[0].codon, "ATG");
    assert_eq!(
        report.intervals[0].codons[0]
            .calls
            .iter()
            .map(|call| (call.source_index, call.reverse))
            .collect::<Vec<_>>(),
        [(5, true), (4, true), (3, true)]
    );
    let (workspace, request) = fixture(
        "GCTATG",
        Topology::Circular,
        Location::Join(vec![Location::range(3, 6), Location::range(0, 3)]),
        TranslationOptions::default(),
    );
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(report.intervals[0].codons[0].codon, "ATG");
    assert_eq!(report.intervals[0].codons[1].calls[0].source_index, 0);
    report.validate_request(&workspace, &request).unwrap();
}

#[test]
fn metadata_only_import_and_repeated_source_paths_do_not_grant_mapping() {
    let (mut workspace, request) = fixture(
        "ATGGCT",
        Topology::Linear,
        Location::range(0, 6),
        TranslationOptions::default(),
    );
    let protein = workspace.revisions[&request.protein.revision].clone();
    let imported = DocumentHistory::new("imported", protein).unwrap();
    let binding = EventBinding {
        document_id: imported.id.clone(),
        event_id: imported.head_event().into(),
        revision: imported.head_revision().into(),
    };
    imported.contribute(&mut workspace).unwrap();
    let imported_request = Request {
        protein: binding,
        ..request.clone()
    };
    assert!(inspect(&workspace, &imported_request).is_err());
    let mut histories = DocumentHistory::restore_all(&workspace).unwrap();
    let current = histories
        .iter_mut()
        .find(|history| history.id == "protein")
        .unwrap();
    current
        .commit(
            vec![
                crate::documents::reference_edit::Operation::ReplaceSequence {
                    start: 0,
                    end: 1,
                    replacement: "V".into(),
                },
            ],
            "Edited protein call",
        )
        .unwrap();
    let edited_request = Request {
        protein: current.binding(),
        ..request.clone()
    };
    workspace.documents.clear();
    workspace.history.clear();
    workspace.revisions.clear();
    for history in histories {
        history.contribute(&mut workspace).unwrap();
    }
    assert!(inspect(&workspace, &edited_request).is_err());

    let (workspace, request) = fixture(
        "ATG",
        Topology::Linear,
        Location::Join(vec![Location::range(0, 3), Location::range(0, 3)]),
        TranslationOptions::default(),
    );
    assert!(inspect(&workspace, &request).is_err());
}

#[test]
fn stale_interval_and_forged_coordinate_refuse_without_translation_authority() {
    let (workspace, mut request) = fixture(
        "ATGGCT",
        Topology::Linear,
        Location::range(0, 6),
        TranslationOptions::default(),
    );
    let mut report = inspect(&workspace, &request).unwrap();
    report.intervals[0].codons[0].calls[0].source_index = 1;
    assert!(report.validate_binding(&report.context_revision).is_err());
    request.intervals[0].end = 3;
    assert!(revision(&workspace, &request).is_err());
    request.intervals[0].end = 2;
    request.limits.max_mapped_residues = 1;
    assert!(matches!(
        inspect(&workspace, &request),
        Err(Error::TooLarge)
    ));
}

#[test]
fn cds_omitted_terminal_stop_and_recoded_initiator_retain_actual_calls() {
    let mut source = Molecule::dna("CDS", "GTGGCTTAA", Topology::Linear).unwrap();
    source.features.push(collagene_model::Feature {
        kind: "CDS".into(),
        location: Location::range(0, 9),
        qualifiers: vec![("transl_table".into(), Some("11".into()))],
        needs_review: false,
    });
    let (workspace, request) =
        fixture_selection(source, super::super::Selection::Cds { feature_index: 0 });
    let report = inspect(&workspace, &request).unwrap();
    assert_eq!(report.protein_length, 2);
    assert!(report.terminal_stop_omitted);
    assert!(report.initiator_methionine_applied);
    assert_eq!(report.intervals[0].codons[0].amino_acid, 'M');
    assert_eq!(report.intervals[0].codons[0].codon, "GTG");
    assert!(report.intervals[0].codons[0].initiator_recoded);
    report.validate_request(&workspace, &request).unwrap();
}

#[test]
fn actual_worker_roundtrip_binds_current_frame_and_literal_selectors() {
    use crate::protocol::{
        request::Request as WireRequest,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    };
    let (workspace, request) = fixture(
        "ATGGCT",
        Topology::Linear,
        Location::range(0, 6),
        TranslationOptions::default(),
    );
    let revision = revision(&workspace, &request).unwrap();
    let wire = WireRequest {
        id: 7,
        revision: revision.clone(),
        job: AnalysisJob::InspectLinkedTranslation {
            workspace: workspace.clone(),
            request: request.clone(),
        },
    };
    let frame = wire.encode().unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&frame[42..]).unwrap();
    assert_eq!(selector, 238);
    let response_bytes = crate::protocol::execution::process_request(&frame).unwrap();
    let session_response = crate::protocol::session::AnalysisSession::default()
        .process_request(&frame)
        .unwrap();
    assert_eq!(response_bytes, session_response);
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&response_bytes[42..]).unwrap();
    assert_eq!(selector, 225);
    let response = Response::decode(&response_bytes).unwrap();
    let AnalysisResult::LinkedTranslation(report) = response.result else {
        panic!("wrong reply");
    };
    assert_eq!(report.intervals[0].codons[0].codon, "ATG");
    let stale = WireRequest {
        revision: "0".repeat(64),
        ..wire
    };
    assert!(
        stale
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
    let raw = crate::protocol::envelope::encode(b"CGQ\0", &stale).unwrap();
    assert!(crate::protocol::execution::process_request(&raw).is_err());
    let export_revision = export_revision(&workspace, &request, Format::CodonsTsv).unwrap();
    let wire = WireRequest {
        id: 8,
        revision: export_revision,
        job: AnalysisJob::ExportLinkedTranslation {
            workspace,
            request,
            format: Format::CodonsTsv,
        },
    };
    let frame = wire.encode().unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&frame[42..]).unwrap();
    assert_eq!(selector, 239);
    let response = crate::protocol::execution::process_request(&frame).unwrap();
    let ((_, _, selector), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&response[42..]).unwrap();
    assert_eq!(selector, 226);
    let response = Response::decode(&response).unwrap();
    assert!(matches!(
        response.result,
        AnalysisResult::LinkedTranslationExport(_)
    ));
}

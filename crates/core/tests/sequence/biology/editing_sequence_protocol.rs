//! Connected binary worker contracts for source-bound prime and array design.
use collagene_core::{
    protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
    },
    sequence::{
        crispr::{
            self, ReferenceBorrow, ReferenceInput, arrays,
            design_export::{DesignKind, ExportFormat},
            prime_editing,
        },
        literal_edit::Edit,
        template::GuideBinding,
    },
};
use collagene_model::{Molecule, Topology};

fn selected(molecule: &Molecule, options: crispr::GuideOptions, first: usize) -> GuideBinding {
    let candidate = crispr::design_guides(molecule, &options)
        .unwrap()
        .candidates
        .into_iter()
        .find(|candidate| !candidate.reverse && candidate.guide_positions.first() == Some(&first))
        .expect("actual guide in the independently specified literal source");
    GuideBinding { options, candidate }
}

fn roundtrip(id: u32, revision: &str, job: AnalysisJob) -> Response {
    let request = Request {
        id,
        revision: revision.into(),
        job,
    };
    let encoded = request.encode().unwrap();
    assert_eq!(&encoded[..4], b"CGQ\0");
    assert_eq!(&encoded[4..6], &WORKER_SCHEMA_VERSION.to_le_bytes());
    let reply = process_request(&encoded).unwrap();
    let response = Response::decode(&reply).unwrap();
    assert_eq!(response.id, id);
    assert_eq!(response.revision, revision);
    response
}

#[test]
fn prime_assess_and_export_roundtrip_through_actual_binary_worker() {
    let source = Molecule::dna(
        "original source",
        "ACGTACGTACGTACGTACGTTGGAACCGGTTAACC",
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna(
        "independently authored target",
        "ACGTACGTACGTACGTACGTAGGAACCGGTTAACC",
        Topology::Linear,
    )
    .unwrap();
    let request = prime_editing::Request {
        source_revision: source.revision(),
        intended_target_revision: target.revision(),
        guide: selected(&source, crispr::GuideOptions::default(), 0),
        profile: prime_editing::profiles().unwrap().remove(0).pin,
        edit: Edit {
            start: 20,
            delete_length: 1,
            replacement: "A".into(),
        },
        pbs_length: 8,
        rtt_length: 10,
        post_edit_homology: 5,
        limits: prime_editing::Limits::default(),
    };
    let context = prime_editing::revision(&source, &target, &request).unwrap();
    let response = roundtrip(
        234,
        &context,
        AnalysisJob::AssessPrimeEdit {
            source: source.clone(),
            target: target.clone(),
            request: request.clone(),
        },
    );
    let AnalysisResult::PrimeEdit(report) = response.result else {
        panic!("expected typed prime assessment");
    };
    report.validate_request(&source, &target, &request).unwrap();
    assert!(report.checks.intended_target_matches);
    assert_eq!(report.context_revision, context);
    let format = ExportFormat::RnaFasta;
    let export_context =
        prime_editing::export_revision(&source, &target, &request, format).unwrap();
    assert_ne!(export_context, context);
    let response = roundtrip(
        235,
        &export_context,
        AnalysisJob::ExportPrimeEdit {
            source,
            target,
            request,
            format,
        },
    );
    let AnalysisResult::PrimeEditExport(export) = response.result else {
        panic!("expected typed prime export");
    };
    export.validate_binding(&export_context).unwrap();
    assert_eq!(export.kind, DesignKind::PrimeGuide);
    assert_eq!(export.format, format);
    assert_eq!(export.report_revision, report.report_revision);
    let fasta = String::from_utf8(export.bytes).unwrap();
    let sequence = fasta.lines().skip(1).collect::<String>();
    assert_eq!(sequence, report.rna);
    assert!(sequence.contains('U'));
    assert!(!sequence.contains('T'));
}

#[test]
fn ordered_array_assess_and_export_roundtrip_through_actual_binary_worker() {
    let source = Molecule::dna(
        "explicit array guide reference",
        "TTTAACGTACGTACGTACGTACGTACG",
        Topology::Linear,
    )
    .unwrap();
    let guide = selected(
        &source,
        crispr::GuideOptions {
            profile: crispr::cas12a(),
            ..Default::default()
        },
        4,
    );
    let sources = vec![ReferenceInput {
        id: "explicit-source-role".into(),
        molecule: source.clone(),
        build: None,
        accession: None,
    }];
    let request = arrays::Request {
        profile: arrays::profiles().unwrap().remove(0).pin,
        guides: ["first-use", "same-guide-second-use"]
            .into_iter()
            .map(|id| arrays::BoundGuide {
                occurrence_id: id.into(),
                source_id: "explicit-source-role".into(),
                source_revision: source.revision(),
                guide: guide.clone(),
            })
            .collect(),
        limits: arrays::Limits::default(),
    };
    let borrowed = [ReferenceBorrow {
        id: &sources[0].id,
        molecule: &sources[0].molecule,
        build: None,
        accession: None,
    }];
    let context = arrays::revision(&borrowed, &request).unwrap();
    let response = roundtrip(
        236,
        &context,
        AnalysisJob::AssessCrisprArray {
            sources: sources.clone(),
            request: request.clone(),
        },
    );
    let AnalysisResult::CrisprArray(report) = response.result else {
        panic!("expected typed ordered array assessment");
    };
    report.validate_request(&borrowed, &request).unwrap();
    assert_eq!(report.context_revision, context);
    assert_eq!(report.rows.len(), 2);
    assert_eq!(report.rows[1].occurrence_id, "same-guide-second-use");
    let output = report
        .output
        .as_ref()
        .expect("both exact guide occurrences retained");
    let format = ExportFormat::DnaFasta;
    let export_context = arrays::export_revision(&borrowed, &request, format).unwrap();
    assert_ne!(export_context, context);
    let response = roundtrip(
        237,
        &export_context,
        AnalysisJob::ExportCrisprArray {
            sources,
            request,
            format,
        },
    );
    let AnalysisResult::CrisprArrayExport(export) = response.result else {
        panic!("expected typed array export");
    };
    export.validate_binding(&export_context).unwrap();
    assert_eq!(export.kind, DesignKind::CrisprArray);
    assert_eq!(export.format, format);
    assert_eq!(export.report_revision, report.report_revision);
    let fasta = String::from_utf8(export.bytes).unwrap();
    assert_eq!(
        fasta.lines().skip(1).collect::<String>(),
        output.dna_encoding
    );
    assert_eq!(output.components.len(), 4);
}

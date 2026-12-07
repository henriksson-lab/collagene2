//! Original project bytes have one owner; standalone documents carry their closure.
use collagene_core::{
    formats::original::{self, source},
    planning::workflow::{self, AssessmentStatus, Workflow},
    protocol::{self, document::NativeDocument},
};
use collagene_model::{Error, Molecule, Topology};

fn record(name: &str, upper: &str, lower: &str) -> String {
    format!("<oneseq><sequence name='{name}' su='{upper}' sl='{lower}' circular='false'/></oneseq>")
}

fn source_record() -> String {
    let upper = "ACGTTGCAAGTCGATCGTAGCTAGGATCCGATATCGACTGACCTGTAGCCGTTACAAGGGCTGA";
    let lower: String = upper
        .bytes()
        .map(|base| collagene_model::complement(base, collagene_model::Alphabet::Dna) as char)
        .collect();
    record("Original source", upper, &lower)
}

/// A separately written current envelope allows invalid package admission tests
/// to reach the loader without the save-side checks rejecting their fixtures.
fn encoded(document: &NativeDocument) -> Vec<u8> {
    let payload = postcard::to_allocvec(document).unwrap();
    let mut bytes = b"CG2\0".to_vec();
    bytes.extend_from_slice(&2u16.to_le_bytes());
    bytes.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    bytes.extend_from_slice(blake3::hash(&payload).as_bytes());
    bytes.extend(payload);
    bytes
}

#[test]
fn multi_record_project_retains_one_original_and_distinct_record_bindings() {
    let upper = "ACGT".repeat(1024);
    let lower = "TGCA".repeat(1024);
    let mut xml = String::from("<madgene>");
    for index in 0..64 {
        xml.push_str(&record(&format!("record-{index}"), &upper, &lower));
    }
    xml.push_str("</madgene>");
    // Per-record embedded copies would exceed the report budget even before
    // sequence/metadata overhead. The source package itself fits comfortably.
    assert!(xml.len().div_ceil(3) * 4 * 64 > collagene_core::formats::sequence::MAX_IMPORT_BYTES);
    let report = original::import_collagene_xml(xml.as_bytes()).unwrap();
    report.validate_bounds().unwrap();
    assert_eq!(report.molecules.len(), 64);
    assert_eq!(report.sources.len(), 1);
    assert_eq!(
        report
            .sources
            .values()
            .map(|file| file.bytes.len())
            .sum::<usize>(),
        xml.len()
    );
    let hash = blake3::hash(xml.as_bytes()).to_hex().to_string();
    for (index, molecule) in report.molecules.iter().enumerate() {
        assert_eq!(molecule.metadata[original::SOURCE_HASH_KEY], hash);
        assert_eq!(
            molecule.metadata[source::RECORD_INDEX_KEY],
            index.to_string()
        );
        assert!(!molecule.metadata.contains_key("legacy:original_base64"));
        assert_eq!(
            original::original_legacy_bytes(molecule, &report.sources).unwrap(),
            xml.as_bytes()
        );
    }
}

#[test]
fn standalone_native_document_preserves_only_its_required_original() {
    let xml = source_record();
    let report = original::import_collagene_xml(xml.as_bytes()).unwrap();
    let molecule = report.molecules[0].clone();
    protocol::validate_document(&molecule).unwrap();
    assert!(protocol::save_document(&molecule).is_err());
    let mut available = report.sources;
    let private = b"Unrelated original file with private information";
    available.extend(source::package(private));
    let bytes = NativeDocument::save(&molecule, &available).unwrap();
    assert_eq!(&bytes[4..6], &2u16.to_le_bytes());
    let reopened = NativeDocument::load(&bytes).unwrap();
    assert_eq!(reopened.molecule, molecule);
    assert_eq!(reopened.sources.len(), 1);
    assert!(
        !reopened
            .sources
            .contains_key(blake3::hash(private).to_hex().as_str())
    );
    assert_eq!(
        original::original_legacy_bytes(&reopened.molecule, &reopened.sources).unwrap(),
        xml.as_bytes()
    );
    let mut obsolete = bytes;
    obsolete[4..6].copy_from_slice(&1u16.to_le_bytes());
    assert!(matches!(
        NativeDocument::load(&obsolete),
        Err(Error::Unsupported(_))
    ));
    let plain = Molecule::dna("Plain", "ACGT", Topology::Linear).unwrap();
    let plain = NativeDocument::load(&protocol::save_document(&plain).unwrap()).unwrap();
    assert!(plain.sources.is_empty());
}

#[test]
fn standalone_loader_refuses_missing_tampered_and_unrelated_source_packages() {
    let xml = source_record();
    let report = original::import_collagene_xml(xml.as_bytes()).unwrap();
    let document = NativeDocument {
        molecule: report.molecules[0].clone(),
        sources: report.sources,
    };
    let mut missing = document.clone();
    missing.sources.clear();
    assert!(NativeDocument::load(&encoded(&missing)).is_err());
    let mut tampered = document.clone();
    tampered.sources.values_mut().next().unwrap().bytes[0] ^= 1;
    assert!(NativeDocument::load(&encoded(&tampered)).is_err());
    let mut unrelated = document;
    unrelated
        .sources
        .extend(source::package(b"Other private source"));
    assert!(NativeDocument::load(&encoded(&unrelated)).is_err());
}

#[test]
fn scientific_reconstruction_does_not_require_original_file_bytes() {
    let xml = source_record();
    let mut report = original::import_collagene_xml(xml.as_bytes()).unwrap();
    let source = report.molecules.remove(0);
    drop(report);
    let mut workflow = Workflow::new("Source-referenced PCR".into());
    workflow.builder = None;
    workflow
        .capture(&source, "document".into(), "event".into(), None, false)
        .unwrap();
    let pcr = workflow
        .default_pcr(&workflow.components[0].id, false, "", "")
        .unwrap();
    workflow.plan.steps.push(pcr);
    let result = workflow::resolve(workflow).unwrap();
    assert_eq!(
        result.assessment.status,
        AssessmentStatus::ProductCalculated,
        "{}",
        result.assessment.detail
    );
    assert_eq!(result.assessment.product.unwrap().sequence, source.sequence);
}

#[test]
fn foreign_original_exports_require_the_exact_retained_package() {
    use collagene_core::formats::{
        benchling, geneious,
        sequence::file_service::{ExportProfile, ExportRequest, OriginalKind},
    };
    let benchling = br#"{"dnaSequences":[{"id":"seq_one","name":"One","bases":"ACGT","length":4,"isCircular":false,"annotations":[]},{"id":"seq_two","name":"Two","bases":"TTAA","length":4,"isCircular":false,"annotations":[]}]}"#;
    let geneious = include_bytes!("../../../../../fixtures/geneious-publication-scope.geneious");
    for (report, kind, expected) in [
        (
            benchling::import_api_v2(benchling).unwrap(),
            OriginalKind::Benchling,
            benchling.as_slice(),
        ),
        (
            geneious::try_import(geneious).unwrap().unwrap(),
            OriginalKind::Geneious,
            geneious.as_slice(),
        ),
    ] {
        assert_eq!(report.sources.len(), 1);
        for molecule in report.molecules {
            let mut request = ExportRequest {
                molecule,
                profile: ExportProfile::Original(kind),
                sources: report.sources.clone(),
            };
            let artifact = request.execute().unwrap();
            assert_eq!(artifact.bytes, expected);
            let native = NativeDocument::save(&request.molecule, &request.sources).unwrap();
            let reopened = NativeDocument::load(&native).unwrap();
            assert_eq!(reopened.sources.len(), 1);
            request.sources.clear();
            assert!(request.execute().is_err());
            request.sources = report.sources.clone();
            request
                .sources
                .extend(source::package(b"Other private source"));
            assert!(request.execute().is_err());
        }
    }
}

//! Original synthetic field fixtures, not redistributed vendor tutorial files.
mod admission;
mod migration;

use std::io::Write;
const DEFAULT: &str =
    "com.biomatters.geneious.publicapi.implementations.sequence.DefaultNucleotideSequence";
const GENBANK: &str = "com.biomatters.plugins.ncbi.documents.GenBankNucleotideSequence";
fn record(class: &str, name: &str, dna: &str, topology: &str, annotations: &str) -> String {
    format!(
        r#"<geneiousDocument class="{class}" version="1.3-11" geneiousVersion="10.0.5" isReferenceOnly="false"><fields><molType>DNA</molType><sequence_length>{}</sequence_length><topology>{topology}</topology><sequence_residues>TTTT</sequence_residues></fields><originalElement><XMLSerialisableRootElement><name>{name}</name><description>Original synthetic test</description><charSequence>{dna}</charSequence><sequenceAnnotations>{annotations}</sequenceAnnotations></XMLSerialisableRootElement></originalElement></geneiousDocument>"#,
        dna.len()
    )
}
fn xml(records: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?><geneious version="10.0.5">{records}</geneious>"#
    )
}
fn archive(name: &str, xml: &str, deflate: bool, descriptor: bool) -> Vec<u8> {
    // Independently authored literal ZIP framing; compression is the standard codec.
    let payload = if deflate {
        let mut encoder =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(xml.as_bytes()).unwrap();
        encoder.finish().unwrap()
    } else {
        xml.as_bytes().to_vec()
    };
    let crc = crc32fast::hash(xml.as_bytes());
    let flags = 0x800u16 | if descriptor { 8 } else { 0 };
    let method = if deflate { 8u16 } else { 0 };
    let mut b = b"PK\x03\x04".to_vec();
    for n in [20u16, flags, method, 0, 0] {
        b.extend(n.to_le_bytes());
    }
    for n in if descriptor {
        [0; 3]
    } else {
        [crc, payload.len() as u32, xml.len() as u32]
    } {
        b.extend(n.to_le_bytes());
    }
    b.extend((name.len() as u16).to_le_bytes());
    b.extend(0u16.to_le_bytes());
    b.extend(name.as_bytes());
    b.extend(&payload);
    if descriptor {
        b.extend(b"PK\x07\x08");
        for n in [crc, payload.len() as u32, xml.len() as u32] {
            b.extend(n.to_le_bytes());
        }
    }
    let offset = b.len() as u32;
    b.extend(b"PK\x01\x02");
    for n in [20u16, 20, flags, method, 0, 0] {
        b.extend(n.to_le_bytes());
    }
    for n in [crc, payload.len() as u32, xml.len() as u32] {
        b.extend(n.to_le_bytes());
    }
    for n in [name.len() as u16, 0, 0, 0, 0] {
        b.extend(n.to_le_bytes());
    }
    for n in [0u32, 0] {
        b.extend(n.to_le_bytes());
    }
    b.extend(name.as_bytes());
    let size = b.len() as u32 - offset;
    b.extend(b"PK\x05\x06");
    for n in [0u16, 0, 1, 1] {
        b.extend(n.to_le_bytes());
    }
    b.extend(size.to_le_bytes());
    b.extend(offset.to_le_bytes());
    b.extend(0u16.to_le_bytes());
    b
}

#[test]
fn full_sequence_classes_topology_and_exact_original_survive_native_reopen_and_edits() {
    use collagene_core::formats::{geneious, sequence};
    use collagene_model::Topology;
    let long = "ACGT".repeat(151);
    let operation = r#"<geneiousDocument class="com.biomatters.geneious.publicapi.documents.OperationRecordDocument" isReferenceOnly="true"><originalElement><fakeProduct>TTTT</fakeProduct></originalElement></geneiousDocument>"#;
    let records = format!(
        "{operation}{}{}",
        record(GENBANK, "circle", &long, "circular", ""),
        record(DEFAULT, "linear", "aCgTRYN", "linear", "")
    );
    for deflate in [false, true] {
        for descriptor in [false, true] {
            let bytes = archive("synthetic.geneious", &xml(&records), deflate, descriptor);
            let report = sequence::import_bytes(&bytes).unwrap();
            assert_eq!(report.molecules.len(), 2);
            assert_eq!(report.molecules[0].sequence.as_str(), long);
            assert_eq!(report.molecules[0].topology, Topology::Circular);
            assert_eq!(report.molecules[1].sequence.as_str(), "ACGTRYN");
            assert_eq!(report.molecules[1].topology, Topology::Linear);
            assert!(
                report
                    .warnings
                    .iter()
                    .any(|w| w.contains("1 unsupported/reference-only"))
            );
            for molecule in &report.molecules {
                assert!(
                    !molecule
                        .metadata
                        .contains_key("source:geneious:object_inventory")
                );
                let package = collagene_core::protocol::document::NativeDocument::load(
                    &collagene_core::protocol::document::NativeDocument::save(
                        molecule,
                        &report.sources,
                    )
                    .unwrap(),
                )
                .unwrap();
                let reopened = package.molecule;
                assert_eq!(
                    geneious::original_geneious_bytes(&reopened, &package.sources).unwrap(),
                    bytes
                );
                let edited = reopened.replace(0, 1, "T").unwrap();
                assert_eq!(
                    geneious::original_geneious_bytes(&edited, &package.sources).unwrap(),
                    bytes
                );
                let mut files = package.sources.clone();
                files.values_mut().next().unwrap().bytes[0] ^= 1;
                assert!(geneious::original_geneious_bytes(&reopened, &files).is_err());
                let unrelated = b">not-a-container\nACGT\n";
                let files = collagene_core::formats::original::source::package(unrelated);
                let mut forged = reopened.clone();
                collagene_core::formats::original::source::attach(
                    &mut forged,
                    blake3::hash(unrelated).to_hex().as_str(),
                    collagene_core::formats::original::source::Format::Geneious,
                    0,
                )
                .unwrap();
                assert!(geneious::original_geneious_bytes(&forged, &files).is_err());
            }
        }
    }
}
#[test]
fn ordered_reverse_compound_and_fuzzy_intervals_preserve_actual_calls_and_qualifiers() {
    use collagene_core::formats::sequence;
    use collagene_model::Location;
    let annotations = r#"<annotation><description>joined reverse</description><type>CDS</type><intervals><interval><minimumIndex>9</minimumIndex><maximumIndex>12</maximumIndex><direction>rightToLeft</direction></interval><interval><minimumIndex>1</minimumIndex><maximumIndex>4</maximumIndex><direction>rightToLeft</direction></interval></intervals><qualifiers><qualifier><name>note</name><value>first</value></qualifier><qualifier><name>note</name><value>second</value></qualifier><qualifier><name>annotation_merge:contributions</name><value>external, not a native ledger</value></qualifier></qualifiers></annotation><annotation><description>partial</description><type>gene</type><intervals><interval beginsBeforeMinimumIndex="true" endsAfterMaximumIndex="true" isTruncatedAtMinimumIndexWhenRestoringGaps="true"><minimumIndex>2</minimumIndex><maximumIndex>7</maximumIndex><direction>leftToRight</direction></interval></intervals><qualifiers/></annotation>"#;
    let bytes = archive(
        "test.geneious",
        &xml(&record(
            DEFAULT,
            "calls",
            "AAAACCCCGGGGTTTT",
            "circular",
            annotations,
        )),
        true,
        true,
    );
    let report = sequence::import_bytes(&bytes).unwrap();
    let m = &report.molecules[0];
    assert_eq!(
        m.features[0].location.extract(&m.sequence).unwrap(),
        "CCCCTTTT"
    );
    assert_eq!(
        m.features[0]
            .qualifiers
            .iter()
            .filter(|(k, _)| k == "note")
            .count(),
        2
    );
    assert!(
        !m.features[0]
            .qualifiers
            .iter()
            .any(|(k, _)| k == "annotation_merge:contributions")
    );
    assert!(
        m.features[0]
            .qualifiers
            .iter()
            .any(|(k, _)| k == "source:geneious:qualifier:annotation_merge:contributions")
    );
    assert_eq!(
        m.features[1].location,
        Location::Range {
            start: 1,
            end: 7,
            before: true,
            after: true
        }
    );
}
#[test]
fn undirected_between_outside_and_unobserved_interval_semantics_stay_unresolved() {
    use collagene_core::formats::sequence;
    use collagene_model::Location;
    for (min, max, direction, attrs) in [
        ("1", "4", "none", ""),
        ("4", "3", "leftToRight", ""),
        ("1", "20", "leftToRight", ""),
        ("1", "4", "leftToRight", "unknownGapMode=\"true\""),
    ] {
        let annotations = format!(
            r#"<annotation><description>uncertain</description><type>gene</type><intervals><interval {attrs}><minimumIndex>{min}</minimumIndex><maximumIndex>{max}</maximumIndex><direction>{direction}</direction></interval></intervals><qualifiers/></annotation>"#
        );
        let report = sequence::import_bytes(&archive(
            "t.geneious",
            &xml(&record(DEFAULT, "calls", "ACGT", "linear", &annotations)),
            false,
            false,
        ))
        .unwrap();
        let feature = &report.molecules[0].features[0];
        assert!(matches!(feature.location, Location::Unresolved(_)));
        assert!(feature.needs_review);
        assert!(
            feature
                .qualifiers
                .iter()
                .any(|(k, _)| k == "source:geneious:intervals_xml")
        );
    }
}

#[test]
#[ignore = "requires separately acquired official research DATA; never shipped as fixtures"]
fn official_research_only_geneious_observations() {
    use collagene_core::formats::{geneious, sequence};
    use collagene_model::Topology;
    let directory = std::path::PathBuf::from(
        std::env::var_os("COLLAGENE_GENEIOUS_RESEARCH")
            .expect("set the research-only corpus directory"),
    );
    for (name, length, topology, features) in [
        ("pET26B.geneious", 5360, Topology::Circular, 20),
        ("xynA_PCR_Product.geneious", 987, Topology::Linear, 17),
    ] {
        let bytes = std::fs::read(directory.join(name)).unwrap();
        let report = sequence::import_bytes(&bytes).unwrap();
        assert_eq!(report.molecules.len(), 1);
        let m = &report.molecules[0];
        assert_eq!(m.sequence.len(), length);
        assert_eq!(m.topology, topology);
        assert_eq!(m.features.len(), features);
        assert_eq!(
            geneious::original_geneious_bytes(m, &report.sources).unwrap(),
            bytes
        );
    }
}

fn folder_archive(members: &[(&str, Vec<u8>)]) -> Vec<u8> {
    let mut writer = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
    for (name, bytes) in members {
        writer
            .start_file(
                *name,
                zip::write::SimpleFileOptions::default()
                    .compression_method(zip::CompressionMethod::Deflated),
            )
            .unwrap();
        writer.write_all(bytes).unwrap();
    }
    writer.finish().unwrap().into_inner()
}
#[test]
fn folder_export_retains_members_and_resolves_foreign_identity_without_native_ancestry() {
    use collagene_core::{
        documents::workspace::Workspace,
        formats::{geneious, migration::*},
    };
    use collagene_model::{Molecule, Topology};
    let one = record(DEFAULT, "Template", "ACGTACGT", "linear", "")
        .replace(
            "<fields>",
            "<fields><cache_urn type=\"urn\">urn:local:template</cache_urn>",
        )
        .replace(
            "version=\"1.3-11\"",
            "version=\"1.3-11\" revisionNumber=\"1\"",
        );
    let two=record(DEFAULT,"Product","AATTCCGG","linear","").replace("<fields>","<fields><cache_urn type=\"urn\">urn:local:product</cache_urn><referenced_documents>urn:local:template@1</referenced_documents>");
    let bytes = folder_archive(&[
        (
            "promoters/template.geneious",
            archive("template.geneious", &xml(&one), true, true),
        ),
        (
            "products/product.geneious",
            archive("product.geneious", &xml(&two), true, false),
        ),
    ]);
    let imported = geneious::try_import(&bytes).unwrap().unwrap();
    assert_eq!(imported.molecules.len(), 2);
    assert_eq!(
        imported.molecules[0].metadata["source:geneious:member_path"],
        "promoters/template.geneious"
    );
    assert_eq!(
        geneious::original_geneious_bytes(&imported.molecules[1], &imported.sources).unwrap(),
        bytes
    );
    let workspace = Workspace::from_documents(
        "Before",
        vec![Molecule::dna("Existing", "ACGT", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let mut session = Session::begin(
        &workspace,
        vec![Entry {
            id: "foreign".into(),
            relative_name: "lab/export.zip".into(),
            bytes,
        }],
        Limits::default(),
    )
    .unwrap();
    let context = session.context_revision().to_owned();
    session.advance(&context, 0, Profile::Detect).unwrap();
    let inspection = session.inspect(&context, 0).unwrap();
    assert_eq!(inspection.records[0].folder_path, vec!["lab", "promoters"]);
    let applied = session
        .apply(
            &workspace,
            &context,
            &[Decision {
                entry_id: inspection.row.id,
                entry_revision: inspection.row.entry_revision,
                action: Action::Import,
            }],
        )
        .unwrap();
    assert_eq!(
        applied.receipt.imported[1].foreign_references[0].targets,
        vec![applied.receipt.imported[0].document_id.clone()]
    );
    assert_eq!(
        applied.workspace.history.len(),
        3,
        "foreign references do not become native history operations"
    );
}
#[test]
fn folder_archives_refuse_traversal_and_unrecognized_members() {
    use collagene_core::formats::geneious;
    let native = archive(
        "a.geneious",
        &xml(&record(DEFAULT, "A", "ACGT", "linear", "")),
        false,
        false,
    );
    let traversal = folder_archive(&[("../a.geneious", native.clone())]);
    assert!(geneious::try_import(&traversal).is_err());
    let wrong = folder_archive(&[("a.geneious", native), ("unexpected.txt", b"data".to_vec())]);
    assert!(geneious::try_import(&wrong).is_err());
}

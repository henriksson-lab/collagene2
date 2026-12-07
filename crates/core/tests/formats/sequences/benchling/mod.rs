use collagene_core::{
    formats::{benchling, migration, sequence},
    protocol,
};
use collagene_model::{Alphabet, Location, Molecule, Topology};
use serde_json::{Value, json};
fn record() -> Value {
    json!({
        "apiURL": "https://example.benchling.com/api/v2/dna-sequences/seq_literal",
        "id": "seq_literal",
        "name": "Independent literal source",
        "bases": "ACGTTGCAAGTC",
        "length": 12,
        "isCircular": true,
        "annotations": []
    })
}
fn raw(value: &Value) -> Vec<u8> {
    serde_json::to_vec_pretty(value).unwrap()
}
#[test]
fn exact_v2_boundary_sentinel_reverse_origin_and_undirected_facts_are_distinct() {
    let mut source = record();
    source["annotations"] = json!([
        {"name":"entire","type":"misc_feature","start":0,"end":0,"strand":1},
        {"name":"suffix","type":"gene","start":5,"end":0,"strand":1},
        {"name":"reverse wrap","type":"CDS","start":9,"end":3,"strand":-1},
        {"name":"undirected","type":"region","start":1,"end":5,"strand":0},
        {"name":"ambiguous same endpoints","type":"region","start":3,"end":3,"strand":1},
        {"name":"first base","type":"region","start":0,"end":1,"strand":1},
        {"name":"last base","type":"region","start":11,"end":0,"strand":1}
    ]);
    let bytes = raw(&source);
    let report = sequence::import_bytes(&bytes).unwrap();
    let m = &report.molecules[0];
    assert_eq!(m.topology, Topology::Circular);
    assert_eq!(m.features[0].location, Location::range(0, 12));
    assert_eq!(
        m.features[1]
            .location
            .extract(&m.sequence)
            .unwrap()
            .as_str(),
        "GCAAGTC"
    );
    // Independently authored reverse complement of the literal GTC+ACG wrap.
    assert_eq!(
        m.features[2]
            .location
            .extract(&m.sequence)
            .unwrap()
            .as_str(),
        "CGTGAC"
    );
    assert!(matches!(m.features[2].location, Location::Complement(_)));
    assert!(matches!(m.features[3].location, Location::Unresolved(_)));
    assert!(matches!(m.features[4].location, Location::Unresolved(_)));
    assert_eq!(m.features[5].location.extract(&m.sequence).unwrap(), "A");
    assert_eq!(m.features[6].location.extract(&m.sequence).unwrap(), "C");
    assert!(m.features.iter().all(|f| f.needs_review));
    assert!(
        m.features[3]
            .qualifiers
            .contains(&("benchling:strand".into(), Some("0".into())))
    );
    assert_eq!(
        benchling::original_bytes(m, &report.sources).unwrap(),
        bytes
    );
}
#[test]
fn documented_rna_wrapper_and_partial_page_never_claim_chemistry_or_full_collection() {
    let source = json!({
        "rnaSequences": [{
            "id": "seq_rna",
            "name": "Explicit RNA",
            "bases": "augcau",
            "length": 6,
            "isCircular": false,
            "annotations": [{
                "name": "RNA domain",
                "type": "region",
                "start": 1,
                "end": 4,
                "strand": 1
            }],
            "helm": "RNA1{source chemistry only}"
        }],
        "nextToken": "another-page"
    });
    let report = benchling::import_api_v2(&raw(&source)).unwrap();
    let m = &report.molecules[0];
    assert_eq!(m.sequence.alphabet(), Alphabet::Rna);
    assert_eq!(m.sequence.as_str(), "AUGCAU");
    assert_eq!(
        m.features[0]
            .location
            .extract(&m.sequence)
            .unwrap()
            .as_str(),
        "UGC"
    );
    assert!(report.warnings.iter().any(|w| w.contains("nextToken")));
    assert!(report.warnings.iter().any(|w| w.contains("helm")));
    assert_eq!(m.metadata["source:legacy:chemistry_unmapped"], "true");
    assert!(collagene_core::formats::fidelity::reference_export_guard(m).is_err());
    let mut wrong = source;
    wrong["rnaSequences"][0]["annotations"][0]["strand"] = json!(-1);
    assert!(benchling::import_api_v2(&raw(&wrong)).is_err());
}
#[test]
fn positive_profile_and_exact_declared_fields_refuse_native_json_or_wrong_version() {
    let arbitrary = json!({"id":"seq_arbitrary","name":"Not identified","bases":"ACGT","length":4,"isCircular":false});
    assert!(benchling::try_import(&raw(&arbitrary)).unwrap().is_none());
    assert!(sequence::import_text(&String::from_utf8(raw(&arbitrary)).unwrap()).is_err());
    assert!(benchling::import_api_v2(&raw(&arbitrary)).is_err());
    let internal = serde_json::to_vec(
        &Molecule::dna(
            "internal is not an external profile",
            "ACGT",
            Topology::Linear,
        )
        .unwrap(),
    )
    .unwrap();
    assert!(benchling::try_import(&internal).unwrap().is_none());
    assert!(sequence::import_bytes(&internal).is_err());
    let mut invalid = Vec::new();
    for (key, value) in [
        ("length", json!(11)),
        ("isCircular", Value::Null),
        ("bases", json!("ACGUUGCAAGTC")),
        ("id", json!("seq_changed")),
        (
            "apiURL",
            json!("https://example.benchling.com/api/v3/dna-sequence/seq_literal"),
        ),
    ] {
        let mut r = record();
        r[key] = value;
        invalid.push(r);
    }
    for (start, end, strand) in [(0, 12, 1), (12, 0, 1), (0, 2, 2), (-1, 2, 1)] {
        let mut r = record();
        r["annotations"] =
            json!([{"name":"bad","type":"gene","start":start,"end":end,"strand":strand}]);
        invalid.push(r);
    }
    let mut linear = record();
    linear["isCircular"] = json!(false);
    linear["annotations"] = json!([{"name":"bad wrap","type":"gene","start":9,"end":3,"strand":1}]);
    invalid.push(linear);
    for r in invalid {
        assert!(benchling::import_api_v2(&raw(&r)).is_err(), "{r}");
    }
}
#[test]
fn foreign_primers_and_hostile_source_fields_remain_original_only_after_reopen_and_edit() {
    let mut r = record();
    r["primers"] = json!([{"bases":"TTTTACGT","start":0,"end":4,"strand":1,"overhangLength":4,"oligoId":"seq_oligo"}]);
    r["translations"] = json!([{"start":0,"end":0,"strand":1,"aminoAcids":"FAKE"}]);
    r["tracked_modifications"] = json!({"claimed":"native"});
    r["source_document"] = json!("another-event");
    let bytes = raw(&r);
    let report = benchling::import_api_v2(&bytes).unwrap();
    let m = &report.molecules[0];
    assert!(m.features.is_empty());
    assert!(!m.metadata.contains_key("tracked_modifications"));
    assert!(!m.metadata.contains_key("source_document"));
    assert!(
        report
            .warnings
            .iter()
            .any(|w| w.contains("primers") && w.contains("translations"))
    );
    let package = protocol::document::NativeDocument::load(
        &protocol::document::NativeDocument::save(m, &report.sources).unwrap(),
    )
    .unwrap();
    let reopened = package.molecule;
    assert_eq!(
        benchling::original_bytes(&reopened, &package.sources).unwrap(),
        bytes
    );
    let edited = reopened.replace(0, 1, "T").unwrap();
    assert_eq!(
        benchling::original_bytes(&edited, &package.sources).unwrap(),
        bytes
    );
    let exported = sequence::export_with_report(&edited, sequence::TextFormat::Fasta).unwrap();
    assert!(exported.warnings.iter().any(|w| w.contains("Benchling")));
    let mut files = package.sources.clone();
    files.values_mut().next().unwrap().bytes[0] ^= 1;
    assert!(benchling::original_bytes(&edited, &files).is_err());
    let unrelated = b"{}";
    let files = collagene_core::formats::original::source::package(unrelated);
    let mut tampered = edited;
    collagene_core::formats::original::source::attach(
        &mut tampered,
        blake3::hash(unrelated).to_hex().as_str(),
        collagene_core::formats::original::source::Format::Benchling,
        0,
    )
    .unwrap();
    assert!(benchling::original_bytes(&tampered, &files).is_err());
}
#[test]
fn json_is_bounded_and_multi_record_original_is_retained_once() {
    let duplicate = br#"{"dnaSequences":[],"dnaSequences":[]}"#;
    assert!(benchling::import_api_v2(duplicate).is_err());
    let mut nested = record();
    let mut tree = json!("leaf");
    for _ in 0..34 {
        tree = json!([tree]);
    }
    nested["unknown"] = tree;
    assert!(matches!(
        benchling::import_api_v2(&raw(&nested)),
        Err(collagene_model::Error::TooLarge)
    ));
    let mut r = record();
    r["bases"] = json!("ACGT".repeat(1250));
    r["length"] = json!(5000);
    let many = json!({"dnaSequences":vec![r;100]});
    let bytes = raw(&many);
    assert!(bytes.len().div_ceil(3) * 4 * 100 > sequence::MAX_IMPORT_BYTES);
    let pooled = benchling::import_api_v2(&bytes).unwrap();
    assert_eq!(pooled.molecules.len(), 100);
    assert_eq!(pooled.sources.len(), 1);
    assert_eq!(pooled.sources.values().next().unwrap().bytes, bytes);
    for (index, molecule) in pooled.molecules.iter().enumerate() {
        let binding = collagene_core::formats::original::source::binding(molecule)
            .unwrap()
            .unwrap();
        assert_eq!(binding.record_index, index);
        assert_eq!(
            binding.format,
            collagene_core::formats::original::source::Format::Benchling
        );
    }
    let mut too_many_nodes = record();
    too_many_nodes["unmapped"] = json!(vec![Value::Null; 100_000]);
    assert!(matches!(
        benchling::import_api_v2(&raw(&too_many_nodes)),
        Err(collagene_model::Error::TooLarge)
    ));
    let too_many = json!({"dnaSequences":vec![record();101]});
    assert!(benchling::import_api_v2(&raw(&too_many)).is_err());
    assert!(benchling::import_api_v2(&vec![b' '; benchling::MAX_SOURCE_BYTES + 1]).is_err());
}
#[test]
fn actual_atomic_migration_preserves_repeated_source_occurrences_and_exact_attachment() {
    use collagene_core::documents::workspace::{self, Workspace};
    use migration::*;
    let workspace = Workspace::from_documents(
        "existing",
        vec![Molecule::dna("existing", "TTTT", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let bytes = raw(&json!({"dnaSequences":[record(),record()]}));
    let mut session = Session::begin(
        &workspace,
        vec![Entry {
            id: "one".into(),
            relative_name: "response.json".into(),
            bytes: bytes.clone(),
        }],
        Limits::default(),
    )
    .unwrap();
    let context = session.context_revision().to_owned();
    session
        .advance(&context, 0, Profile::BenchlingApiV2)
        .unwrap();
    let inspection = session.inspect(&context, 0).unwrap();
    assert_eq!(inspection.row.state, State::Ready);
    assert_eq!(inspection.records.len(), 2);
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
    assert_eq!(workspace.documents.len(), 1);
    assert_eq!(applied.receipt.imported.len(), 2);
    let restored =
        workspace::load_workspace(&workspace::save_workspace(&applied.workspace).unwrap()).unwrap();
    for imported in &applied.receipt.imported {
        let m = restored.head(&imported.document_id).unwrap();
        assert_eq!(
            benchling::original_bytes(m, &restored.attachments).unwrap(),
            bytes
        );
    }
    assert_eq!(
        restored.attachments[&blake3::hash(&bytes).to_hex().to_string()].bytes,
        bytes
    );
}

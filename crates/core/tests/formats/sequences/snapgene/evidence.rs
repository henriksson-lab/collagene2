//! Independent interval oracles plus a separately supplied native/FASTA pair.
use collagene_core::formats::snapgene::{self, evidence::Evidence};
use collagene_model::{Location, Topology};

fn packet(kind: u8, payload: &[u8]) -> Vec<u8> {
    let mut bytes = vec![kind];
    bytes.extend_from_slice(&(payload.len() as u32).to_be_bytes());
    bytes.extend_from_slice(payload);
    bytes
}
fn file(flags: u8, sequence: &str, extra: &[(u8, &[u8])]) -> Vec<u8> {
    let mut cookie = b"SnapGene".to_vec();
    for value in [1u16, 15, 20] {
        cookie.extend_from_slice(&value.to_be_bytes());
    }
    let mut bytes = packet(9, &cookie);
    let mut dna = vec![flags];
    dna.extend_from_slice(sequence.as_bytes());
    bytes.extend(packet(0, &dna));
    for (kind, payload) in extra {
        bytes.extend(packet(*kind, payload));
    }
    bytes
}
fn evidence(bytes: &[u8]) -> Evidence {
    let report = snapgene::import_snapgene(bytes).unwrap();
    Evidence::from_original(&report.molecules[0]).unwrap()
}
#[test]
fn primer_wrap_reverse_and_feature_intervals_have_independent_coordinate_conventions() {
    let sequence = "CAAATTGGAGTCATATTGTAAGAAGCCGAAAAGGAGATTGATGC";
    let primers=br#"<Primers><Primer name="forward" sequence="TGATGCCAAATTGG"><BindingSite location="38-7" boundStrand="0" annealedBases="TGATGCCAAATTGG"><Component hybridizedRange="38-7" bases="TGATGCCAAATTGG"/></BindingSite><BindingSite simplified="1" location="38-7" boundStrand="0"/></Primer><Primer name="reverse" sequence="ACTCCAATTTGGCATCAAT"><BindingSite location="36-10" boundStrand="1"><Component hybridizedRange="36-10" bases="ACTCCAATTTGGCATCAAT"/></BindingSite></Primer></Primers>"#;
    let features=br#"<Features><Feature name="same displayed numbers" directionality="1"><Segment range="38-7"/></Feature></Features>"#;
    let bytes = file(3, sequence, &[(5, primers), (10, features)]);
    let imported = snapgene::import_snapgene(&bytes).unwrap();
    let molecule = &imported.molecules[0];
    assert_eq!(molecule.topology, Topology::Circular);
    assert_eq!(
        molecule.features[0].location,
        Location::Join(vec![Location::range(37, 44), Location::range(0, 7)])
    );
    let result = Evidence::from_original(molecule).unwrap();
    assert_eq!(result.primers.len(), 2);
    assert_eq!(result.primers[0].bindings.len(), 2);
    assert!(result.primers[0].bindings[1].simplified);
    for primer in &result.primers {
        assert!(
            primer
                .bindings
                .iter()
                .all(|b| b.whole_oligo_matches_reference)
        );
    }
    assert_eq!(result.primers[0].bindings[0].start, 38);
    assert_eq!(result.primers[1].bindings[0].bound_strand, 1);
    assert_eq!(snapgene::original_snapgene_bytes(molecule).unwrap(), bytes);
    assert!(snapgene::import_snapgene(&file(2, sequence, &[(5, primers)])).is_err());
}
#[test]
fn oligo_order_nonhybridized_components_and_mismatches_are_source_evidence_only() {
    let primers=br#"<Primers><Primer name="tail" sequence="TTACGT"><BindingSite location="0-3" boundStrand="0" annealedBases="ACGT"><Component bases="TT"/><Component hybridizedRange="0-3" bases="ACGT"/></BindingSite></Primer><Primer name="mismatch" sequence="ACGA"><BindingSite location="0-3" boundStrand="0" annealedBases="ACGT"><Component hybridizedRange="0-2" bases="ACG"/><Component bases="A"/></BindingSite></Primer><Primer name="same letters different instance" sequence="TTACGT"/></Primers>"#;
    let result = evidence(&file(2, "ACGTACGT", &[(5, primers)]));
    assert_eq!(
        result
            .primers
            .iter()
            .map(|p| p.name.as_str())
            .collect::<Vec<_>>(),
        vec!["tail", "mismatch", "same letters different instance"]
    );
    assert_eq!(result.primers[0].sequence, "TTACGT");
    assert_eq!(
        result.primers[0].bindings[0].components[0].hybridized_range,
        None
    );
    assert_eq!(
        result.primers[0].bindings[0].components[1].hybridized_range,
        Some((0, 3))
    );
    assert!(!result.primers[0].bindings[0].whole_oligo_matches_reference);
    assert!(!result.primers[1].bindings[0].whole_oligo_matches_reference);
    assert!(result.primers[2].bindings.is_empty());
    assert!(result.authority.contains("not annealing/PCR authority"));
}
#[test]
fn observed_compressed_snapshots_match_the_separate_standard_sequences_without_native_history() {
    let bytes = include_bytes!("../../data/snapgene_documentary/gibson_assembly.dna");
    let standard = include_str!("../../data/snapgene_documentary/gibson_assembly.fasta");
    let records = standard
        .split('>')
        .skip(1)
        .map(|record| {
            let mut lines = record.lines();
            (lines.next().unwrap().trim(), lines.collect::<String>())
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    let report = snapgene::import_snapgene(bytes).unwrap();
    assert_eq!(report.molecules.len(), 1);
    let molecule = &report.molecules[0];
    assert_eq!(
        molecule.sequence.as_str(),
        records["product"].to_ascii_uppercase()
    );
    assert_eq!(molecule.sequence.len(), 10558);
    assert_eq!(molecule.topology, Topology::Circular);
    let result = Evidence::from_original(molecule).unwrap();
    assert_eq!(
        result
            .snapshots
            .iter()
            .find(|s| s.node_id == 1)
            .unwrap()
            .dna
            .as_ref()
            .unwrap(),
        &records["linearized_vector"]
    );
    assert_eq!(
        result
            .snapshots
            .iter()
            .find(|s| s.node_id == 5)
            .unwrap()
            .dna
            .as_ref()
            .unwrap(),
        &records["fragment"]
    );
    assert_eq!(records["linearized_vector"].len(), 8355);
    assert_eq!(records["fragment"].len(), 2283);
    assert_eq!(
        result.history[0].operation.as_deref(),
        Some("gibsonAssembly")
    );
    assert_eq!(result.history[0].circular, Some(true));
    assert!(result.authority.contains("not native verified runs"));
    assert!(!molecule.metadata.contains_key("producer_revision"));
    assert_eq!(snapgene::original_snapgene_bytes(molecule).unwrap(), bytes);
}
#[test]
fn xz_history_integrity_and_dictionary_admission_never_establish_native_replay() {
    let bytes = file(
        3,
        "ACGT",
        &[(
            7,
            include_bytes!("../../data/snapgene_documentary/authored_history.xz"),
        )],
    );
    let result = evidence(&bytes);
    assert_eq!(result.history.len(), 2);
    assert_eq!(result.history[1].parent, Some(0));
    assert_eq!(result.history[0].sequence_length, Some(44));
    assert_eq!(result.history[1].circular, Some(false));
    // The foreign length is not substituted for the current four-base molecule.
    assert_eq!(
        snapgene::import_snapgene(&bytes).unwrap().molecules[0]
            .sequence
            .len(),
        4
    );
    let limited = evidence(&file(
        3,
        "ACGT",
        &[(
            7,
            include_bytes!("../../data/snapgene_documentary/authored_large_dictionary.xz"),
        )],
    ));
    assert!(limited.history.is_empty());
    assert!(limited.losses.iter().any(|s| s.contains("XZ decode")));
    let mut trailing =
        include_bytes!("../../data/snapgene_documentary/authored_history.xz").to_vec();
    trailing.push(0);
    assert!(snapgene::import_snapgene(&file(3, "ACGT", &[(7, &trailing)])).is_err());
    let duplicate = file(3, "ACGT", &[(7, b"opaque"), (7, b"opaque")]);
    assert!(snapgene::import_snapgene(&duplicate).is_err());
}
#[test]
fn unsupported_compressed_patterns_are_explicit_and_hostile_nested_lengths_are_bounded() {
    let mut multi = 7u32.to_be_bytes().to_vec();
    // node7, decoded length4, opaque stamp2, two sections, no lowercase pairs.
    multi.extend_from_slice(&4u32.to_be_bytes());
    multi.push(2);
    multi.extend_from_slice(&2u32.to_be_bytes());
    multi.extend_from_slice(&0u32.to_be_bytes());
    multi.push(1);
    multi.extend_from_slice(&4u32.to_be_bytes());
    multi.push(0);
    let encoded = packet(1, &multi[4..]);
    let mut snapshot = 7u32.to_be_bytes().to_vec();
    snapshot.extend(encoded);
    assert!(
        snapgene::import_snapgene(&file(2, "ACGT", &[(11, &snapshot)])).is_err(),
        "a descriptor claiming a missing second section is malformed"
    );
    let mut malformed = 7u32.to_be_bytes().to_vec();
    malformed.push(1);
    malformed.extend_from_slice(&u32::MAX.to_be_bytes());
    assert!(snapgene::import_snapgene(&file(2, "ACGT", &[(11, &malformed)])).is_err());
    let mut over_limit = 7u32.to_be_bytes().to_vec();
    let mut descriptor = (9u32 << 20).to_be_bytes().to_vec();
    descriptor.push(2);
    descriptor.extend_from_slice(&1u32.to_be_bytes());
    descriptor.extend_from_slice(&0u32.to_be_bytes());
    descriptor.push(1);
    descriptor.extend_from_slice(&(9u32 << 20).to_be_bytes());
    over_limit.extend(packet(1, &descriptor));
    assert!(snapgene::import_snapgene(&file(2, "ACGT", &[(11, &over_limit)])).is_err());
    let unique_snapshots = (0..65u32)
        .map(|id| {
            let mut value = snapshot.clone();
            value[..4].copy_from_slice(&id.to_be_bytes());
            value
        })
        .collect::<Vec<_>>();
    let extra = unique_snapshots
        .iter()
        .map(|bytes| (11, bytes.as_slice()))
        .collect::<Vec<_>>();
    assert!(snapgene::import_snapgene(&file(2, "ACGT", &extra)).is_err());
}

#[test]
fn source_inspection_worker_binds_document_exports_plain_oligos_and_keeps_snapshots_references() {
    use collagene_core::{
        formats::{oligos, snapgene::inspection},
        protocol::{
            execution,
            request::Request,
            response::Response,
            schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        },
    };
    let bytes = include_bytes!("../../data/snapgene_documentary/gibson_assembly.dna");
    let source = snapgene::import_snapgene(bytes)
        .unwrap()
        .molecules
        .remove(0);
    let revision = inspection::revision(&source).unwrap();
    let request = Request {
        id: 77,
        revision: revision.clone(),
        job: AnalysisJob::InspectSnapGeneSource {
            molecule: source.clone(),
        },
    };
    let wire = request.encode().unwrap();
    assert_eq!(
        postcard::take_from_bytes::<(u32, &str, u32)>(&wire[42..])
            .unwrap()
            .0
            .2,
        250
    );
    let mut old = wire.clone();
    old[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(execution::process_request(&old).is_err());
    let reply = execution::process_request(&wire).unwrap();
    assert_eq!(
        postcard::take_from_bytes::<(u32, &str, u32)>(&reply[42..])
            .unwrap()
            .0
            .2,
        236
    );
    let response = Response::decode(&reply).unwrap();
    let AnalysisResult::SnapGeneSourceEvidence(report) = response.result else {
        panic!("source report")
    };
    report.validate_request(&source).unwrap();
    let mut changed = source.clone();
    changed.name.push_str(" changed");
    assert!(report.validate_request(&changed).is_err());
    let stale = Request {
        id: 77,
        revision: revision.clone(),
        job: AnalysisJob::InspectSnapGeneSource { molecule: changed },
    };
    assert!(
        stale
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
    let mut tampered = report.clone();
    tampered.evidence.primers[0].sequence = "AAAA".into();
    assert!(
        Response {
            id: 77,
            revision,
            result: AnalysisResult::SnapGeneSourceEvidence(tampered)
        }
        .encode()
        .is_err()
    );
    let table = report.primer_table(oligos::Delimiter::Tab).unwrap();
    assert!(table.text.contains("Ordered sequence"));
    let index = report
        .evidence
        .snapshots
        .iter()
        .position(|s| s.node_id == 5)
        .unwrap();
    let reference = report
        .snapshot_reference(index, inspection::ReferenceTopology::SourceDeclared)
        .unwrap();
    assert_eq!(reference.molecules.len(), 1);
    assert_eq!(reference.molecules[0].sequence.len(), 2283);
    assert_eq!(reference.molecules[0].topology, Topology::Linear);
    assert_eq!(
        reference.molecules[0].metadata["source:snapgene:chemistry_unmapped"],
        "true"
    );
    assert!(
        !reference.molecules[0]
            .metadata
            .contains_key("producer_revision")
    );
    assert!(
        report
            .snapshot_fasta(index)
            .unwrap()
            .contains("FASTA omits topology")
    );
    let circular_index = report
        .evidence
        .snapshots
        .iter()
        .position(|s| s.node_id == 0)
        .unwrap();
    let circular = report
        .snapshot_reference(
            circular_index,
            inspection::ReferenceTopology::SourceDeclared,
        )
        .unwrap();
    assert_eq!(circular.molecules[0].topology, Topology::Circular);
    assert!(
        report
            .snapshot_reference(
                circular_index,
                inspection::ReferenceTopology::UserDeclared(Topology::Linear)
            )
            .is_err()
    );
    // A fresh authored snapshot has no HistoryTree topology to transfer.
    let mut descriptor = 4u32.to_be_bytes().to_vec();
    descriptor.push(2);
    descriptor.extend_from_slice(&1u32.to_be_bytes());
    descriptor.extend_from_slice(&0u32.to_be_bytes());
    descriptor.push(1);
    descriptor.extend_from_slice(&4u32.to_be_bytes());
    descriptor.push(0x1b);
    let mut snapshot = 7u32.to_be_bytes().to_vec();
    snapshot.extend(packet(1, &descriptor));
    let unknown_source = snapgene::import_snapgene(&file(2, "ACGT", &[(11, &snapshot)]))
        .unwrap()
        .molecules
        .remove(0);
    let unknown = inspection::inspect(&unknown_source).unwrap();
    assert_eq!(unknown.snapshot_topology(0).unwrap(), None);
    assert!(
        unknown
            .snapshot_reference(0, inspection::ReferenceTopology::SourceDeclared)
            .is_err()
    );
    let declared = unknown
        .snapshot_reference(
            0,
            inspection::ReferenceTopology::UserDeclared(Topology::Circular),
        )
        .unwrap();
    assert_eq!(declared.molecules[0].topology, Topology::Circular);
    assert!(
        declared.molecules[0].metadata["source:snapgene:snapshot_topology"]
            .contains("User explicitly declared")
    );
}

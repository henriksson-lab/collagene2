use collagene_core::{
    antibody_numbering::{self as n, domain_candidates as d, domain_tracks as t},
    protocol::{
        self,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
    },
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
fn inputs() -> (Molecule, d::Options, d::Limits) {
    let m=Molecule {name:"Conditional track fixture".into(),sequence:Sequence::new(Alphabet::Protein,"EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVWGQGTLVTVSS").unwrap(),topology:Topology::Linear,features:vec![],metadata:Default::default(),original_genbank:None};
    let o = d::Options {
        references: n::v_mapping::ReferenceSelection {
            corpus: collagene_antibody_numbering::references::pin(
                collagene_antibody_numbering::references::HUMAN_IG_ID,
            )
            .unwrap(),
            loci: vec![
                n::v_mapping::Locus::Heavy,
                n::v_mapping::Locus::Kappa,
                n::v_mapping::Locus::Lambda,
            ],
        },
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 1,
    };
    let l = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: 4,
    };
    (m, o, l)
}
#[test]
fn worker_sessions_use_one_current_source_options_bound_binary_analysis() {
    let (m, o, l) = inputs();
    let revision = t::request_revision(&m, &o, &l, &selection()).unwrap();
    let q = Request {
        id: 37,
        revision: revision.clone(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: m.clone(),
            options: o.clone(),
            limits: l.clone(),
            selection: selection(),
        },
    };
    let wire = protocol::request::Request::encode(&q).unwrap();
    assert_eq!(
        &wire[4..6],
        &protocol::schema::WORKER_SCHEMA_VERSION.to_le_bytes()
    );
    let ((_, _, tag), _) = postcard::take_from_bytes::<(u32, &str, u32)>(&wire[42..]).unwrap();
    assert_eq!(tag, 195);
    let mut session = protocol::session::AnalysisSession::default();
    for bytes in [
        protocol::execution::process_request(&wire).unwrap(),
        session.process_request(&wire).unwrap(),
    ] {
        let ((_, _, tag), _) = postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
        assert_eq!(tag, 185);
        let r = protocol::response::Response::decode(&bytes).unwrap();
        assert_eq!(r.revision, revision);
        let AnalysisResult::Antibody(r) = r.result else {
            panic!("antibody response")
        };
        assert_eq!(r.tracks.len(), 1);
        r.validate_binding(&revision).unwrap();
        r.validate_for(&m, &o, &l, &selection()).unwrap();
    }
    let mut old = wire.clone();
    old[4..6].copy_from_slice(&117u16.to_le_bytes());
    assert!(protocol::execution::process_request(&old).is_err());
    assert!(session.process_request(&old).is_err());
    let mut stale = q;
    stale.revision = "f".repeat(64);
    assert!(
        protocol::execution::process_request(&protocol::request::Request::encode(&stale).unwrap())
            .is_err()
    );
    let mut cap = l;
    cap.max_candidates = 0;
    assert_ne!(
        revision,
        t::request_revision(&m, &o, &cap, &selection()).unwrap()
    );
}
#[test]
fn rewritten_packet_checksums_cannot_hide_inconsistent_tracks_or_context() {
    let (m, o, l) = inputs();
    let r = t::analyze(&m, &o, &l, &selection(), &mut || false).unwrap();
    let refuse = |value: t::Report| {
        let body = postcard::to_allocvec(&Response {
            id: 37,
            revision: r.context_revision.clone(),
            result: AnalysisResult::Antibody(value),
        })
        .unwrap();
        let mut wire = b"CGR\0".to_vec();
        wire.extend_from_slice(&protocol::schema::WORKER_SCHEMA_VERSION.to_le_bytes());
        wire.extend_from_slice(&(body.len() as u32).to_le_bytes());
        wire.extend_from_slice(blake3::hash(&body).as_bytes());
        wire.extend_from_slice(&body);
        // Browser decoding checks bounded shape/pins; untrusted scientific tracks
        // must additionally pass the native admission owner before being accepted.
        let refused = match protocol::response::Response::decode(&wire) {
            Err(_) => true,
            Ok(response) => {
                let AnalysisResult::Antibody(report) = response.result else {
                    panic!("wrong reply kind")
                };
                report.validate_binding(&response.revision).is_err()
            }
        };
        assert!(refused);
    };
    let mut bad = r.clone();
    bad.tracks[0].residues[0].assignment = None;
    refuse(bad);
    let mut bad = r.clone();
    bad.tracks[0].residues[0].residue = 'W';
    refuse(bad);
    let mut bad = r.clone();
    bad.tracks[0].unassigned_residues += 1;
    refuse(bad);
    let mut bad = r.clone();
    bad.tracks[0].candidate_id.push('x');
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.options.max_fr4_mismatches = 0;
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.v_evidence.corpus_revision = "f".repeat(64);
    refuse(bad);
    let mut bad = r.clone();
    bad.tracks[0].source_end = usize::MAX;
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.candidates.clear();
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.pair_retention_truncated = true;
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.qualified_pairs_in_retained_v = 0;
    refuse(bad);
    let mut bad = r.clone();
    bad.evidence.v_retention_truncated = true;
    refuse(bad);
    let mut bad = r.clone();
    bad.engine = "antibody-domain-tracks-1".into();
    refuse(bad);
}

#[test]
fn mouse_heavy_reference_context_routes_without_extending_species_or_scheme_scope() {
    let (mut molecule, mut options, limits) = inputs();
    molecule.name = "Synthetic conditional mouse-reference routing fixture".into();
    molecule.sequence = Sequence::new(Alphabet::Protein,
        "QIQLQQSGPELVKPGASVKISCKASGYTFTDYYINWVKQRPGQGLEWIGWIYPGSGNTKYNEKFKGKATLTVDTSSSTAYMQLSSLTSEDSAVYFCARDYWGTGTTVTVSS").unwrap();
    options.references = n::v_mapping::ReferenceSelection {
        corpus: collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGH_ID,
        )
        .unwrap(),
        loci: vec![n::v_mapping::Locus::Heavy],
    };
    let expected = t::request_revision(&molecule, &options, &limits, &selection()).unwrap();
    let request = Request {
        id: 38,
        revision: expected.clone(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: molecule.clone(),
            options: options.clone(),
            limits: limits.clone(),
            selection: selection(),
        },
    };
    let response = Response::decode(
        &protocol::execution::process_request(&request.encode().unwrap()).unwrap(),
    )
    .unwrap();
    let AnalysisResult::Antibody(report) = response.result else {
        panic!("expected mouse-reference analysis");
    };
    assert!(!report.tracks.is_empty());
    assert!(
        report
            .tracks
            .iter()
            .all(|track| track.locus == n::v_mapping::Locus::Heavy)
    );
    assert_eq!(report.evidence.options.references, options.references);
    assert_eq!(report.evidence.v_evidence.selection, options.references);
    assert_eq!(report.evidence.v_evidence.mappings.len(), 1);
    assert_eq!(
        report.evidence.v_evidence.mappings[0]
            .training_alleles
            .len(),
        92
    );
    assert_eq!(
        report.evidence.v_evidence.mappings[0].omitted_alleles.len(),
        3
    );
    report
        .validate_for(&molecule, &options, &limits, &selection())
        .unwrap();
    let mut human = options.clone();
    human.references = n::v_mapping::ReferenceSelection::human_all();
    assert_ne!(
        expected,
        t::request_revision(&molecule, &human, &limits, &selection()).unwrap()
    );
    assert!(
        report
            .validate_for(&molecule, &human, &limits, &selection())
            .is_err()
    );
    let mut light = options.clone();
    light.references.loci = vec![n::v_mapping::Locus::Kappa];
    assert!(t::request_revision(&molecule, &light, &limits, &selection()).is_err());
    let supported = t::Selection {
        numbering_scheme: t::NumberingScheme::Kabat1991,
        region_definition: t::RegionDefinition::North2011,
    };
    assert_ne!(
        expected,
        t::request_revision(&molecule, &options, &limits, &supported).unwrap()
    );
    let unsupported = t::Selection {
        numbering_scheme: t::NumberingScheme::Martin2008,
        region_definition: t::RegionDefinition::Imgt,
    };
    assert!(t::request_revision(&molecule, &options, &limits, &unsupported).is_err());
    let mut stale = request;
    stale.revision = t::request_revision(&molecule, &human, &limits, &selection()).unwrap();
    assert!(protocol::execution::process_request(&stale.encode().unwrap()).is_err());
}

fn selection() -> collagene_core::antibody_numbering::domain_tracks::Selection {
    collagene_core::antibody_numbering::domain_tracks::Selection {
        numbering_scheme: collagene_core::antibody_numbering::domain_tracks::NumberingScheme::Imgt,
        region_definition:
            collagene_core::antibody_numbering::domain_tracks::RegionDefinition::Imgt,
    }
}

#[test]
fn scheme_and_definition_choices_bind_worker_requests_and_preserve_independent_regions() {
    let (m, o, l) = inputs();
    let mut c = selection();
    c.numbering_scheme = t::NumberingScheme::Kabat1991;
    let q = Request {
        id: 42,
        revision: t::request_revision(&m, &o, &l, &c).unwrap(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: m.clone(),
            options: o.clone(),
            limits: l.clone(),
            selection: c.clone(),
        },
    };
    let reply = protocol::response::Response::decode(
        &protocol::execution::process_request(&protocol::request::Request::encode(&q).unwrap())
            .unwrap(),
    )
    .unwrap();
    let AnalysisResult::Antibody(r) = reply.result else {
        panic!("numbered response")
    };
    assert_eq!(r.selection, c);
    assert_eq!(r.tracks[0].unassigned_residues, 8);
    assert_eq!(r.tracks[0].unassigned_regions, 0);
    r.validate_for(&m, &o, &l, &c).unwrap();
    let mut stale = q;
    let AnalysisJob::AnalyzeAntibody { selection, .. } = &mut stale.job else {
        unreachable!()
    };
    selection.region_definition = t::RegionDefinition::Kabat1991;
    assert!(
        protocol::execution::process_request(&protocol::request::Request::encode(&stale).unwrap())
            .is_err()
    );
}

#[test]
fn canonical_region_selection_survives_worker_transport_with_independent_imgt_labels() {
    let (m, o, l) = inputs();
    let mut c = selection();
    c.region_definition = t::RegionDefinition::ChothiaCanonical;
    let q = Request {
        id: 43,
        revision: t::request_revision(&m, &o, &l, &c).unwrap(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: m.clone(),
            options: o.clone(),
            limits: l.clone(),
            selection: c.clone(),
        },
    };
    let wire = protocol::request::Request::encode(&q).unwrap();
    let mut session = protocol::session::AnalysisSession::default();
    let reply =
        protocol::response::Response::decode(&session.process_request(&wire).unwrap()).unwrap();
    let AnalysisResult::Antibody(r) = reply.result else {
        panic!("antibody response")
    };
    assert_eq!(r.selection, c);
    assert_eq!(
        r.tracks[0].cdrs[0].status,
        t::CdrStatus::Mapped { start: 25, end: 32 }
    );
    assert_eq!(r.tracks[0].unassigned_residues, 0);
    assert_eq!(r.tracks[0].unassigned_regions, 8);
    r.validate_for(&m, &o, &l, &c).unwrap();
    let mut old = wire;
    old[4..6].copy_from_slice(&120u16.to_le_bytes());
    assert!(session.process_request(&old).is_err());
}

#[test]
fn north_regions_survive_worker_transport_without_requiring_the_display_numbering_window() {
    let (m, o, l) = inputs();
    let c = t::Selection {
        numbering_scheme: t::NumberingScheme::Chothia1997,
        region_definition: t::RegionDefinition::North2011,
    };
    let revision = t::request_revision(&m, &o, &l, &c).unwrap();
    let q = Request {
        id: 44,
        revision: revision.clone(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: m.clone(),
            options: o.clone(),
            limits: l.clone(),
            selection: c.clone(),
        },
    };
    let wire = q.encode().unwrap();
    let mut session = protocol::session::AnalysisSession::default();
    for bytes in [
        protocol::execution::process_request(&wire).unwrap(),
        session.process_request(&wire).unwrap(),
    ] {
        let reply = Response::decode(&bytes).unwrap();
        assert_eq!(reply.revision, revision);
        let AnalysisResult::Antibody(report) = reply.result else {
            panic!("North response")
        };
        assert_eq!(report.selection, c);
        assert_eq!(report.tracks[0].unassigned_residues, 8);
        assert_eq!(report.tracks[0].unassigned_regions, 0);
        for (i, start, end) in [(0, 22, 35), (1, 49, 59), (2, 96, 104)] {
            assert_eq!(
                report.tracks[0].cdrs[i].status,
                t::CdrStatus::Mapped { start, end }
            );
        }
        report.validate_for(&m, &o, &l, &c).unwrap();
    }
    // The immediately superseded development format is not a second reader.
    let mut previous = wire.clone();
    previous[4..6].copy_from_slice(&(protocol::schema::WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(protocol::execution::process_request(&previous).is_err());
    assert!(session.process_request(&previous).is_err());
    let mut changed = q;
    let AnalysisJob::AnalyzeAntibody { selection, .. } = &mut changed.job else {
        unreachable!()
    };
    selection.region_definition = t::RegionDefinition::Imgt;
    assert!(protocol::execution::process_request(&changed.encode().unwrap()).is_err());
}

#[test]
fn martin_and_independent_abm_regions_roundtrip_the_actual_worker_source() {
    let (mut molecule, options, limits) = inputs();
    molecule.sequence = Sequence::new(Alphabet::Protein,
        "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVAAADAWGQGTLVTVSS").unwrap();
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Martin2008,
        region_definition: t::RegionDefinition::AbM,
    };
    let revision = t::request_revision(&molecule, &options, &limits, &selection).unwrap();
    let request = Request {
        id: 47,
        revision: revision.clone(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: molecule.clone(),
            options: options.clone(),
            limits: limits.clone(),
            selection: selection.clone(),
        },
    };
    let wire = request.encode().unwrap();
    let mut session = protocol::session::AnalysisSession::default();
    let response = Response::decode(&session.process_request(&wire).unwrap()).unwrap();
    let AnalysisResult::Antibody(report) = response.result else {
        panic!("antibody result")
    };
    report
        .validate_for(&molecule, &options, &limits, &selection)
        .unwrap();
    assert_eq!(report.selection, selection);
    assert_eq!(
        report.tracks[0].cdrs[0].status,
        t::CdrStatus::Mapped { start: 25, end: 35 }
    );
    let actual = report.tracks[0]
        .residues
        .iter()
        .find(|r| r.source_index == 83)
        .unwrap();
    assert_eq!(
        actual.assignment.as_ref().unwrap().position.to_string(),
        "80"
    );
    let mut stale = request;
    let AnalysisJob::AnalyzeAntibody { selection, .. } = &mut stale.job else {
        unreachable!()
    };
    selection.numbering_scheme = t::NumberingScheme::Chothia1997;
    assert!(protocol::execution::process_request(&stale.encode().unwrap()).is_err());
}

#[test]
fn actual_aho_primary_anchor_and_source_gap_order_roundtrip_worker_transport() {
    let (mut molecule, options, limits) = inputs();
    molecule.sequence=Sequence::new(Alphabet::Protein,
        "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVAAADAWGQGTLVTVSS").unwrap();
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::AHo2001,
        region_definition: t::RegionDefinition::Imgt,
    };
    let request = Request {
        id: 48,
        revision: t::request_revision(&molecule, &options, &limits, &selection).unwrap(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: molecule.clone(),
            options: options.clone(),
            limits: limits.clone(),
            selection: selection.clone(),
        },
    };
    let mut session = protocol::session::AnalysisSession::default();
    let reply =
        Response::decode(&session.process_request(&request.encode().unwrap()).unwrap()).unwrap();
    let AnalysisResult::Antibody(report) = reply.result else {
        panic!("antibody result")
    };
    assert_eq!(report.selection, selection);
    report
        .validate_for(&molecule, &options, &limits, &selection)
        .unwrap();
    let row = report.tracks[0]
        .residues
        .iter()
        .find(|row| row.source_index == 28)
        .unwrap();
    assert_eq!(row.assignment.as_ref().unwrap().position.to_string(), "31");
    assert_eq!(
        row.assignment.as_ref().unwrap().evidence,
        t::AssignmentEvidence::PrimaryAHoAnchor {
            fact_id: "primary-heavy-gap28".into()
        }
    );
    let mut wrong = report;
    wrong.tracks[0]
        .residues
        .iter_mut()
        .find(|row| row.source_index == 28)
        .unwrap()
        .assignment
        .as_mut()
        .unwrap()
        .position = "32".parse().unwrap();
    assert!(wrong.validate_binding(&reply.revision).is_err());
}

#[test]
fn actual_mouse_traj35_twelve_codon_tail_reaches_worker_track_position129() {
    let sequence = "GQQVQQSPASLVLQEGENAELQCNFSSTATQLQWFYQRPGGSLVSLLYNPSGTKHTGRLTSTTVTKERRSSLHISSSQITDSGTYFCAAAFGSGTKVIPCLP";
    let source = Molecule {
        name: "Literal mouseTRAJ35 complete codon tail".into(),
        sequence: Sequence::new(Alphabet::Protein, sequence).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let options = d::Options {
        references: n::v_mapping::ReferenceSelection {
            corpus: n::references::pin(n::references::MOUSE_TCR_ID).unwrap(),
            loci: vec![n::v_mapping::Locus::TcrAlpha],
        },
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 32,
        max_fr4_mismatches: 0,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: 2_000_000,
            max_endpoints_per_locus: 64,
            max_trace_states: 2_000_000,
        },
        max_scan_windows: 2_000_000,
        max_candidates: 64,
    };
    let settings = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    let context = t::request_revision(&source, &options, &limits, &settings).unwrap();
    let request = Request {
        id: 129,
        revision: context.clone(),
        job: AnalysisJob::AnalyzeAntibody {
            molecule: source.clone(),
            options: options.clone(),
            limits: limits.clone(),
            selection: settings.clone(),
        },
    };
    let response = Response::decode(
        &protocol::execution::process_request(&request.encode().unwrap()).unwrap(),
    )
    .unwrap();
    let AnalysisResult::Antibody(report) = response.result else {
        panic!("wrong result");
    };
    report.validate_binding(&context).unwrap();
    let label: n::Position = "129".parse().unwrap();
    let row = report
        .tracks
        .iter()
        .flat_map(|track| &track.residues)
        .find(|row| {
            row.assignment
                .as_ref()
                .is_some_and(|assignment| assignment.position == label)
        })
        .expect("actual source codon129 retained through wire decoder");
    assert_eq!(row.residue, 'P');
    assert_eq!(row.source_index + 1, sequence.len());
    assert_eq!(row.region, Some(t::Region::Fr4));
}

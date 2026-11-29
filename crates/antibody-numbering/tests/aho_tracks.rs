//! Full-source fixtures with independently transcribed primary gap/anchor facts.
use collagene_antibody_numbering::{
    self as n,
    aho::Segment,
    alternate_tracks::{IssueKind, Scope},
    domain_candidates as d,
    domain_tracks::{self as t, AssignmentEvidence, NumberingScheme, RegionDefinition},
    v_mapping::{self as v, Locus},
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
const V: &str = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC";
const J: &str = "WGQGTLVTVSS";
fn molecule(sequence: &str) -> Molecule {
    Molecule {
        name: "Independent AHo source".into(),
        sequence: Sequence::new(Alphabet::Protein, sequence).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    }
}
fn options(locus: Locus) -> d::Options {
    let mut references = v::ReferenceSelection::human_all();
    references.loci = vec![locus];
    d::Options {
        references,
        v_scoring: v::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 2,
    }
}
fn limits() -> d::Limits {
    d::Limits {
        v_mapping: v::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: 8,
    }
}
fn selection() -> t::Selection {
    t::Selection {
        numbering_scheme: NumberingScheme::AHo2001,
        region_definition: RegionDefinition::Imgt,
    }
}
fn analyze(source: &Molecule, locus: Locus) -> t::Report {
    t::analyze(
        source,
        &options(locus),
        &limits(),
        &selection(),
        &mut || false,
    )
    .unwrap()
}
fn label(track: &t::Track, index: usize) -> Option<String> {
    track
        .residues
        .iter()
        .find(|r| r.source_index == index)
        .and_then(|r| r.assignment.as_ref())
        .map(|a| a.position.to_string())
}
fn track_at(report: &t::Report, cys_index: usize) -> &t::Track {
    report
        .tracks
        .iter()
        .find(|t| label(t, cys_index).as_deref() == Some("23"))
        .expect("actual source-bound first cysteine")
}
#[test]
fn actual_heavy_source_has_two_gap_centers_and_a_fixed_internal_anchor() {
    let source = molecule(&format!("{V}ARDYGMDVAAADA{J}"));
    let report = analyze(&source, Locus::Heavy);
    let track = track_at(&report, 21);
    assert_eq!(track.unassigned_residues, 0, "{:#?}", track.issues);
    // Literal primary first-loop rule: N-half gap28 and C-half gaps34..38.
    let expected = [
        "23", "24", "25", "26", "27", "29", "30", "31", "32", "33", "39", "40", "41", "42", "43",
    ];
    assert_eq!(
        (21..=35)
            .map(|index| label(track, index).unwrap())
            .collect::<Vec<_>>(),
        expected
    );
    let anchor = track
        .residues
        .iter()
        .find(|row| row.source_index == 28)
        .unwrap();
    assert_eq!(anchor.residue, 'F');
    assert_eq!(
        anchor.assignment.as_ref().unwrap().evidence,
        AssignmentEvidence::PrimaryAHoAnchor {
            fact_id: "primary-heavy-gap28".into()
        }
    );
    report
        .validate_for(&source, &options(Locus::Heavy), &limits(), &selection())
        .unwrap();
    let mut alternative = selection();
    alternative.region_definition = RegionDefinition::AbM;
    let regions = t::analyze(
        &source,
        &options(Locus::Heavy),
        &limits(),
        &alternative,
        &mut || false,
    )
    .unwrap();
    assert_eq!(report.evidence, regions.evidence);
    assert_eq!(
        track
            .residues
            .iter()
            .map(|row| &row.assignment)
            .collect::<Vec<_>>(),
        track_at(&regions, 21)
            .residues
            .iter()
            .map(|row| &row.assignment)
            .collect::<Vec<_>>()
    );
}
fn structural_source(entry: &str) -> Molecule {
    let records: serde_json::Value = serde_json::from_str(include_str!(
        "../data/aho2001-rule-facts/structural-fixtures.json"
    ))
    .unwrap();
    let record = records["records"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["entry"] == entry)
        .unwrap();
    molecule(record["sequence"].as_str().unwrap())
}
#[test]
fn actual_complete_structural_sources_resolve_distinct_lambda_internal_anchor_profiles() {
    for (entry, internal, expected) in [
        (
            "2FB4",
            28,
            vec![
                "23", "24", "25", "26", "27", "29", "30", "31", "32", "33", "39", "40", "41", "42",
                "43",
            ],
        ),
        (
            "8FAB",
            27,
            vec![
                "23", "24", "25", "26", "29", "30", "31", "32", "39", "40", "41", "42", "43",
            ],
        ),
    ] {
        let source = structural_source(entry);
        let report = analyze(&source, Locus::Lambda);
        let track = track_at(&report, 21);
        assert_eq!(
            label(track, internal).as_deref(),
            Some("31"),
            "{entry}: {:#?}",
            track.issues
        );
        let actual = (21..21 + expected.len())
            .map(|index| label(track, index).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(actual, expected, "{entry}");
        assert!(
            !track
                .issues
                .iter()
                .any(|i| i.scope == Scope::AHo(Segment::FirstLoop)),
            "{entry}: {:#?}",
            track.issues
        );
        let row = track
            .residues
            .iter()
            .find(|row| row.source_index == internal)
            .unwrap();
        assert_eq!(
            row.assignment.as_ref().unwrap().evidence,
            AssignmentEvidence::PrimaryAHoAnchor {
                fact_id: format!("AHo2001-{entry}-lambda-loop1")
            }
        );
        report.validate_binding(&report.context_revision).unwrap();
    }
}
#[test]
fn equal_length_lambda_changes_do_not_mint_a_primary_internal_anchor() {
    let mut source = structural_source("2FB4");
    let mut changed = source.sequence.as_str().as_bytes().to_vec();
    changed[28] = b'V';
    source.sequence =
        Sequence::new(Alphabet::Protein, std::str::from_utf8(&changed).unwrap()).unwrap();
    let report = analyze(&source, Locus::Lambda);
    let track = track_at(&report, 21);
    assert!(
        track
            .issues
            .iter()
            .any(|i| i.scope == Scope::AHo(Segment::FirstLoop)
                && i.issue == IssueKind::MissingPrimaryInternalAnchor),
        "{:#?}",
        track.issues
    );
    assert!(label(track, 28).is_none());
    // The actual invariant tryptophan and other independently mapped sections survive.
    assert_eq!(label(track, 35).as_deref(), Some("43"));
}
#[test]
fn actual_long_junction_keeps_source_order_across_imgt_reverse_decimal_insertions() {
    let junction = "ARDYGMDVAAAADDDDEEEEKKKKK";
    assert_eq!(junction.len(), 25);
    let source = molecule(&format!("{V}{junction}{J}"));
    let report = analyze(&source, Locus::Heavy);
    let track = track_at(&report, 21);
    let labels = (V.len()..V.len() + 25)
        .map(|index| label(track, index).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(
        labels,
        [
            "107", "108", "109", "110", "111", "112", "113", "114", "115", "116", "117", "118",
            "119", "127", "128", "129", "130", "131", "132", "133", "134", "135", "136", "137",
            "138"
        ]
    );
    let imgt = t::analyze(
        &source,
        &options(Locus::Heavy),
        &limits(),
        &t::Selection {
            numbering_scheme: NumberingScheme::Imgt,
            region_definition: RegionDefinition::Imgt,
        },
        &mut || false,
    )
    .unwrap();
    assert!(imgt.tracks[0].residues.iter().any(|r| {
        r.assignment
            .as_ref()
            .is_some_and(|a| a.position.to_string() == "112.6")
    }));
    for row in &track.residues {
        assert_eq!(
            row.residue,
            source.sequence.as_str().as_bytes()[row.source_index] as char
        );
    }
}
#[test]
fn aho_source_settings_and_named_reference_scope_remain_exact_and_bounded() {
    let source = molecule(&format!("{V}ARDYGMDVAAADA{J}"));
    let report = analyze(&source, Locus::Heavy);
    let mut forged = report.clone();
    let anchor = forged.tracks[0]
        .residues
        .iter_mut()
        .find(|row| row.source_index == 28)
        .unwrap();
    anchor.assignment.as_mut().unwrap().evidence = AssignmentEvidence::PrimaryAHoAnchor {
        fact_id: "unrelated-source".into(),
    };
    assert!(forged.validate_binding(&report.context_revision).is_err());
    let mut withheld = report.clone();
    for mapping in &mut withheld.evidence.v_evidence.mappings {
        for projection in &mut mapping.projections {
            if let Some(invariants) = &mut projection.invariant_correspondences {
                invariants.retain(|m| m.reference_position != "30".parse().unwrap());
            }
        }
    }
    // The raw displayed IMGT loop labels still exist. They cannot replace the
    // withheld all-optimal internal reference correspondence.
    assert!(withheld.validate_binding(&report.context_revision).is_err());
    let mut low = limits();
    low.v_mapping.max_cells = 1;
    assert!(
        t::analyze(
            &source,
            &options(Locus::Heavy),
            &low,
            &selection(),
            &mut || false
        )
        .is_err()
    );
    let tcr = v::ReferenceSelection {
        corpus: n::references::pin(n::references::HUMAN_TCR_ID).unwrap(),
        loci: vec![Locus::TcrAlpha],
    };
    assert!(selection().validate_for_references(&tcr).is_err());
    let mouse = v::ReferenceSelection {
        corpus: n::references::pin(n::references::MOUSE_IGH_ID).unwrap(),
        loci: vec![Locus::Heavy],
    };
    assert!(selection().validate_for_references(&mouse).is_err());
}

#[test]
fn actual_kappa_source_uses_its_own_n_half_and_independent_c_half() {
    let v =
        "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYC";
    let source = molecule(&format!("{v}QQSYSTPLTFGQGTKVEIK"));
    let report = analyze(&source, Locus::Kappa);
    let track = track_at(&report, 22);
    assert_eq!(
        (22..=34)
            .map(|index| label(track, index).unwrap())
            .collect::<Vec<_>>(),
        [
            "23", "24", "25", "26", "29", "30", "31", "32", "39", "40", "41", "42", "43"
        ]
    );
    assert_eq!(
        track
            .residues
            .iter()
            .find(|row| row.source_index == 28)
            .unwrap()
            .assignment
            .as_ref()
            .unwrap()
            .evidence,
        AssignmentEvidence::PrimaryAHoAnchor {
            fact_id: "primary-kappa-gaps27-28".into()
        }
    );
}
#[test]
fn excess_actual_framework_loop_does_not_receive_invented_aho_insertion_letters() {
    let mut v = V.to_owned();
    v.insert(75, 'W');
    let source = molecule(&format!("{v}ARDYGMDVAAADA{J}"));
    let report = analyze(&source, Locus::Heavy);
    let track = track_at(&report, 21);
    assert!(
        track
            .issues
            .iter()
            .any(|issue| issue.scope == Scope::AHo(Segment::Fr3Hairpin)
                && issue.issue == IssueKind::UnsupportedLength { residues: 7 }),
        "{:#?}",
        track.issues
    );
    assert!(track.unassigned_residues > 0);
    assert_eq!(label(track, 28).as_deref(), Some("31"));
    assert!(
        track
            .residues
            .iter()
            .filter_map(|row| row.assignment.as_ref())
            .all(|assignment| assignment.position.insertion == n::Insertion::None)
    );
}

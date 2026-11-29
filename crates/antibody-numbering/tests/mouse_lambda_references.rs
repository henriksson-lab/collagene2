//! Literal source-bound routing and matched-end alternatives, not classifier calibration.
use collagene_antibody_numbering::{
    domain_candidates as d, domain_tracks as t, profile,
    references::{self, Corpus},
    v_mapping::{self, Locus, ReferenceSelection},
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
fn selection() -> ReferenceSelection {
    ReferenceSelection {
        corpus: collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGL_ID,
        )
        .unwrap(),
        loci: vec![Locus::Lambda],
    }
}
fn options() -> d::Options {
    d::Options {
        references: selection(),
        v_scoring: v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 64,
        max_fr4_mismatches: 3,
    }
}
fn limits() -> d::Limits {
    d::Limits {
        v_mapping: v_mapping::Limits {
            max_cells: profile::MAX_CELLS,
            max_endpoints_per_locus: profile::MAX_ENDPOINTS,
            max_trace_states: profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: d::MAX_CANDIDATES,
    }
}
#[test]
fn mouse_lambda_routes_two_actual_source_sets_and_preserves_distinct_fr4_ends() {
    let corpus = references::load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGL_ID,
        )
        .unwrap(),
    )
    .unwrap();
    let models = v_mapping::models(&selection(), &options().v_scoring, &mut || false).unwrap();
    assert_eq!(models.len(), 1);
    assert_eq!(models[0].locus, Locus::Lambda);
    assert_eq!(models[0].training_alleles.len(), 3);
    let prefix = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGLV-DXAF")
        .unwrap()
        .aligned_protein
        .replace('-', "");
    let sequence = format!("{prefix}ARDYFGGGTRLTVLD");
    let source = Molecule {
        name: "explicit lambda reference mosaic".into(),
        sequence: Sequence::new(Alphabet::Protein, &sequence).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let report = d::find_candidates(&source, &options(), &limits(), &mut || false).unwrap();
    let j_start = prefix.len() + 4;
    let alternatives = report
        .candidates
        .iter()
        .filter(|candidate| {
            candidate.v_endpoint == prefix.len() && candidate.cdr3.anchors.j_anchor_index == j_start
        })
        .collect::<Vec<_>>();
    let ends = alternatives
        .iter()
        .map(|candidate| candidate.source_end - j_start)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        ends,
        [10, 11]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
    );
    for candidate in alternatives {
        assert!(
            candidate
                .j_matches
                .iter()
                .all(|matched| matched.reference_protein.len() == candidate.fr4.len())
        );
        assert!(
            candidate
                .fr4
                .iter()
                .all(|residue| residue.position.number <= 128)
        );
    }
    let mut capped = limits();
    capped.max_candidates = 1;
    let limited = d::find_candidates(&source, &options(), &capped, &mut || false).unwrap();
    assert_eq!(limited.candidates.len(), 1);
    assert!(limited.pair_retention_truncated);
    assert_eq!(limited.windows_examined, report.windows_examined);
    assert_eq!(
        limited.qualified_pairs_in_retained_v,
        report.qualified_pairs_in_retained_v
    );
    assert!(
        report
            .reference_diagnostics
            .iter()
            .any(|note| note.contains("UWMQ"))
    );
    let track = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    track.validate_for_references(&selection()).unwrap();
    let unsupported = t::Selection {
        numbering_scheme: t::NumberingScheme::AHo2001,
        region_definition: t::RegionDefinition::Imgt,
    };
    assert!(unsupported.validate_for_references(&selection()).is_err());
    assert!(
        ReferenceSelection {
            corpus: collagene_antibody_numbering::references::pin(
                collagene_antibody_numbering::references::MOUSE_IGL_ID
            )
            .unwrap(),
            loci: vec![Locus::Heavy]
        }
        .validate()
        .is_err()
    );
    assert!(
        ReferenceSelection {
            corpus: collagene_antibody_numbering::references::pin(
                collagene_antibody_numbering::references::MOUSE_IGH_ID
            )
            .unwrap(),
            loci: vec![Locus::Lambda]
        }
        .validate()
        .is_err()
    );
}
#[test]
fn current_mouse_lambda_corpus_refuses_old_gate_and_changed_omission_or_j_tail() {
    let corpus = references::load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGL_ID,
        )
        .unwrap(),
    )
    .unwrap();
    for case in 0..4 {
        let mut value = serde_json::to_value(corpus).unwrap();
        match case {
            0 => value["version"] = 3.into(),
            1 => value["sources"][1]["excluded"] = serde_json::json!([]),
            2 => value["j_entries"][0]["trailing_nucleotides"] = serde_json::json!(""),
            _ => value["j_entries"][0]["provider_codon_frame"] = 1.into(),
        }
        let changed: Corpus = serde_json::from_value(value).unwrap();
        assert!(changed.revision().is_err());
    }
    let heavy = references::load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGH_ID,
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!((heavy.v_entries().len(), heavy.j_entries().len()), (95, 4));
    assert!(
        heavy
            .j_entries()
            .iter()
            .all(
                |entry| entry.fr4_positions.last().map(|p| p.number) == Some(128)
                    && entry.trailing_nucleotides == "G"
            )
    );
}

#[test]
fn mouse_lambda_named_j_tail_stays_unassigned_in_alternates_but_keeps_actual_imgt_regions() {
    use collagene_antibody_numbering::{
        alternate_tracks::{IssueKind, Scope},
        domain_tracks::{AssignmentEvidence, Region},
        martin::Framework,
    };
    // Independent literal source: IGLV-DXAF plus authored ARDY and the actual
    // 11-residue PG3G tail. Its supported 10-residue J alternatives end earlier.
    const PREFIX: &str = "QAVVTQESALTTSPGETVTLTCRSSTGAVTTSNYANWVQEKPDHLFTGLIGGTNNRAPGVPARFSGSLIGDKAALTITGAQTEDEAIYFC";
    let source = Molecule {
        name: "Explicit mouse lambda alternate correspondence".into(),
        sequence: Sequence::new(Alphabet::Protein, &format!("{PREFIX}ARDYFGGGTRLTVLD")).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let j_start = PREFIX.len() + 4;
    let baseline = t::analyze(
        &source,
        &options(),
        &limits(),
        &t::Selection {
            numbering_scheme: t::NumberingScheme::Imgt,
            region_definition: t::RegionDefinition::Imgt,
        },
        &mut || false,
    )
    .unwrap();
    for scheme in [
        t::NumberingScheme::Kabat1991,
        t::NumberingScheme::Chothia1997,
    ] {
        let report = t::analyze(
            &source,
            &options(),
            &limits(),
            &t::Selection {
                numbering_scheme: scheme.clone(),
                region_definition: t::RegionDefinition::Imgt,
            },
            &mut || false,
        )
        .unwrap();
        assert_eq!(report.evidence, baseline.evidence);
        assert_eq!(
            report.evidence.options.references.corpus,
            selection().corpus
        );
        let mut ends = std::collections::BTreeSet::new();
        for (candidate, track) in report
            .evidence
            .candidates
            .iter()
            .zip(&report.tracks)
            .filter(|(c, _)| {
                c.v_endpoint == PREFIX.len() && c.cdr3.anchors.j_anchor_index == j_start
            })
        {
            ends.insert(candidate.fr4.len());
            for (offset, expected) in (98..=107).enumerate() {
                let row = track
                    .residues
                    .iter()
                    .find(|r| r.source_index == j_start + offset)
                    .unwrap();
                let assignment = row.assignment.as_ref().unwrap();
                assert_eq!(assignment.position.to_string(), expected.to_string());
                assert_eq!(assignment.evidence, AssignmentEvidence::JFr4Reference);
                assert_eq!(row.region, Some(Region::Fr4));
            }
            assert!(
                track
                    .residues
                    .iter()
                    .filter_map(|r| r.assignment.as_ref())
                    .all(|a| a.position.number <= 107)
            );
            if candidate.fr4.len() == 11 {
                let row = track
                    .residues
                    .iter()
                    .find(|r| r.source_index == j_start + 10)
                    .unwrap();
                assert_eq!(row.residue, 'D');
                assert!(row.assignment.is_none());
                assert_eq!(row.region, Some(Region::Fr4));
                assert!(track.issues.iter().any(|i| i.numbering_scheme == scheme && i.scope == Scope::Framework(Framework::Fr4) && matches!(&i.issue, IssueKind::UnresolvedJCorrespondence { source_index, reference_position } if *source_index == j_start + 10 && reference_position.to_string() == "128")));
                let original = baseline
                    .tracks
                    .iter()
                    .find(|t| t.candidate_id == track.candidate_id)
                    .unwrap();
                assert_eq!(
                    original
                        .residues
                        .last()
                        .unwrap()
                        .assignment
                        .as_ref()
                        .unwrap()
                        .position
                        .to_string(),
                    "128"
                );
            } else {
                assert!(
                    !track
                        .issues
                        .iter()
                        .any(|i| matches!(i.issue, IssueKind::UnresolvedJCorrespondence { .. }))
                );
            }
        }
        assert_eq!(ends, [10, 11].into_iter().collect());
        report.validate_binding(&report.context_revision).unwrap();
    }
    let north = t::analyze(
        &source,
        &options(),
        &limits(),
        &t::Selection {
            numbering_scheme: t::NumberingScheme::Imgt,
            region_definition: t::RegionDefinition::North2011,
        },
        &mut || false,
    )
    .unwrap();
    assert_eq!(north.evidence, baseline.evidence);
    for (original, projected) in baseline.tracks.iter().zip(&north.tracks) {
        assert_eq!(
            original
                .residues
                .iter()
                .map(|r| &r.assignment)
                .collect::<Vec<_>>(),
            projected
                .residues
                .iter()
                .map(|r| &r.assignment)
                .collect::<Vec<_>>()
        );
    }
    north.validate_binding(&north.context_revision).unwrap();
}

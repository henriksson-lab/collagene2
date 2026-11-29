//! Independent literal TableII/III expectations plus actual source-bound tracks.
use collagene_antibody_numbering::{
    self as n,
    alternate_tracks::{IssueKind, Scope},
    domain_candidates as d,
    domain_tracks::{self as t, CdrStatus, NumberingScheme, Region, RegionDefinition},
    martin::Framework,
    v_mapping::{self as v, Locus},
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
const V: &str = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC";
const LOOP: &str = "ARDYGMDVAAADA";
const J: &str = "WGQGTLVTVSS";
fn source(v: &str) -> Molecule {
    Molecule {
        name: "Independently authored Martin/AbM source".into(),
        sequence: Sequence::new(Alphabet::Protein, &format!("{v}{LOOP}{J}")).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    }
}
fn options() -> d::Options {
    d::Options {
        references: v::ReferenceSelection::human_all(),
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
        max_fr4_mismatches: 1,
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
        max_candidates: 4,
    }
}
fn selection(
    numbering_scheme: NumberingScheme,
    region_definition: RegionDefinition,
) -> t::Selection {
    t::Selection {
        numbering_scheme,
        region_definition,
    }
}
fn labels(framework: Framework, locus: Locus, length: usize) -> Vec<String> {
    framework
        .layout(&locus, length)
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect()
}
#[test]
fn primary_table_ii_iii_hfr3_remaps_the_whole_frame_in_source_order() {
    assert_eq!(
        labels(Framework::Fr3, Locus::Heavy, 32),
        [
            "66", "67", "68", "69", "70", "71", "72", "72A", "72B", "72C", "73", "74", "75", "76",
            "77", "78", "79", "80", "81", "82", "83", "84", "85", "86", "87", "88", "89", "90",
            "91", "92", "93", "94",
        ]
    );
    // Former82A/B/C calls occupy80/81/82. Relabeling only suffixes is wrong.
    assert_eq!(
        &labels(Framework::Fr3, Locus::Heavy, 32)[17..20],
        &["80", "81", "82"]
    );
}
#[test]
fn primary_framework_insertions_deletions_and_caps_are_literal() {
    assert_eq!(
        labels(Framework::Fr2, Locus::Kappa, 16),
        [
            "35", "36", "37", "38", "39", "40", "40A", "41", "42", "43", "44", "45", "46", "47",
            "48", "49",
        ]
    );
    assert_eq!(
        labels(Framework::Fr2, Locus::Heavy, 13),
        [
            "36", "37", "38", "39", "40", "41", "43", "44", "45", "46", "47", "48", "49",
        ]
    );
    assert!(
        !labels(Framework::Fr1, Locus::Lambda, 22)
            .iter()
            .any(|p| p == "10")
    );
    assert!(
        !labels(Framework::Fr2, Locus::Kappa, 14)
            .iter()
            .any(|p| p == "41")
    );
    assert!(
        !labels(Framework::Fr3, Locus::Lambda, 31)
            .iter()
            .any(|p| p == "68")
    );
    assert_eq!(
        &labels(Framework::Fr3, Locus::Kappa, 40)[12..20],
        &["68A", "68B", "68C", "68D", "68E", "68F", "68G", "68H"]
    );
    assert_eq!(
        &labels(Framework::Fr1, Locus::Heavy, 34)[8..12],
        &["8A", "8B", "8C", "8D"]
    );
    assert!(
        Framework::Fr1
            .layout(&Locus::Heavy, 29)
            .unwrap_err()
            .to_string()
            .contains("conflicting")
    );
    for length in [0, 41, usize::MAX] {
        assert!(Framework::Fr3.layout(&Locus::Heavy, length).is_err());
    }
    // No extrapolated full biological FR4 from longer J-like input.
    assert!(Framework::Fr4.layout(&Locus::Lambda, 11).is_err());
}
#[test]
fn actual_martin_track_preserves_letters_coordinates_and_independent_imgt_regions() {
    let molecule = source(V);
    let choice = selection(NumberingScheme::Martin2008, RegionDefinition::Imgt);
    let report = t::analyze(&molecule, &options(), &limits(), &choice, &mut || false).unwrap();
    assert_eq!(report.tracks.len(), 1);
    let track = &report.tracks[0];
    assert_eq!(track.unassigned_residues, 0, "{:#?}", track.issues);
    for (index, label) in [
        (49, "50"),
        (58, "58"),
        (65, "65"),
        (73, "72A"),
        (74, "72B"),
        (75, "72C"),
        (76, "73"),
        (83, "80"),
        (84, "81"),
        (85, "82"),
    ] {
        let row = track
            .residues
            .iter()
            .find(|r| r.source_index == index)
            .unwrap();
        assert_eq!(row.assignment.as_ref().unwrap().position.to_string(), label);
        assert_eq!(
            row.residue,
            molecule.sequence.as_str().as_bytes()[index] as char
        );
    }
    report
        .validate_for(&molecule, &options(), &limits(), &choice)
        .unwrap();
    let mut forged = report.clone();
    forged.tracks[0]
        .residues
        .iter_mut()
        .find(|r| r.source_index == 73)
        .unwrap()
        .assignment
        .as_mut()
        .unwrap()
        .position = "73".parse().unwrap();
    assert!(forged.validate_binding(&report.context_revision).is_err());
}
#[test]
fn abm_regions_include_the_actual_additional_boundary_calls_without_renumbering() {
    let molecule = source(V);
    for scheme in [
        NumberingScheme::Imgt,
        NumberingScheme::Martin2008,
        NumberingScheme::Chothia1997,
    ] {
        let base = t::analyze(
            &molecule,
            &options(),
            &limits(),
            &selection(scheme.clone(), RegionDefinition::Imgt),
            &mut || false,
        )
        .unwrap();
        let abm = t::analyze(
            &molecule,
            &options(),
            &limits(),
            &selection(scheme, RegionDefinition::AbM),
            &mut || false,
        )
        .unwrap();
        assert_eq!(base.evidence, abm.evidence);
        let a = &base.tracks[0];
        let b = &abm.tracks[0];
        assert_eq!(
            a.residues.iter().map(|r| &r.assignment).collect::<Vec<_>>(),
            b.residues.iter().map(|r| &r.assignment).collect::<Vec<_>>()
        );
        assert_eq!(b.cdrs[0].status, CdrStatus::Mapped { start: 25, end: 35 });
        assert_eq!(b.cdrs[1].status, CdrStatus::Mapped { start: 49, end: 59 });
        assert_eq!(
            b.cdrs[2].status,
            CdrStatus::Mapped {
                start: V.len() + 2,
                end: V.len() + LOOP.len()
            }
        );
        let actual = &molecule.sequence.as_str()[V.len() + 2..V.len() + LOOP.len()];
        assert_eq!(actual, "DYGMDVAAADA");
        assert_eq!(
            t::abm_region(&Locus::Heavy, &"95".parse().unwrap()).unwrap(),
            Region::Cdr3
        );
        assert_eq!(
            t::chothia_canonical_region(&Locus::Heavy, &"95".parse().unwrap()).unwrap(),
            Region::Fr3
        );
        assert_eq!(
            t::abm_region(&Locus::Heavy, &"100A".parse().unwrap()).unwrap(),
            Region::Cdr3
        );
    }
}
#[test]
fn actual_short_heavy_first_framework_is_explicitly_unresolved() {
    let mut v = V.to_owned();
    v.remove(7);
    let molecule = source(&v);
    let choice = selection(NumberingScheme::Martin2008, RegionDefinition::Imgt);
    let report = t::analyze(&molecule, &options(), &limits(), &choice, &mut || false).unwrap();
    assert!(!report.tracks.is_empty());
    let track = &report.tracks[0];
    assert!(
        track
            .issues
            .iter()
            .any(|i| i.scope == Scope::Framework(Framework::Fr1)
                && i.issue == IssueKind::ConflictingHeavyFr1Deletion),
        "{:#?}",
        track.issues
    );
    assert!(
        track
            .residues
            .iter()
            .find(|r| r.source_index == 0)
            .unwrap()
            .assignment
            .is_none()
    );
    report
        .validate_for(&molecule, &options(), &limits(), &choice)
        .unwrap();
}
#[test]
fn martin_and_abm_do_not_extend_exact_mouse_reference_admission() {
    for references in [
        v::ReferenceSelection {
            corpus: n::references::pin(n::references::MOUSE_IGH_ID).unwrap(),
            loci: vec![Locus::Heavy],
        },
        v::ReferenceSelection {
            corpus: n::references::pin(n::references::MOUSE_IGL_ID).unwrap(),
            loci: vec![Locus::Lambda],
        },
    ] {
        assert!(
            selection(NumberingScheme::Martin2008, RegionDefinition::Imgt)
                .validate_for_references(&references)
                .is_err()
        );
        assert!(
            selection(NumberingScheme::Imgt, RegionDefinition::AbM)
                .validate_for_references(&references)
                .is_err()
        );
    }
}

#[test]
fn primary_martin_light_middle_loop_keeps_l52_insertions_and_before_l52_deletions() {
    use n::numbering_windows::{self as w, Convention, Window};
    let actual = |length| {
        w::layout(
            &Convention::Martin2008,
            &Locus::Lambda,
            &Window::MiddleLoop,
            length,
        )
        .unwrap()
        .residues
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
    };
    assert_eq!(actual(1), ["50"]);
    assert_eq!(actual(2), ["50", "51"]);
    assert_eq!(actual(3), ["50", "51", "52"]);
    assert_eq!(
        actual(8),
        ["50", "51", "52", "52A", "52B", "52C", "52D", "52E"]
    );
    assert!(
        w::layout(
            &Convention::Martin2008,
            &Locus::Kappa,
            &Window::MiddleLoop,
            9
        )
        .is_err()
    );
    // A literal conditional window, not a claim that these letters classify a domain.
    let mut molecule = source(V);
    molecule.sequence = Sequence::new(Alphabet::Protein, "MACDEFGHIW").unwrap();
    let anchors = w::Anchors {
        source_revision: n::source_revision(&molecule).unwrap(),
        left_index: 0,
        right_index: 9,
        provenance:
            "Independently supplied L49/L53 boundary assumptions; primary Martin TableIII/IV".into(),
    };
    let report = w::number_anchored_window(
        &molecule,
        &Convention::Martin2008,
        &Locus::Kappa,
        &Window::MiddleLoop,
        &anchors,
    )
    .unwrap();
    assert_eq!(report.residues[7].position.to_string(), "52E");
    assert_eq!(report.residues[7].source_index, 8);
    report
        .validate_for(
            &molecule,
            &Convention::Martin2008,
            &Locus::Kappa,
            &Window::MiddleLoop,
            &anchors,
        )
        .unwrap();
    let mut wrong = anchors;
    wrong.source_revision = "0".repeat(64);
    assert!(
        report
            .validate_for(
                &molecule,
                &Convention::Martin2008,
                &Locus::Kappa,
                &Window::MiddleLoop,
                &wrong
            )
            .is_err()
    );
}

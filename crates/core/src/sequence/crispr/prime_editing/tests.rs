use super::*;
use crate::{
    chemistry::Strand,
    sequence::{
        crispr::{self, design_export::ExportFormat},
        literal_edit::Edit,
        template::GuideBinding,
    },
};
use collagene_model::{Error, Molecule, Topology};
const SOURCE: &str = "ACGTACGTACGTACGTACGTTGGAACCGGTTAACC";
const TARGET: &str = "ACGTACGTACGTACGTACGTAGGAACCGGTTAACC";
const SCAFFOLD: &str =
    "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC";
fn fixture(
    source: &str,
    target: &str,
    topology: Topology,
    reverse: bool,
    first: usize,
    edit: Edit,
) -> (Molecule, Molecule, Request) {
    let source = Molecule::dna("original reference", source, topology).unwrap();
    let target = Molecule::dna(
        "independently authored intended reference",
        target,
        topology,
    )
    .unwrap();
    let options = crispr::GuideOptions::default();
    let candidate = crispr::design_guides(&source, &options)
        .unwrap()
        .candidates
        .into_iter()
        .find(|candidate| {
            candidate.reverse == reverse && candidate.guide_positions.first() == Some(&first)
        })
        .expect("literal intended guide/PAM locus");
    let request = Request {
        source_revision: source.revision(),
        intended_target_revision: target.revision(),
        guide: GuideBinding { options, candidate },
        profile: profiles().unwrap().remove(0).pin,
        edit,
        pbs_length: 8,
        rtt_length: 10,
        post_edit_homology: 4,
        limits: Limits::default(),
    };
    (source, target, request)
}
#[test]
fn literal_pbs_rtt_and_h840a_three_prime_end_match_both_stored_strands() {
    let cases = [
        (SOURCE, TARGET, false, 0, 20, "A", Strand::Top, 17, 16),
        (
            "GGTTAACCGGTTCCAACGTACGTACGTACGTACGT",
            "GGTTAACCGGTTCCTACGTACGTACGTACGTACGT",
            true,
            34,
            14,
            "T",
            Strand::Bottom,
            18,
            18,
        ),
    ];
    for (source, target, reverse, first, start, replacement, strand, boundary, primer) in cases {
        let (source, target, request) = fixture(
            source,
            target,
            Topology::Linear,
            reverse,
            first,
            Edit {
                start,
                delete_length: 1,
                replacement: replacement.into(),
            },
        );
        let original = source.clone();
        let report = assess(&source, &target, &request).unwrap();
        assert_eq!(
            report.rna,
            format!("ACGUACGUACGUACGUACGU{SCAFFOLD}GGUUCCUACGUACGUACG")
        );
        assert_eq!(report.encoded_extension_dna, "CGTAGGAACC");
        assert_eq!(
            report.nick,
            Nick {
                strand,
                stored_boundary: boundary,
                primer_three_prime_position: primer
            }
        );
        assert!(report.checks.intended_target_matches && report.checks.reference_changes);
        assert!(
            report.checks.pbs_complement_matches && report.checks.rtt_reverse_transcription_matches
        );
        assert!(report.checks.post_edit_homology_matches && report.checks.entire_edit_covered);
        assert_eq!(source, original);
        assert!(report.components[2].origins.iter().any(|origin| matches!(origin, Origin::Replacement { reverse: value, .. } if *value != reverse)));
        assert!(report.components[3].origins.iter().all(|origin| matches!(origin, Origin::SourceCall { reverse: value, .. } if *value != reverse)));
        report.validate_request(&source, &target, &request).unwrap();
    }
}
#[test]
fn insertions_deletions_and_origin_crossing_keep_exact_primer_and_template_coordinates() {
    let cases = [
        (
            "ACGTACGTACGTACGTACGTATGGAACCGGTTAACC",
            Edit {
                start: 20,
                delete_length: 0,
                replacement: "A".into(),
            },
            "CGTATGGAAC",
            "GUUCCAUACG",
        ),
        (
            "ACGTACGTACGTACGTACGTGGAACCGGTTAACC",
            Edit {
                start: 20,
                delete_length: 1,
                replacement: String::new(),
            },
            "CGTGGAACCG",
            "CGGUUCCACG",
        ),
    ];
    for (target, edit, extension, rtt) in cases {
        let (source, target, request) = fixture(SOURCE, target, Topology::Linear, false, 0, edit);
        let report = assess(&source, &target, &request).unwrap();
        assert_eq!(report.encoded_extension_dna, extension);
        assert_eq!(
            &report.rna[report.components[2].start..report.components[2].end],
            rtt
        );
        assert!(report.checks.intended_target_matches && report.checks.post_edit_homology_matches);
    }
    // Stored origin twelve calls into SOURCE; PBS wraps that origin, while the
    // nick-centered physical coordinate path remains one distinct source turn.
    let (source, target, request) = fixture(
        "ACGTACGTTGGAACCGGTTAACCACGTACGTACGT",
        "ACGTACGTAGGAACCGGTTAACCACGTACGTACGT",
        Topology::Circular,
        false,
        23,
        Edit {
            start: 8,
            delete_length: 1,
            replacement: "A".into(),
        },
    );
    let report = assess(&source, &target, &request).unwrap();
    assert_eq!(report.nick.stored_boundary, 5);
    assert_eq!(
        &report.rna[report.components[3].start..report.components[3].end],
        "UACGUACG"
    );
    assert_eq!(report.encoded_extension_dna, "CGTAGGAACC");
    assert!(report.checks.intended_target_matches);
    let positions = report.components[3]
        .origins
        .iter()
        .map(|origin| match origin {
            Origin::SourceCall { position, .. } => *position,
            _ => panic!("PBS must be original source calls"),
        })
        .collect::<Vec<_>>();
    assert_eq!(positions, vec![4, 3, 2, 1, 0, 34, 33, 32]);
    let reversed_source = source.sequence.reverse_complement().unwrap();
    let reversed_target = target.sequence.reverse_complement().unwrap();
    let (source, target, request) = fixture(
        reversed_source.as_str(),
        reversed_target.as_str(),
        Topology::Circular,
        true,
        11,
        Edit {
            start: 26,
            delete_length: 1,
            replacement: "T".into(),
        },
    );
    let report = assess(&source, &target, &request).unwrap();
    assert_eq!(
        report.nick,
        Nick {
            strand: Strand::Bottom,
            stored_boundary: 30,
            primer_three_prime_position: 30
        }
    );
    assert_eq!(report.encoded_extension_dna, "CGTAGGAACC");
    assert!(report.checks.intended_target_matches && report.checks.post_edit_homology_matches);
}
#[test]
fn unsupported_geometry_stale_pins_and_small_actual_work_never_certify_a_design() {
    let (source, target, request) = fixture(
        SOURCE,
        TARGET,
        Topology::Linear,
        false,
        0,
        Edit {
            start: 20,
            delete_length: 1,
            replacement: "A".into(),
        },
    );
    for (start, deleted) in [(16, 1), (16, 2)] {
        let mut wrong = request.clone();
        wrong.edit.start = start;
        wrong.edit.delete_length = deleted;
        assert!(assess(&source, &target, &wrong).is_err());
    }
    let mut short = request.clone();
    short.rtt_length = 7;
    assert!(assess(&source, &target, &short).is_err());
    let mut stale = request.clone();
    stale.source_revision = "0".repeat(64);
    assert!(assess(&source, &target, &stale).is_err());
    let mut stale = request.clone();
    stale.profile.revision = "0".repeat(64);
    assert!(assess(&source, &target, &stale).is_err());
    let mut stale = request.clone();
    stale.guide.candidate.nominal_top_cut = Some(18);
    assert!(assess(&source, &target, &stale).is_err());
    let mut limited = request.clone();
    limited.limits.max_work = 1;
    assert!(matches!(
        assess(&source, &target, &limited),
        Err(Error::TooLarge)
    ));
    // A complete genuine report for another valid request cannot be rebound by
    // replacing its context and recalculating the unkeyed documentary hash.
    let mut revised_request = request.clone();
    revised_request.pbs_length = 9;
    let mut revised_report = assess(&source, &target, &revised_request).unwrap();
    let original_context = revision(&source, &target, &request).unwrap();
    revised_report.context_revision = original_context.clone();
    revised_report.report_revision.clear();
    revised_report.report_revision = crate::encoding::bounded_json::hash(&revised_report).unwrap();
    assert!(revised_report.validate_binding(&original_context).is_err());
    let mut different_target = target.clone();
    different_target.sequence = collagene_model::Sequence::dna(SOURCE).unwrap();
    let mut mismatch = request.clone();
    mismatch.intended_target_revision = different_target.revision();
    let report = assess(&source, &different_target, &mismatch).unwrap();
    assert!(!report.checks.intended_target_matches);
    assert_eq!(different_target.sequence.as_str(), SOURCE);
}
#[test]
fn exports_keep_rna_alphabet_dna_design_purpose_and_bound_every_format() {
    let (source, target, request) = fixture(
        SOURCE,
        TARGET,
        Topology::Linear,
        false,
        0,
        Edit {
            start: 20,
            delete_length: 1,
            replacement: "A".into(),
        },
    );
    let report = assess(&source, &target, &request).unwrap();
    for format in [
        ExportFormat::Json,
        ExportFormat::RnaFasta,
        ExportFormat::DnaFasta,
        ExportFormat::Csv,
        ExportFormat::Tsv,
        ExportFormat::Html,
        ExportFormat::Pdf,
    ] {
        let output = report.export(&source, &target, &request, format).unwrap();
        output
            .validate_binding(&export_revision(&source, &target, &request, format).unwrap())
            .unwrap();
        assert!(!output.bytes.is_empty());
        let mut tampered = output.clone();
        tampered.bytes.push(b'X');
        assert!(tampered.validate_binding(&output.context_revision).is_err());
        if format == ExportFormat::RnaFasta {
            assert!(
                std::str::from_utf8(&output.bytes)
                    .unwrap()
                    .contains(&report.rna)
            );
        }
        if format == ExportFormat::Csv {
            assert!(
                std::str::from_utf8(&output.bytes)
                    .unwrap()
                    .contains("Sequence design")
            );
        }
    }
}

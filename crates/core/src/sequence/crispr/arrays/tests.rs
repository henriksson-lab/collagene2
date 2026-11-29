use super::*;
use crate::sequence::{
    crispr::{
        self, ReferenceBorrow,
        design_export::{DesignKind, ExportFormat},
    },
    template::GuideBinding,
};
use collagene_model::{Molecule, Sequence, Topology};
const GUIDE1: &str = "ACGTACGTACGTACGTACGTACG";
const GUIDE2: &str = "GATTACAGATTACAGATTACAGA";
const REPEAT: &str = "AAUUUCUACUCUUGUAGAU";
fn binding(
    molecule: &Molecule,
    profile: crispr::NucleaseProfile,
    reverse: bool,
    first: usize,
) -> GuideBinding {
    let options = crispr::GuideOptions {
        profile,
        ..Default::default()
    };
    let candidate = crispr::design_guides(molecule, &options)
        .unwrap()
        .candidates
        .into_iter()
        .find(|candidate| {
            candidate.reverse == reverse && candidate.guide_positions.first() == Some(&first)
        })
        .expect("literal source-bound guide locus");
    GuideBinding { options, candidate }
}
fn request(guides: Vec<BoundGuide>) -> Request {
    Request {
        profile: profiles().unwrap().remove(0).pin,
        guides,
        limits: Limits::default(),
    }
}
fn occurrence(id: &str, source_id: &str, source: &Molecule, guide: GuideBinding) -> BoundGuide {
    BoundGuide {
        occurrence_id: id.into(),
        source_id: source_id.into(),
        source_revision: source.revision(),
        guide,
    }
}
#[test]
fn actual_ordered_guide_occurrences_keep_repeat_policy_reverse_calls_and_distinct_source_roles() {
    let a = Molecule::dna(
        "first exact source",
        &format!("TTTA{GUIDE1}"),
        Topology::Linear,
    )
    .unwrap();
    let b_sequence = Sequence::dna(&format!("TTTC{GUIDE2}"))
        .unwrap()
        .reverse_complement()
        .unwrap();
    let b = Molecule::dna(
        "second reverse source",
        b_sequence.as_str(),
        Topology::Linear,
    )
    .unwrap();
    let a_guide = binding(&a, crispr::cas12a(), false, 4);
    let b_guide = binding(&b, crispr::cas12a(), true, b.sequence.len() - 5);
    let sources = [
        ReferenceBorrow {
            id: "a",
            molecule: &a,
            build: None,
            accession: None,
        },
        ReferenceBorrow {
            id: "b",
            molecule: &b,
            build: Some("declared assembly"),
            accession: None,
        },
    ];
    let request = request(vec![
        occurrence("first", "a", &a, a_guide.clone()),
        occurrence("second", "b", &b, b_guide),
        occurrence("first-used-again", "a", &a, a_guide),
    ]);
    let report = assess(&sources, &request).unwrap();
    let output = report.output.as_ref().unwrap();
    assert_eq!(
        output.rna,
        format!(
            "{REPEAT}{}{REPEAT}{}{REPEAT}{}",
            GUIDE1.replace('T', "U"),
            GUIDE2.replace('T', "U"),
            GUIDE1.replace('T', "U")
        )
    );
    assert_eq!(output.components.len(), 6);
    assert_eq!(
        output.components.last().unwrap().kind,
        ComponentKind::Spacer
    );
    assert_eq!(
        output.components[1].source_calls,
        output.components[5].source_calls
    );
    assert_ne!(output.components[1].start, output.components[5].start);
    assert!(
        output.components[3]
            .source_calls
            .iter()
            .all(|call| call.reverse)
    );
    assert_eq!(report.sources.len(), 2);
    assert_eq!(
        report.rows.iter().map(|row| row.index).collect::<Vec<_>>(),
        vec![0, 1, 2]
    );
    report.validate_request(&sources, &request).unwrap();
    let table = report
        .export(&sources, &request, ExportFormat::Csv)
        .unwrap();
    assert_eq!(table.kind, DesignKind::CrisprArray);
    assert!(
        String::from_utf8(table.bytes)
            .unwrap()
            .contains("Sequence design")
    );
}
#[test]
fn unsupported_and_uncertain_rows_keep_indices_and_never_become_a_compacted_partial_array() {
    let ready = Molecule::dna("ready", &format!("TTTA{GUIDE1}"), Topology::Linear).unwrap();
    let other = Molecule::dna(
        "other nuclease",
        "ACGTACGTACGTACGTACGTTGG",
        Topology::Linear,
    )
    .unwrap();
    let unknown = Molecule::dna(
        "uncertain spacer",
        "TTTANNNNNNNNNNNNNNNNNNNNNNN",
        Topology::Linear,
    )
    .unwrap();
    let sources = [
        ReferenceBorrow {
            id: "ready",
            molecule: &ready,
            build: None,
            accession: None,
        },
        ReferenceBorrow {
            id: "other",
            molecule: &other,
            build: None,
            accession: None,
        },
        ReferenceBorrow {
            id: "unknown",
            molecule: &unknown,
            build: None,
            accession: None,
        },
    ];
    let request = request(vec![
        occurrence(
            "row0",
            "ready",
            &ready,
            binding(&ready, crispr::cas12a(), false, 4),
        ),
        occurrence(
            "row1",
            "other",
            &other,
            binding(&other, crispr::spcas9(), false, 0),
        ),
        occurrence(
            "row2",
            "unknown",
            &unknown,
            binding(&unknown, crispr::cas12a(), false, 4),
        ),
    ]);
    let report = assess(&sources, &request).unwrap();
    assert_eq!(
        report.rows.iter().map(|row| &row.state).collect::<Vec<_>>(),
        vec![&State::Ready, &State::Unsupported, &State::Unresolved]
    );
    assert!(report.output.is_none());
    assert_eq!(report.rows[2].occurrence_id, "row2");
    report.validate_request(&sources, &request).unwrap();
    assert!(
        report
            .export(&sources, &request, ExportFormat::RnaFasta)
            .is_err()
    );
    let json = report
        .export(&sources, &request, ExportFormat::Json)
        .unwrap();
    assert!(
        String::from_utf8(json.bytes)
            .unwrap()
            .contains("\"output\": null")
    );
}
#[test]
fn exact_pins_role_identity_aggregate_work_and_output_binding_refuse_without_mutation() {
    let source = Molecule::dna(
        "same source sequence",
        &format!("TTTA{GUIDE1}"),
        Topology::Linear,
    )
    .unwrap();
    let before = source.clone();
    let guide = binding(&source, crispr::cas12a(), false, 4);
    // Equal bytes do not collapse caller-bound roles. Transport binds each role
    // to its exact immutable source event separately.
    let sources = [
        ReferenceBorrow {
            id: "stock-a",
            molecule: &source,
            build: None,
            accession: None,
        },
        ReferenceBorrow {
            id: "stock-b",
            molecule: &source,
            build: None,
            accession: None,
        },
    ];
    let request = request(vec![
        occurrence("a", "stock-a", &source, guide.clone()),
        occurrence("b", "stock-b", &source, guide),
    ]);
    let report = assess(&sources, &request).unwrap();
    assert_eq!(report.sources.len(), 2);
    assert_eq!(report.sources[0].revision, report.sources[1].revision);
    assert_ne!(report.sources[0].id, report.sources[1].id);
    let mut wrong = request.clone();
    wrong.guides[1].source_revision = "0".repeat(64);
    assert!(assess(&sources, &wrong).is_err());
    let mut wrong = request.clone();
    wrong.guides[1].occurrence_id = wrong.guides[0].occurrence_id.clone();
    assert!(assess(&sources, &wrong).is_err());
    let mut wrong = request.clone();
    wrong.profile.revision = "0".repeat(64);
    assert!(assess(&sources, &wrong).is_err());
    let mut wrong = request.clone();
    wrong.guides[0].guide.candidate.id = "0".repeat(64);
    assert!(assess(&sources, &wrong).is_err());
    let mut limited = request.clone();
    limited.limits.max_work = 2;
    assert!(matches!(assess(&sources, &limited), Err(Error::TooLarge)));
    let mut limited = request.clone();
    for index in 2..16 {
        let mut row = limited.guides[index % 2].clone();
        row.occurrence_id = format!("repeat-{index}");
        limited.guides.push(row);
    }
    limited.limits.max_report_bytes = 4096;
    assert!(matches!(assess(&sources, &limited), Err(Error::TooLarge)));
    let mut tampered = report.clone();
    tampered.output.as_mut().unwrap().components[1].source_calls[0].reverse = true;
    assert!(tampered.validate_request(&sources, &request).is_err());
    assert_eq!(source, before);
}

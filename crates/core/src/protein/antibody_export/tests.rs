use super::*;
use crate::{
    antibody_numbering::{domain_candidates as d, v_mapping},
    formats::alignment::{AlignmentFormat, import_alignment},
};
use collagene_model::{Alphabet, Sequence, Topology};

const SEQUENCE: &str = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVWGQGTLVTVSS";

#[test]
fn multiple_row_exports_keep_distinct_sources_columns_headers_and_atomic_refusal() {
    let doc = import_alignment(
        format!(">left\n--{SEQUENCE}--\n>right\n{SEQUENCE}----\n").as_bytes(),
        AlignmentFormat::AlignedFasta,
        Alphabet::Protein,
        "Two independently projected rows",
    )
    .unwrap();
    let (o, l, s) = options();
    let reports = doc
        .rows
        .iter()
        .map(|row| {
            let source = antibody_alignment::source(&doc, &row.id).unwrap();
            antibody_alignment::analyze(&doc, &source, &o, &l, &s, &mut || false).unwrap()
        })
        .collect::<Vec<_>>();
    let rows = [(&reports[0], 0), (&reports[1], 0)];
    let tsv = alignment_rows(&doc, &rows, Scope::Cdr3, Format::ResiduesTsv).unwrap();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.bytes.as_slice());
    let headers = reader.headers().unwrap().clone();
    let label = headers.iter().position(|h| h == "Source label").unwrap();
    let residue = headers
        .iter()
        .position(|h| h == "Source residue (1-based)")
        .unwrap();
    let column = headers
        .iter()
        .position(|h| h.starts_with("Alignment column"))
        .unwrap();
    let records = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(records.len(), 16);
    for row in &records {
        let shift = if &row[label] == "left" {
            2
        } else {
            assert_eq!(&row[label], "right");
            0
        };
        assert_eq!(
            row[column].parse::<usize>().unwrap(),
            row[residue].parse::<usize>().unwrap() + shift
        );
    }
    let fasta = String::from_utf8(
        alignment_rows(&doc, &rows, Scope::Cdr3, Format::RegionFasta)
            .unwrap()
            .bytes,
    )
    .unwrap();
    let identifiers = fasta
        .lines()
        .filter(|line| line.starts_with('>'))
        .map(|line| line.split_whitespace().next().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(identifiers.len(), 2);
    assert_ne!(identifiers[0], identifiers[1]);
    assert_eq!(fasta.lines().filter(|line| *line == "ARDYGMDV").count(), 2);
    let html = String::from_utf8(
        alignment_rows(&doc, &rows, Scope::Cdr3, Format::Html)
            .unwrap()
            .bytes,
    )
    .unwrap();
    assert_eq!(html.matches("<!doctype html>").count(), 1);
    assert_eq!(html.matches("<section>").count(), 2);
    assert_eq!(html.matches("</html>").count(), 1);
    assert!(alignment_rows(&doc, &[], Scope::Cdr3, Format::Html).is_err());
    assert!(
        alignment_rows(
            &doc,
            &[(&reports[0], 0), (&reports[0], 0)],
            Scope::Cdr3,
            Format::Html
        )
        .is_err()
    );
    let mut wrong = reports[1].clone();
    wrong.residue_columns[0] += 1;
    assert!(
        alignment_rows(
            &doc,
            &[(&reports[0], 0), (&wrong, 0)],
            Scope::Cdr3,
            Format::RegionFasta
        )
        .is_err()
    );
    assert!(
        alignment_rows(
            &doc,
            &[(&reports[0], 0), (&reports[1], usize::MAX)],
            Scope::Cdr3,
            Format::Html
        )
        .is_err()
    );
}

fn options() -> (d::Options, d::Limits, t::Selection) {
    (
        d::Options {
            references: v_mapping::ReferenceSelection::human_all(),
            v_scoring: v_mapping::Scoring {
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
        },
        d::Limits {
            v_mapping: v_mapping::Limits {
                max_cells: n::profile::MAX_CELLS,
                max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
                max_trace_states: n::profile::MAX_TRACE_STATES,
            },
            max_scan_windows: d::MAX_SCAN_WINDOWS,
            max_candidates: 32,
        },
        t::Selection {
            numbering_scheme: t::NumberingScheme::Imgt,
            region_definition: t::RegionDefinition::Imgt,
        },
    )
}
fn fixture() -> (Molecule, EventBinding, t::Report) {
    let source = Molecule {
        name: "Conditional export".into(),
        sequence: Sequence::new(Alphabet::Protein, SEQUENCE).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let event = EventBinding {
        document_id: "document </dd><script>alert(1)</script>\n@foreign".into(),
        event_id: "event\t1".into(),
        revision: source.revision(),
    };
    let (o, l, s) = options();
    let report = t::analyze(&source, &o, &l, &s, &mut || false).unwrap();
    assert!(!report.tracks.is_empty());
    (source, event, report)
}
#[test]
fn selected_region_exports_literal_calls_exact_labels_source_and_safe_html() {
    let (source, event, report) = fixture();
    let request = Request {
        candidate_index: 0,
        scope: Scope::Cdr3,
        format: Format::RegionFasta,
    };
    let output = document(&source, &event, &report, request).unwrap();
    let fasta = String::from_utf8(output.bytes).unwrap();
    let lines = fasta.lines().collect::<Vec<_>>();
    assert_eq!(
        lines.len(),
        2,
        "opaque identifiers cannot inject FASTA records"
    );
    assert_eq!(lines[1], "ARDYGMDV");
    assert!(lines[0].contains(&report.context_revision));
    assert!(lines[0].contains(&source.name));
    assert!(lines[0].contains("Cdr3") || lines[0].contains("CDR3"));
    let tsv = document(
        &source,
        &event,
        &report,
        Request {
            format: Format::ResiduesTsv,
            ..request
        },
    )
    .unwrap();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(tsv.bytes.as_slice());
    let headers = reader.headers().unwrap().clone();
    let position = headers
        .iter()
        .position(|s| s.starts_with("Conditional position"))
        .unwrap();
    let source_index = headers
        .iter()
        .position(|s| s.starts_with("Source residue ("))
        .unwrap();
    let records = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(records.len(), 8);
    assert_eq!(&records[0][source_index], "97");
    assert_eq!(&records[0][position], "105");
    assert!(records.iter().all(|row| row.len() == headers.len()));
    let html = String::from_utf8(
        document(
            &source,
            &event,
            &report,
            Request {
                format: Format::Html,
                ..request
            },
        )
        .unwrap()
        .bytes,
    )
    .unwrap();
    assert!(!html.contains("<script>"));
    assert!(html.contains("&lt;script&gt;"));
    assert!(html.contains("class=\"cdr3\""));
    assert!(html.contains("not proof of a complete biological domain"));
}
#[test]
fn stale_sources_absent_candidates_and_unresolved_regions_cannot_be_exported_as_complete() {
    let (mut source, event, report) = fixture();
    let request = Request {
        candidate_index: 0,
        scope: Scope::Cdr1,
        format: Format::RegionFasta,
    };
    let mut wrong = event.clone();
    wrong.revision = "0".repeat(64);
    assert!(document(&source, &wrong, &report, request).is_err());
    assert!(
        document(
            &source,
            &event,
            &report,
            Request {
                candidate_index: report.tracks.len(),
                ..request
            }
        )
        .is_err()
    );
    let mut track = report.tracks[0].clone();
    track
        .cdrs
        .iter_mut()
        .find(|c| c.kind == t::Region::Cdr1)
        .unwrap()
        .status = t::CdrStatus::Unresolved;
    assert!(Scope::Cdr1.rows(&track).is_err());
    let original_name = source.name.clone();
    source.name.push_str(" changed");
    assert!(document(&source, &event, &report, request).is_err());
    source.name = original_name;
    let mut changed = report.clone();
    changed.tracks[0].residues[0].residue = 'A';
    assert!(document(&source, &event, &changed, request).is_err());
    assert_eq!(spreadsheet("  =SUM(1)"), "'  =SUM(1)");
}
#[test]
fn alignment_export_uses_actual_columns_without_numbering_gaps_or_retargeting_equal_rows() {
    let doc = import_alignment(
        format!(
            ">a\n--{}---{}--\n>b\n--{}---{}--\n",
            &SEQUENCE[..100],
            &SEQUENCE[100..],
            &SEQUENCE[..100],
            &SEQUENCE[100..]
        )
        .as_bytes(),
        AlignmentFormat::AlignedFasta,
        Alphabet::Protein,
        "Rows",
    )
    .unwrap();
    let source = antibody_alignment::source(&doc, &doc.rows[0].id).unwrap();
    let (o, l, s) = options();
    let report = antibody_alignment::analyze(&doc, &source, &o, &l, &s, &mut || false).unwrap();
    let output = alignment(
        &doc,
        &report,
        Request {
            candidate_index: 0,
            scope: Scope::Cdr3,
            format: Format::ResiduesTsv,
        },
    )
    .unwrap();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(output.bytes.as_slice());
    let headers = reader.headers().unwrap().clone();
    let residue = headers
        .iter()
        .position(|s| s.starts_with("Source residue ("))
        .unwrap();
    let column = headers
        .iter()
        .position(|s| s.starts_with("Alignment column ("))
        .unwrap();
    for row in reader.records() {
        let row = row.unwrap();
        let index = row[residue].parse::<usize>().unwrap() - 1;
        assert_eq!(
            row[column].parse::<usize>().unwrap() - 1,
            index + 2 + if index >= 100 { 3 } else { 0 }
        );
    }
    let mut wrong = report.clone();
    wrong.source.row_id = doc.rows[1].id.clone();
    assert!(
        alignment(
            &doc,
            &wrong,
            Request {
                candidate_index: 0,
                scope: Scope::SupportedInterval,
                format: Format::Html
            }
        )
        .is_err()
    );
    let mut wrong = report.clone();
    wrong.residue_columns[0] += 1;
    assert!(
        alignment(
            &doc,
            &wrong,
            Request {
                candidate_index: 0,
                scope: Scope::SupportedInterval,
                format: Format::Html
            }
        )
        .is_err()
    );
}

#[test]
fn linked_region_request_reuses_exact_current_conditional_cdr_rows() {
    let (source, event, report) = fixture();
    let request = linked_request(
        &source,
        &event,
        &report,
        0,
        Scope::Cdr3,
        crate::sequence::translation_reference::linked::Limits::default(),
    )
    .unwrap();
    let start = SEQUENCE.find("ARDYGMDV").unwrap();
    assert_eq!(request.protein, event);
    assert_eq!(
        request.intervals,
        vec![
            crate::sequence::translation_reference::linked::ProteinInterval {
                start,
                end: start + 8
            }
        ]
    );
    // This helper selects numbering rows only. A protein-only import still has
    // no retained source translation and cannot pass the native linked inspector.
    assert!(
        linked_request(
            &source,
            &event,
            &report,
            usize::MAX,
            Scope::Cdr3,
            Default::default()
        )
        .is_err()
    );
    let mut stale = event;
    stale.revision = "0".repeat(64);
    assert!(linked_request(&source, &stale, &report, 0, Scope::Cdr3, Default::default()).is_err());
}

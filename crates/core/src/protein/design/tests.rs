//! Literal target and source-ordinal oracles; no physical assembly is implied.
use super::*;
use crate::{
    documents::workspace::Workspace,
    material::lineage::EventBinding,
    sequence::{codon_design as codon, translation},
};
use collagene_model::{Alphabet, Feature, Location, Molecule, Sequence, Topology};

fn protein(name: &str, sequence: &str) -> Molecule {
    Molecule {
        name: name.into(),
        sequence: Sequence::new(Alphabet::Protein, sequence).unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    }
}
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn fixture() -> (Workspace, Request) {
    let mut source = protein("source A", "MKWV");
    source.features.push(Feature {
        kind: "domain".into(),
        location: Location::range(1, 3),
        qualifiers: vec![("label".into(), Some("actual source domain".into()))],
        needs_review: false,
    });
    source.features.push(Feature {
        kind: "misc_feature".into(),
        location: Location::range(0, 4),
        qualifiers: vec![("label".into(), Some("clipped full source".into()))],
        needs_review: false,
    });
    let mut other = source.clone();
    other.name = "source B: same letters, independent event".into();
    let workspace = Workspace::from_documents("protein handoff", vec![source, other], 0).unwrap();
    let request = Request {
        name: "independently declared MKWGSKW".into(),
        sources: vec![
            Source {
                id: "left".into(),
                event: event(&workspace, 0),
            },
            Source {
                id: "right".into(),
                event: event(&workspace, 1),
            },
        ],
        segments: vec![
            Segment {
                id: "N domain".into(),
                kind: SegmentKind::Source {
                    source_id: "left".into(),
                    start: 0,
                    end: 3,
                },
            },
            Segment {
                id: "explicit GS linker".into(),
                kind: SegmentKind::Linker {
                    sequence: "GS".into(),
                },
            },
            Segment {
                id: "C domain".into(),
                kind: SegmentKind::Source {
                    source_id: "right".into(),
                    start: 1,
                    end: 3,
                },
            },
        ],
        terminal_stop: false,
        variants: vec![],
        limits: Limits::default(),
    };
    (workspace, request)
}

#[test]
fn literal_protein_handoff_retains_order_occurrences_and_annotation_ordinals() {
    let (workspace, request) = fixture();
    let before = crate::material::lineage::workspace_fingerprint(&workspace).unwrap();
    let report = compile(&workspace, &request).unwrap();
    assert_eq!(report.target.sequence.as_str(), "MKWGSKW");
    assert_eq!(
        report
            .segments
            .iter()
            .map(|s| (s.target_start, s.target_end))
            .collect::<Vec<_>>(),
        vec![(0, 3), (3, 5), (5, 7)]
    );
    assert_ne!(report.sources[0].event, report.sources[1].event);
    assert_eq!(
        report.annotations[0].mapped[0],
        AnnotationBinding {
            source_feature_index: 0,
            target_feature_index: 0
        }
    );
    assert_eq!(
        report.annotations[1].mapped[0],
        AnnotationBinding {
            source_feature_index: 0,
            target_feature_index: 2
        }
    );
    assert_eq!(report.target.features[0].location, Location::range(1, 3));
    assert_eq!(report.target.features[2].location, Location::range(5, 7));
    assert!(report.target.features[1].needs_review);
    assert!(report.target.features[3].needs_review);
    assert!(report.coding_source().unwrap().features.is_empty());
    report.validate_request(&workspace, &request).unwrap();
    assert_eq!(
        crate::material::lineage::workspace_fingerprint(&workspace).unwrap(),
        before
    );

    // A second actual occurrence of the SAME source is retained, not deduped.
    let mut repeated = request.clone();
    repeated.sources.pop();
    if let SegmentKind::Source { source_id, .. } = &mut repeated.segments[2].kind {
        *source_id = "left".into();
    }
    let repeated = compile(&workspace, &repeated).unwrap();
    assert_eq!(repeated.target.sequence.as_str(), "MKWGSKW");
    assert_eq!(repeated.annotations.len(), 2);
    assert_eq!(repeated.target.features.len(), 4);
    assert_ne!(repeated.context_revision, report.context_revision);
}

#[test]
fn actual_host_variant_is_independently_checked_and_ordinary_translation_matches_target() {
    let (workspace, mut request) = fixture();
    let host = codon::hosts::catalogue().unwrap().remove(0);
    request.terminal_stop = true;
    request.variants.push(Variant {
        id: "MG1655 observed preferences".into(),
        options: codon::DesignOptions {
            genetic_code: host.genetic_code,
            preferences: codon::CodonPreferences::ReferenceHost {
                reference: host.reference.clone(),
            },
            forbidden_motifs: vec!["GGTCTC".into(), "GAGACC".into()],
            beam_width: 32,
            max_work: 100_000,
            ..Default::default()
        },
    });
    let report = compile(&workspace, &request).unwrap();
    assert_eq!(report.target.sequence.as_str(), "MKWGSKW*");
    let design = &report.variants[0].design;
    let dna = design.candidate.as_ref().expect("small coding candidate");
    let translated = translation::translate(
        &dna.sequence,
        &translation::TranslationOptions {
            genetic_code: 11,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(translated.protein, "MKWGSKW*");
    assert!(!dna.sequence.as_str().contains("GGTCTC"));
    assert!(!dna.sequence.as_str().contains("GAGACC"));
    assert_eq!(
        design.candidate_check.as_ref().unwrap().satisfies,
        Some(true)
    );
    assert_eq!(
        design
            .preference_evidence
            .reference_host
            .as_ref()
            .unwrap()
            .identity,
        host.reference.identity
    );
    assert_eq!(report.work.reserved_coding_work, 200_000);
    assert_eq!(design.source_revision, report.coding_source_revision);
    assert_ne!(design.source_revision, report.target.revision());
    report.validate_request(&workspace, &request).unwrap();
}

#[test]
fn changed_event_order_linker_and_annotation_binding_never_retarget_retained_report() {
    let (workspace, request) = fixture();
    let report = compile(&workspace, &request).unwrap();
    let mut changed = request.clone();
    changed.sources[0].event = changed.sources[1].event.clone();
    assert!(report.validate_request(&workspace, &changed).is_err());
    assert_eq!(
        compile(&workspace, &changed)
            .unwrap()
            .target
            .sequence
            .as_str(),
        report.target.sequence.as_str()
    );
    let mut changed = request.clone();
    changed.segments.swap(0, 2);
    assert!(report.validate_request(&workspace, &changed).is_err());
    let mut changed = request.clone();
    changed.segments[1].kind = SegmentKind::Linker {
        sequence: "GG".into(),
    };
    assert!(report.validate_request(&workspace, &changed).is_err());
    let mut bad = report.clone();
    bad.annotations[0].mapped[0].target_feature_index = usize::MAX;
    bad.report_revision = bad.identity().unwrap();
    assert!(bad.validate_binding(&bad.context_revision).is_err());
    let mut bad = report.clone();
    bad.target.sequence = Sequence::new(Alphabet::Protein, "MKWGSRW").unwrap();
    bad.coding_source_revision = contract::coding_source(&bad.target).unwrap().revision();
    bad.report_revision = bad.identity().unwrap();
    assert!(bad.validate_request(&workspace, &request).is_err());
}

#[test]
fn unsupported_residues_and_aggregate_work_copy_bounds_refuse_before_publication() {
    let (workspace, request) = fixture();
    let mut bad = request.clone();
    bad.segments[0].kind = SegmentKind::Source {
        source_id: "left".into(),
        start: 0,
        end: usize::MAX,
    };
    assert!(preflight(&workspace, &bad).is_err());
    let mut bad = request.clone();
    bad.segments[1].kind = SegmentKind::Linker {
        sequence: "G*".into(),
    };
    assert!(preflight(&workspace, &bad).is_err());
    let mut bad = request.clone();
    bad.segments[1].kind = SegmentKind::Linker {
        sequence: "GX".into(),
    };
    assert!(preflight(&workspace, &bad).is_err());
    let mut bad = request.clone();
    bad.limits.max_residues = 6;
    assert!(matches!(preflight(&workspace, &bad), Err(Error::TooLarge)));
    let mut bad = request.clone();
    bad.limits.max_annotation_bytes = 10;
    assert!(matches!(preflight(&workspace, &bad), Err(Error::TooLarge)));
    let mut bad = request.clone();
    bad.limits.max_reserved_coding_work = 199;
    bad.variants.push(Variant {
        id: "caller preferences".into(),
        options: codon::DesignOptions {
            max_work: 100,
            ..Default::default()
        },
    });
    assert!(matches!(preflight(&workspace, &bad), Err(Error::TooLarge)));
    let mut deep = protein("deep protein annotation", "MK");
    let mut location = Location::range(0, 1);
    for _ in 0..100 {
        location = Location::Complement(Box::new(location));
    }
    deep.features.push(Feature {
        kind: "misc_feature".into(),
        location,
        qualifiers: vec![],
        needs_review: true,
    });
    let mut hostile = workspace.clone();
    // Direct-owned malformed source enters the real compiler's canonical workspace
    // guard before its content hash/JSON traversal; no deep clone is performed.
    hostile
        .revisions
        .get_mut(&request.sources[0].event.revision)
        .unwrap()
        .features = std::mem::take(&mut deep.features);
    assert!(matches!(
        preflight(&hostile, &request),
        Err(Error::TooLarge)
    ));
    std::mem::forget(hostile);
}

#[test]
fn actual_unsatisfiable_coding_constraints_preserve_the_declared_protein_target() {
    let (workspace, mut request) = fixture();
    request.sources.truncate(1);
    request.segments = vec![Segment {
        id: "one methionine".into(),
        kind: SegmentKind::Source {
            source_id: "left".into(),
            start: 0,
            end: 1,
        },
    }];
    request.variants = vec![Variant {
        id: "ATG forbidden".into(),
        options: codon::DesignOptions {
            forbidden_motifs: vec!["ATG".into()],
            beam_width: 8,
            max_work: 10_000,
            ..Default::default()
        },
    }];
    let report = compile(&workspace, &request).unwrap();
    assert_eq!(report.target.sequence.as_str(), "M");
    assert_eq!(
        report.variants[0].design.status,
        codon::DesignStatus::Unsatisfiable
    );
    assert!(report.variants[0].design.candidate.is_none());
    assert!(report.variants[0].design.search_complete);
    report.validate_request(&workspace, &request).unwrap();
}

#[test]
fn protein_handoff_exports_escape_labels_and_open_only_source_bound_reference_intent() {
    use crate::documents::{
        history::transition::{AnalysisRecord, Transition},
        workspace as archive,
    };
    let (workspace, mut request) = fixture();
    request.name = "<protein> & target".into();
    let report = compile(&workspace, &request).unwrap();
    let html = report.export(&workspace, ExportFormat::Html).unwrap();
    assert!(html.text.contains("&lt;protein&gt; &amp; target"));
    assert!(!html.text.contains("<protein>"));
    let fasta = report
        .export(&workspace, ExportFormat::TargetFasta)
        .unwrap();
    assert!(fasta.text.contains("MKWGSKW"));
    assert!(
        report
            .export(
                &workspace,
                ExportFormat::CodingVariantFasta {
                    variant_id: "absent".into()
                }
            )
            .is_err()
    );
    let frame = report
        .open_reference(&workspace, &OutputSelection::TargetProtein)
        .unwrap();
    assert_eq!(frame.documents.len(), workspace.documents.len() + 1);
    assert!(
        report
            .open_reference(&frame, &OutputSelection::TargetProtein)
            .is_err(),
        "opening changes the exact workspace context; an old report cannot be reused"
    );
    let event = frame
        .history
        .iter()
        .find(|e| e.document_id == frame.active_document)
        .unwrap();
    assert_eq!(
        event
            .parents
            .iter()
            .collect::<std::collections::BTreeSet<_>>(),
        request
            .sources
            .iter()
            .map(|s| &s.event.event_id)
            .collect::<std::collections::BTreeSet<_>>()
    );
    let Transition::Analysis { origin } = &event.transition else {
        panic!("sequence intent must not become a material/run transition");
    };
    let AnalysisRecord::Attachment { hash } = &origin.record else {
        panic!("complete source mapping must be retained");
    };
    let retained: Report = serde_json::from_slice(&frame.attachments[hash].bytes).unwrap();
    assert_eq!(retained, report);
    let reopened = archive::load_workspace(&archive::save_workspace(&frame).unwrap()).unwrap();
    assert_eq!(reopened.revisions[&event.revision], report.target);
    assert_eq!(workspace.documents.len(), 2);
}

#[test]
fn protein_handoff_binary_jobs_bind_full_source_context_and_export_selection() {
    use crate::protocol::{
        execution::process_request,
        request::Request as Job,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
    };
    let (workspace, request) = fixture();
    let context = revision(&workspace, &request).unwrap();
    let job = Job {
        id: 0x55,
        revision: context.clone(),
        job: AnalysisJob::CompileProteinDesign {
            workspace: workspace.clone(),
            request: request.clone(),
        },
    };
    let encoded = job.encode().unwrap();
    let response = Response::decode(&process_request(&encoded).unwrap()).unwrap();
    let AnalysisResult::ProteinDesign(report) = response.result else {
        panic!("wrong result");
    };
    report.validate_request(&workspace, &request).unwrap();
    assert_eq!(report.target.sequence.as_str(), "MKWGSKW");
    let mut stale = job.clone();
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
    let mut previous = encoded;
    previous[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(process_request(&previous).is_err());
    let mut hostile_report = report.clone();
    let mut location = Location::range(0, 1);
    for _ in 0..100 {
        location = Location::Complement(Box::new(location));
    }
    hostile_report.target.features[0].location = location;
    let hostile_reply = Response {
        id: 0x55,
        revision: report.context_revision.clone(),
        result: AnalysisResult::ProteinDesign(hostile_report),
    };
    assert!(matches!(hostile_reply.encode(), Err(Error::TooLarge)));
    std::mem::forget(hostile_reply);
    let format = ExportFormat::MappingTsv;
    let context = export_revision(&workspace, &report, &format).unwrap();
    let export = Job {
        id: 0x56,
        revision: context,
        job: AnalysisJob::ExportProteinDesign {
            workspace,
            report,
            format,
        },
    };
    let reply = Response::decode(&process_request(&export.encode().unwrap()).unwrap()).unwrap();
    let AnalysisResult::ProteinDesignExport(exported) = reply.result else {
        panic!("wrong export result");
    };
    assert!(exported.text.contains("N domain\t0\t3\tsource\tleft\t0\t3"));
}

#[test]
fn protein_report_rosters_refuse_oversized_decode_before_documentary_validation() {
    let (workspace, mut request) = fixture();
    request.variants.push(Variant {
        id: "coding".into(),
        options: codon::DesignOptions::default(),
    });
    let report = compile(&workspace, &request).unwrap();
    let value = serde_json::to_value(&report).unwrap();
    for (field, cap) in [
        ("sources", 32),
        ("segments", 128),
        ("annotations", 128),
        ("variants", 4),
    ] {
        let mut oversized = value.clone();
        let element = oversized[field][0].clone();
        assert!(!element.is_null());
        let mut at_bound = value.clone();
        at_bound[field] = serde_json::Value::Array(vec![element.clone(); cap]);
        assert!(
            serde_json::from_value::<Report>(at_bound).is_ok(),
            "early bound {field}"
        );
        oversized[field] = serde_json::Value::Array(vec![element; cap + 1]);
        assert!(
            serde_json::from_value::<Report>(oversized).is_err(),
            "unbounded {field}"
        );
    }
    for (field, cap, element) in [
        (
            "mapped",
            4096,
            serde_json::json!({"source_feature_index": 0, "target_feature_index": 0}),
        ),
        ("unmapped", 4096, serde_json::json!(0)),
        ("dropped", 4096, serde_json::json!(0)),
        (
            "warnings",
            257,
            serde_json::json!("Explicit retained diagnostic"),
        ),
    ] {
        let mut oversized = value.clone();
        let mut at_bound = value.clone();
        at_bound["annotations"][0][field] = serde_json::Value::Array(vec![element.clone(); cap]);
        assert!(
            serde_json::from_value::<Report>(at_bound).is_ok(),
            "early annotation bound {field}"
        );
        oversized["annotations"][0][field] = serde_json::Value::Array(vec![element; cap + 1]);
        assert!(
            serde_json::from_value::<Report>(oversized).is_err(),
            "unbounded annotation {field}"
        );
    }
    serde_json::from_value::<Report>(value)
        .unwrap()
        .validate_request(&workspace, &request)
        .unwrap();
}

use super::model::*;
use crate::assembly::{
    draft::{
        assembly_alternatives as alternatives,
        model::{CapturedSource, Draft},
    },
    library::assembly_batch_projection,
};
use crate::{
    cloning::preparation::cloning_methods_model::{Mode, OverlapPreparation},
    sources::identity::SourceInfo,
};
use collagene_core::{
    documents::workspace::Workspace, material::lineage::EventBinding, protocol::schema::AnalysisJob,
};
use collagene_model::{Molecule, Topology};
use std::{collections::BTreeSet, sync::Arc};
fn fixture() -> (Draft, Workspace) {
    let frame = Workspace::from_document_receipts(
        "library",
        vec![
            Molecule::dna("A", "AACCGGTT", Topology::Linear).unwrap(),
            Molecule::dna("B", "TTGCAACC", Topology::Linear).unwrap(),
        ],
        0,
    )
    .unwrap();
    let mut draft = Draft::default();
    draft.name = "source tuple".into();
    draft.circular = false;
    draft.methods.mode = Mode::Ligation;
    for (slot, document) in draft.slots.iter_mut().zip(&frame.documents) {
        let molecule = frame.revisions[&document.head].clone();
        slot.selector = collagene_core::cloning::assembly::intent::Selector::ReferenceRange {
            start: 0,
            end: molecule.sequence.len(),
            reverse: false,
        };
        slot.captured = Some(Arc::new(CapturedSource {
            source: SourceInfo {
                binding: EventBinding {
                    document_id: document.id.clone(),
                    event_id: document.head_event.clone().unwrap(),
                    revision: document.head.clone(),
                },
                name: molecule.name.clone(),
                length: molecule.sequence.len(),
                alphabet: molecule.sequence.alphabet(),
                topology: molecule.topology,
            },
            molecule,
        }));
    }
    draft.sync_rows();
    for row in &mut draft.methods.rows {
        row.preparation = OverlapPreparation::WholeLinear;
    }
    (alternatives::enable(&draft, "sbol-library").unwrap(), frame)
}
fn form(draft: &Draft) -> Form {
    Form {
        namespace: "https://example.org/library/".into(),
        scope: "selected".into(),
        rows: BTreeSet::from([draft.alternatives.as_ref().unwrap().active_row.clone()]),
        statement: String::new(),
    }
}
#[test]
fn actual_library_projection_and_forms_bind_selection_epoch_and_workspace() {
    let (draft, frame) = fixture();
    let form = form(&draft);
    let (capture, job) = Capture::new(
        &draft,
        frame.clone(),
        &frame.documents[0].id,
        form.clone(),
        5,
    )
    .unwrap();
    assert!(matches!(job, AnalysisJob::ExportSbolSelectedLibrary { .. }));
    capture.current(&draft, &frame, &form, 5).unwrap();
    let mut changed = form.clone();
    changed.rows.clear();
    assert!(capture.current(&draft, &frame, &changed, 5).is_err());
    assert!(capture.current(&draft, &frame, &form, 6).is_err());
    let mut changed_frame = frame;
    changed_frame.name = "other workspace context".into();
    assert!(capture.current(&draft, &changed_frame, &form, 5).is_err());
}
#[test]
fn full_cartesian_export_checks_real_preparations_not_the_stripped_batch_catalogue() {
    let (mut draft, _) = fixture();
    assert!(assembly_batch_projection::sbol_design(&draft).is_ok());
    draft.methods.rows[0].preparation = OverlapPreparation::Digest;
    let library = draft.alternatives.as_mut().unwrap();
    library.bins[0].choices[0].row.preparation = OverlapPreparation::Digest;
    assert!(assembly_batch_projection::sbol_design(&draft).is_err());
}
#[test]
fn physical_claim_is_explicit_and_pins_current_exact_event() {
    let (draft, frame) = fixture();
    let mut config = form(&draft);
    config.scope = "implementation".into();
    assert!(
        Capture::new(
            &draft,
            frame.clone(),
            &frame.documents[0].id,
            config.clone(),
            1
        )
        .is_err()
    );
    config.statement =
        "I declare this retained reference describes the physical sample; unverified.".into();
    let (_, job) = Capture::new(
        &Draft::default(),
        frame.clone(),
        &frame.documents[0].id,
        config,
        1,
    )
    .unwrap();
    let AnalysisJob::ExportSbolImplementation { claim, .. } = job else {
        panic!()
    };
    assert_eq!(
        claim.event.event_id,
        frame.documents[0].head_event.as_deref().unwrap()
    );
}

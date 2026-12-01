use super::model::{self, Capture, Choice, Proposal};
use crate::assembly::{
    draft::{
        assembly_alternatives as alternatives,
        model::{CapturedSource, Draft},
    },
    library::{assembly_batch_projection as projection, assembly_library_commit as bridge},
    primer_design::overlap_options::model::Form,
};
use crate::cloning::preparation::cloning_methods_model::{Mode, OverlapPreparation};
use crate::sources::identity::SourceInfo;
use collagene_core::{
    cloning::assembly::{intent::Selector, junction_edit::Edit},
    documents::workspace::Workspace,
    material::lineage::EventBinding,
    planning::combinatorial::primer_proposals as native,
};
use collagene_model::{Molecule, Topology};
use std::{collections::BTreeSet, sync::Arc};

const LEFT: &str = "GCTACGATGCATCGTAGCATGCTAGCTGACGTAGTCGACTGACCTAGCATGCTACG";
const RIGHT: &str = "CAGTCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCAGTGCATGACCTAGCTG";
fn fixture() -> (Workspace, Draft, BTreeSet<String>) {
    let mut frame = Workspace::from_document_receipts(
        "Literal shared source primer library",
        vec![
            Molecule::dna("left", LEFT, Topology::Linear).unwrap(),
            Molecule::dna("right", RIGHT, Topology::Linear).unwrap(),
        ],
        0,
    )
    .unwrap();
    let mut draft = Draft::default();
    draft.name = "First literal junction".into();
    draft.circular = false;
    draft.methods.mode = Mode::Overlap;
    draft.methods.overlaps = "20".into();
    for index in 0..2 {
        let document = &frame.documents[index];
        let molecule = frame.revisions[&document.head].clone();
        draft.slots[index].captured = Some(Arc::new(CapturedSource {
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
        draft.slots[index].selector = Selector::ReferenceRange {
            start: 0,
            end: frame.revisions[&document.head].sequence.len(),
            reverse: false,
        };
        draft.methods.rows[index].preparation = OverlapPreparation::WholeLinear;
    }
    draft.sync_rows();
    draft.junction_edits = vec![Edit {
        junction: 0,
        remove_left: 0,
        remove_right: 0,
        inserted: "CC".into(),
    }];
    draft = alternatives::enable(&draft, "primer-test").unwrap();
    let selection = draft.alternatives.as_ref().unwrap().rows[0].choices.clone();
    draft = alternatives::add_row(&draft, selection).unwrap();
    draft.junction_edits = vec![Edit {
        junction: 0,
        remove_left: 0,
        remove_right: 0,
        inserted: "GG".into(),
    }];
    draft = alternatives::save_active(&draft).unwrap();
    let ids = draft
        .alternatives
        .as_ref()
        .unwrap()
        .rows
        .iter()
        .map(|row| row.id.clone())
        .collect();
    let bytes = bridge::raw_encode(&draft).unwrap();
    frame.attachments.insert(
        blake3::hash(&bytes).to_hex().to_string(),
        collagene_core::documents::workspace::WorkspaceAttachment {
            kind: collagene_core::cloning::assembly::library_history::ACTIVE_DRAFT_KIND.into(),
            name: "assembly-draft.json".into(),
            media_type: "application/json".into(),
            bytes,
        },
    );
    (frame, draft, ids)
}
#[test]
fn stale_raw_options_epoch_and_source_events_cannot_apply_reviewed_library_primers() {
    let (frame, draft, ids) = fixture();
    let form = Form::default();
    let capture = Capture::new(draft.clone(), &frame, 4, form.clone(), &ids).unwrap();
    capture.current(&draft, 4, &form).unwrap();
    assert!(capture.current(&draft, 5, &form).is_err());
    let mut options = form.clone();
    options.tm = "59.9".into();
    assert!(capture.current(&draft, 4, &options).is_err());
    let mut changed = draft.clone();
    changed.methods.rows[0].forward_tail = "TT".into();
    assert!(capture.current(&changed, 4, &form).is_err());
    let mut changed = draft.clone();
    let slot = &mut changed.slots[0];
    let source = Arc::make_mut(slot.captured.as_mut().unwrap());
    source.source.binding.event_id = "0".repeat(64);
    assert!(capture.current(&changed, 4, &form).is_err());
    let mut changed = frame.clone();
    changed.name = "Another retained workspace".into();
    assert!(capture.workspace_current(&changed).is_err());
}
#[test]
fn native_accept_skip_roundtrips_raw_overrides_and_shared_choices_with_atomic_recovery() {
    let (frame, draft, ids) = fixture();
    let capture = Capture::new(draft.clone(), &frame, 0, Form::default(), &ids).unwrap();
    let mut session =
        native::Session::begin(frame.clone(), capture.request.as_ref().clone()).unwrap();
    for index in 0..2 {
        session.advance(&capture.context, index).unwrap();
    }
    let inspections = (0..2)
        .map(|index| session.inspect(&capture.context, index).unwrap())
        .collect::<Vec<_>>();
    for (index, inspection) in inspections.iter().enumerate() {
        assert_eq!(
            inspection.row.state,
            native::State::Proposed,
            "{:?}",
            inspection.row.message
        );
        let proposal = inspection.proposal.as_ref().unwrap();
        assert_eq!(
            proposal.intent.target.sequence.as_str(),
            format!("{LEFT}{}{RIGHT}", if index == 0 { "CC" } else { "GG" })
        );
    }
    let rows = inspections
        .iter()
        .map(|inspection| inspection.row.clone())
        .collect::<Vec<_>>();
    let decisions = model::decisions(
        &rows,
        &[
            Choice::Skip,
            Choice::Accept {
                acknowledge_incomplete: true,
            },
        ],
    )
    .unwrap();
    assert!(model::decisions(&rows, &[Choice::Unchosen, Choice::Skip]).is_err());
    let mut conditional = rows.clone();
    conditional[1].status = Some(collagene_core::verification::evidence::Status::Incomplete);
    assert!(
        model::decisions(
            &conditional,
            &[
                Choice::Skip,
                Choice::Accept {
                    acknowledge_incomplete: false
                },
            ]
        )
        .is_err()
    );
    assert!(
        model::decisions(
            &conditional,
            &[
                Choice::Skip,
                Choice::Accept {
                    acknowledge_incomplete: true
                },
            ]
        )
        .is_ok()
    );
    conditional[1].status = Some(collagene_core::verification::evidence::Status::Invalid);
    assert!(
        model::decisions(
            &conditional,
            &[
                Choice::Skip,
                Choice::Accept {
                    acknowledge_incomplete: true
                },
            ]
        )
        .is_err()
    );
    let applied = session
        .apply(&frame, &capture.request, &capture.context, &decisions)
        .unwrap();
    let proposal = Proposal::from_applied(&capture, &draft, &applied).unwrap();
    let after = proposal.apply(&draft).unwrap();
    let before_library = draft.alternatives.as_ref().unwrap();
    let after_library = after.alternatives.as_ref().unwrap();
    assert_eq!(
        serde_json::to_value(&after_library.bins).unwrap(),
        serde_json::to_value(&before_library.bins).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&after_library.rows[0]).unwrap(),
        serde_json::to_value(&before_library.rows[0]).unwrap()
    );
    assert_eq!(after.junction_edits, draft.junction_edits);
    assert_eq!(after.methods.overlaps, draft.methods.overlaps);
    assert!(after.methods.standard == draft.methods.standard);
    assert!(after.methods.rows == after_library.rows[1].edits.methods.rows);
    assert!(
        after
            .methods
            .rows
            .iter()
            .all(|row| row.preparation == OverlapPreparation::ExactPcr)
    );
    assert_eq!(
        serde_json::to_value(projection::project(&after).unwrap().request).unwrap(),
        serde_json::to_value(&applied.matrix).unwrap()
    );
    let staged =
        bridge::stage_primer_proposals(&frame, &draft, &proposal, &capture.fingerprint).unwrap();
    assert_eq!(
        bridge::raw_encode(&staged.draft).unwrap(),
        bridge::raw_encode(&after).unwrap()
    );
    assert_ne!(staged.record_hash, staged.after_hash);
    assert!(!frame.attachments.contains_key(&staged.record_hash));
    assert!(
        staged
            .workspace
            .attachments
            .contains_key(&staged.record_hash)
    );
    let mut changed = draft;
    changed.methods.rows[0].reverse_name.push_str(" changed");
    assert!(proposal.apply(&changed).is_err());
}
#[test]
fn explicit_template_strand_is_preserved_by_shared_raw_application() {
    use collagene_core::{
        chemistry::Strand, cloning::assembly::recipe::Preparation, sequence::analysis::Primer,
    };
    let mut row = crate::cloning::preparation::cloning_methods_model::OverlapInput::default();
    row.preparation = OverlapPreparation::ExactPcr;
    row.template_strand = Strand::Bottom;
    let preparation = |strand| Preparation::ExactPcr {
        template_strand: strand,
        forward: Primer::new("literal forward", "ACGTCAGT", "").unwrap(),
        reverse: Primer::new("literal reverse", "GTCAGTAC", "").unwrap(),
    };
    let before = serde_json::to_value(&row).unwrap();
    assert!(
        row.apply_overlap_primer_preparation(&preparation(Strand::Top), false)
            .is_err()
    );
    assert_eq!(serde_json::to_value(&row).unwrap(), before);
    row.apply_overlap_primer_preparation(&preparation(Strand::Bottom), false)
        .unwrap();
    assert_eq!(row.template_strand, Strand::Bottom);
}

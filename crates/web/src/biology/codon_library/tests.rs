use super::model::*;
use collagene_model::{Molecule, Topology};
#[test]
fn codon_library_stamp_distinguishes_equal_dna_events_epoch_and_inactive_draft_changes() {
    let draft = Draft::new(6);
    let held = Stamp {
        identity: "document:actual-event-a".into(),
        revision: "a".repeat(64),
        epoch: 3,
        draft,
    };
    assert!(held.validate(&held).is_ok());
    let mut current = held.clone();
    current.identity = "document:actual-event-b".into();
    assert!(held.validate(&current).is_err());
    current = held.clone();
    current.epoch += 1;
    assert!(held.validate(&current).is_err());
    current = held.clone();
    current.draft.positions[0].patterns = "TGG".into();
    assert!(held.validate(&current).is_err());
}
#[test]
fn choosing_alternative_changes_only_the_explicit_position_and_keeps_source_intent() {
    let source = Molecule::dna("source", "GCTGCT", Topology::Linear).unwrap();
    let mut draft = Draft::new(6);
    draft.coding = "1..6".into();
    draft.positions.push(PositionDraft::new(1, 2));
    let other = draft.positions[1].clone();
    draft.choose_alternative(0, "TGG").unwrap();
    assert_eq!(draft.positions[1], other);
    assert_eq!(draft.coding, "1..6");
    let request = draft.request(&source).unwrap();
    assert_eq!(request.source_revision, source.revision());
    assert!(
        matches!(&request.positions[0].scheme,collagene_core::sequence::codon_library::Scheme::Explicit {patterns}if patterns==&vec!["TGG".to_string()])
    );
    let before = draft.clone();
    assert!(draft.choose_alternative(9, "NNK").is_err());
    assert_eq!(draft, before);
    draft.positions[0].patterns = "N".repeat(129);
    draft.positions[0].scheme = "nnk".into();
    assert!(
        draft.request(&source).is_err(),
        "inactive text must remain bounded"
    );
}

use super::model::{Draft, Stamp};
use collagene_core::{
    material::lineage::EventBinding,
    sequence::{
        crispr::{self, arrays},
        template::GuideBinding,
    },
};
use collagene_model::{Molecule, Topology};
fn guide() -> GuideBinding {
    let molecule =
        Molecule::dna("source", "TTTAACGTACGTACGTACGTACGTACG", Topology::Linear).unwrap();
    let options = crispr::GuideOptions {
        profile: crispr::cas12a(),
        ..Default::default()
    };
    let candidate = crispr::design_guides(&molecule, &options)
        .unwrap()
        .candidates
        .into_iter()
        .find(|guide| !guide.reverse && guide.guide_positions[0] == 4)
        .unwrap();
    GuideBinding { options, candidate }
}
fn source(event: &str) -> EventBinding {
    EventBinding {
        document_id: "same-document".into(),
        event_id: format!("event-{}", event.repeat(64)),
        revision: "f".repeat(64),
    }
}
#[test]
fn array_queue_preserves_occurrence_order_duplicates_and_equal_dna_event_identity() {
    let mut draft = Draft::default();
    let guide = guide();
    draft
        .push(source("a"), "first".into(), guide.clone())
        .unwrap();
    draft
        .push(source("a"), "first again".into(), guide.clone())
        .unwrap();
    draft
        .push(source("b"), "distinct event".into(), guide)
        .unwrap();
    let ids = draft
        .occurrences
        .iter()
        .map(|row| row.id.clone())
        .collect::<Vec<_>>();
    assert_eq!(draft.bindings().unwrap().len(), 2);
    draft.move_to(2, 0).unwrap();
    assert_eq!(
        draft
            .occurrences
            .iter()
            .map(|row| row.id.clone())
            .collect::<Vec<_>>(),
        vec![ids[2].clone(), ids[0].clone(), ids[1].clone()]
    );
    let profiles = arrays::profiles().unwrap();
    draft.profile_id = profiles[0].pin.id.clone();
    let capture = draft.capture(&profiles).unwrap();
    assert_eq!(capture.request.guides.len(), 3);
    assert_ne!(
        capture.request.guides[0].source_id,
        capture.request.guides[1].source_id
    );
    assert_eq!(
        capture.request.guides[1].source_id,
        capture.request.guides[2].source_id
    );
    assert_ne!(
        capture.request.guides[1].occurrence_id,
        capture.request.guides[2].occurrence_id
    );
}
#[test]
fn array_stale_guards_cover_order_profile_work_event_and_epoch_without_mutating_queue_on_refusal() {
    let mut draft = Draft::default();
    draft.push(source("a"), "first".into(), guide()).unwrap();
    draft.push(source("b"), "second".into(), guide()).unwrap();
    let held = Stamp {
        epoch: 7,
        draft: draft.clone(),
    };
    held.validate(&held).unwrap();
    for change in 0..5 {
        let mut current = held.clone();
        match change {
            0 => current.epoch += 1,
            1 => current.draft.move_to(0, 1).unwrap(),
            2 => current.draft.profile_id = "other".into(),
            3 => current.draft.max_work = "1".into(),
            _ => current.draft.occurrences[0].source.event_id = format!("event-{}", "c".repeat(64)),
        }
        assert!(held.validate(&current).is_err());
    }
    assert!(draft.push(source("c"), "x".repeat(1025), guide()).is_err());
    assert_eq!(draft, held.draft);
    assert!(draft.move_to(0, 99).is_err());
    assert_eq!(draft, held.draft);
}

//! The ordinary editable source roster includes26modules and one receiver.
use super::*;
use crate::assembly::{
    draft::{assembly_alternatives, assembly_role_ids},
    library::assembly_saved_designs_model as saved,
};
use collagene_core::{documents::workspace::Workspace, material::lineage::EventBinding};
fn fixture() -> (Workspace, Draft) {
    let frame = Workspace::from_document_receipts(
        "Exact27sourceevents",
        (0..27)
            .map(|index| {
                Molecule::dna(
                    format!("Original source {index}"),
                    "AAACCCGTAATGGCATACGA",
                    Topology::Linear,
                )
                .unwrap()
            })
            .collect(),
        0,
    )
    .unwrap();
    let mut draft = Draft::default();
    draft.name = "26modulesandreceiver".into();
    draft.methods.mode = Mode::GoldenGate;
    draft.slots = (0..27)
        .map(|index| {
            let document = &frame.documents[index];
            let molecule = frame.head(&document.id).unwrap().clone();
            let mut slot = Slot::empty(&format!("Role {index}"));
            slot.selector = assembly_intent::Selector::ReferenceRange {
                start: 0,
                end: 20,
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
                    length: 20,
                    alphabet: Alphabet::Dna,
                    topology: Topology::Linear,
                },
                molecule,
            }));
            slot
        })
        .collect();
    draft.active_slot = 26;
    draft.methods.source_roles = Some(assembly_role_ids::resolve(&None, 27).unwrap());
    draft.sync_rows();
    draft.validate().unwrap();
    (frame, draft)
}
#[test]
fn twenty_seven_sources_survive_editable_codec_saved_library_and_exact_role_movement() {
    let (frame, mut draft) = fixture();
    assert!(decode(&encode_raw(&draft).unwrap()).unwrap() == draft);
    let before = draft.methods.role_ids(27).unwrap();
    let first = draft.slots[0]
        .captured
        .as_ref()
        .unwrap()
        .source
        .binding
        .clone();
    let last = draft.slots[26]
        .captured
        .as_ref()
        .unwrap()
        .source
        .binding
        .clone();
    assert_ne!(
        first, last,
        "equal DNA in different retained events stays distinct"
    );
    draft.slots.swap(0, 26);
    draft.methods.swap_rows(0, 26);
    draft.active_slot = 0;
    draft.junction_edits.clear();
    draft.sync_rows();
    let moved = draft.methods.role_ids(27).unwrap();
    assert_eq!(moved[0].input_id, before[26].input_id);
    assert_eq!(moved[26].input_id, before[0].input_id);
    assert_eq!(
        draft.slots[0].captured.as_ref().unwrap().source.binding,
        last
    );
    let library = assembly_alternatives::enable(&draft, "large-layout").unwrap();
    assert_eq!(library.alternatives.as_ref().unwrap().bins.len(), 27);
    assert_eq!(
        library
            .alternatives
            .as_ref()
            .unwrap()
            .matrix_size()
            .unwrap(),
        1
    );
    let (saved_frame, entry) = saved::save(&frame, "Complete27slotdesign", &library).unwrap();
    let reopened = saved::load(&saved_frame, &entry.id).unwrap();
    assert!(reopened == assembly_alternatives::for_storage(&library).unwrap());
    assert_eq!(reopened.slots.len(), 27);
    assert_eq!(reopened.methods.rows.len(), 27);
    assert_eq!(
        reopened.slots[0].captured.as_ref().unwrap().source.binding,
        last
    );
}
#[test]
fn one_shared_thirty_two_row_bound_refuses_the_next_append_and_raw_decode_atomically() {
    let (_, mut draft) = fixture();
    for _ in 27..MAX_BINS {
        draft = draft.appended_source_slots(1).unwrap();
    }
    assert_eq!(draft.slots.len(), 32);
    assert_eq!(draft.methods.role_ids(32).unwrap().len(), 32);
    let before = encode_raw(&draft).unwrap();
    assert!(draft.appended_source_slots(1).is_err());
    assert_eq!(encode_raw(&draft).unwrap(), before);
    let mut excessive = serde_json::to_value(&draft).unwrap();
    let slot = excessive["slots"][0].clone();
    excessive["slots"].as_array_mut().unwrap().push(slot);
    let row = excessive["methods"]["rows"][0].clone();
    excessive["methods"]["rows"]
        .as_array_mut()
        .unwrap()
        .push(row);
    assert!(decode(&serde_json::to_vec(&excessive).unwrap()).is_err());
}

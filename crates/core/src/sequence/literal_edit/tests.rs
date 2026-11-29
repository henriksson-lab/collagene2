use super::*;
#[test]
fn one_literal_edit_owner_retains_native_coordinates_for_linear_and_origin_removing_edits() {
    let source = Molecule::dna("reference", "AACCGGTT", Topology::Linear).unwrap();
    let edited = Edit {
        start: 2,
        delete_length: 2,
        replacement: "TGA".into(),
    }
    .resolve(&source)
    .unwrap();
    assert_eq!(edited.sequence().unwrap(), "AATGAGGTT");
    assert_eq!(edited.source_position(0).unwrap(), Some(0));
    assert_eq!(edited.source_position(2).unwrap(), None);
    assert_eq!(edited.source_position(5).unwrap(), Some(4));
    assert_eq!(edited.destination_position(3), None);
    assert_eq!(edited.destination_position(4), Some(5));
    let circular = Molecule::dna("circular reference", "AACCGGTT", Topology::Circular).unwrap();
    let edited = Edit {
        start: 6,
        delete_length: 4,
        replacement: "GT".into(),
    }
    .resolve(&circular)
    .unwrap();
    assert_eq!(edited.sequence().unwrap(), "GTCCGG");
    assert!(edited.wraps_origin());
    assert_eq!(edited.replacement_start(), 0);
    assert_eq!(edited.source_position(2).unwrap(), Some(2));
    assert_eq!(edited.source_position(5).unwrap(), Some(5));
    assert_eq!(edited.destination_position(7), None);
    assert!(
        Edit {
            start: 0,
            delete_length: 8,
            replacement: "A".into()
        }
        .resolve(&circular)
        .is_err()
    );
}

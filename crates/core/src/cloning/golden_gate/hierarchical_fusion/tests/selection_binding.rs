use super::super::*;

#[test]
fn materialization_pin_binds_acknowledgement_and_all_ordered_shifts() {
    let context = "a".repeat(64);
    let mut selection = Selection {
        context_revision: context.clone(),
        candidate_id: "b".repeat(64),
        placements: vec![Placement {
            assembly_step: 3,
            shifts: vec![0, 1],
        }],
        acknowledge_incomplete: false,
    };
    let first = selection_revision(&context, &selection).unwrap();
    selection.acknowledge_incomplete = true;
    assert_ne!(first, selection_revision(&context, &selection).unwrap());
    selection.acknowledge_incomplete = false;
    selection.placements[0].shifts[1] = -1;
    assert_ne!(first, selection_revision(&context, &selection).unwrap());
    assert!(selection_revision(&"c".repeat(64), &selection).is_err());
    selection.placements.push(selection.placements[0].clone());
    assert!(selection_revision(&context, &selection).is_err());
    selection.placements.pop();
    selection.placements[0].shifts = vec![129];
    assert!(selection_revision(&context, &selection).is_err());
}

//! Existing source closure is not a new completed-exchange bond.
use super::*;
#[test]
fn unreacted_circular_continuity_is_not_mislabeled_as_recombinase_sealing() {
    let inputs = [
        ("circle-a", "GATCAGTC", Topology::Circular),
        ("linear", "ACGT", Topology::Linear),
        ("circle-b", "TTGCA", Topology::Circular),
    ]
    .into_iter()
    .map(|(role, s, t)| Input {
        role: role.into(),
        molecule: Molecule::dna(role, s, t).unwrap(),
    })
    .collect::<Vec<_>>();
    // Native graph can carry untouched sources in a selected network. This
    // minimal private graph isolates those existing source-continuity joins.
    let graph = graph(&inputs, &[], &[]).unwrap();
    let mut capture = crate::physical::Capture::new(0, crate::physical::Limits::default(), true);
    let mut builder = capture.begin(0).unwrap();
    let products = materialize(
        &inputs,
        &graph,
        Reaction::LR,
        &three_entry_source_contexts().unwrap(),
        Some(&mut builder),
    )
    .unwrap()
    .unwrap();
    capture.charge_attempt(&builder);
    capture.install(
        0,
        "private-source-continuity-geometry-fixture",
        &inputs,
        &products,
        builder,
    );
    let maps = capture.outcome().unwrap();
    assert_eq!(maps.products().len(), 3);
    for map in maps.products() {
        for strand in [
            crate::physical::Strand::Top,
            crate::physical::Strand::Bottom,
        ] {
            assert!(map.exchange_bonds(strand).is_empty());
            let intervals = map.segments(strand);
            assert_eq!(intervals.len(), 1);
            assert_eq!(intervals[0].output_start, 0);
            assert_eq!(
                intervals[0].output_end,
                products[map.product_index()].molecule.sequence.len()
            );
        }
    }
}

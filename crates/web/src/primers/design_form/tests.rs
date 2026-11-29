use super::*;

#[test]
fn displayed_binding_starts_and_ends_use_distinct_physical_boundaries() {
    let mut draft = Draft::new(30);
    draft.forward.positions = IntervalDraft::new(3, 5);
    draft.reverse.positions = IntervalDraft::new(24, 27);
    draft.forward.tail = "GG".into();
    let options = draft.options(ThermoConditions::default()).unwrap();
    match options.forward.choice {
        AnnealingChoice::Search {
            five_prime_boundaries,
            tail,
            ..
        } => {
            assert_eq!(
                (five_prime_boundaries.min, five_prime_boundaries.max),
                (2, 4)
            );
            assert_eq!(tail, "GG");
        }
        _ => panic!("searched primer changed to a forced primer"),
    }
    match options.reverse.choice {
        AnnealingChoice::Search {
            five_prime_boundaries,
            ..
        } => {
            assert_eq!(
                (five_prime_boundaries.min, five_prime_boundaries.max),
                (24, 27)
            );
        }
        _ => panic!("searched primer changed to a forced primer"),
    }
    assert_eq!(
        options.required_product_regions,
        [Span {
            start: 0,
            length: 30
        }]
    );
    draft.window = IntervalDraft::new(0, 30);
    assert!(draft.options(ThermoConditions::default()).is_err());
}

#[test]
fn circular_selection_is_contained_in_one_unwrapped_turn_with_real_flanks() {
    let mut draft = Draft::new(12);
    // Bases11,12,1,2 on a12-base circle: leave four bases on either side.
    draft.require_selection(10, 14, 12, true).unwrap();
    let options = draft.options(ThermoConditions::default()).unwrap();
    assert_eq!(
        options.window,
        Span {
            start: 6,
            length: 12
        }
    );
    assert_eq!(
        options.required_product_regions,
        [Span {
            start: 10,
            length: 4
        }]
    );
    assert_eq!(draft.window, IntervalDraft::new(7, 18));
    let before = draft.clone();
    assert!(draft.require_selection(10, 14, 12, false).is_err());
    assert_eq!(draft, before);
    assert!(draft.require_selection(0, 13, 12, true).is_err());
    assert!(draft.require_selection(0, 0, 0, true).is_err());
}

#[test]
fn fixed_oligo_domains_and_binding_constraints_are_preserved_without_inference() {
    let mut draft = Draft::new(30);
    draft.reverse.forced = true;
    draft.reverse.name = "chosen reverse".into();
    draft.reverse.annealing = "ACGTACGT".into();
    draft.reverse.tail = "GG".into();
    draft.reverse.site = IntervalDraft::new(3, 10);
    draft.reverse.regions.push(RegionDraft {
        key: 9,
        kind: RegionKind::Excluded,
        interval: IntervalDraft::new(20, 22),
    });
    draft.reverse.junctions.push(JunctionDraft {
        key: 10,
        after_base: "7".into(),
        before: "2".into(),
        after: "3".into(),
    });
    let options = draft.options(ThermoConditions::default()).unwrap();
    let AnnealingChoice::Forced { primer, site } = options.reverse.choice else {
        panic!("fixed primer was silently redesigned");
    };
    assert_eq!(primer.ordered_sequence(), "GGACGTACGT");
    assert_eq!(
        site,
        Span {
            start: 2,
            length: 8
        }
    );
    assert_eq!(
        options.reverse.excluded_annealing_regions,
        [Span {
            start: 19,
            length: 3
        }]
    );
    assert_eq!(
        options.reverse.junctions,
        [Junction {
            boundary: 7,
            minimum_before: 2,
            minimum_after: 3
        }]
    );
}

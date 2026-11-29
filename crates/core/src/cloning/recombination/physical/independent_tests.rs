//! Literal deposited-context atom and positional-state conservation oracle.
//! Source tags distinguish equal core letters; none are inferred from targets.
use super::*;
use crate::chemistry::Strand;
use crate::chemistry::tracked_duplex::{CallState, Chemical, StrandModifications};
use collagene_model::Topology;
const INSERT: &str = "ACAAGTTTGTACAAAAAAGCAGGCTATGCCGTAAACCCAGCTTTCTTGTACAAAGTGGT";
fn fixture() -> (Vec<reference::Input>, Request, Vec<TrackedDuplex>) {
    let donor = include_str!("../../../../../recombination/tests/fixtures/pdonr221_seq.txt")
        .split_whitespace()
        .collect::<String>();
    let inputs = vec![
        reference::Input {
            role: "insert".into(),
            molecule: Molecule::dna("Insert", INSERT, Topology::Linear).unwrap(),
        },
        reference::Input {
            role: "donor".into(),
            molecule: Molecule::dna("Donor", &donor, Topology::Circular).unwrap(),
        },
    ];
    let exchange = super::super::Request::new(
        super::super::ProfileSnapshot::manufacturer_context().unwrap(),
        reference::Reaction::BP,
    );
    let exchange = Exchange::TwoParent(exchange);
    let batch = discover(&inputs, &exchange).unwrap();
    let ReferenceBatch::TwoParent(report) = &batch.batch else {
        panic!("two parent discovery")
    };
    let component_id = report.reference.candidates[0]
        .products
        .iter()
        .position(|p| p.molecule.topology == Topology::Circular)
        .unwrap();
    let request = Request {
        exchange,
        selection: super::super::Selection {
            batch_revision: batch.geometry_revision().into(), candidate_id: 0, component_id,
        },
        hypothesis: Hypothesis::completed(
            "Explicit completed exchange and substrate activity hypothesis for atom conservation; no measured reaction claim",
        ).unwrap(),
        capture_limits: Default::default(),
    };
    let mut states = inputs
        .iter()
        .map(|i| TrackedDuplex::exact_pcr(&i.molecule.sequence).unwrap())
        .collect::<Vec<_>>();
    // exact_pcr supplies a linear duplex; donor topology is an explicit fixture
    // state, not authority obtained from reference metadata.
    states[1].duplex.topology = Topology::Circular;
    for (index, state) in states.iter_mut().enumerate() {
        state.top_modifications = StrandModifications {
            n6a_default: if index == 0 {
                CallState::Modified
            } else {
                CallState::Unknown
            },
            c5c_default: if index == 0 {
                CallState::Unknown
            } else {
                CallState::Modified
            },
            spans: vec![],
        };
        state.bottom_modifications = StrandModifications {
            n6a_default: if index == 0 {
                CallState::Unmodified
            } else {
                CallState::Modified
            },
            c5c_default: if index == 0 {
                CallState::Modified
            } else {
                CallState::Unmodified
            },
            spans: vec![],
        };
        state.validate().unwrap();
    }
    (inputs, request, states)
}
fn ranges(circle: bool, strand: Strand) -> Vec<(usize, usize, usize)> {
    match (circle, strand) {
        (true, Strand::Top) => vec![(1, 0, 651), (0, 8, 44), (1, 2895, 4761)],
        (true, Strand::Bottom) => vec![(1, 0, 658), (0, 15, 51), (1, 2902, 4761)],
        (false, Strand::Top) => vec![(0, 0, 8), (1, 651, 2895), (0, 44, 59)],
        (false, Strand::Bottom) => vec![(0, 0, 15), (1, 658, 2902), (0, 51, 59)],
    }
}
fn expected(circle: bool, strand: Strand) -> Vec<(usize, usize)> {
    let mut atoms = ranges(circle, strand)
        .into_iter()
        .flat_map(|(input, start, end)| (start..end).map(move |p| (input, p)))
        .collect::<Vec<_>>();
    if strand == Strand::Bottom {
        atoms.reverse();
        for (input, p) in &mut atoms {
            *p = if *input == 0 { 59 } else { 4761 } - 1 - *p;
        }
    }
    atoms
}
fn call(mods: &StrandModifications, chemical: Chemical, index: usize) -> CallState {
    mods.spans
        .iter()
        .find(|s| s.chemical == chemical && s.start <= index && index < s.end)
        .map(|s| s.state)
        .unwrap_or(match chemical {
            Chemical::N6A => mods.n6a_default,
            Chemical::C5C => mods.c5c_default,
        })
}
#[test]
fn every_reciprocal_call_inherits_literal_parent_strand_modifications_without_synthesis() {
    let (inputs, request, states) = fixture();
    let fresh = simulate(
        &inputs,
        &states.iter().collect::<Vec<_>>(),
        &request,
        &mut Budget::default(),
    )
    .unwrap();
    assert!(fresh.report.complete);
    assert_eq!(fresh.report.components.len(), 2);
    let mut seen = std::collections::BTreeSet::new();
    for component in &fresh.report.components {
        let circle = component.duplex.topology == Topology::Circular;
        for strand in [Strand::Top, Strand::Bottom] {
            let mut expected = expected(circle, strand);
            assert_eq!(expected.len(), component.duplex.top_length);
            let modifications = if strand == Strand::Top {
                &component.top_modifications
            } else {
                &component.bottom_modifications
            };
            let mut actual = vec![None; expected.len()];
            for source in component
                .mappings
                .iter()
                .filter(|s| s.mapping.product_strand == strand)
            {
                let map = &source.mapping;
                assert!(!map.synthesized);
                assert!(!map.reverse);
                for (offset, index) in (map.source_start..map.source_end).enumerate() {
                    let position = map.product_start + offset;
                    assert!(
                        actual[position]
                            .replace((source.input, map.source_strand as u8, index))
                            .is_none()
                    );
                }
            }
            if circle {
                let first = actual[0].unwrap();
                assert_eq!(first.1, strand as u8);
                let origin = expected
                    .iter()
                    .position(|(input, index)| (*input, *index) == (first.0, first.2))
                    .unwrap();
                expected.rotate_left(origin);
            }
            for (position, (input, index)) in expected.into_iter().enumerate() {
                assert_eq!(
                    actual[position],
                    Some((input, strand as u8, index)),
                    "literal deposited core atom at {position}"
                );
                assert!(
                    seen.insert((input, strand as u8, index)),
                    "source atom copied across reciprocals"
                );
                for chemical in [Chemical::N6A, Chemical::C5C] {
                    if let Some(expected) = states[input].state_at(strand, chemical, index).unwrap()
                    {
                        assert_eq!(
                            call(modifications, chemical, position),
                            expected,
                            "positional chemical state reset"
                        );
                    }
                }
            }
        }
    }
    assert_eq!(seen.len(), 2 * (59 + 4761));
    assert_eq!(
        fresh.tracked.state_revision().unwrap(),
        fresh
            .report
            .components
            .iter()
            .find(|c| c.component_id == request.selection.component_id)
            .unwrap()
            .state_revision
    );
}
#[test]
fn crossover_backbone_nick_is_refused_but_exterior_nick_is_retained() {
    let (inputs, request, mut states) = fixture();
    states[0].duplex.nicks.push(chemistry::Nick {
        chemistry: crate::chemistry::Terminus::UNKNOWN,
        strand: Strand::Top,
        position: 8,
    });
    assert!(
        simulate(
            &inputs,
            &states.iter().collect::<Vec<_>>(),
            &request,
            &mut Budget::default()
        )
        .is_err()
    );
    states[0].duplex.nicks[0].position = 2;
    let fresh = simulate(
        &inputs,
        &states.iter().collect::<Vec<_>>(),
        &request,
        &mut Budget::default(),
    )
    .unwrap();
    assert_eq!(
        fresh
            .report
            .components
            .iter()
            .map(|c| c.duplex.nicks.len())
            .sum::<usize>(),
        1
    );
    let linear = fresh
        .report
        .components
        .iter()
        .find(|c| c.duplex.topology == Topology::Linear)
        .unwrap();
    assert_eq!(
        linear.duplex.nicks[0],
        chemistry::Nick {
            chemistry: crate::chemistry::Terminus::UNKNOWN,
            strand: Strand::Top,
            position: 2
        }
    );
    states[0].duplex.left.three_prime = chemistry::ThreePrime::Blocked;
    let retained = simulate(
        &inputs,
        &states.iter().collect::<Vec<_>>(),
        &request,
        &mut Budget::default(),
    )
    .unwrap();
    let linear = retained
        .report
        .components
        .iter()
        .find(|c| c.duplex.topology == Topology::Linear)
        .unwrap();
    assert_eq!(
        linear.duplex.ends.as_ref().unwrap().0.chemistry.three_prime,
        chemistry::ThreePrime::Blocked
    );
}
#[test]
fn carried_hemi_and_unknown_dpni_sites_remain_unresolved_after_completed_exchange() {
    use crate::chemistry::{
        methylation::Outcome,
        tracked_duplex::{self, CheckedDigestOptions, CleavageBudget},
    };
    let (inputs, request, mut states) = fixture();
    for state in &mut states {
        state.top_modifications = StrandModifications {
            n6a_default: CallState::Unmodified,
            c5c_default: CallState::Unmodified,
            spans: vec![],
        };
        state.bottom_modifications = StrandModifications {
            n6a_default: CallState::Modified,
            c5c_default: CallState::Unmodified,
            spans: vec![],
        };
    }
    let options = CheckedDigestOptions {
        selection: tracked_duplex::checked_selection("DpnI").unwrap(),
        max_comparisons: 100_000,
        max_sites: 100,
    };
    for unknown in [false, true] {
        if unknown {
            states[1].top_modifications.n6a_default = CallState::Unknown;
        }
        let fresh = simulate(
            &inputs,
            &states.iter().collect::<Vec<_>>(),
            &request,
            &mut Budget::default(),
        )
        .unwrap();
        let cleavage = tracked_duplex::checked_cleavage_with_budget(
            &fresh.tracked,
            &options,
            &mut CleavageBudget::new(1_000_000).unwrap(),
        )
        .unwrap();
        assert!(!cleavage.sites.is_empty());
        assert!(cleavage.sites.iter().all(|site| site.outcome
            == if unknown {
                Outcome::Unknown
            } else {
                Outcome::Impaired
            }));
        assert!(
            !cleavage.products_determined,
            "conditional exchange is not methylation repair"
        );
    }
}

#[test]
fn selected_dna_receipts_trace_only_actual_top_parent_at_both_equal_letter_crossover_cores() {
    let (mut inputs, request, states) = fixture();
    for (input, start, end, label) in [
        (0, 8, 15, "insert forward core annotation"),
        (1, 651, 658, "donor forward core annotation"),
        (0, 44, 51, "insert reverse core annotation"),
        (1, 2895, 2902, "donor reverse core annotation"),
    ] {
        inputs[input]
            .molecule
            .features
            .push(collagene_model::Feature {
                kind: "misc_feature".into(),
                location: collagene_model::Location::range(start, end),
                qualifiers: vec![("label".into(), Some(label.into()))],
                needs_review: false,
            });
    }
    let fresh = simulate(
        &inputs,
        &states.iter().collect::<Vec<_>>(),
        &request,
        &mut Budget::default(),
    )
    .unwrap();
    let projections = fresh
        .projections
        .as_ref()
        .expect("bounded same-execution receipts");
    assert_eq!(
        fresh.molecule.features.len(),
        4,
        "all four annotation correspondences remain independent of DNA ownership"
    );
    for label in [
        "donor forward core annotation",
        "donor reverse core annotation",
    ] {
        let feature = fresh
            .molecule
            .features
            .iter()
            .find(|feature| feature.label() == label)
            .unwrap();
        assert!(
            feature.needs_review,
            "co-sourced annotation remains explicitly reviewed"
        );
    }
    assert_eq!(
        projections
            .iter()
            .map(|source| source.reference.native.destination_feature_indices.len())
            .sum::<usize>(),
        4
    );
    let mut calls = vec![Vec::new(); 2553];
    for source in projections {
        assert!(source.reference.introduced.is_empty());
        for map in &source.reference.map {
            for offset in 0..map.source_end - map.source_start {
                let original = if map.reverse {
                    map.source_end - 1 - offset
                } else {
                    map.source_start + offset
                };
                calls[map.destination_start + offset].push((source.input, original));
            }
        }
    }
    assert!(
        calls.iter().all(|parents| parents.len() == 1),
        "reference annotation co-sourcing must not create a second DNA parent"
    );
    let actual = calls
        .into_iter()
        .map(|parents| parents[0])
        .collect::<Vec<_>>();
    let mut literal = expected(true, Strand::Top);
    let origin = literal.iter().position(|atom| *atom == actual[0]).unwrap();
    literal.rotate_left(origin);
    assert_eq!(
        actual, literal,
        "native DNA receipts must preserve physical atom ownership"
    );
    // attB1/attP1 is forward; attB2/attP2 is reversed. Letters in each
    // seven-base core agree, but their actual Top parents are different.
    for offset in 0..7 {
        assert!(actual.contains(&(0, 8 + offset)));
        assert!(!actual.contains(&(1, 651 + offset)));
        assert!(actual.contains(&(1, 2895 + offset)));
        assert!(!actual.contains(&(0, 44 + offset)));
    }
}

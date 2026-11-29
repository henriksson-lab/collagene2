//! Independent labelled-atom oracles. No target or output DNA is used to infer
//! source ownership. Private synthetic graph cases test geometry, not profile activity.
use super::*;
use crate::{
    Family, Molecule, Reaction, SiteHit, manufacturer_context_profile, materialize, plan_graph,
};
use std::collections::BTreeSet;
fn fixture(circular: bool) -> (Vec<Input>, [SiteHit; 4]) {
    let mut inputs = Vec::new();
    let mut sites = Vec::new();
    for input in 0..2 {
        let mut sequence = vec![if input == 0 { b'A' } else { b'C' }; 40];
        let definitions = if circular {
            [(1, 37, false, "GTACAAA"), (2, 18, false, "GTACAAG")]
        } else {
            [(1, 3, false, "GTACAAA"), (2, 27, true, "CTTGTAC")]
        };
        for (subtype, start, reverse, core) in definitions {
            let first = if reverse { start + 1 } else { (start + 1) % 40 };
            for (k, b) in core.bytes().enumerate() {
                sequence[(first + k) % 40] = b;
            }
            sites.push(SiteHit {
                input,
                variant_id: format!("test-{input}-{subtype}"),
                family: if input == 0 { Family::B } else { Family::P },
                subtype,
                start,
                length: 9,
                reverse,
                certain: true,
                switch_boundary: if reverse { start + 8 } else { (start + 1) % 40 },
                overlap_positions: if reverse {
                    (first..first + 7).rev().collect()
                } else {
                    (0..7).map(|k| (first + k) % 40).collect()
                },
            });
        }
        inputs.push(Input {
            role: format!("occurrence-{input}"),
            molecule: Molecule::dna(
                format!("source-{input}"),
                std::str::from_utf8(&sequence).unwrap(),
                if circular {
                    Topology::Circular
                } else {
                    Topology::Linear
                },
            )
            .unwrap(),
        });
    }
    (inputs, sites.try_into().unwrap())
}
fn captured(circular: bool, limits: Limits) -> (Vec<Input>, Vec<Product>, Capture) {
    let (inputs, sites) = fixture(circular);
    let graph = plan_graph(&inputs, &sites).unwrap().unwrap();
    let mut capture = Capture::new(0, limits, true);
    let mut builder = capture.begin(0).unwrap();
    let products = materialize(
        &inputs,
        &graph,
        Reaction::BP,
        &manufacturer_context_profile().unwrap(),
        Some(&mut builder),
    )
    .unwrap()
    .unwrap();
    capture.charge_attempt(&builder);
    capture.install(
        0,
        "synthetic-private-coordinate-fixture",
        &inputs,
        &products,
        builder,
    );
    (inputs, products, capture)
}
fn atom(map: &ProductMap, strand: Strand, position: usize) -> (usize, Strand, usize) {
    let segment = map
        .segments(strand)
        .iter()
        .find(|s| s.output_start <= position && position < s.output_end)
        .unwrap();
    (
        segment.input,
        segment.source_strand,
        segment.source_start + position - segment.output_start,
    )
}
fn all_atoms(inputs: &[Input], maps: &CandidateMaps) {
    let mut actual = BTreeSet::new();
    for product in maps.products() {
        for strand in [Strand::Top, Strand::Bottom] {
            for segment in product.segments(strand) {
                for position in segment.source_start..segment.source_end {
                    assert!(
                        actual.insert((segment.input, segment.source_strand as u8, position)),
                        "a physical source atom was copied twice"
                    );
                }
            }
        }
    }
    let expected = inputs
        .iter()
        .enumerate()
        .flat_map(|(input, m)| {
            [Strand::Top, Strand::Bottom]
                .into_iter()
                .flat_map(move |s| (0..m.molecule.sequence.len()).map(move |p| (input, s as u8, p)))
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(
        actual, expected,
        "each physical source atom retained exactly once across reciprocal components"
    );
}
#[test]
fn forward_and_reverse_core_ownership_matches_literal_seven_base_strand_oracles() {
    let (inputs, products, capture) = captured(false, Limits::default());
    let maps = capture.outcome().unwrap();
    assert_eq!(maps.products().len(), 2);
    all_atoms(&inputs, maps);
    let p = &maps.products()[0];
    assert_eq!(products[0].molecule.sequence.len(), 40);
    // Input0 left/right exterior arms, Input1 internal cassette. Forward site
    // cuts Top4/Bottom11; reverse site cuts Top28/Bottom35 on reference axes.
    for k in 0..7 {
        assert_eq!(atom(p, Strand::Top, 4 + k), (1, Strand::Top, 4 + k));
        assert_eq!(atom(p, Strand::Bottom, 29 + k), (0, Strand::Bottom, 29 + k));
        assert_eq!(atom(p, Strand::Top, 28 + k), (0, Strand::Top, 28 + k));
        assert_eq!(atom(p, Strand::Bottom, 5 + k), (1, Strand::Bottom, 5 + k));
    }
    let top = p.exchange_bonds(Strand::Top);
    let bottom = p.exchange_bonds(Strand::Bottom);
    assert_eq!(
        top.iter().map(|b| b.output_boundary).collect::<Vec<_>>(),
        vec![4, 28]
    );
    assert_eq!(
        bottom.iter().map(|b| b.output_boundary).collect::<Vec<_>>(),
        vec![29, 5]
    );
    assert_eq!(
        top[0].from,
        Endpoint {
            input: 0,
            strand: Strand::Top,
            boundary: 4
        }
    );
    assert_eq!(
        top[0].to,
        Endpoint {
            input: 1,
            strand: Strand::Top,
            boundary: 4
        }
    );
    assert_eq!(
        bottom[0].from,
        Endpoint {
            input: 1,
            strand: Strand::Bottom,
            boundary: 29
        }
    );
    assert_eq!(
        bottom[0].to,
        Endpoint {
            input: 0,
            strand: Strand::Bottom,
            boundary: 29
        }
    );
}
#[test]
fn circular_source_origin_and_output_origin_splits_preserve_actual_stored_strand_axes() {
    let (inputs, products, capture) = captured(true, Limits::default());
    let maps = capture.outcome().unwrap();
    all_atoms(&inputs, maps);
    assert!(
        products
            .iter()
            .all(|p| p.molecule.topology == Topology::Circular)
    );
    // Reference first traversal is reversed around Input0's wrap edge ending19.
    // Its Bottom cut is26. Aligning the actual Top to the same output origin
    // skips seven temporary prefix calls: native Bottom index40-19=21.
    assert_eq!(
        atom(&maps.products()[0], Strand::Top, 0),
        (0, Strand::Bottom, 21)
    );
    for map in maps.products() {
        for strand in [Strand::Top, Strand::Bottom] {
            assert!(
                map.segments(strand)
                    .iter()
                    .all(|s| s.output_start < s.output_end)
            );
            assert_eq!(map.exchange_bonds(strand).len(), 2);
        }
    }
}
#[test]
fn capture_refusal_is_separate_from_ordinary_reference_products_and_counters() {
    let (inputs, products, capture) = captured(
        false,
        Limits {
            max_segments: 0,
            ..Limits::default()
        },
    );
    assert_eq!(capture.outcome().unwrap_err(), Unavailable::CaptureLimit);
    let (_, sites) = fixture(false);
    let graph = plan_graph(&inputs, &sites).unwrap().unwrap();
    let ordinary = materialize(
        &inputs,
        &graph,
        Reaction::BP,
        &manufacturer_context_profile().unwrap(),
        None,
    )
    .unwrap()
    .unwrap();
    assert_eq!(
        products, ordinary,
        "refused transient evidence cannot change sequence reconstruction"
    );
}

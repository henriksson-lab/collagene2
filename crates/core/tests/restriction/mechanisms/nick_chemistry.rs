use collagene_core::{
    chemistry::{
        self, Duplex, EndTreatment, FivePrime, Nick, Strand, Terminus, ThreePrime,
        tracked_duplex::TrackedDuplex,
    },
    sequence::analysis::Enzyme,
};
use collagene_model::{
    Molecule, Topology,
    restriction::{Cleavage, CutStrand, Mechanism},
};

fn nicking(strand: CutStrand) -> Enzyme {
    Enzyme {
        name: if strand == CutStrand::Top {
            "Nt.BbvCI"
        } else {
            "Nb.BbvCI"
        }
        .into(),
        recognition: "CCTCAGC".into(),
        mechanism: Mechanism::Deterministic {
            cuts: vec![Cleavage::Nick {
                strand,
                boundary: if strand == CutStrand::Top { 2 } else { 5 },
            }],
        },
    }
}

#[test]
fn actual_single_strand_cleavage_exposes_phosphate_and_hydroxyl_without_fake_fragmentation() {
    let molecule = Molecule::dna("paired nick substrate", "AACCTCAGCTT", Topology::Linear).unwrap();
    let source = Duplex::from_molecule(&molecule).unwrap();
    for (strand, expected, at) in [
        (CutStrand::Top, Strand::Top, 4),
        (CutStrand::Bottom, Strand::Bottom, 7),
    ] {
        let product = chemistry::digest(&source, &[nicking(strand)]).unwrap();
        assert_eq!(product.len(), 1);
        let actual = &product[0].duplex;
        assert_eq!(actual.top, source.top);
        assert_eq!(actual.bottom, source.bottom);
        assert_eq!(actual.left, source.left);
        assert_eq!(actual.right, source.right);
        assert_eq!(
            actual.nicks,
            [Nick {
                strand: expected,
                position: at,
                chemistry: Terminus::CLEAVED
            }]
        );
        assert!(chemistry::digest(actual, &[nicking(strand)]).is_err());
        let sealed = chemistry::ligate(&[actual.clone()], false, false).unwrap();
        assert!(sealed.nicks.is_empty());
    }
}

#[test]
fn nick_phosphorylation_enables_sealing_but_unknown_or_blocked_groups_never_disappear() {
    let molecule = Molecule::dna("literal nick", "AACCTCAGCTT", Topology::Linear).unwrap();
    let mut source = Duplex::from_molecule(&molecule).unwrap();
    source.nicks.push(Nick {
        strand: Strand::Top,
        position: 4,
        chemistry: Terminus::PCR,
    });
    assert!(chemistry::ligate(&[source.clone()], false, false).is_err());
    let phosphorylated = source.treat(EndTreatment::Phosphorylate).unwrap();
    assert_eq!(phosphorylated.nicks[0].chemistry, Terminus::CLEAVED);
    assert!(
        chemistry::ligate(&[phosphorylated], false, false)
            .unwrap()
            .nicks
            .is_empty()
    );
    for chemistry in [
        Terminus::UNKNOWN,
        Terminus {
            five_prime: FivePrime::Phosphate,
            three_prime: ThreePrime::Blocked,
        },
    ] {
        source.nicks[0].chemistry = chemistry;
        let treated = source.treat(EndTreatment::Phosphorylate).unwrap();
        assert_eq!(treated.nicks[0].chemistry, chemistry);
        assert!(chemistry::ligate(&[treated.clone()], false, false).is_err());
        assert_eq!(
            chemistry::ligate(&[treated], false, true).unwrap().nicks[0].chemistry,
            chemistry
        );
    }
}

#[test]
fn source_reversal_and_tracked_projection_preserve_actual_nick_groups() {
    let molecule = Molecule::dna("native circle", "AACCTCAGCTT", Topology::Circular).unwrap();
    let source = Duplex::from_molecule(&molecule).unwrap();
    let mut tracked = TrackedDuplex::annealed_unmodified(&source).unwrap();
    use collagene_core::chemistry::tracked_duplex::{CallState, Chemical, ModificationSpan};
    tracked.top_modifications.spans.push(ModificationSpan {
        chemical: Chemical::N6A,
        start: 0,
        end: 1,
        state: CallState::Modified,
    });
    tracked.bottom_modifications.spans.push(ModificationSpan {
        chemical: Chemical::C5C,
        start: 3,
        end: 4,
        state: CallState::Modified,
    });
    tracked.validate().unwrap();
    let product = chemistry::tracked_duplex::digest(&tracked, &[nicking(CutStrand::Top)]).unwrap();
    let original = &product[0].duplex;
    let reversed = original.reverse().unwrap();
    assert_eq!(
        reversed.duplex.nicks,
        [Nick {
            strand: Strand::Bottom,
            position: 7,
            chemistry: Terminus::CLEAVED
        }]
    );
    assert_eq!(reversed.duplex.top, original.duplex.bottom);
    assert_eq!(reversed.duplex.bottom, original.duplex.top);
    for (strand, reversed_strand) in [(Strand::Top, Strand::Bottom), (Strand::Bottom, Strand::Top)]
    {
        for chemical in [Chemical::N6A, Chemical::C5C] {
            for index in 0..source.top.len() {
                let expected = tracked.state_at(strand, chemical, index).unwrap();
                assert_eq!(
                    original.state_at(strand, chemical, index).unwrap(),
                    expected
                );
                assert_eq!(
                    reversed.state_at(reversed_strand, chemical, index).unwrap(),
                    expected
                );
            }
        }
    }
    assert_eq!(original.generation, tracked.generation);
    assert_eq!(original.duplex.top, source.top);
    assert_eq!(original.duplex.bottom, source.bottom);
    assert_eq!(original.duplex.bottom_start, source.bottom_start);
    assert_eq!(original.duplex.left, source.left);
    assert_eq!(original.duplex.right, source.right);
    assert_eq!(
        original.duplex.nicks,
        [Nick {
            strand: Strand::Top,
            position: 4,
            chemistry: Terminus::CLEAVED
        }]
    );
    // A detached raw fragment cannot acquire the private same-execution nick allowance.
    let raw = chemistry::digest(&source, &[nicking(CutStrand::Top)])
        .unwrap()
        .remove(0);
    let decoded: chemistry::DigestFragment =
        serde_json::from_slice(&serde_json::to_vec(&raw).unwrap()).unwrap();
    assert!(chemistry::tracked_duplex::map_digest_fragment(&tracked, &decoded).is_err());
    let mut rerooted = chemistry::DigestFragment {
        duplex: source.clone(),
        top_start: 1,
        bottom_start: 1,
    };
    assert!(chemistry::tracked_duplex::map_digest_fragment(&tracked, &rerooted).is_err());
    rerooted.top_start = 0;
    rerooted.bottom_start = 0;
    let unchanged = chemistry::tracked_duplex::map_digest_fragment(&tracked, &rerooted).unwrap();
    assert_eq!(unchanged.duplex.duplex, source);
    for strand in [Strand::Top, Strand::Bottom] {
        for chemical in [Chemical::N6A, Chemical::C5C] {
            for index in 0..source.top.len() {
                assert_eq!(
                    unchanged.duplex.state_at(strand, chemical, index).unwrap(),
                    tracked.state_at(strand, chemical, index).unwrap()
                );
            }
        }
    }
    let repeated = Duplex::from_molecule(
        &Molecule::dna("repeated circle", "AAAAAAAA", Topology::Circular).unwrap(),
    )
    .unwrap();
    let repeated = TrackedDuplex::annealed_unmodified(&repeated).unwrap();
    let shifted = chemistry::DigestFragment {
        duplex: repeated.duplex.clone(),
        top_start: 1,
        bottom_start: 1,
    };
    assert!(chemistry::tracked_duplex::map_digest_fragment(&repeated, &shifted).is_err());
}

#[test]
fn opposite_strand_nick_mixture_is_explicitly_unsupported_instead_of_an_intact_product() {
    let source =
        Duplex::from_molecule(&Molecule::dna("paired", "AACCTCAGCTT", Topology::Linear).unwrap())
            .unwrap();
    assert!(
        chemistry::digest(
            &source,
            &[nicking(CutStrand::Top), nicking(CutStrand::Bottom)]
        )
        .is_err()
    );
}

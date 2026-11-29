use collagene_core::{
    chemistry::{self, Duplex, Terminus},
    sequence::analysis::{self, Enzyme},
};
use collagene_model::{
    Molecule, Topology,
    restriction::{Cleavage, Mechanism, PairedBreak, UnsupportedMechanism},
};

fn both(name: &str, recognition: &str, left: (i32, i32), right: (i32, i32)) -> Enzyme {
    Enzyme {
        name: name.into(),
        recognition: recognition.into(),
        mechanism: Mechanism::Deterministic {
            cuts: vec![
                Cleavage::Paired(PairedBreak {
                    top: left.0,
                    bottom: left.1,
                }),
                Cleavage::Paired(PairedBreak {
                    top: right.0,
                    bottom: right.1,
                }),
            ],
        },
    }
}

#[test]
fn bcgi_and_bsaxi_actual_two_sided_cleavage_preserves_all_four_bonds() {
    // Literal primary offsets independently specified here; no catalogue parser.
    for (enzyme, literal, top_lengths, bottom_lengths) in [
        (
            both("BcgI", "CGANNNNNNTGC", (-10, -12), (24, 22)),
            "AAAAAAAAAAAAAAAAAAAACGAAAAAAATGCAAAAAAAAAAAAAAAAAAAA",
            [10, 34, 8],
            [8, 34, 10],
        ),
        (
            both("BsaXI", "ACNNNNNCTCC", (-9, -12), (21, 18)),
            "AAAAAAAAAAAAAAAAAAAAACAAAAACTCCAAAAAAAAAAAAAAAAAAAA",
            [11, 30, 10],
            [8, 30, 13],
        ),
    ] {
        let molecule =
            Molecule::dna("literal two-sided substrate", literal, Topology::Linear).unwrap();
        let source = Duplex::from_molecule(&molecule).unwrap();
        let sites = analysis::restriction_sites(&molecule, &enzyme).unwrap();
        assert_eq!(sites.len(), 2);
        assert_eq!(
            sites.iter().map(|site| site.cut_index).collect::<Vec<_>>(),
            [0, 1]
        );
        assert!(enzyme.mechanism.require_single_pair().is_err());
        let fragments = chemistry::digest(&source, &[enzyme]).unwrap();
        assert_eq!(fragments.len(), 3);
        assert_eq!(
            fragments
                .iter()
                .map(|f| f.duplex.top.len())
                .collect::<Vec<_>>(),
            top_lengths
        );
        assert_eq!(
            fragments
                .iter()
                .map(|f| f.duplex.bottom.len())
                .collect::<Vec<_>>(),
            bottom_lengths
        );
        assert_eq!(
            fragments
                .iter()
                .map(|f| f.duplex.top.as_str())
                .collect::<String>(),
            source.top.as_str()
        );
        assert_eq!(
            fragments
                .iter()
                .rev()
                .map(|f| f.duplex.bottom.as_str())
                .collect::<String>(),
            source.bottom.as_str()
        );
        assert_eq!(fragments[0].duplex.left, Terminus::UNKNOWN);
        assert_eq!(fragments[1].duplex.left, Terminus::CLEAVED);
        assert_eq!(fragments[1].duplex.right, Terminus::CLEAVED);
        assert_eq!(fragments[2].duplex.right, Terminus::UNKNOWN);
    }
}

#[test]
fn both_sided_circle_origin_and_reverse_keep_signed_staggers() {
    let enzyme = both("BcgI", "CGANNNNNNTGC", (-10, -12), (24, 22));
    let bases = format!("AAACGAAAAAAATGC{}", "A".repeat(45));
    let molecule = Molecule::dna("origin-crossing", &bases, Topology::Circular).unwrap();
    assert_eq!(molecule.sequence.len(), 60);
    let sites = analysis::restriction_sites(&molecule, &enzyme).unwrap();
    assert_eq!(
        sites.iter().map(|site| site.cleavage).collect::<Vec<_>>(),
        [
            Cleavage::Paired(PairedBreak {
                top: -7,
                bottom: -9
            }),
            Cleavage::Paired(PairedBreak {
                top: 27,
                bottom: 25
            }),
        ]
    );
    let source = Duplex::from_molecule(&molecule).unwrap();
    let forward = chemistry::digest(&source, &[enzyme.clone()]).unwrap();
    let reverse_source = source.reverse().unwrap();
    let reverse = chemistry::digest(&reverse_source, &[enzyme]).unwrap();
    let mut a = forward
        .iter()
        .map(|f| f.duplex.top.len())
        .collect::<Vec<_>>();
    let mut b = reverse
        .iter()
        .map(|f| f.duplex.bottom.len())
        .collect::<Vec<_>>();
    a.sort();
    b.sort();
    assert_eq!(a, [26, 34]);
    assert_eq!(a, b);
    assert!(forward.iter().all(|f| f.duplex.bottom_start == -2));
    assert!(reverse.iter().all(|f| f.duplex.bottom_start == -2));
}

#[test]
fn unresolved_mechanism_cannot_claim_an_unchanged_product_from_no_example_hits() {
    let molecule = Molecule::dna("no exemplar", "AAAAAAAAAAAA", Topology::Linear).unwrap();
    let enzyme = Enzyme {
        name: "source-scoped variable mechanism".into(),
        recognition: "GGTGA".into(),
        mechanism: Mechanism::Unsupported(UnsupportedMechanism::Variable {
            source_reason: "Primary evidence does not establish one cut outcome".into(),
        }),
    };
    assert!(analysis::restriction_sites(&molecule, &enzyme).is_err());
    assert!(chemistry::digest(&Duplex::from_molecule(&molecule).unwrap(), &[enzyme]).is_err());
}

#[test]
fn exact_bond_roster_rejects_duplicates_and_ambiguous_palindromic_orientation() {
    let repeated = Mechanism::Deterministic {
        cuts: vec![
            Cleavage::Paired(PairedBreak {
                top: -10,
                bottom: -12,
            }),
            Cleavage::Paired(PairedBreak {
                top: -10,
                bottom: 22,
            }),
        ],
    };
    assert!(repeated.validate().is_err());
    let molecule = Molecule::dna("palindrome", "AAAAGAATTCAAAA", Topology::Linear).unwrap();
    let enzyme = Enzyme {
        name: "unresolved orientation".into(),
        recognition: "GAATTC".into(),
        mechanism: Mechanism::paired(1, 4),
    };
    assert!(analysis::restriction_sites(&molecule, &enzyme).is_err());
}

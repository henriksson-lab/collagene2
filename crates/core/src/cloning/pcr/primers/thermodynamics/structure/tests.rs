use super::*;
use collagene_model::Sequence;
fn strand(id: &str, dna: &str, tail: usize) -> Strand {
    Strand {
        id: id.into(),
        ordered: Sequence::dna(dna).unwrap(),
        declared_tail_length: tail,
    }
}
fn request(strands: Vec<Strand>, mode: Mode) -> Request {
    Request {
        profile: Profile::PrimaryDnaUnbranched37V1,
        conditions: Conditions::reference(),
        strands,
        mode,
        options: Options::default(),
        limits: Limits::default(),
    }
}
fn eval(r: &Request, pairs: &[(usize, usize)], outer: EndState, inner: EndState) -> Evaluation {
    let s = Structure {
        pairs: pairs.iter().map(|(a, b)| Pair { a: *a, b: *b }).collect(),
        outer_end: outer,
        inner_end: inner,
    };
    evaluate(r, &s, &mut Budget::new(r.limits).unwrap()).unwrap()
}
#[test]
fn literal_hairpin_energy_and_tail_coordinates_bind_full_ordered_source() {
    let r = request(
        vec![strand("one", "CGCGAAAAGCG", 3)],
        Mode::Hairpin { three_prime: true },
    );
    let value = eval(
        &r,
        &[(0, 10), (1, 9), (2, 8)],
        EndState::Bare,
        EndState::Bare,
    );
    assert_eq!(value.energy_microkcal_per_mol, Some(-2_340_000));
    assert!(value.objective_satisfied);
    assert_eq!(
        value
            .terms
            .iter()
            .map(|t| t.microkcal_per_mol)
            .collect::<Vec<_>>(),
        [-2_170_000, -2_240_000, 3_300_000, -1_230_000]
    );
    assert!(r.strands[0].in_declared_tail(2).unwrap());
    assert!(!r.strands[0].in_declared_tail(8).unwrap());
    let mut changed = r.clone();
    changed.strands[0].declared_tail_length = 0;
    assert_ne!(r.revision().unwrap(), changed.revision().unwrap());
    assert!(value.validate(&changed).is_err());
    assert_eq!(
        eval(
            &changed,
            &[(0, 10), (1, 9), (2, 8)],
            EndState::Bare,
            EndState::Bare
        )
        .energy_microkcal_per_mol,
        value.energy_microkcal_per_mol
    );
}
#[test]
fn complete_special_roster_is_additive_and_missing_closure_never_zero() {
    let r = request(
        vec![strand("tetra", "CGCAAG", 0)],
        Mode::Hairpin { three_prime: false },
    );
    let v = eval(&r, &[(0, 5)], EndState::Bare, EndState::Bare);
    assert_eq!(v.energy_microkcal_per_mol, Some(670_000));
    let r = request(
        vec![strand("tri", "CGAAG", 0)],
        Mode::Hairpin { three_prime: false },
    );
    assert_eq!(
        eval(&r, &[(0, 4)], EndState::Bare, EndState::Bare).energy_microkcal_per_mol,
        Some(1_500_000)
    );
    assert_eq!(super::facts::SPECIAL.len(), 131);
    assert_eq!(
        super::facts::SPECIAL
            .iter()
            .filter(|r| r.0.len() == 5)
            .count(),
        16
    );
    let r = request(
        vec![strand("missing", "CGTTCG", 0)],
        Mode::Hairpin { three_prime: false },
    );
    let v = eval(&r, &[(0, 5)], EndState::Bare, EndState::Bare);
    assert!(v.energy_microkcal_per_mol.is_none());
    assert!(
        v.missing
            .iter()
            .any(|m| m.kind == MissingKind::ComplementaryClosingFlanks)
    );
    assert!(
        v.terms
            .iter()
            .any(|t| t.kind == TermKind::SpecialLoopBonus && t.microkcal_per_mol == 800_000)
    );
    let r = request(
        vec![strand("gt", "GAAAAT", 0)],
        Mode::Hairpin { three_prime: false },
    );
    assert!(
        eval(&r, &[(0, 5)], EndState::Bare, EndState::Bare)
            .missing
            .iter()
            .any(|m| m.kind == MissingKind::GtStackOrClosure)
    );
}
#[test]
fn physical_dangle_orientation_is_not_physical_three_prime_pairing() {
    let r = request(
        vec![strand("A", "AC", 1), strand("B", "G", 0)],
        Mode::Dimer {
            ends: EndConstraint::BothThreePrime,
        },
    );
    let five = eval(&r, &[(1, 0)], EndState::TopDangle, EndState::Bare);
    assert_eq!(five.energy_microkcal_per_mol, Some(1_000_000));
    assert!(five.objective_satisfied);
    assert!(
        five.terms
            .iter()
            .any(|t| t.kind == TermKind::Dangle && t.microkcal_per_mol == -960_000)
    );
    let r = request(
        vec![strand("A", "CA", 0), strand("B", "G", 0)],
        Mode::Dimer {
            ends: EndConstraint::BothThreePrime,
        },
    );
    let three = eval(&r, &[(0, 0)], EndState::Bare, EndState::TopDangle);
    assert_eq!(three.energy_microkcal_per_mol, Some(1_140_000));
    assert!(!three.objective_satisfied);
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    assert!(report.search_complete);
    assert!(report.best_evaluated_energy_microkcal_per_mol.is_none());
    let r = request(
        vec![strand("tail", "CGCGAAAAGCGA", 3)],
        Mode::Hairpin { three_prime: true },
    );
    assert!(
        !eval(
            &r,
            &[(0, 10), (1, 9), (2, 8)],
            EndState::BottomDangle,
            EndState::Bare
        )
        .objective_satisfied
    );
}
#[test]
fn actual_graph_symmetry_is_not_a_blanket_homo_penalty() {
    let r = request(
        vec![
            strand("copy-a", "AAAATTTT", 0),
            strand("copy-b", "AAAATTTT", 0),
        ],
        Mode::Dimer {
            ends: EndConstraint::None,
        },
    );
    let full: Vec<_> = (0..8).map(|i| (i, 7 - i)).collect();
    let symmetric = eval(&r, &full, EndState::Bare, EndState::Bare);
    assert_eq!(symmetric.energy_microkcal_per_mol, Some(-4_390_000));
    assert_eq!(
        symmetric
            .terms
            .iter()
            .filter(|t| t.kind == TermKind::StructuralSymmetry)
            .count(),
        1
    );
    let asymmetric = eval(&r, &full[..7], EndState::Bare, EndState::Bare);
    assert_eq!(asymmetric.energy_microkcal_per_mol, Some(-3_820_000));
    assert!(
        !asymmetric
            .terms
            .iter()
            .any(|t| t.kind == TermKind::StructuralSymmetry)
    );
    let mut labeled = r.clone();
    labeled.strands[0].id = "different-label".into();
    labeled.strands[1].declared_tail_length = 3;
    assert!(labeled.same_species());
    labeled.validate().unwrap();
    assert_eq!(
        eval(&labeled, &full, EndState::Bare, EndState::Bare).energy_microkcal_per_mol,
        Some(-4_390_000)
    );
}
#[test]
fn genuine_bulge_internal_loop_and_existing_mismatch_facts_have_separate_terms() {
    let r = request(
        vec![strand("A", "CAG", 0), strand("B", "CG", 0)],
        Mode::Dimer {
            ends: EndConstraint::None,
        },
    );
    let v = eval(&r, &[(0, 1), (2, 0)], EndState::Bare, EndState::Bare);
    assert_eq!(v.energy_microkcal_per_mol, Some(3_790_000));
    assert!(
        v.terms
            .iter()
            .any(|t| t.kind == TermKind::Bulge && t.microkcal_per_mol == 4_000_000)
    );
    let r = request(
        vec![strand("A", "CAAG", 0), strand("B", "CAAG", 0)],
        Mode::Dimer {
            ends: EndConstraint::None,
        },
    );
    assert_eq!(
        eval(&r, &[(0, 3), (3, 0)], EndState::Bare, EndState::Bare).energy_microkcal_per_mol,
        // The full ordered strands are identical and this loop graph is
        // invariant under exchange: include the physical +0.43 correction.
        Some(3_970_000)
    );
    let r = request(
        vec![strand("A", "CAC", 0), strand("B", "GAG", 0)],
        Mode::Dimer {
            ends: EndConstraint::None,
        },
    );
    let v = eval(&r, &[(0, 2), (2, 0)], EndState::Bare, EndState::Bare);
    assert_eq!(v.energy_microkcal_per_mol, Some(2_502_100));
    assert_eq!(
        v.terms
            .iter()
            .filter(|t| t.source == TermSource::PrimaryMismatchHsAt31015)
            .count(),
        2
    );
}
#[test]
fn independent_pair_subset_oracle_checks_a_complete_three_prime_hairpin_domain() {
    let mut r = request(
        vec![strand("oracle", "CCGAAGG", 0)],
        Mode::Hairpin { three_prime: true },
    );
    r.options.max_loop_unpaired = 3;
    let dna = b"CCGAAGG";
    // Enumerate subsets of every possible pair, independently of the production
    // inward-gap recurrence. Literal small domain has only four eligible pairs.
    let possible = [(0usize, 5usize), (0, 6), (1, 5), (1, 6)];
    let mut valid = vec![];
    for mask in 1u16..16 {
        let mut pairs: Vec<_> = possible
            .iter()
            .enumerate()
            .filter_map(|(i, p)| ((mask >> i) & 1 == 1).then_some(*p))
            .collect();
        pairs.sort();
        if pairs[0].1 != 6
            || pairs
                .windows(2)
                .any(|p| p[0].0 >= p[1].0 || p[0].1 <= p[1].1)
        {
            continue;
        }
        if pairs
            .iter()
            .any(|(i, j)| !matches!((dna[*i], dna[*j]), (b'C', b'G')))
        {
            continue;
        }
        let last = pairs.last().unwrap();
        if last.1 - last.0 - 1 != 3 {
            continue;
        }
        if pairs
            .windows(2)
            .any(|p| (p[1].0 - p[0].0 - 1) + (p[0].1 - p[1].1 - 1) > 3)
        {
            continue;
        }
        valid.push(pairs);
    }
    assert_eq!(valid, vec![vec![(0, 6), (1, 5)]]);
    // Explicit independent sum: one CC/GG stack plus CGAAG triloop1.5.
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    report.validate_request(&r).unwrap();
    assert!(report.search_complete);
    assert!(report.parameter_coverage_complete);
    assert_eq!(
        report.best_evaluated_energy_microkcal_per_mol,
        Some(-340_000)
    );
    assert_eq!(
        report.retained[0].structure.pairs,
        vec![Pair { a: 0, b: 6 }, Pair { a: 1, b: 5 }]
    );
}
#[test]
fn limits_and_missing_parameters_are_distinct_and_shared_charges_never_reset() {
    let mut r = request(
        vec![strand("one", "CGCGAAAAGCG", 0)],
        Mode::Hairpin { three_prime: false },
    );
    r.limits.max_work = 3;
    let mut budget = Budget::new(r.limits).unwrap();
    let first = search(&r, &mut budget).unwrap();
    assert!(!first.search_complete);
    let before = budget.used();
    let second = search(&r, &mut budget).unwrap();
    assert!(!second.search_complete);
    assert!(budget.used().work_charge >= before.work_charge);
    assert!(budget.used().trace_bytes > before.trace_bytes);
    assert!(budget.used().work_charge <= 3);
    assert!(budget.used().refusals > before.refusals);
    let r = request(
        vec![strand("unknown", "CGTTCG", 0)],
        Mode::Hairpin { three_prime: false },
    );
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    assert!(!report.parameter_coverage_complete);
    assert!(report.counts.evaluated_unknown > 0);
    let mut wrong = r.clone();
    wrong.conditions.temperature_milli_c = 25000;
    assert!(search(&wrong, &mut Budget::new(wrong.limits).unwrap()).is_err());
    let mut forged = report;
    forged.parameter_coverage_complete = true;
    assert!(forged.validate_request(&r).is_err());
}
#[test]
fn native_batch_has_exact_request_roster_and_one_budget_for_all_objectives() {
    let mut r = request(
        vec![strand("first", "CGAAG", 0)],
        Mode::Hairpin { three_prime: true },
    );
    r.options.max_loop_unpaired = 3;
    // One actual evaluation globally: the later homo/hetero requests must remain
    // explicitly unassessed, not receive another per-interaction allowance.
    r.limits.max_evaluations = 1;
    let mut homo = request(
        vec![
            strand("copy-a", "AAAATTTT", 0),
            strand("copy-b", "AAAATTTT", 0),
        ],
        Mode::Dimer {
            ends: EndConstraint::BothThreePrime,
        },
    );
    homo.limits = r.limits;
    let mut hetero = request(
        vec![strand("A", "AC", 1), strand("B", "G", 0)],
        Mode::Dimer {
            ends: EndConstraint::BothThreePrime,
        },
    );
    hetero.limits = r.limits;
    let batch = BatchRequest {
        requests: vec![r, homo, hetero],
    };
    let mut budget = Budget::new(batch.limits().unwrap()).unwrap();
    let report = assess(&batch, &mut budget).unwrap();
    report.validate_request(&batch).unwrap();
    assert_eq!(report.rows.len(), 3);
    assert_eq!(report.usage_after.evaluations, 1);
    assert!(
        report.rows[0]
            .report
            .as_ref()
            .unwrap()
            .best_evaluated_energy_microkcal_per_mol
            .is_some()
    );
    assert_eq!(report.rows[1].state, RowState::NotEvaluatedLimit);
    assert_eq!(report.rows[2].state, RowState::NotEvaluatedLimit);
    assert!(!report.search_complete);
    let mut changed = batch;
    changed.requests[0].strands[0].declared_tail_length = 1;
    assert!(report.validate_request(&changed).is_err());
}

#[test]
fn row_trace_and_live_admissions_refuse_before_unbounded_retention() {
    let mut r = request(
        vec![strand("one", "CGAAG", 0)],
        Mode::Hairpin { three_prime: true },
    );
    r.options.max_loop_unpaired = 3;
    r.options.max_retained_structures = 0;
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    report.validate_request(&r).unwrap();
    assert!(report.search_complete);
    assert!(report.best_evaluated_energy_microkcal_per_mol.is_some());
    assert!(report.retained.is_empty());
    assert!(!report.best_trace_retained);
    assert!(!report.trace_retention_complete);

    let oversized = BatchRequest {
        requests: vec![r.clone(); super::batch::MAX_REQUESTS + 1],
    };
    assert!(oversized.validate().is_err());

    let mut trace_limited = r.clone();
    trace_limited.limits.max_trace_bytes = 0;
    let mut budget = Budget::new(trace_limited.limits).unwrap();
    assert!(
        assess(
            &BatchRequest {
                requests: vec![trace_limited]
            },
            &mut budget
        )
        .is_err()
    );
    assert_eq!(budget.used().evaluations, 0);
    assert_eq!(budget.used().trace_bytes, 0);
    assert_eq!(budget.used().refusals, 1);

    let mut live_limited = r.clone();
    live_limited.limits.max_live_payload_bytes = 0;
    let mut budget = Budget::new(live_limited.limits).unwrap();
    assert!(
        assess(
            &BatchRequest {
                requests: vec![live_limited]
            },
            &mut budget
        )
        .is_err()
    );
    assert_eq!(budget.used().evaluations, 0);
    assert_eq!(budget.used().peak_live_payload_bytes, 0);
    assert!(budget.used().trace_bytes > 0);

    let malformed = Structure {
        pairs: vec![Pair {
            a: usize::MAX,
            b: 0,
        }],
        outer_end: EndState::Bare,
        inner_end: EndState::Bare,
    };
    assert!(evaluate(&r, &malformed, &mut Budget::new(r.limits).unwrap()).is_err());
}

#[test]
fn independent_two_base_dimer_domain_has_one_both_three_prime_graph() {
    // The only canonical contacts between AC and GT are (0,1) and (1,0).
    // Pairing both actual 3′ calls requires BOTH contacts; there are no other
    // valid contact subsets and no exterior bases available to stack.
    let mut r = request(
        vec![strand("A", "AC", 0), strand("B", "GT", 0)],
        Mode::Dimer {
            ends: EndConstraint::BothThreePrime,
        },
    );
    let expected = Structure {
        pairs: vec![Pair { a: 0, b: 1 }, Pair { a: 1, b: 0 }],
        outer_end: EndState::Bare,
        inner_end: EndState::Bare,
    };
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    report.validate_request(&r).unwrap();
    assert!(report.search_complete && report.parameter_coverage_complete);
    assert_eq!(report.counts.evaluated_known, 1);
    assert_eq!(report.retained.len(), 1);
    assert_eq!(report.retained[0].structure, expected);
    // Independent Table 1 sum: association +1.96, AC/TG stack −1.44
    // and one free terminal A/T penalty +0.05. Distinct complete species.
    assert_eq!(
        report.best_evaluated_energy_microkcal_per_mol,
        Some(570_000)
    );

    // Identical chemical copies require the actual twofold graph correction.
    r.strands = vec![strand("A", "GC", 0), strand("B", "GC", 1)];
    assert!(r.same_species());
    let report = search(&r, &mut Budget::new(r.limits).unwrap()).unwrap();
    assert_eq!(report.counts.evaluated_known, 1);
    assert_eq!(report.retained[0].structure, expected);
    assert_eq!(
        report.best_evaluated_energy_microkcal_per_mol,
        Some(150_000)
    );
    report.validate_request(&r).unwrap();
}

#[test]
fn exchanged_strands_preserve_literal_five_and_three_prime_dangle_energies() {
    // A 5′ A on an AC strand adjoining its C/G contact contributes −0.96;
    // a 3′ A on CA adjoining C/G contributes −0.82 (primary Table 2).
    // Exchanging the two actual strand occurrences changes the reported end
    // and strand labels, but cannot change either physical dangling motif.
    for (a, b, pair, outer, inner, expected, objective) in [
        (
            "AC",
            "G",
            (1, 0),
            EndState::TopDangle,
            EndState::Bare,
            1_000_000,
            true,
        ),
        (
            "CA",
            "G",
            (0, 0),
            EndState::Bare,
            EndState::TopDangle,
            1_140_000,
            false,
        ),
    ] {
        let mut r = request(
            vec![strand("A", a, 0), strand("B", b, 0)],
            Mode::Dimer {
                ends: EndConstraint::BothThreePrime,
            },
        );
        let original = eval(&r, &[pair], outer, inner);
        r.strands.swap(0, 1);
        let exchanged = eval(
            &r,
            &[(pair.1, pair.0)],
            inner.exchanged(),
            outer.exchanged(),
        );
        assert_eq!(original.energy_microkcal_per_mol, Some(expected));
        assert_eq!(exchanged.energy_microkcal_per_mol, Some(expected));
        assert_eq!(original.objective_satisfied, objective);
        assert_eq!(exchanged.objective_satisfied, objective);
    }
}

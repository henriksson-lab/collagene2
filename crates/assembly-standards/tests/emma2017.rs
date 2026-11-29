//! Synthetic structural oracles, not copied plasmids or experimental validation.
use collagene_assembly_standards::{
    assessment::{FindingKind, Limits, Outcome},
    input::{Axis, Context, Input, Item, Span},
    profile::{
        EMMA_2017_ENTRY_BOUNDARIES_ID, EMMA_2017_ENTRY_TU_A_OUTPUT_ID,
        EMMA_2017_ENTRY_TU_A_PROTEIN_ID, EMMA_2017_ENTRY_TU_A_UPSTREAM_ID, EMMA_2017_ENTRY_TU_B_ID,
        EMMA_2017_ENTRY_TU_C_TERMINAL_ID, EMMA_2017_FIRST_CASSETTE_ID, EMMA_2017_ORDINARY_ID,
        EMMA_2017_SECOND_CASSETTE_ID, EMMA_2017_TWO_CASSETTE_ID, Profile,
    },
    rules::RuleIssue,
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::{Sequence, Topology};

// Independently transcribed forward boundaries. L=CGTC and Q=GCTC are distinct.
const POSITIONS: &[(&str, &str, &str)] = &[
    ("1", "TAGG", "ATGG"),
    ("2", "ATGG", "GACT"),
    ("3", "GACT", "GGAC"),
    ("4", "GGAC", "TCCG"),
    ("5", "TCCG", "CCAG"),
    ("6", "CCAG", "CAGC"),
    ("7", "CAGC", "AGGC"),
    ("8", "AGGC", "GCGT"),
    ("8a", "AGGC", "ATCC"),
    ("8b", "ATCC", "GCGT"),
    ("9", "GCGT", "TGCT"),
    ("10", "TGCT", "GGTA"),
    ("11", "GGTA", "CGTC"),
    ("12", "CGTC", "TCAC"),
    ("13", "TCAC", "CTAC"),
    ("14", "CTAC", "GCAA"),
    ("15", "GCAA", "CCCT"),
    ("16", "CCCT", "GCTC"),
    ("17", "GCTC", "CGGT"),
    ("18", "CGGT", "GTGC"),
    ("19", "GTGC", "AGCG"),
    ("20", "AGCG", "TGGA"),
    ("21", "TGGA", "GTTG"),
    ("22", "GTTG", "CGAA"),
    ("23", "CGAA", "CACG"),
    ("24", "CACG", "ACTG"),
    ("25", "ACTG", "ACGA"),
];
fn profile(id: &str) -> Profile {
    Profile::builtin(id, &Catalog::builtin().unwrap()).unwrap()
}
fn source_profile(position: &str) -> &'static str {
    match position {
        "1" | "25" => EMMA_2017_ENTRY_BOUNDARIES_ID,
        "2" | "3" | "4" | "5" | "6" => EMMA_2017_ENTRY_TU_A_UPSTREAM_ID,
        "7" | "8" | "8a" | "8b" | "9" => EMMA_2017_ENTRY_TU_A_PROTEIN_ID,
        "10" | "11" | "12" => EMMA_2017_ENTRY_TU_A_OUTPUT_ID,
        "13" | "14" | "15" | "16" | "17" => EMMA_2017_ENTRY_TU_B_ID,
        "18" | "19" | "20" | "21" | "22" | "23" | "24" => EMMA_2017_ENTRY_TU_C_TERMINAL_ID,
        _ => panic!("fixture has no source facts for this position"),
    }
}
fn vector(phase: &str, components: &[(&str, String)]) -> Input {
    let mut dna = String::new();
    let mut items = Vec::new();
    for (slot, sequence) in components {
        let start = dna.len();
        dna.push_str(sequence);
        items.push(Item {
            id: slot.to_string(),
            slot: slot.to_string(),
            axis_id: "circle".into(),
            interval: Span {
                start,
                length: sequence.len(),
            },
            reverse: false,
            body_start: 0,
            body_end: sequence.len(),
        });
    }
    let length = dna.len();
    let members = items.iter().map(|item| item.id.clone()).collect();
    Input {
        phase_id: phase.into(),
        axes: vec![Axis {
            id: "circle".into(),
            sequence: Sequence::dna(&dna).unwrap(),
            topology: Topology::Circular,
        }],
        items,
        contexts: vec![Context {
            class_id: "vector".into(),
            axis_id: "circle".into(),
            interval: Span { start: 0, length },
            reverse: false,
            members,
        }],
    }
}
fn selected(input: &mut Input, class: &str, start: usize, length: usize) {
    input.contexts.push(Context {
        class_id: class.into(),
        axis_id: "circle".into(),
        interval: Span { start, length },
        reverse: false,
        members: Vec::new(),
    });
}
fn part_source(p: &str, left: &str, right: &str, receiver: bool) -> Input {
    // Every A spacer/filler is independently chosen fixture DNA. It is not an
    // asserted EMMA clamp, RFP identity, or a copied upstream sequence.
    let module = if receiver {
        format!("CGTCTCA{left}AGAGACCAAAAAAGGTCTCA{right}AGAGACG")
    } else {
        format!("CGTCTCA{left}AAAAAA{right}AGAGACG")
    };
    let m = module.len();
    let mut result = vector(
        &format!("part-{p}-{}", if receiver { "receiver" } else { "source" }),
        &[
            ("module", module),
            ("backbone", "AAAAAAAAAAAAAAAAAAAA".into()),
        ],
    );
    selected(&mut result, "part-output", 7, m - 18);
    if receiver {
        let n = result.axes[0].sequence.len();
        selected(
            &mut result,
            "receiver-backbone-output",
            m - 11,
            n - (m - 18),
        );
    }
    result
}
fn synthetic_hierarchy_source(
    length: usize,
    left: &str,
    right: &str,
    site: usize,
    motif: &str,
    cut: usize,
    label: &str,
) -> String {
    let mut bytes = vec![b'A'; length];
    for (at, literal) in [
        (0, "CGTCTC"),
        (7, left),
        (length - 11, right),
        (length - 6, "GAGACG"),
        (site, motif),
        (cut, label),
    ] {
        bytes[at..at + literal.len()].copy_from_slice(literal.as_bytes());
    }
    String::from_utf8(bytes).unwrap()
}
fn hierarchy(first: bool) -> Input {
    // Independent paper cut oracles: first source top cuts 41/60; second 72/46.
    // Subtract only the known left BsmBI Top cut7 on these synthetic source records.
    let (left_name, left, right_name, right, output_start, output_end_within_right) = if first {
        (
            "hierarchy-x",
            synthetic_hierarchy_source(114, "TAGG", "ATGG", 34, "GGTCTC", 41, "GGAC"),
            "hierarchy-one-right",
            synthetic_hierarchy_source(114, "ACTG", "ACGA", 65, "GAGACC", 60, "ATCC"),
            34,
            53,
        )
    } else {
        (
            "hierarchy-one-left",
            synthetic_hierarchy_source(132, "TAGG", "ATGG", 65, "GGTCTC", 72, "ATCC"),
            "hierarchy-y",
            synthetic_hierarchy_source(114, "ACTG", "ACGA", 51, "GAGACC", 46, "TCCG"),
            65,
            39,
        )
    };
    let left = left[7..left.len() - 11].to_string();
    let right = right[7..right.len() - 11].to_string();
    let mut components = vec![(left_name.to_string(), left)];
    for (p, l, _) in POSITIONS
        .iter()
        .filter(|(p, _, _)| p.parse::<usize>().is_ok_and(|n| (2..=24).contains(&n)))
    {
        components.push((format!("position-{p}"), format!("{l}AAAAAA")));
    }
    let right_start = components.iter().map(|(_, dna)| dna.len()).sum::<usize>();
    components.push((right_name.to_string(), right));
    components.push(("backbone".into(), "ACGAAAAAAA".into()));
    let borrowed = components
        .iter()
        .map(|(slot, dna)| (slot.as_str(), dna.clone()))
        .collect::<Vec<_>>();
    let mut result = vector(
        if first {
            "level-i-first-cassette"
        } else {
            "level-i-second-cassette"
        },
        &borrowed,
    );
    selected(
        &mut result,
        "cassette-output",
        output_start,
        right_start + output_end_within_right - output_start,
    );
    result
}
fn fragment(input: &Input, class: &str) -> String {
    let context = input
        .contexts
        .iter()
        .find(|context| context.class_id == class)
        .unwrap();
    let dna = input.axes[0].sequence.as_str();
    (0..context.interval.length)
        .map(|i| dna.as_bytes()[(context.interval.start + i) % dna.len()] as char)
        .collect()
}
fn level_ii() -> Input {
    let first = fragment(&hierarchy(true), "cassette-output");
    let second = fragment(&hierarchy(false), "cassette-output");
    assert!(first.starts_with("GGAC"));
    assert!(second.starts_with("ATCC"));
    // The p4 receiver retains its OUTER BsmBI pair after its BsaI stuffer replacement.
    let backbone = "TCCGAGAGACGAAAAAAAAAAAAAAAAAAAACGTCTCA".to_string();
    let selected_length = first.len() + second.len();
    let mut result = vector(
        "level-ii-two-cassette",
        &[
            ("first-cassette", first),
            ("second-cassette", second),
            ("backbone", backbone),
        ],
    );
    selected(&mut result, "combined-cassette-output", 0, selected_length);
    result
}
fn rotate(input: &mut Input, left: usize) {
    let dna = input.axes[0].sequence.as_str().to_string();
    let n = dna.len();
    input.axes[0].sequence = Sequence::dna(&format!("{}{}", &dna[left..], &dna[..left])).unwrap();
    for item in &mut input.items {
        item.interval.start = (item.interval.start + n - left) % n;
    }
    for context in &mut input.contexts {
        context.interval.start = if context.interval.length == n {
            0
        } else {
            (context.interval.start + n - left) % n
        };
    }
}
fn reverse(input: &mut Input) {
    let n = input.axes[0].sequence.len();
    input.axes[0].sequence = input.axes[0].sequence.reverse_complement().unwrap();
    for item in &mut input.items {
        item.interval.start = (n - (item.interval.start + item.interval.length) % n) % n;
        item.reverse = !item.reverse;
    }
    for context in &mut input.contexts {
        context.interval.start = (n - (context.interval.start + context.interval.length) % n) % n;
        context.reverse = !context.reverse;
    }
}

#[test]
fn all_27_entry_sources_and_receivers_have_actual_labels_sites_and_exact_release_extents() {
    for &(p, left, right) in POSITIONS {
        for receiver in [false, true] {
            let input = part_source(p, left, right, receiver);
            let report = profile(source_profile(p))
                .assess(&input, &Limits::default())
                .unwrap();
            assert_eq!(
                report.outcome,
                Outcome::Conforms,
                "{p} receiver={receiver}: {:?}",
                report.findings
            );
            assert!(report.complete);
        }
    }
    let mut source = part_source("4", "GGAC", "TCCG", false);
    // A repeated local fusion word in the body must not be treated as an extra restriction site.
    let mut dna = source.axes[0].sequence.as_str().as_bytes().to_vec();
    dna[11..17].copy_from_slice(b"GGACAA");
    source.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    assert_eq!(
        profile(EMMA_2017_ENTRY_TU_A_UPSTREAM_ID)
            .assess(&source, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
}

#[test]
fn source_label_extra_site_and_arbitrary_selected_substring_fail_without_stock_identity_claims() {
    let p = profile(EMMA_2017_ENTRY_TU_A_UPSTREAM_ID);
    for mutation in 0..3 {
        let mut source = part_source("4", "GGAC", "TCCG", false);
        if mutation == 2 {
            source.contexts[1].interval.length -= 1;
        } else {
            let mut dna = source.axes[0].sequence.as_str().as_bytes().to_vec();
            if mutation == 0 {
                dna[7..11].copy_from_slice(b"CCAG");
            } else {
                let n = dna.len();
                dna[n - 6..].copy_from_slice(b"CGTCTC");
            }
            source.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
        }
        assert_eq!(
            p.assess(&source, &Limits::default()).unwrap().outcome,
            Outcome::Violations
        );
    }
}

#[test]
fn deposited_b_e_and_distinct_l_q_interfaces_have_only_real_grammar_connections() {
    let p = profile(EMMA_2017_ORDINARY_ID);
    let grammar = &p.phase("level-i-ordinary").unwrap().grammar;
    let bridge = grammar
        .slot("connector-B-E")
        .unwrap()
        .interface
        .as_ref()
        .unwrap();
    assert_eq!(
        (&bridge.left_overhang[..], &bridge.right_overhang[..]),
        ("ATGG", "TCCG")
    );
    assert!(grammar.slot("connector-B-F").is_none());
    assert_eq!(
        grammar
            .slot("position-11")
            .unwrap()
            .interface
            .as_ref()
            .unwrap()
            .right_overhang,
        "CGTC"
    );
    assert_eq!(
        grammar
            .slot("position-16")
            .unwrap()
            .interface
            .as_ref()
            .unwrap()
            .right_overhang,
        "GCTC"
    );
    assert!(
        !grammar
            .transitions
            .iter()
            .any(|edge| edge.from == "position-11" && edge.to == "connector-Q-R")
    );
    let next = p
        .legal_successors("level-i-ordinary", &["position-1".into()])
        .unwrap();
    assert!(
        next.allowed_slots
            .iter()
            .any(|slot| slot == "connector-B-E")
    );
}

#[test]
fn ordinary_whole_product_has_native_prerequisites_and_no_automatic_imported_authority() {
    let components = POSITIONS
        .iter()
        .filter(|(p, _, _)| p.parse::<usize>().is_ok())
        .map(|(p, left, _)| (format!("position-{p}"), format!("{left}AAAAAA")))
        .chain(std::iter::once(("backbone".into(), "ACGAAAAAAA".into())))
        .collect::<Vec<_>>();
    let borrowed = components
        .iter()
        .map(|(slot, dna)| (slot.as_str(), dna.clone()))
        .collect::<Vec<_>>();
    let source = vector("level-i-ordinary", &borrowed);
    let report = profile(EMMA_2017_ORDINARY_ID)
        .assess(&source, &Limits::default())
        .unwrap();
    assert_eq!(report.violations_observed, 0);
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(report.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::PriorUnassessed { .. },
            ..
        }
    )));
}

#[test]
fn both_hierarchy_sources_have_exactly_reserved_bsa_i_and_entire_cut_defined_output_contexts() {
    for (first, id) in [
        (true, EMMA_2017_FIRST_CASSETTE_ID),
        (false, EMMA_2017_SECOND_CASSETTE_ID),
    ] {
        let p = profile(id);
        let source = hierarchy(first);
        let report = p.assess(&source, &Limits::default()).unwrap();
        assert_eq!(report.violations_observed, 0, "{:?}", report.findings);
        assert_eq!(report.outcome, Outcome::Indeterminate);
        assert!(report.complete);
        let mut shortened = source.clone();
        shortened.contexts[1].interval.length -= 1;
        assert_eq!(
            p.assess(&shortened, &Limits::default()).unwrap().outcome,
            Outcome::Violations
        );
        let mut rotated = source;
        rotate(&mut rotated, 31);
        assert_eq!(
            p.assess(&rotated, &Limits::default())
                .unwrap()
                .violations_observed,
            0
        );
        reverse(&mut rotated);
        assert_eq!(
            p.assess(&rotated, &Limits::default())
                .unwrap()
                .violations_observed,
            0
        );
    }
}

#[test]
fn two_cassette_order_retains_receiver_bsmbi_and_rejects_an_origin_spanning_extra_bsai_site() {
    let p = profile(EMMA_2017_TWO_CASSETTE_ID);
    let source = level_ii();
    let report = p.assess(&source, &Limits::default()).unwrap();
    assert_eq!(report.violations_observed, 0, "{:?}", report.findings);
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert_eq!(
        p.phase("level-ii-two-cassette")
            .unwrap()
            .prior_requirements
            .len(),
        3
    );
    let mut swapped = source.clone();
    swapped.items.swap(0, 1);
    assert_eq!(
        p.assess(&swapped, &Limits::default()).unwrap().outcome,
        Outcome::Violations
    );
    let mut extra = source;
    let at = extra.items[2].interval.start + 11;
    let mut dna = extra.axes[0].sequence.as_str().as_bytes().to_vec();
    dna[at..at + 6].copy_from_slice(b"GGTCTC");
    extra.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    rotate(&mut extra, at + 3);
    let report = p.assess(&extra, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Violations);
    assert!(report.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::Site { wraps: true, .. },
            ..
        }
    )));
}

#[test]
fn reversing_one_physical_cassette_and_its_declaration_cannot_fake_forward_product_order() {
    let p = profile(EMMA_2017_TWO_CASSETTE_ID);
    let mut source = level_ii();
    let first = source.items[0].interval;
    let dna = source.axes[0].sequence.as_str();
    let reversed = Sequence::dna(&dna[..first.length])
        .unwrap()
        .reverse_complement()
        .unwrap();
    source.axes[0].sequence =
        Sequence::dna(&format!("{}{}", reversed.as_str(), &dna[first.length..])).unwrap();
    source.items[0].reverse = true;
    let report = p.assess(&source, &Limits::default()).unwrap();
    assert_eq!(report.outcome, Outcome::Violations);
    assert!(report.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::MemberOrientation { .. },
            ..
        }
    )));
    let mut coherent = level_ii();
    reverse(&mut coherent);
    assert_eq!(
        p.assess(&coherent, &Limits::default())
            .unwrap()
            .violations_observed,
        0
    );
}

#[test]
fn hierarchy_wrong_recognition_polarity_extra_site_and_wrong_cut_label_are_independent_violations()
{
    let p = profile(EMMA_2017_FIRST_CASSETTE_ID);
    for mutation in 0..3 {
        let mut source = hierarchy(true);
        let mut dna = source.axes[0].sequence.as_str().as_bytes().to_vec();
        match mutation {
            // Internal forward source site34 becomes product site27 after cut7.
            0 => dna[27..33].copy_from_slice(b"GAGACC"),
            1 => {
                let n = dna.len();
                dna[n - 6..].copy_from_slice(b"GGTCTC");
            }
            // Correct recognition geometry cannot excuse the wrong emitted label.
            _ => dna[34..38].copy_from_slice(b"TCCG"),
        }
        source.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
        assert_eq!(
            p.assess(&source, &Limits::default()).unwrap().outcome,
            Outcome::Violations
        );
    }
}

#[test]
fn only_actual_consumer_slots_request_native_priors() {
    let report = profile(EMMA_2017_FIRST_CASSETTE_ID)
        .assess(&hierarchy(true), &Limits::default())
        .unwrap();
    let mut required = report
        .findings
        .iter()
        .filter_map(|finding| match &finding.kind {
            FindingKind::Rule {
                issue: RuleIssue::PriorUnassessed { requirement_id },
                ..
            } => Some(requirement_id.as_str()),
            _ => None,
        })
        .collect::<Vec<_>>();
    required.sort();
    // This independent full-module fixture uses the unsplit numbered path2–24.
    // The alternative8a/8b classes are absent and must not request native proof.
    let mut expected = (2..=24)
        .map(|position| format!("source-{position}"))
        .collect::<Vec<_>>();
    expected.extend([
        "receiver-backbone".into(),
        "source-hierarchy-one-right".into(),
        "source-hierarchy-x".into(),
    ]);
    expected.sort();
    assert_eq!(required, expected);
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(report.complete);
}

//! Independently authored synthetic DNA and primary forward-cut boundary oracles.
use collagene_assembly_standards::{
    assessment::{FindingKind, Limits, Outcome},
    input::{Axis, Context, Input, Item, Span},
    profile::Profile,
    rules::RuleIssue,
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::{Sequence, Topology};

fn profile(id: &str) -> Profile {
    Profile::builtin(id, &Catalog::builtin().unwrap()).unwrap()
}
fn source_profile(key: &str) -> Profile {
    let owner = if key.starts_with("left-") {
        "left-connectors"
    } else if key.starts_with("right-") {
        "right-connectors"
    } else if matches!(key, "6" | "7" | "8" | "8a" | "8b" | "678") {
        "maintenance"
    } else {
        "tu-modules"
    };
    profile(&format!("ytk-2015-sources-{owner}"))
}
fn vector(phase: &str, parts: &[(&str, String)]) -> Input {
    let mut dna = String::new();
    let mut items = Vec::new();
    for (slot, sequence) in parts {
        items.push(Item {
            id: slot.to_string(),
            slot: slot.to_string(),
            axis_id: "circle".into(),
            interval: Span {
                start: dna.len(),
                length: sequence.len(),
            },
            reverse: false,
            body_start: 0,
            body_end: sequence.len(),
        });
        dna.push_str(sequence);
    }
    let length = dna.len();
    Input {
        phase_id: phase.into(),
        axes: vec![Axis {
            id: "circle".into(),
            sequence: Sequence::dna(&dna).unwrap(),
            topology: Topology::Circular,
        }],
        contexts: vec![Context {
            class_id: "vector".into(),
            axis_id: "circle".into(),
            interval: Span { start: 0, length },
            reverse: false,
            members: items.iter().map(|item| item.id.clone()).collect(),
        }],
        items,
    }
}
fn selected(input: &mut Input, id: &str, start: usize, length: usize) {
    input.contexts.push(Context {
        class_id: id.into(),
        axis_id: "circle".into(),
        interval: Span { start, length },
        reverse: false,
        members: vec![],
    });
}
fn literal_at(bytes: &mut [u8], at: usize, dna: &str) {
    bytes[at..at + dna.len()].copy_from_slice(dna.as_bytes());
}
fn donor(left: &str, right: &str, bacterial: bool) -> String {
    // C filler is arbitrary independent fixture DNA, not a toolkit module.
    let mut bytes = format!("GGTCTCA{left}{}{right}AGAGACC", "C".repeat(40)).into_bytes();
    if bacterial {
        let end = bytes.len();
        literal_at(&mut bytes, 11, "GCGGCCGC");
        literal_at(&mut bytes, end - 19, "GCGGCCGC");
    }
    String::from_utf8(bytes).unwrap()
}
fn connector(left: bool, label: &str, prime: bool) -> String {
    // Primary record cut locations are transcribed independently: ordinary L
    // BsmBI n-43+, ordinary R16-, prime L31-, prime R154+ within donor module.
    let n = if left == prime { 191 } else { 212 };
    let mut bytes = vec![b'C'; n];
    literal_at(&mut bytes, 0, "GGTCTC");
    literal_at(&mut bytes, 7, if left { "CCCT" } else { "GCTG" });
    literal_at(&mut bytes, n - 11, if left { "AACG" } else { "TACA" });
    literal_at(&mut bytes, n - 6, "GAGACC");
    if left {
        literal_at(&mut bytes, 11, "GAATTCGCATCTAGA");
    } else {
        literal_at(&mut bytes, n - 26, "ACTAGTGCACTGCAG");
    }
    let (at, reverse) = match (left, prime) {
        (true, false) => (n - 43, false),
        (true, true) => (31, true),
        (false, false) => (16, true),
        (false, true) => (154, false),
    };
    literal_at(&mut bytes, at, if reverse { "GAGACG" } else { "CGTCTC" });
    literal_at(&mut bytes, if reverse { at - 5 } else { at + 7 }, label);
    String::from_utf8(bytes).unwrap()
}
fn source(key: &str, module: String, dropout: bool) -> Input {
    let n = module.len();
    let mut input = vector(
        &format!("part-{key}-source"),
        &[("module", module), ("backbone", "C".repeat(32))],
    );
    selected(
        &mut input,
        "part-output",
        if dropout { 0 } else { 7 },
        n - if dropout { 4 } else { 18 },
    );
    input
}
fn no_local_violations(p: &Profile, input: &Input) {
    let report = p.assess(input, &Limits::default()).unwrap();
    assert_eq!(report.violations_observed, 0, "{:?}", report.findings);
}

#[test]
fn all_ordinary_source_classes_and_intended_bacterial_noti_sites_use_full_context() {
    let cases = [
        ("2", "AACG", "TATG", 1),
        ("3", "TATG", "ATCC", 1),
        ("3a", "TATG", "TTCT", 1),
        ("3b", "TTCT", "ATCC", 1),
        ("4", "ATCC", "GCTG", 1),
        ("4a", "ATCC", "TGGC", 1),
        ("4b", "TGGC", "GCTG", 2),
        ("6", "TACA", "GAGT", 2),
        ("7", "GAGT", "CCGA", 2),
        ("8", "CCGA", "CCCT", 2),
        ("8a", "CCGA", "CAAT", 2),
        ("8b", "CAAT", "CCCT", 2),
        ("234", "AACG", "GCTG", 3),
        ("678", "TACA", "CCCT", 3),
    ];
    for (key, left, right, _cohort) in cases {
        let p = source_profile(key);
        let input = source(
            key,
            donor(left, right, matches!(key, "8" | "8a" | "678")),
            false,
        );
        let report = p.assess(&input, &Limits::default()).unwrap();
        assert_eq!(
            report.outcome,
            Outcome::Conforms,
            "{key}: {:?}",
            report.findings
        );
    }
}

#[test]
fn every_supplied_numbered_and_prime_connector_has_literal_forward_labels() {
    let left = [
        ("S", "CTGA", 3),
        ("1", "CCAA", 3),
        ("2", "GATG", 3),
        ("3", "GTTC", 3),
        ("4", "GGTA", 4),
        ("5", "AAGT", 4),
    ];
    let right = [
        ("1", "CCAA", 4),
        ("2", "GATG", 4),
        ("3", "GTTC", 4),
        ("4", "GGTA", 4),
        ("5", "AAGT", 5),
        ("E", "AGCA", 5),
    ];
    for (side, cases) in [(true, left.as_slice()), (false, right.as_slice())] {
        for &(name, label, _cohort) in cases {
            let key = format!("{}-{name}", if side { "left" } else { "right" });
            let p = source_profile(&key);
            let input = source(&key, connector(side, label, false), false);
            assert_eq!(
                p.assess(&input, &Limits::default()).unwrap().outcome,
                Outcome::Conforms,
                "{key}"
            );
        }
    }
    for (key, side, label) in [
        ("left-S-prime", true, "CTGA"),
        ("right-E-prime", false, "AGCA"),
    ] {
        let p = source_profile(key);
        let input = source(key, connector(side, label, true), false);
        assert_eq!(
            p.assess(&input, &Limits::default()).unwrap().outcome,
            Outcome::Conforms
        );
    }
}

#[test]
fn wrong_connector_label_extra_site_and_shortened_output_are_real_violations() {
    let p = source_profile("left-1");
    let good = source("left-2", connector(true, "GATG", false), false);
    no_local_violations(&p, &good);
    let wrong = source("left-2", connector(true, "CCAA", false), false);
    assert!(
        p.assess(&wrong, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
    let mut missing_flank = good.clone();
    let mut dna = missing_flank.axes[0].sequence.as_str().as_bytes().to_vec();
    dna[11] = b'C';
    missing_flank.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    assert!(
        p.assess(&missing_flank, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
    let mut shorter = good.clone();
    shorter.contexts[1].interval.length -= 1;
    assert!(
        p.assess(&shorter, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
    let mut extra = good;
    let mut dna = extra.axes[0].sequence.as_str().as_bytes().to_vec();
    let start = extra.items[1].interval.start + 4;
    literal_at(&mut dna, start, "CGTCTC");
    extra.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    assert!(
        p.assess(&extra, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
}

#[test]
fn reversed_dropout_bsai_is_intentional_and_cannot_be_replaced_by_normal_donor_geometry() {
    let p = source_profile("234r");
    let mut module = vec![b'C'; 64];
    literal_at(&mut module, 0, "AACG");
    literal_at(&mut module, 5, "GAGACC");
    literal_at(&mut module, 53, "GGTCTC");
    literal_at(&mut module, 60, "GCTG");
    let input = source("234r", String::from_utf8(module.clone()).unwrap(), true);
    assert_eq!(
        p.assess(&input, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    literal_at(&mut module, 5, "GGTCTC");
    let wrong = source("234r", String::from_utf8(module).unwrap(), true);
    assert!(
        p.assess(&wrong, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
}

#[test]
fn rotated_source_and_ambiguous_cut_labels_preserve_actual_scope() {
    let p = source_profile("left-1");
    let mut rotated = source("left-1", connector(true, "CCAA", false), false);
    let n = rotated.axes[0].sequence.len();
    let mut dna = rotated.axes[0].sequence.as_str().as_bytes().to_vec();
    dna.rotate_left(170);
    rotated.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    for item in &mut rotated.items {
        item.interval.start = (item.interval.start + n - 170) % n;
    }
    for context in &mut rotated.contexts {
        context.interval.start = (context.interval.start + n - 170) % n;
    }
    assert_eq!(
        p.assess(&rotated, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let mut ambiguous = source("left-1", connector(true, "CCAA", false), false);
    let mut dna = ambiguous.axes[0].sequence.as_str().as_bytes().to_vec();
    dna[176] = b'N';
    ambiguous.axes[0].sequence = Sequence::dna(&String::from_utf8(dna).unwrap()).unwrap();
    assert_eq!(
        p.assess(&ambiguous, &Limits::default()).unwrap().outcome,
        Outcome::Indeterminate
    );
    let mut limits = Limits::default();
    limits.max_comparisons = 1;
    assert_eq!(
        p.assess(&rotated, &limits).unwrap().outcome,
        Outcome::Indeterminate
    );
}

#[test]
fn all_supplied_connector_orders_allow_nonincreasing_internal_numbers_without_fake_priors() {
    let p = profile("ytk-2015-multigene-product");
    let grammar = &p.definition().phases[0].grammar;
    assert!(
        grammar
            .violations(&[
                "cassette-S-3".into(),
                "cassette-3-1".into(),
                "cassette-1-E".into(),
                "backbone".into()
            ])
            .unwrap()
            .is_empty()
    );
    assert!(
        !grammar
            .violations(&[
                "cassette-S-3".into(),
                "cassette-2-1".into(),
                "cassette-1-E".into(),
                "backbone".into()
            ])
            .unwrap()
            .is_empty()
    );
    let mut backbone = vec![b'C'; 40];
    literal_at(&mut backbone, 0, "AGCA");
    literal_at(&mut backbone, 8, "GCGGCCGC");
    literal_at(&mut backbone, 24, "GCGGCCGC");
    let input = vector(
        "multigene-product",
        &[
            ("cassette-S-3", "CTGACCCCCCCC".into()),
            ("cassette-3-1", "GTTCCCCCCCCC".into()),
            ("cassette-1-E", "CCAACCCCCCCC".into()),
            ("backbone", String::from_utf8(backbone).unwrap()),
        ],
    );
    let report = p.assess(&input, &Limits::default()).unwrap();
    assert_eq!(report.violations_observed, 0, "{:?}", report.findings);
    assert_eq!(report.outcome, Outcome::Indeterminate);
    assert!(report.findings.iter().any(|f| matches!(
        f.kind,
        FindingKind::Rule {
            issue: RuleIssue::PriorUnassessed { .. },
            ..
        }
    )));
}

fn released(module: String) -> String {
    // Explicit BsaI Top-cut oracle on this independent synthetic source module:
    // forward +7; reverse recognition at n-6 gives Top cut n-11.
    module[7..module.len() - 11].to_string()
}
fn dropout() -> String {
    let mut dna = vec![b'C'; 64];
    literal_at(&mut dna, 0, "AACG");
    literal_at(&mut dna, 5, "GAGACC");
    literal_at(&mut dna, 53, "GGTCTC");
    literal_at(&mut dna, 60, "GCTG");
    String::from_utf8(dna[..60].to_vec()).unwrap()
}
fn cassette(receiver: bool, prime: bool) -> Input {
    let left = released(connector(true, "CTGA", prime));
    let middle = if receiver {
        dropout()
    } else {
        released(donor("AACG", "GCTG", false))
    };
    let right = released(connector(false, if prime { "AGCA" } else { "CCAA" }, prime));
    let middle_len = middle.len();
    let right_start = left.len() + middle_len;
    let n = right_start + right.len() + 44;
    let phase = if prime {
        "prime-receiver"
    } else if receiver {
        "cassette-receiver-S-1"
    } else {
        "cassette-S-1"
    };
    let mut input = vector(
        phase,
        &[
            (if prime { "left-S-prime" } else { "left-S" }, left.clone()),
            (if receiver { "type-234r" } else { "type-234" }, middle),
            (
                if prime { "right-E-prime" } else { "right-1" },
                right.clone(),
            ),
            ("type-678", released(donor("TACA", "CCCT", true))),
        ],
    );
    if prime {
        let start = right_start + right.len() - 40;
        selected(
            &mut input,
            "hierarchy-backbone-output",
            start,
            n - start + 19,
        );
    } else if receiver {
        selected(&mut input, "replacement-output", left.len(), middle_len);
        selected(&mut input, "backbone-output", right_start, n - middle_len);
    } else {
        selected(
            &mut input,
            "cassette-output",
            left.len() - 25,
            25 + middle_len + 4,
        );
    }
    input
}

#[test]
fn cassette_receiver_retains_bsai_while_finished_cassette_releases_exact_bsm_bi_extent() {
    let p = profile("ytk-2015-cassette-s-1");
    let receiver = cassette(true, false);
    no_local_violations(&p, &receiver);
    let finished = cassette(false, false);
    no_local_violations(&p, &finished);
    let output = finished
        .contexts
        .iter()
        .find(|c| c.class_id == "cassette-output")
        .unwrap();
    let dna = finished.axes[0].sequence.as_str();
    assert_eq!(
        &dna[output.interval.start..output.interval.start + output.interval.length],
        format!("CTGA{}AACG{}GCTG", "C".repeat(21), "C".repeat(40))
    );
    let mut substring = finished;
    substring.contexts[1].interval.start += 1;
    substring.contexts[1].interval.length -= 1;
    assert!(
        p.assess(&substring, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
    let mut wrong_phase = receiver;
    wrong_phase.phase_id = "cassette-S-1".into();
    wrong_phase.contexts.retain(|c| c.class_id == "vector");
    selected(&mut wrong_phase, "cassette-output", 169, 89);
    assert!(
        p.assess(&wrong_phase, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
}

#[test]
fn prime_receiver_uses_bsm_bi_complementary_arc_not_arbitrary_equal_length_body() {
    let p = profile("ytk-2015-prime-multigene-receiver");
    let input = cassette(true, true);
    no_local_violations(&p, &input);
    let output = input
        .contexts
        .iter()
        .find(|c| c.class_id == "hierarchy-backbone-output")
        .unwrap();
    assert_eq!(output.interval.start, 387);
    assert_eq!(output.interval.length, 103);
    let mut wrong = input.clone();
    wrong.contexts[1].interval.start -= 1;
    assert!(
        p.assess(&wrong, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
    let mut foreign_axis = input;
    let mut alias = foreign_axis.axes[0].clone();
    alias.id = "equal-dna-other-axis".into();
    foreign_axis.axes.push(alias);
    foreign_axis.contexts[1].axis_id = "equal-dna-other-axis".into();
    assert!(
        p.assess(&foreign_axis, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
}

#[test]
fn part_entry_receiver_reserves_actual_tcg_gacc_cuts_without_claiming_stock_function() {
    let p = profile("ytk-2015-part-entry-receiver");
    let mut stuffer = vec![b'C'; 60];
    literal_at(&mut stuffer, 0, "TCGG");
    literal_at(&mut stuffer, 5, "GAGACG");
    literal_at(&mut stuffer, 53, "CGTCTC");
    let mut input = vector(
        "part-entry-receiver",
        &[
            ("dropout", String::from_utf8(stuffer).unwrap()),
            ("backbone", format!("GACC{}", "C".repeat(40))),
        ],
    );
    selected(&mut input, "backbone-output", 60, 44);
    assert_eq!(
        p.assess(&input, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
    let mut reversed = input;
    reversed.contexts[1].reverse = true;
    assert!(
        p.assess(&reversed, &Limits::default())
            .unwrap()
            .violations_observed
            > 0
    );
}

#[test]
fn contextual_definitions_close_current_pins_with_explicit_aggregate_byte_admission() {
    use collagene_assembly_standards::profile::{
        BUILTIN_IDS, MAX_DEPENDENCY_BYTES, MAX_DEPENDENCY_PROFILES, YTK_2015_ID,
    };
    let catalog = Catalog::builtin().unwrap();
    let mut count = 0;
    let mut bytes = 0;
    for id in BUILTIN_IDS
        .iter()
        .copied()
        .filter(|id| id.starts_with("ytk-2015-") && *id != YTK_2015_ID)
    {
        let p = Profile::builtin(id, &catalog).unwrap();
        p.validate(&catalog).unwrap();
        bytes += serde_json::to_vec(p.definition()).unwrap().len();
        count += 1;
    }
    assert_eq!(count, 43);
    assert!(count <= MAX_DEPENDENCY_PROFILES);
    assert!(bytes <= MAX_DEPENDENCY_BYTES);
    let final_profile = profile("ytk-2015-multigene-product");
    assert_eq!(
        final_profile.definition().phases[0]
            .prior_requirements
            .len(),
        37
    );
    assert!(
        serde_json::to_vec(final_profile.definition())
            .unwrap()
            .len()
            <= 128 * 1024
    );
}

#[test]
fn current_prior_inventory_accepts_sixty_four_and_rejects_the_next_before_decode_growth() {
    let catalog = Catalog::builtin().unwrap();
    let mut definition = profile("ytk-2015-multigene-product").definition().clone();
    let template = definition.phases[0].prior_requirements[0].clone();
    while definition.phases[0].prior_requirements.len() < 64 {
        let mut next = template.clone();
        next.id = format!(
            "explicit-prior-{}",
            definition.phases[0].prior_requirements.len()
        );
        definition.phases[0].prior_requirements.push(next);
    }
    definition.validate(&catalog).unwrap();
    let bytes = serde_json::to_vec(&definition).unwrap();
    serde_json::from_slice::<collagene_assembly_standards::profile::Definition>(&bytes).unwrap();
    let mut next = template;
    next.id = "explicit-prior-64".into();
    definition.phases[0].prior_requirements.push(next);
    assert!(definition.validate(&catalog).is_err());
    assert!(
        serde_json::from_slice::<collagene_assembly_standards::profile::Definition>(
            &serde_json::to_vec(&definition).unwrap()
        )
        .is_err()
    );
}

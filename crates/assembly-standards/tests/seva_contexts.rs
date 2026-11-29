//! Literal current-deposit oracles, independent of the profile data generator.
use collagene_assembly_standards::{
    assessment::{FindingKind, Limits, Outcome},
    input::{Axis, Context, Input, Item, Span},
    profile::{Profile, SEVA_DEFAULT_CONTEXTS_ID},
    rules::{Predicate, RuleIssue},
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::{Sequence, Topology};

const P111: &str = include_str!("fixtures/seva-default-contexts/JX560321.2.dna");
const P121: &str = include_str!("fixtures/seva-default-contexts/JX560322.1.dna");
fn profile() -> Profile {
    Profile::builtin(SEVA_DEFAULT_CONTEXTS_ID, &Catalog::builtin().unwrap()).unwrap()
}
fn reference(second: bool) -> Input {
    let (dna, phase, rows): (&str, &str, [(&str, usize, usize, usize); 6]) = if second {
        (
            P121,
            "jx560322-1-default-context",
            [
                ("cargo", 0, 144, 8),
                ("t0", 144, 127, 6),
                ("marker", 271, 1047, 8),
                ("orit", 1318, 256, 10),
                ("replication", 1574, 2230, 8),
                ("t1", 3804, 120, 8),
            ],
        )
    } else {
        (
            P111,
            "jx560321-2-default-context",
            [
                ("cargo", 0, 144, 8),
                ("t0", 144, 127, 6),
                ("marker", 271, 1047, 8),
                ("orit", 1318, 256, 10),
                ("replication", 1574, 400, 8),
                ("t1", 1974, 120, 8),
            ],
        )
    };
    let items = rows
        .iter()
        .map(|&(role, start, length, leading)| Item {
            id: role.into(),
            slot: role.into(),
            axis_id: "actual-vector".into(),
            interval: Span { start, length },
            reverse: false,
            body_start: leading,
            body_end: length,
        })
        .collect();
    Input {
        phase_id: phase.into(),
        axes: vec![Axis {
            id: "actual-vector".into(),
            sequence: Sequence::dna(dna).unwrap(),
            topology: Topology::Circular,
        }],
        items,
        contexts: vec![Context {
            class_id: "vector".into(),
            axis_id: "actual-vector".into(),
            interval: Span {
                start: 0,
                length: dna.len(),
            },
            reverse: false,
            members: rows.iter().map(|row| row.0.into()).collect(),
        }],
    }
}

#[test]
fn both_exact_default_contexts_have_full_partition_and_no_invented_fusion_or_activity() {
    let profile = profile();
    assert!(profile.definition().enzymes.is_empty());
    assert_eq!(profile.definition().phases.len(), 4);
    assert_eq!((P111.len(), P121.len()), (2094, 3924));
    for second in [false, true] {
        let input = reference(second);
        let phase = profile.phase(&input.phase_id).unwrap();
        assert!(
            phase
                .grammar
                .slots
                .iter()
                .all(|slot| slot.interface.is_none())
        );
        let result = profile.assess(&input, &Limits::default()).unwrap();
        assert_eq!(result.outcome, Outcome::Conforms);
        assert!(result.complete);
        assert!(result.findings.is_empty());
        result
            .validate_for(&profile, &input, &Limits::default())
            .unwrap();
        let noti = phase
            .rules
            .iter()
            .find(|rule| rule.id == "reserved-noti")
            .unwrap();
        let Predicate::Sites {
            occurrences: collagene_assembly_standards::rules::Occurrences::ExactlyAt { reserved },
            ..
        } = &noti.predicate
        else {
            panic!("default cargo requires its actual reserved NotI occurrences");
        };
        assert_eq!(
            reserved
                .iter()
                .map(|site| site.position.offset)
                .collect::<Vec<_>>(),
            vec![45, 112]
        );
        assert_eq!(input.items[1].body_end - input.items[1].body_start, 121);
        assert_eq!(input.items[3].body_end - input.items[3].body_start, 246);
        assert_eq!(input.items[5].body_end - input.items[5].body_start, 112);
    }
}

#[test]
fn changed_fixed_connector_and_observed_extra_asci_do_not_gain_reference_identity() {
    let profile = profile();
    let mut changed = reference(false);
    let mut bytes = P111.as_bytes().to_vec();
    bytes[160] = if bytes[160] == b'A' { b'C' } else { b'A' };
    changed.axes[0].sequence = Sequence::dna(std::str::from_utf8(&bytes).unwrap()).unwrap();
    let result = profile.assess(&changed, &Limits::default()).unwrap();
    assert_eq!(result.outcome, Outcome::Violations);
    assert!(result.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule { rule_id, issue: RuleIssue::SequenceDigest { ambiguous: false, .. } }
            if rule_id == "identity-t0"
    )));
    // The documented old extra AscI is real additional DNA, not a decoder alias
    // or evidence of one uniquely observable edit placement/history.
    let mut extra = reference(false);
    let old_calls = format!("{}GGCGCGCC{}", &P111[..1582], &P111[1582..]);
    extra.axes[0].sequence = Sequence::dna(&old_calls).unwrap();
    extra.items[4].interval.length += 8;
    extra.items[4].body_end += 8;
    extra.items[5].interval.start += 8;
    extra.contexts[0].interval.length += 8;
    let result = profile.assess(&extra, &Limits::default()).unwrap();
    assert_eq!(result.outcome, Outcome::Violations);
    assert!(result.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule { rule_id, issue: RuleIssue::Site { start: 1582, unexpected: true, .. } }
            if rule_id == "reserved-asci"
    )));
}

#[test]
fn explicitly_selected_rotation_and_reverse_map_the_actual_reference_context() {
    let profile = profile();
    let mut rotated = reference(false);
    let shift = 37;
    let length = P111.len();
    rotated.axes[0].sequence =
        Sequence::dna(&format!("{}{}", &P111[shift..], &P111[..shift])).unwrap();
    rotated.contexts[0].interval.start = length - shift;
    for item in &mut rotated.items {
        item.interval.start = (item.interval.start + length - shift) % length;
    }
    assert_eq!(
        profile
            .assess(&rotated, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let mut reversed = reference(false);
    reversed.axes[0].sequence = Sequence::dna(P111).unwrap().reverse_complement().unwrap();
    reversed.contexts[0].reverse = true;
    for item in &mut reversed.items {
        item.interval.start = length - item.interval.start - item.interval.length;
        item.reverse = true;
    }
    assert_eq!(
        profile
            .assess(&reversed, &Limits::default())
            .unwrap()
            .outcome,
        Outcome::Conforms
    );
    let mut linear = reference(false);
    linear.axes[0].topology = Topology::Linear;
    assert_ne!(
        profile.assess(&linear, &Limits::default()).unwrap().outcome,
        Outcome::Conforms
    );
}

fn engineered(second: bool, cargo: &str) -> Input {
    let mut input = reference(second);
    let original = if second { P121 } else { P111 };
    // Replace only the known site-excluded default cargo8..144. Independent
    // literal boundary coordinates above still own all five unchanged modules.
    let calls = format!("{}{}{}", &original[..8], cargo, &original[144..]);
    input.axes[0].sequence = Sequence::dna(&calls).unwrap();
    input.items[0].interval.length = 8 + cargo.len();
    input.items[0].body_end = 8 + cargo.len();
    for item in &mut input.items[1..] {
        item.interval.start = item.interval.start - 136 + cargo.len();
    }
    input.contexts[0].interval.length = calls.len();
    input.phase_id = if second {
        "jx560322-1-fixed-backbone-variable-cargo"
    } else {
        "jx560321-2-fixed-backbone-variable-cargo"
    }
    .into();
    input
}

#[test]
fn novel_cargo_and_explicit_rotation_preserve_pinned_backbones_without_default_cargo_identity() {
    let profile = profile();
    // These deliberately retain intended EcoRI and NotI cloning motifs. They
    // are not a submission-domestication or transcription/function oracle.
    for second in [false, true] {
        for cargo in ["AGTGAATTCACGCGGCCGCTCA", "ACGTTACGATCGAATTCGCGGCCGCTAGCA"] {
            let input = engineered(second, cargo);
            let result = profile.assess(&input, &Limits::default()).unwrap();
            assert_eq!(result.outcome, Outcome::Conforms);
            assert!(result.complete && result.findings.is_empty());
            assert!(
                profile
                    .phase(&input.phase_id)
                    .unwrap()
                    .prior_requirements
                    .is_empty()
            );
            let mut receiver = input.clone();
            receiver.phase_id = if second {
                "jx560322-1-default-context"
            } else {
                "jx560321-2-default-context"
            }
            .into();
            assert_eq!(
                profile
                    .assess(&receiver, &Limits::default())
                    .unwrap()
                    .outcome,
                Outcome::Violations
            );
            let n = input.axes[0].sequence.len();
            let calls = input.axes[0].sequence.as_str();
            let shift = 13;
            let mut rotated = input.clone();
            rotated.axes[0].sequence =
                Sequence::dna(&format!("{}{}", &calls[shift..], &calls[..shift])).unwrap();
            rotated.contexts[0].interval.start = n - shift;
            for item in &mut rotated.items {
                item.interval.start = (item.interval.start + n - shift) % n;
            }
            assert_eq!(
                profile
                    .assess(&rotated, &Limits::default())
                    .unwrap()
                    .outcome,
                Outcome::Conforms
            );
        }
    }
}

#[test]
fn whole_item_backbone_pins_reject_hidden_extra_dna_and_principal_boundary_duplication() {
    let profile = profile();
    let source = engineered(false, "AGTGAATTCACGCGGCCGCTCA");
    let mut hidden = source.clone();
    let at = hidden.items[1].interval.start + 12;
    let calls = hidden.axes[0].sequence.as_str();
    hidden.axes[0].sequence = Sequence::dna(&format!("{}A{}", &calls[..at], &calls[at..])).unwrap();
    hidden.items[1].interval.length += 1;
    // Keep the declared body window unchanged; whole-item identity must still
    // see the added call even if a caller tries to exclude it from that window.
    for item in &mut hidden.items[2..] {
        item.interval.start += 1;
    }
    hidden.contexts[0].interval.length += 1;
    let result = profile.assess(&hidden, &Limits::default()).unwrap();
    assert_eq!(result.outcome, Outcome::Violations);
    assert!(result.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule { rule_id, issue: RuleIssue::SequenceLength { actual: 128, expected: 127 } }
            if rule_id == "fixed-backbone-t0"
    )));
    let duplicated = engineered(false, "AGTGAATTCACGCGGCCGCTCATTAATTAA");
    let result = profile.assess(&duplicated, &Limits::default()).unwrap();
    assert_eq!(result.outcome, Outcome::Violations);
    assert!(result.findings.iter().any(|finding| matches!(
        &finding.kind,
        FindingKind::Rule { rule_id, issue: RuleIssue::Site { unexpected: true, .. } }
            if rule_id == "principal-paci"
    )));
    assert!(
        !result.findings.iter().any(|finding| matches!(
            &finding.kind,
            FindingKind::Rule { rule_id, .. } if rule_id.starts_with("fixed-backbone-")
        )),
        "the principal-site duplicate did not mutate a noncargo module"
    );
}

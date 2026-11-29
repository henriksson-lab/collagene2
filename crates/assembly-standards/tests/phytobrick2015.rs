//! Independently authored literal figure facts and finite-graph invariants.
//! Literal endpoint and body witnesses are independent of the profile data generator.
use collagene_assembly_standards::{
    Error,
    assessment::{Certainty, FindingKind, Limits, Outcome, Severity},
    grammar::{Grammar, GrammarIssue, MAX_SLOTS, Successors, Transition},
    profile::{BUILTIN_IDS, CatalogPin, PHYTOBRICK_2015_ID, Profile, ProfileKind},
};
use collagene_assembly_standards::{
    input::{Axis, Item},
    rules::RuleIssue,
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::Sequence;
mod support;
use std::collections::BTreeSet;
use support::declared;

fn installed() -> (Catalog, Profile) {
    let catalog = Catalog::builtin().unwrap();
    let profile = Profile::builtin(PHYTOBRICK_2015_ID, &catalog).unwrap();
    (catalog, profile)
}
fn part(slot: &str, body: &str) -> (Axis, Item) {
    support::item(slot, slot, Sequence::dna(body).unwrap(), 0, body.len())
}

#[test]
fn literal_primitive_sites_keep_one_utr_class_and_two_alternative_junction_labels() {
    let (catalog, profile) = installed();
    assert_eq!(profile.kind(), ProfileKind::Builtin);
    assert!(BUILTIN_IDS.contains(&PHYTOBRICK_2015_ID));
    assert_eq!(profile.catalog_pin(), &CatalogPin::current(&catalog));
    let grammar = &profile.definition().phases[0].grammar;
    assert_eq!(grammar.slots.len(), 65);
    assert_eq!(grammar.transitions.len(), 210);
    assert!(
        matches!(&grammar.order, collagene_assembly_standards::grammar::Order::Linear { starts, ends } if starts.len() == 11 && ends.len() == 11)
    );
    for (id, left, right) in [
        ("span-ggag-tgac", "GGAG", "TGAC"),
        ("span-tgac-tccc", "TGAC", "TCCC"),
        ("span-tccc-tact", "TCCC", "TACT"),
        ("span-tact-ccat", "TACT", "CCAT"),
        ("span-ccat-aatg", "CCAT", "AATG"),
        ("span-aatg-agcc", "AATG", "AGCC"),
        ("span-aatg-aggt", "AATG", "AGGT"),
        ("span-agcc-ttcg", "AGCC", "TTCG"),
        ("span-aggt-ttcg", "AGGT", "TTCG"),
        ("span-ttcg-gctt", "TTCG", "GCTT"),
        ("span-gctt-ggta", "GCTT", "GGTA"),
        ("span-ggta-cgct", "GGTA", "CGCT"),
    ] {
        let slot = grammar.slot(id).unwrap();
        assert_eq!(
            (
                slot.interface.as_ref().unwrap().left_overhang.as_str(),
                slot.interface.as_ref().unwrap().right_overhang.as_str()
            ),
            (left, right)
        );
    }
    let utr = grammar.slot("span-tact-ccat").unwrap();
    assert!(utr.name.contains("B1") && utr.name.contains("A4"));
    assert!(
        !grammar
            .slots
            .iter()
            .any(|s| s.interface.as_ref().unwrap().left_overhang == "AGCC"
                && s.interface.as_ref().unwrap().right_overhang == "AGGT")
    );
    for slot in &grammar.slots {
        assert_eq!((slot.minimum, slot.maximum), (0, Some(1)));
        assert!(slot.left_addition.is_empty() && slot.right_addition.is_empty());
        assert!(
            slot.body_rules.is_empty(),
            "role labels do not certify coding/function"
        );
    }
}

#[test]
fn every_forward_partition_and_real_branch_has_a_complete_path_without_spurious_edges() {
    let (_, profile) = installed();
    let grammar = &profile.definition().phases[0].grammar;
    let ordinary = [
        "GGAG", "TGAC", "TCCC", "TACT", "CCAT", "AATG", "AGCC", "TTCG", "GCTT", "GGTA", "CGCT",
    ];
    let mut paths = BTreeSet::new();
    for mask in 0usize..(1 << 9) {
        let mut positions = vec![0];
        positions.extend((1..10).filter(|position| mask & (1 << (position - 1)) != 0));
        positions.push(10);
        let branches: &[&str] = if positions.contains(&6) {
            &["AGCC", "AGGT"]
        } else {
            &["AGCC"]
        };
        for branch in branches {
            let calls: Vec<&str> = positions
                .iter()
                .map(|&position| {
                    if position == 6 {
                        *branch
                    } else {
                        ordinary[position]
                    }
                })
                .collect();
            let slots: Vec<String> = calls
                .windows(2)
                .map(|pair| {
                    format!(
                        "span-{}-{}",
                        pair[0].to_ascii_lowercase(),
                        pair[1].to_ascii_lowercase()
                    )
                })
                .collect();
            assert!(grammar.violations(&slots).unwrap().is_empty(), "{slots:?}");
            assert!(
                profile
                    .legal_successors("declared-parts", &slots)
                    .unwrap()
                    .may_finish
            );
            assert!(
                paths.insert(slots),
                "distinct declared partitions retain distinct paths"
            );
        }
    }
    assert_eq!(paths.len(), 768);
    for edge in &grammar.transitions {
        let left = grammar.slot(&edge.from).unwrap();
        let right = grammar.slot(&edge.to).unwrap();
        assert_eq!(
            left.interface.as_ref().unwrap().right_overhang,
            right.interface.as_ref().unwrap().left_overhang
        );
    }
}

#[test]
fn pictured_composites_and_whole_span_never_insert_or_require_unpublished_coding_bases() {
    let (_, profile) = installed();
    let parts = vec![
        part("span-ggag-aatg", "AACCTT"),
        part("span-aatg-gctt", "CCGGAA"),
        part("span-gctt-cgct", "TTCCAA"),
    ];
    let report = profile
        .assess(&declared(&parts), &Limits::default())
        .unwrap();
    assert_eq!(report.outcome, Outcome::Conforms);
    report
        .validate_for(&profile, &declared(&parts), &Limits::default())
        .unwrap();
    assert_eq!(parts[1].0.sequence.as_str(), "CCGGAA");
    let whole = profile
        .assess(
            &declared(&[part("span-ggag-cgct", "AACCTT")]),
            &Limits::default(),
        )
        .unwrap();
    assert_eq!(whole.outcome, Outcome::Conforms);
    let partial = profile
        .legal_successors("declared-parts", &["span-ggag-aatg".into()])
        .unwrap();
    assert!(!partial.may_finish);
    assert!(partial.allowed_slots.contains(&"span-aatg-gctt".into()));
    assert!(partial.allowed_slots.contains(&"span-aatg-cgct".into()));
}

#[test]
fn mixed_alternative_labels_reverse_order_and_overlapping_spans_are_rejected() {
    let (_, profile) = installed();
    for slots in [
        vec!["span-ggag-agcc", "span-aggt-cgct"],
        vec!["span-ggag-aatg", "span-ccat-cgct"],
        vec!["span-aatg-cgct", "span-ggag-aatg"],
        vec!["span-ggag-cgct", "span-ggag-cgct"],
    ] {
        let slots = slots.into_iter().map(String::from).collect::<Vec<_>>();
        assert!(
            !profile.definition().phases[0]
                .grammar
                .violations(&slots)
                .unwrap()
                .is_empty()
        );
    }
    let issues = profile.definition().phases[0]
        .grammar
        .violations(&["span-ggag-agcc".into(), "span-aggt-cgct".into()])
        .unwrap();
    assert!(
        issues
            .iter()
            .any(|issue| matches!(issue, GrammarIssue::OverhangMismatch { .. }))
    );
    assert!(
        issues
            .iter()
            .any(|issue| matches!(issue, GrammarIssue::InvalidTransition { .. }))
    );
}

#[test]
fn baseline_domestication_and_extra_system_readiness_have_distinct_severity() {
    let (_, profile) = installed();
    for (id, motif, severity) in [
        ("bsai", "GGTCTC", Severity::Violation),
        ("bsai", "GAGACC", Severity::Violation),
        ("bpii", "GAAGAC", Severity::Advisory),
        ("bpii", "GTCTTC", Severity::Advisory),
        ("bsmbi", "CGTCTC", Severity::Advisory),
        ("bsmbi", "GAGACG", Severity::Advisory),
    ] {
        let report = profile
            .assess(
                &declared(&[part("span-ggag-cgct", &format!("AA{motif}TT"))]),
                &Limits::default(),
            )
            .unwrap();
        assert!(report.findings.iter().any(|f| f.severity == severity && matches!(&f.kind, FindingKind::Rule { rule_id, issue: RuleIssue::Site { certainty: Certainty::Certain, ..} } if support::rule_uses_motif(&profile, rule_id, id))));
    }
    let uncertain = profile
        .assess(
            &declared(&[part("span-ggag-cgct", "AAGGTCTNTT")]),
            &Limits::default(),
        )
        .unwrap();
    assert_eq!(uncertain.outcome, Outcome::Indeterminate);
    let mut limits = Limits::default();
    limits.max_comparisons = 1;
    let capped = profile
        .assess(
            &declared(&[part("span-ggag-cgct", "AACCGGTTAACCGGTT")]),
            &limits,
        )
        .unwrap();
    assert!(!capped.complete);
    assert!(!capped.budgets_hit.is_empty());
}

#[test]
fn builtin_membership_and_catalog_pins_cannot_be_replaced_with_claimed_identifiers() {
    let (catalog, profile) = installed();
    let mut changed = profile.definition().clone();
    changed.phases[0].grammar.slots[0]
        .interface
        .as_mut()
        .unwrap()
        .left_overhang = "AAAA".into();
    assert!(Profile::new(changed, CatalogPin::current(&catalog), &catalog).is_err());
    let mut pin = CatalogPin::current(&catalog);
    pin.content_hash = "0".repeat(64);
    assert!(matches!(
        Profile::new(profile.definition().clone(), pin, &catalog),
        Err(Error::CatalogMismatch)
    ));
    let encoded = serde_json::to_vec(profile.definition()).unwrap();
    assert!(encoded.len() <= collagene_assembly_standards::MAX_PROFILE_BYTES);
    let decoded = Profile::from_json(&encoded, CatalogPin::current(&catalog), &catalog).unwrap();
    assert_eq!(decoded.identity(), profile.identity());
}

#[test]
fn expanded_slot_and_successor_inventory_keeps_a_single_bounded_current_decoder() {
    let (_, profile) = installed();
    let mut grammar = profile.definition().phases[0].grammar.clone();
    let template = grammar.slots[0].clone();
    grammar.slots = (0..MAX_SLOTS)
        .map(|index| {
            let mut slot = template.clone();
            slot.id = format!("role-{index}");
            slot.interface.as_mut().unwrap().left_overhang = "GGAG".into();
            slot.interface.as_mut().unwrap().right_overhang = "GGAG".into();
            slot
        })
        .collect();
    grammar.minimum_parts = 1;
    grammar.maximum_parts = Some(2);
    grammar.order = collagene_assembly_standards::grammar::Order::Linear {
        starts: vec!["role-0".into()],
        ends: vec!["role-1".into()],
    };
    grammar.transitions = (1..MAX_SLOTS)
        .map(|index| Transition {
            from: "role-0".into(),
            to: format!("role-{index}"),
        })
        .collect();
    grammar.validate().unwrap();
    let successors = grammar.legal_successors(&["role-0".into()]).unwrap();
    assert_eq!(successors.allowed_slots.len(), 127);
    let bytes = postcard::to_allocvec(&successors).unwrap();
    assert_eq!(
        postcard::from_bytes::<Successors>(&bytes)
            .unwrap()
            .allowed_slots,
        successors.allowed_slots
    );
    let mut extra = template;
    extra.id = "over-limit".into();
    grammar.slots.push(extra);
    assert!(grammar.validate().is_err());
    assert!(serde_json::from_value::<Grammar>(serde_json::to_value(&grammar).unwrap()).is_err());
}

//! Literal named-class oracles from Lee2015 SI S7-S18, not a second grammar generator.
use collagene_assembly_standards::{
    assessment::{FindingKind, Limits, Outcome},
    profile::{BUILTIN_IDS, CatalogPin, Profile, ProfileKind, YTK_2015_ID},
};
use collagene_assembly_standards::{
    input::{Axis, Item},
    rules::RuleIssue,
};
use collagene_enzyme_catalog::Catalog;
use collagene_model::Sequence;
mod support;
use support::declared;

fn installed() -> Profile {
    let catalog = Catalog::builtin().unwrap();
    let profile = Profile::builtin(YTK_2015_ID, &catalog).unwrap();
    assert_eq!(profile.catalog_pin(), &CatalogPin::current(&catalog));
    profile
}
fn parts(types: &[&str]) -> Vec<(Axis, Item)> {
    types
        .iter()
        .enumerate()
        .map(|(index, t)| {
            support::item(
                &format!("row-{index}"),
                &format!("type-{t}"),
                Sequence::dna("ACACAC").unwrap(),
                0,
                6,
            )
        })
        .collect()
}

#[test]
fn literal_forward_interfaces_distinguish_paired_strand_labels_and_named_composites() {
    let profile = installed();
    assert_eq!(profile.kind(), ProfileKind::Builtin);
    assert!(BUILTIN_IDS.contains(&YTK_2015_ID));
    let literal = [
        ("1", "CCCT", "AACG"),
        ("2", "AACG", "TATG"),
        ("3", "TATG", "ATCC"),
        ("3a", "TATG", "TTCT"),
        ("3b", "TTCT", "ATCC"),
        ("4", "ATCC", "GCTG"),
        ("4a", "ATCC", "TGGC"),
        ("4b", "TGGC", "GCTG"),
        ("5", "GCTG", "TACA"),
        ("6", "TACA", "GAGT"),
        ("7", "GAGT", "CCGA"),
        ("8", "CCGA", "CCCT"),
        ("8a", "CCGA", "CAAT"),
        ("8b", "CAAT", "CCCT"),
        ("234", "AACG", "GCTG"),
        ("678", "TACA", "CCCT"),
    ];
    assert_eq!(
        profile.definition().phases[0].grammar.slots.len(),
        literal.len()
    );
    assert_eq!(profile.definition().phases[0].grammar.transitions.len(), 19);
    for (t, left, right) in literal {
        let slot = profile.definition().phases[0]
            .grammar
            .slot(&format!("type-{t}"))
            .unwrap();
        assert_eq!(
            (
                slot.interface.as_ref().unwrap().left_overhang.as_str(),
                slot.interface.as_ref().unwrap().right_overhang.as_str()
            ),
            (left, right)
        );
        assert_eq!(
            (
                slot.interface.as_ref().unwrap().left_enzyme.as_str(),
                slot.interface.as_ref().unwrap().right_enzyme.as_str()
            ),
            ("bsai", "bsai")
        );
        assert!(slot.left_addition.is_empty() && slot.right_addition.is_empty());
        assert!(slot.body_rules.is_empty());
    }
    assert!(
        !profile.definition().phases[0]
            .grammar
            .slots
            .iter()
            .any(|s| s.interface.as_ref().unwrap().left_overhang == "CGAC"
                || s.interface.as_ref().unwrap().right_overhang == "CGAC")
    );
}

#[test]
fn all_fifteen_named_paths_cover_every_split_and_composite_without_closing_the_circle() {
    let profile = installed();
    // Independent path oracle: four coding/terminator choices plus the named234
    // composite, crossed with two maintenance paths plus the named678 composite.
    let middle: [&[&str]; 5] = [
        &["2", "3", "4"],
        &["2", "3a", "3b", "4"],
        &["2", "3", "4a", "4b"],
        &["2", "3a", "3b", "4a", "4b"],
        &["234"],
    ];
    let maintenance: [&[&str]; 3] = [&["6", "7", "8"], &["6", "7", "8a", "8b"], &["678"]];
    let mut observed = std::collections::BTreeSet::new();
    let mut count = 0;
    for coding in middle {
        for ending in maintenance {
            let mut path = vec!["1"];
            path.extend_from_slice(coding);
            path.push("5");
            path.extend_from_slice(ending);
            observed.extend(path.iter().copied());
            let input = parts(&path);
            let before = input.clone();
            let report = profile
                .assess(&declared(&input), &Limits::default())
                .unwrap();
            assert_eq!(report.outcome, Outcome::Conforms, "{path:?}");
            assert!(report.complete);
            report
                .validate_for(&profile, &declared(&input), &Limits::default())
                .unwrap();
            assert_eq!(input, before);
            let ids = input.iter().map(|p| p.1.slot.clone()).collect::<Vec<_>>();
            let next = profile.legal_successors("declared-parts", &ids).unwrap();
            assert!(next.may_finish);
            assert!(
                next.allowed_slots.is_empty(),
                "CCCT is not a closure operation"
            );
            count += 1;
        }
    }
    assert_eq!(count, 15);
    assert_eq!(observed.len(), 16);
}

#[test]
fn invalid_split_omission_duplication_and_unadmitted_composites_are_refused() {
    let profile = installed();
    for path in [
        vec!["1", "2", "3a", "4", "5", "678"],
        vec!["1", "2", "3", "4a", "5", "678"],
        vec!["1", "234", "5", "6", "7", "8a"],
        vec!["1", "234", "5", "6", "678"],
        vec!["1", "234", "5", "678", "1"],
        vec!["1", "23", "4", "5", "678"],
    ] {
        let report = profile
            .assess(&declared(&parts(&path)), &Limits::default())
            .unwrap();
        assert_eq!(report.outcome, Outcome::Violations, "{path:?}");
        assert!(
            report
                .findings
                .iter()
                .any(|f| matches!(f.kind, FindingKind::Grammar(_)))
        );
    }
}

#[test]
fn intentional_scaffold_sites_are_not_blanket_domestication_violations() {
    let profile = installed();
    let mut input = parts(&["1", "234", "5", "678"]);
    // Deliberately retain actual recognition strings. This is interface advice,
    // not authentication of connector placement or propagation scaffolds.
    for (index, dna) in [(0, "ACGTCTCA"), (2, "ATGAGACG"), (3, "AGCGGCCGCA")] {
        input[index].0.sequence = Sequence::dna(dna).unwrap();
        input[index].1.body_end = dna.len();
        input[index].1.interval.length = dna.len();
    }
    let report = profile
        .assess(&declared(&input), &Limits::default())
        .unwrap();
    assert_eq!(report.outcome, Outcome::Conforms);
    assert!(report.complete);
    input[1].0.sequence = Sequence::dna("AGGTCTCA").unwrap();
    input[1].1.body_end = 8;
    input[1].1.interval.length = 8;
    let report = profile
        .assess(&declared(&input), &Limits::default())
        .unwrap();
    assert_eq!(report.outcome, Outcome::Violations);
    assert!(
        report.findings.iter().any(
            |f| matches!(&f.kind, FindingKind::Rule { rule_id, issue: RuleIssue::Site {  .. } } if support::rule_uses_motif(&profile, rule_id, "bsai"))
        )
    );
    input[1].0.sequence = Sequence::dna("AGGTCTNA").unwrap();
    let uncertain = profile
        .assess(&declared(&input), &Limits::default())
        .unwrap();
    assert_eq!(uncertain.outcome, Outcome::Indeterminate);
}

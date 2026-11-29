use super::*;
use crate::chemistry::{
    self, Strand,
    methylation::{MethylationState, Outcome},
    tracked_duplex::{CallState, Chemical, GenerationAssumptions},
};
use collagene_model::{Molecule, Sequence, Topology};

fn parent(dna: &str, topology: Topology) -> TrackedDuplex {
    TrackedDuplex::from_input(
        &Molecule::dna("Actual original parent", dna, topology).unwrap(),
        &GenerationAssumptions {
            host: None,
            dam: MethylationState::FullyModified,
            dcm: MethylationState::Unmodified,
            cpg: MethylationState::Unmodified,
        },
    )
    .unwrap()
}
fn options() -> CheckedDigestOptions {
    CheckedDigestOptions {
        selection: ProfileRef::dpni_current().unwrap().selection,
        max_comparisons: 1_000_000,
        max_sites: 128,
    }
}
fn evidence(source: &TrackedDuplex) -> CheckedCleavageEvidence {
    tracked::checked_cleavage_with_budget(
        source,
        &options(),
        &mut CleavageBudget::new(1_000_000).unwrap(),
    )
    .unwrap()
}
fn binding() -> Binding {
    Binding {
        plan_revision: "a".repeat(64),
        pcr_step: 1,
        parent: Source::Step(0),
    }
}
fn treatment() -> Treatment {
    Treatment {
        profile: ProfileRef::dpni_current().unwrap(),
        conditions: None,
    }
}

#[test]
fn positive_requirement_distinguishes_equal_dna_by_both_actual_adenines() {
    let full = parent("AAGATCTT", Topology::Linear);
    let unmodified = TrackedDuplex::exact_pcr(&full.duplex.top).unwrap();
    let mut hemi = full.clone();
    hemi.bottom_modifications.spans.clear();
    hemi.bottom_modifications.n6a_default = CallState::Unmodified;
    let mut unknown = full.clone();
    unknown.top_modifications.spans.clear();
    unknown.top_modifications.n6a_default = CallState::Unknown;
    for (source, outcome, determined) in [
        (&full, Outcome::PermittedUnderProfile, true),
        (&unmodified, Outcome::Blocked, true),
        (&hemi, Outcome::Impaired, false),
        (&unknown, Outcome::Unknown, false),
    ] {
        let report = evidence(source);
        assert!(report.complete);
        assert_eq!(report.products_determined, determined);
        assert_eq!(report.sites.len(), 1);
        let site = &report.sites[0];
        assert_eq!(site.recognition_start, 2);
        assert_eq!(
            (
                site.cuts[0]
                    .bounded
                    .map(|cut| cut.require_pair().unwrap().top as usize),
                site.cuts[0]
                    .bounded
                    .map(|cut| cut.require_pair().unwrap().bottom as usize)
            ),
            (Some(4), Some(4))
        );
        assert_eq!(site.outcome, outcome);
        let adenines: Vec<_> = site
            .evidence
            .iter()
            .filter(|e| e.chemical == Chemical::N6A)
            .map(|e| (e.strand, e.index))
            .collect();
        assert_eq!(adenines, vec![(Strand::Top, 3), (Strand::Bottom, 3)]);
    }
    // The actual full checked-digest kernel must also respect positive dependence;
    // the ordinary all-unmodified shortcut must not cleave newly synthesized DNA.
    let cut = tracked::checked_digest(&full, &options()).unwrap();
    assert_eq!(cut.fragments.len(), 2);
    assert_eq!(cut.fragments[0].duplex.top.as_str(), "AAGA");
    assert_eq!(cut.fragments[1].duplex.top.as_str(), "TCTT");
    let blocked = tracked::checked_digest(&unmodified, &options()).unwrap();
    assert_eq!(blocked.fragments.len(), 1);
    assert_eq!(blocked.fragments[0].duplex.top.as_str(), "AAGATCTT");
}

#[test]
fn reverse_and_origin_crossing_sites_use_actual_stored_strand_coordinates() {
    let circular = parent("ATCAAAAG", Topology::Circular);
    let site = &evidence(&circular).sites[0];
    assert_eq!(site.recognition_start, 7);
    assert_eq!(
        (
            site.cuts[0]
                .bounded
                .map(|cut| cut.require_pair().unwrap().top as usize),
            site.cuts[0]
                .bounded
                .map(|cut| cut.require_pair().unwrap().bottom as usize)
        ),
        (Some(1), Some(1))
    );
    assert_eq!(site.outcome, Outcome::PermittedUnderProfile);
    let reversed = circular.reverse().unwrap();
    let report = evidence(&reversed);
    assert_eq!(report.sites.len(), 1);
    assert_eq!(report.sites[0].outcome, Outcome::PermittedUnderProfile);
    for e in report.sites[0]
        .evidence
        .iter()
        .filter(|e| e.chemical == Chemical::N6A)
    {
        assert_eq!(
            reversed.state_at(e.strand, e.chemical, e.index).unwrap(),
            Some(CallState::Modified)
        );
    }
}

#[test]
fn competing_c5c_nick_and_partial_pairing_never_acquire_positive_authority() {
    let mut competing = parent("CGATCG", Topology::Linear);
    competing.top_modifications.c5c_default = CallState::Unknown;
    assert_eq!(evidence(&competing).sites[0].outcome, Outcome::Unknown);
    // Only the outside CpG C is changed. Every C5C call inside GATC stays
    // explicitly unmodified, so recognition-only checks would falsely permit it.
    for (dna, topology, strand, outside_index) in [
        ("CGATC", Topology::Linear, Strand::Top, 0),
        ("GATCG", Topology::Linear, Strand::Bottom, 0),
        ("GATCC", Topology::Circular, Strand::Top, 4),
    ] {
        let control = parent(dna, topology);
        assert_eq!(
            evidence(&control).sites[0].outcome,
            Outcome::PermittedUnderProfile
        );
        for state in [CallState::Modified, CallState::Unknown] {
            let mut outside = control.clone();
            let mods = match strand {
                Strand::Top => &mut outside.top_modifications,
                Strand::Bottom => &mut outside.bottom_modifications,
            };
            mods.spans.push(tracked::ModificationSpan {
                chemical: Chemical::C5C,
                start: outside_index,
                end: outside_index + 1,
                state,
            });
            outside.validate().unwrap();
            let report = evidence(&outside);
            assert_eq!(report.sites[0].outcome, Outcome::Unknown);
            assert!(!report.products_determined);
            assert!(report.sites[0].evidence.iter().any(|e| e.strand == strand
                && e.index == outside_index
                && e.chemical == Chemical::C5C
                && e.state == state));
            let reversed = outside.reverse().unwrap();
            assert_eq!(evidence(&reversed).sites[0].outcome, Outcome::Unknown);
        }
    }
    let mut nicked = parent("AAGATCTT", Topology::Linear);
    nicked.duplex.nicks.push(chemistry::Nick {
        chemistry: crate::chemistry::Terminus::UNKNOWN,
        strand: Strand::Top,
        position: 4,
    });
    assert_eq!(evidence(&nicked).sites[0].outcome, Outcome::Unknown);
    let full = parent("AAGATCTT", Topology::Linear);
    // A real ragged duplex has top0..4 unpaired and bottom AAGA paired with
    // top4..8 TCTT. Recognition GATC2..6 is not a complete paired substrate.
    let mut ragged = full.duplex.clone();
    ragged.bottom = Sequence::dna("AAGA").unwrap();
    ragged.bottom_start = 4;
    ragged.validate().unwrap();
    let ragged = TrackedDuplex::from_unknown_duplex(&ragged).unwrap();
    let report = evidence(&ragged);
    assert_eq!(report.sites[0].outcome, Outcome::Unknown);
    assert!(!report.products_determined);
    // A complete paired but ambiguous recognition also cannot authorize a cut.
    assert!(
        TrackedDuplex::exact_pcr(&Sequence::dna("AAGNTCTT").unwrap()).is_err(),
        "Canonical physical duplex admission refuses ambiguous calls before positive-dependency inspection"
    );
    assert_eq!(full.duplex.top.as_str(), "AAGATCTT");
}

#[test]
fn no_site_and_limited_scan_remain_distinct_and_share_actual_work() {
    let no_site = parent("AACCTT", Topology::Linear);
    let complete = evidence(&no_site);
    assert!(complete.complete && complete.sites.is_empty());
    let mut budget = CleavageBudget::new(1).unwrap();
    let partial = tracked::checked_cleavage_with_budget(&no_site, &options(), &mut budget).unwrap();
    assert!(!partial.complete && !partial.products_determined);
    assert!(!partial.limits.is_empty());
    assert!(budget.used() <= 1);
    let exhausted =
        tracked::checked_cleavage_with_budget(&no_site, &options(), &mut budget).unwrap();
    assert!(!exhausted.complete);
    assert!(exhausted.sites.is_empty());
    let many = parent(&"GATC".repeat(129), Topology::Linear);
    let capped = evidence(&many);
    assert!(!capped.complete && !capped.products_determined);
    assert!(capped.sites.len() <= 128);
    assert!(!capped.limits.is_empty());
}

#[test]
fn same_execution_review_pins_both_states_and_never_claims_template_absence() {
    let parent = parent("AAGATCTT", Topology::Circular);
    let product = TrackedDuplex::exact_pcr(&parent.duplex.top).unwrap();
    let before = serde_json::to_vec(&(&parent, &product)).unwrap();
    let review = assess(
        &binding(),
        &parent,
        &product,
        &treatment(),
        &mut CleavageBudget::new(1_000_000).unwrap(),
    )
    .unwrap();
    review
        .validate_for_operation(&binding().plan_revision, 1, &Source::Step(0), &treatment())
        .unwrap();
    assert_eq!(review.template_absence, TemplateAbsence::NotEstablished);
    let ReviewState::Assessed {
        parent: parent_evidence,
        product: product_evidence,
        ..
    } = &review.state
    else {
        panic!("literal native eligibility unavailable")
    };
    assert_eq!(
        parent_evidence.sites[0].outcome,
        Outcome::PermittedUnderProfile
    );
    assert_eq!(product_evidence.sites[0].outcome, Outcome::Blocked);
    assert_eq!(serde_json::to_vec(&(&parent, &product)).unwrap(), before);
    assert!(
        review
            .protocol_lines()
            .unwrap()
            .iter()
            .any(|line| line.contains("Template absence: NotEstablished"))
    );
    assert!(
        review
            .validate_for_operation(
                &binding().plan_revision,
                1,
                &Source::Input("same-DNA-independent-parent".into()),
                &treatment()
            )
            .is_err()
    );
    let mut tampered = review.clone();
    tampered.parent_state_revision = Some("0".repeat(64));
    assert!(tampered.validate_binding(&review.context_revision).is_err());
    let mut stale = treatment();
    stale.profile.selection.catalog_content_hash = "0".repeat(64);
    assert!(
        assess(
            &binding(),
            &parent,
            &product,
            &stale,
            &mut CleavageBudget::new(1_000_000).unwrap()
        )
        .is_err()
    );
}

#[test]
fn bounded_unavailable_keeps_exact_operation_binding_without_positive_evidence() {
    let review = unavailable(
        &binding(),
        &treatment(),
        "The actual template strand state is unavailable.",
    )
    .unwrap();
    review.validate_binding(&review.context_revision).unwrap();
    assert!(matches!(review.state, ReviewState::Unavailable { .. }));
    assert_eq!(review.template_absence, TemplateAbsence::NotEstablished);
    assert!(unavailable(&binding(), &treatment(), &"x".repeat(513)).is_err());
    let mut changed = review;
    changed.binding.pcr_step = 2;
    assert!(changed.validate_binding(&changed.context_revision).is_err());
}

//! Literal source-coordinate constraints and an independent finite placement oracle.
use collagene_core::{
    chemistry::Strand,
    cloning::pcr::primers::{analyze_primer, design::*},
    sequence::analysis::{Primer, TemplateView, simulate_pcr},
};
use collagene_model::{Location, Molecule, Topology};

fn source() -> Molecule {
    Molecule::dna(
        "placement source",
        "ACGTAGTCCATGACCTGAGTCACTGACCTAGT",
        Topology::Linear,
    )
    .unwrap()
}
fn settings() -> PrimerSearchSettings {
    PrimerSearchSettings {
        min_length: 8,
        max_length: 8,
        criteria: Criteria {
            max_pairs: 100,
            min_gc_fraction: 0.,
            max_gc_fraction: 1.,
            max_homopolymer: 200,
            max_three_prime_complementarity: 200,
            max_tm_difference_c: 100.,
            ..Default::default()
        },
    }
}
fn searched(end: &mut EndDesign, min: usize, max: usize, length: usize) {
    end.choice = AnnealingChoice::Search {
        five_prime_boundaries: BoundaryRange { min, max },
        min_length: length,
        max_length: length,
        tail: String::new(),
    };
}
#[test]
fn variable_positions_match_full_finite_oracle_and_retention_keeps_global_best() {
    let source = source();
    let mut options = settings()
        .fixed_interval(0, 32, String::new(), String::new())
        .unwrap();
    searched(&mut options.forward, 0, 3, 8);
    searched(&mut options.reverse, 28, 32, 8);
    options.product_size = ProductSize {
        scope: LengthScope::TemplateSpan,
        min: 25,
        max: 30,
    };
    options.criteria.max_pairs = 1;
    let text = source.sequence.as_str();
    let mut oracle = vec![];
    for f in 0..=3 {
        for r in 28..=32 {
            if !(25..=30).contains(&(r - f)) {
                continue;
            }
            let forward = Primer::new("F", &text[f..f + 8], "").unwrap();
            let reverse_text = collagene_model::Sequence::dna(&text[r - 8..r])
                .unwrap()
                .reverse_complement()
                .unwrap();
            let reverse = Primer::new("R", reverse_text.as_str(), "").unwrap();
            let ft = analyze_primer(&forward, &options.criteria.conditions)
                .unwrap()
                .tm
                .unwrap()
                .tm_c;
            let rt = analyze_primer(&reverse, &options.criteria.conditions)
                .unwrap()
                .tm
                .unwrap()
                .tm_c;
            let score = (ft - 60.).abs() + (rt - 60.).abs() + (ft - rt).abs();
            oracle.push((score, f, r - 8));
        }
    }
    oracle.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    let report = design_primers(&source, &options).unwrap();
    assert!(report.search_complete);
    assert_eq!(report.evaluated_pairs, 20);
    assert_eq!(report.feasible_pairs, oracle.len());
    let best = &report.pairs[0];
    assert!((best.score - oracle[0].0).abs() < 1e-9);
    assert_eq!(
        (best.forward.site.start, best.reverse.site.start),
        (oracle[0].1, oracle[0].2)
    );
    report.validate_request(&source, &options).unwrap();
    let mut stale = options.clone();
    stale.product_size.max -= 1;
    assert!(report.validate_request(&source, &stale).is_err());
}
#[test]
fn required_excluded_union_and_literal_junctions_select_actual_binding_sites() {
    let source = source();
    let mut options = settings()
        .fixed_interval(0, 32, String::new(), String::new())
        .unwrap();
    searched(&mut options.forward, 0, 4, 8);
    options.forward.allowed = AllowedRegions::Union(vec![
        Span {
            start: 0,
            length: 6,
        },
        Span {
            start: 6,
            length: 6,
        },
    ]);
    options.forward.required_annealing_regions = vec![Span {
        start: 9,
        length: 1,
    }];
    options.forward.excluded_annealing_regions = vec![Span {
        start: 0,
        length: 2,
    }];
    options.forward.junctions = vec![Junction {
        boundary: 5,
        minimum_before: 3,
        minimum_after: 5,
    }];
    options.required_product_regions = vec![Span {
        start: 2,
        length: 30,
    }];
    options.product_size.min = 30;
    options.product_size.max = 30;
    let report = design_primers(&source, &options).unwrap();
    assert!(report.search_complete);
    assert_eq!(report.pairs.len(), 1);
    assert_eq!(
        report.pairs[0].forward.site,
        Span {
            start: 2,
            length: 8
        }
    );
    assert_eq!(
        report.pairs[0].forward.primer.annealing.as_str(),
        "GTAGTCCA"
    );
    assert!(
        report
            .rejection_counts
            .iter()
            .any(|row| row.reason == RejectionReason::RequiredAnnealing)
    );
    // Starts 0/1 fail the required [9,10) region before exclusions are checked.
    // Isolate the exclusion predicate without changing the literal junction,
    // allowed-region union or independently required final product interval.
    let mut exclusion_options = options.clone();
    exclusion_options.forward.required_annealing_regions.clear();
    let excluded = design_primers(&source, &exclusion_options).unwrap();
    assert!(excluded.search_complete);
    assert_eq!(excluded.pairs.len(), 1);
    assert_eq!(
        excluded.pairs[0].forward.site,
        Span {
            start: 2,
            length: 8
        }
    );
    assert_eq!(
        excluded.pairs[0].forward.primer.annealing.as_str(),
        "GTAGTCCA"
    );
    assert!(
        excluded
            .rejection_counts
            .iter()
            .any(|row| row.reason == RejectionReason::ExcludedAnnealing)
    );
    let mut impossible = options;
    impossible.forward.junctions[0].minimum_after = 6;
    assert!(
        design_primers(&source, &impossible)
            .unwrap()
            .pairs
            .is_empty()
    );
}
#[test]
fn forced_ordered_oligos_keep_tails_and_distinguish_template_from_ordered_size() {
    let source = source();
    let mut options = settings()
        .fixed_interval(0, 32, String::new(), String::new())
        .unwrap();
    options.forward.choice = AnnealingChoice::Forced {
        primer: Primer::new("manual F", "ACGTAGTC", "GG").unwrap(),
        site: Span {
            start: 0,
            length: 8,
        },
    };
    options.reverse.choice = AnnealingChoice::Forced {
        primer: Primer::new("manual R", "ACTAGGTC", "TT").unwrap(),
        site: Span {
            start: 24,
            length: 8,
        },
    };
    options.product_size = ProductSize {
        scope: LengthScope::OrderedProduct,
        min: 36,
        max: 36,
    };
    let report = design_primers(&source, &options).unwrap();
    let pair = &report.pairs[0];
    assert_eq!(
        (pair.template_span_length, pair.ordered_product_length),
        (32, 36)
    );
    let literal = "GGACGTAGTCCATGACCTGAGTCACTGACCTAGTAA";
    assert!(
        simulate_pcr(&source, &pair.forward.primer, &pair.reverse.primer)
            .unwrap()
            .iter()
            .any(|p| p.sequence.as_str() == literal)
    );
    let mut wrong = options.clone();
    if let AnnealingChoice::Forced { primer, .. } = &mut wrong.forward.choice {
        *primer = Primer::new("wrong", "ACGTAGTA", "GG").unwrap();
    }
    let refused = design_primers(&source, &wrong).unwrap();
    assert!(refused.pairs.is_empty());
    assert!(
        refused
            .rejection_counts
            .iter()
            .any(|r| r.reason == RejectionReason::ForcedMismatch)
    );
    options.product_size.scope = LengthScope::TemplateSpan;
    assert!(design_primers(&source, &options).unwrap().pairs.is_empty());
}
#[test]
fn actual_bottom_circular_axis_uses_one_unwrapped_turn_without_top_length_inference() {
    let stored = Molecule::dna(
        "actual stored Bottom",
        "ACGTCAGTGACCTAGCATGCTGAC",
        Topology::Circular,
    )
    .unwrap();
    let options = settings()
        .fixed_interval(20, 40, String::new(), String::new())
        .unwrap();
    let view = TemplateView {
        sequence: &stored.sequence,
        topology: Topology::Circular,
        template_strand: Strand::Bottom,
    };
    let report = design_primers_view(
        view,
        &options,
        &stored.revision(),
        &mut DesignBudget::default(),
    )
    .unwrap();
    assert_eq!(report.template_strand, Strand::Bottom);
    assert_eq!(
        report.pairs[0].forward.primer.annealing.as_str(),
        "TGACACGT"
    );
    assert_eq!(
        report.pairs[0].reverse.primer.annealing.as_str(),
        "GCTAGGTC"
    );
    assert!(matches!(
        report.pairs[0].forward.location,
        Location::Join(_)
    ));
    report
        .validate_view(view, &stored.revision(), &options)
        .unwrap();
    assert!(report.validate_request(&stored, &options).is_err());
    let mut excessive = options;
    excessive.window.length = 25;
    assert!(
        design_primers_view(
            view,
            &excessive,
            &stored.revision(),
            &mut DesignBudget::default()
        )
        .is_err()
    );
}
#[test]
fn nested_searches_share_spent_work_and_limited_results_never_claim_exhaustion() {
    let source = source();
    let options = settings()
        .fixed_interval(0, 32, String::new(), String::new())
        .unwrap();
    let mut budget = DesignBudget {
        max_work: 1500,
        ..Default::default()
    };
    let first = design_primers_view(
        TemplateView::reference(&source),
        &options,
        &source.revision(),
        &mut budget,
    )
    .unwrap();
    assert!(first.search_complete);
    let spent = budget.work;
    let second = design_primers_view(
        TemplateView::reference(&source),
        &options,
        &source.revision(),
        &mut budget,
    )
    .unwrap();
    assert!(!second.search_complete);
    assert_eq!(second.limit, Some(SearchLimit::Work));
    assert!(budget.work >= spent && budget.work <= 1500);
    second.validate_request(&source, &options).unwrap();
}
#[test]
fn strict_current_dtos_and_extreme_placement_bounds_refuse_before_search() {
    let source = source();
    let options = settings()
        .fixed_interval(0, 32, String::new(), String::new())
        .unwrap();
    let mut serialized = serde_json::to_value(&options).unwrap();
    serialized["target_start"] = 0.into();
    assert!(serde_json::from_value::<DesignOptions>(serialized).is_err());
    let mut settings_json = serde_json::to_value(settings()).unwrap();
    settings_json["forward"] = serde_json::to_value(&options.forward).unwrap();
    assert!(serde_json::from_value::<PrimerSearchSettings>(settings_json).is_err());
    let mut bad = options;
    searched(&mut bad.forward, 0, usize::MAX, 8);
    assert!(design_primers(&source, &bad).is_err());
}

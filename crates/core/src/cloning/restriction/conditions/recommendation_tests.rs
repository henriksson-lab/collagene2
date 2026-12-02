use super::*;
use recommendation::Action;
fn options(pairs: &[(&str, &str)]) -> ReactionConditions {
    ReactionConditions {
        schema_version: 2,
        formulations: pairs
            .iter()
            .map(|(enzyme, formulation)| ChosenFormulation {
                enzyme_id: (*enzyme).into(),
                formulation_id: Some((*formulation).into()),
            })
            .collect(),
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37000,
        incubation_minutes: 60,
        minimum_activity_percent: 75,
        activity_context: Some("NEB unit-assay relative activity".into()),
        temperature_context: Some("vendor recommended incubation".into()),
        setup: None,
    }
}
fn assess_options(catalog: &catalog::Catalog, options: &ReactionConditions) -> ConditionsReport {
    let selection = super::super::catalog::select(
        catalog,
        &options
            .formulations
            .iter()
            .map(|form| form.enzyme_id.clone())
            .collect::<Vec<_>>(),
    )
    .unwrap();
    assess(catalog, &selection, options).unwrap()
}
fn changed(update: impl FnOnce(&mut catalog::Edition)) -> catalog::Catalog {
    let mut edition = catalog::Catalog::builtin().unwrap().edition().clone();
    update(&mut edition);
    catalog::Catalog::from_edition(catalog::seal(edition).unwrap()).unwrap()
}
#[test]
fn real_three_product_stage_cover_retains_exact_formulations_and_required_cleanup() {
    let catalogue = catalog::Catalog::builtin().unwrap();
    let options = options(&[
        ("ecori", "neb-r0101"),
        ("smai", "neb-r0141"),
        ("bsmbi", "neb-r0739"),
    ]);
    let report = assess_options(&catalogue, &options);
    assert_eq!(report.recommendations.simultaneous_count(), 0);
    assert!(!report.recommendations.sequential.is_empty());
    assert!(!report.recommendations.sequential_search_exhaustive);
    for alternative in &report.recommendations.sequential {
        let mut indices = alternative
            .stages
            .iter()
            .flat_map(|stage| stage.enzyme_indices.iter().copied())
            .collect::<Vec<_>>();
        indices.sort_unstable();
        assert_eq!(indices, vec![0, 1, 2]);
        assert!(alternative.transitions.iter().any(|transition| transition.actions.iter().any(|action| matches!(action, Action::CleanupAndRebuffer { guidance_indices, .. } if !guidance_indices.is_empty()))));
        assert!(
            alternative
                .transitions
                .iter()
                .all(|transition| !transition.unresolved.is_empty())
        );
    }
    assert_eq!(
        report.formulations[0].formulation.as_ref().unwrap().id,
        "neb-r0101"
    );
    assert!(
        !report
            .sources
            .iter()
            .all(|source| source.id != "neb-double-digests")
    );
    report.validate().unwrap();
}
#[test]
fn independent_contexts_union_off_optimal_activity_and_explicit_untested_are_distinct() {
    let catalogue = changed(|edition| {
        let form = edition
            .formulations
            .iter_mut()
            .find(|form| form.id == "neb-r0141")
            .unwrap();
        let mut fact = form.evidence.iter().find(|fact| matches!(&fact.condition, catalog::Condition::BufferActivity { buffer, .. } if buffer == "rCutSmart")).unwrap().clone();
        fact.condition = catalog::Condition::BufferActivity {
            buffer: "independent test buffer".into(),
            temperature_milli_c: 25000,
        };
        fact.value = catalog::FactValue::Untested;
        form.evidence.push(fact);
    });
    let report = assess_options(
        &catalogue,
        &options(&[("ecori", "neb-r3101"), ("smai", "neb-r0141")]),
    );
    let stage = report
        .recommendations
        .options
        .iter()
        .find(|stage| stage.buffer == "independent test buffer")
        .unwrap();
    assert_eq!(stage.products[0].activity.status, EvidenceStatus::Unknown);
    assert_eq!(stage.products[1].activity.status, EvidenceStatus::Untested);
    assert_eq!(stage.activity_status, EvidenceStatus::Unknown);
    assert!(stage.choice.is_none());
}
#[test]
fn same_buffer_two_temperature_cover_uses_literal_heat_times_without_time_extrapolation() {
    let catalogue = changed(|edition| {
        let form = edition
            .formulations
            .iter_mut()
            .find(|form| form.id == "neb-r0141")
            .unwrap();
        for fact in &mut form.evidence {
            match &mut fact.condition {
                catalog::Condition::BufferActivity {
                    temperature_milli_c,
                    ..
                } => *temperature_milli_c = 25000,
                catalog::Condition::IncubationTemperature => {
                    fact.value = catalog::FactValue::TemperatureMilliC(25000)
                }
                _ => {}
            }
        }
    });
    let report = assess_options(
        &catalogue,
        &options(&[("ecori", "neb-r3101"), ("smai", "neb-r0141")]),
    );
    let alternative = report
        .recommendations
        .sequential
        .iter()
        .find(|alternative| {
            alternative.stages.iter().all(|stage| {
                report.recommendations.options[stage.option_index].buffer == "rCutSmart"
            })
        })
        .unwrap();
    assert!(
        alternative
            .transitions
            .iter()
            .flat_map(|transition| &transition.actions)
            .any(|action| matches!(
                action,
                Action::HeatInactivate {
                    temperature_milli_c: 65000,
                    minutes: 20,
                    ..
                }
            ))
    );
    assert!(
        alternative
            .transitions
            .iter()
            .flat_map(|transition| &transition.actions)
            .all(|action| !matches!(action, Action::CleanupAndRebuffer { .. }))
    );
    assert_eq!(report.options.incubation_minutes, 60);
    let mut forged = report.clone();
    if let Action::HeatInactivate { minutes, .. } = &mut forged
        .recommendations
        .sequential
        .iter_mut()
        .find(|sequence| sequence.stages == alternative.stages)
        .unwrap()
        .transitions[0]
        .actions[0]
    {
        *minutes = 1;
    }
    assert!(forged.validate().is_err());
}
#[test]
fn absent_transition_guidance_and_unselected_formulation_never_become_supported_removal() {
    let catalogue = changed(|edition| edition.sequential_guidance.clear());
    let mut options = options(&[("ecori", "neb-r0101"), ("smai", "neb-r0141")]);
    let report = assess_options(&catalogue, &options);
    assert!(
        report
            .recommendations
            .sequential
            .iter()
            .flat_map(|sequence| &sequence.transitions)
            .any(|transition| transition
                .unresolved
                .iter()
                .any(|message| message.contains("No admitted")))
    );
    options.formulations[1].formulation_id = None;
    let report = assess_options(&catalogue, &options);
    assert!(report.recommendations.sequential.is_empty());
    assert_eq!(report.recommendations.simultaneous_count(), 0);
}
#[test]
fn retained_candidate_limits_withhold_enumeration_claim_and_preserve_unknown_cells() {
    let catalogue = changed(|edition| {
        for (ordinal, id) in [
            "neb-r3101",
            "neb-r0141",
            "neb-r0739",
            "neb-r0195",
            "neb-r0145",
        ]
        .iter()
        .enumerate()
        {
            let form = edition
                .formulations
                .iter_mut()
                .find(|form| form.id == *id)
                .unwrap();
            let prototype = form
                .evidence
                .iter()
                .find(|fact| matches!(fact.condition, catalog::Condition::BufferActivity { .. }))
                .unwrap()
                .clone();
            form.evidence.clear();
            for index in 0..64 {
                let mut fact = prototype.clone();
                fact.condition = catalog::Condition::BufferActivity {
                    buffer: format!("independent-buffer-{ordinal}-{index}"),
                    temperature_milli_c: 37000,
                };
                fact.value = catalog::FactValue::Percent(100);
                form.evidence.push(fact);
            }
        }
    });
    let choices = options(&[
        ("ecori", "neb-r3101"),
        ("smai", "neb-r0141"),
        ("bsmbi", "neb-r0739"),
        ("ecorv", "neb-r0195"),
        ("xbai", "neb-r0145"),
    ]);
    let forms = choices
        .formulations
        .iter()
        .map(|choice| {
            catalogue
                .edition()
                .formulations
                .iter()
                .find(|form| Some(&form.id) == choice.formulation_id.as_ref())
        })
        .collect::<Vec<_>>();
    // Exercise the bounded recommendation owner directly. The enclosing assessor
    // independently admits its full retained provenance before cloning records.
    let result =
        recommendation::generate(&forms, &choices, &catalogue.edition().sequential_guidance);
    assert!(!result.candidate_enumeration_complete);
    assert!(result.options.len() <= recommendation::MAX_OPTIONS);
    assert!(result.options.iter().all(|stage| {
        stage
            .products
            .iter()
            .any(|product| product.activity.status == EvidenceStatus::Unknown)
    }));
    assert!(!result.sequential_search_exhaustive);
}
#[test]
fn different_product_assay_contexts_remain_separate_and_cannot_silently_fill_global_form() {
    let catalogue = changed(|edition| {
        for form in &mut edition.formulations {
            if ["neb-r3101", "neb-r0141"].contains(&form.id.as_str()) {
                for fact in &mut form.evidence {
                    if matches!(fact.condition, catalog::Condition::BufferActivity { .. }) {
                        fact.context = format!("independent assay for {}", form.id);
                    }
                }
            }
        }
    });
    let mut options = options(&[("ecori", "neb-r3101"), ("smai", "neb-r0141")]);
    options.activity_context = None;
    let report = assess_options(&catalogue, &options);
    let common = report
        .recommendations
        .options
        .iter()
        .find(|stage| stage.activity_status == EvidenceStatus::Known)
        .unwrap();
    assert!(common.choice.is_none());
    assert_ne!(
        common.products[0].activity.available_contexts,
        common.products[1].activity.available_contexts
    );
    assert_eq!(
        common.products[0].activity_values(),
        "100% relative activity"
    );
}
#[test]
fn selected_protocol_conditions_and_separate_recommendations_preserve_material() {
    let catalogue = catalog::Catalog::builtin().unwrap();
    let options = options(&[("ecori", "neb-r0101"), ("smai", "neb-r0141")]);
    let selection =
        super::super::catalog::select(&catalogue, &["ecori".into(), "smai".into()]).unwrap();
    let molecule = collagene_model::Molecule::dna(
        "explicit template",
        "AAGAATTCAACCCGGGTT",
        collagene_model::Topology::Circular,
    )
    .unwrap();
    let duplex = crate::chemistry::Duplex::from_molecule(&molecule).unwrap();
    let tracked =
        crate::chemistry::tracked_duplex::TrackedDuplex::from_unknown_duplex(&duplex).unwrap();
    let before = tracked.state_revision().unwrap();
    let report =
        source::SourceReport::assess(&catalogue, &molecule, &tracked, &selection, &options)
            .unwrap();
    let lines = report.protocol_lines().unwrap().join("\n");
    assert!(lines.contains(&options.buffer));
    assert!(!lines.contains("Sequential alternative"));
    assert!(!lines.contains(&report.context_revision));
    assert!(!lines.contains("\"formulations\":"));
    let names = report
        .report
        .formulations
        .iter()
        .map(|form| {
            form.formulation
                .as_ref()
                .map(|form| form.name.clone())
                .unwrap_or_else(|| "Unspecified enzyme".into())
        })
        .collect::<Vec<_>>();
    let alternatives = report
        .report
        .recommendations
        .protocol_lines(&names)
        .join("\n");
    assert!(alternatives.contains("Sequential alternative"));
    assert!(alternatives.contains("Required: isolate DNA"));
    assert!(alternatives.contains("not established"));
    assert_eq!(tracked.state_revision().unwrap(), before);
    report
        .validate_for(&catalogue, &molecule, &tracked, &selection, &options)
        .unwrap();
}

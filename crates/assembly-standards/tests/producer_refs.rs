//! Exact allowed manufacture paths remain metadata, never native authority.
use collagene_assembly_standards::{
    Error,
    profile::{CatalogPin, Definition, Profile},
    rules::{PriorRequirement, PriorUse, ProducerRef, ResolvedProducer},
};
use collagene_enzyme_catalog::Catalog;

fn definition() -> Definition {
    let catalog = Catalog::builtin().unwrap();
    let mut definition = Profile::builtin("ytk-2015-part-entry-receiver", &catalog)
        .unwrap()
        .definition()
        .clone();
    definition.id = "independent-manufacture-paths".into();
    let producer = definition.phases[0].clone();
    for id in ["path-a", "path-b", "path-c", "path-d"] {
        let mut phase = producer.clone();
        phase.id = id.into();
        definition.phases.push(phase);
    }
    definition.phases[0]
        .prior_requirements
        .push(PriorRequirement {
            id: "actual-backbone".into(),
            consumer_slot: "backbone".into(),
            producers: ["path-a", "path-b", "path-c", "path-d"]
                .into_iter()
                .map(|phase| ProducerRef::ThisDefinition {
                    phase_id: phase.into(),
                    output_context_id: "backbone-output".into(),
                })
                .collect(),
            use_policy: PriorUse::CompleteBodyProjection {
                allow_introduced_calls: false,
            },
            source_ids: vec![definition.sources[0].id.clone()],
        });
    definition
}

#[test]
fn four_exact_nonrecursive_manufacture_paths_are_admitted_without_relabeling() {
    let catalog = Catalog::builtin().unwrap();
    let profile = Profile::new(definition(), CatalogPin::current(&catalog), &catalog).unwrap();
    let requirement = &profile.definition().phases[0].prior_requirements[0];
    for (index, phase_id) in ["path-a", "path-b", "path-c", "path-d"].iter().enumerate() {
        let actual =
            requirement.producers[index].resolve(&profile.definition().id, profile.identity());
        assert_eq!(actual.phase_id, *phase_id);
        assert_eq!(actual.output_context_id, "backbone-output");
        assert!(requirement.allows(&profile.definition().id, profile.identity(), actual));
        let wrong = ResolvedProducer {
            profile_id: "equal-format-unrelated-profile",
            ..actual
        };
        assert!(!requirement.allows(&profile.definition().id, profile.identity(), wrong));
        let wrong = ResolvedProducer {
            output_context_id: "vector",
            ..actual
        };
        assert!(!requirement.allows(&profile.definition().id, profile.identity(), wrong));
    }
}

#[test]
fn empty_duplicate_or_fifth_allowed_reference_refuses_in_the_current_owner() {
    let catalog = Catalog::builtin().unwrap();
    let baseline = definition();
    let mut empty = baseline.clone();
    empty.phases[0].prior_requirements[0].producers.clear();
    assert!(empty.validate(&catalog).is_err());
    let mut duplicate = baseline.clone();
    duplicate.phases[0].prior_requirements[0].producers[1] =
        duplicate.phases[0].prior_requirements[0].producers[0].clone();
    assert!(duplicate.validate(&catalog).is_err());
    let mut fifth = baseline;
    fifth.phases[0].prior_requirements[0]
        .producers
        .push(ProducerRef::ThisDefinition {
            phase_id: "part-entry-receiver".into(),
            output_context_id: "backbone-output".into(),
        });
    assert!(fifth.validate(&catalog).is_err());
    assert!(serde_json::from_slice::<Definition>(&serde_json::to_vec(&fifth).unwrap()).is_err());
}

#[test]
fn every_allowed_installed_reference_must_have_current_pin_phase_and_context() {
    let catalog = Catalog::builtin().unwrap();
    let source = Profile::builtin("ytk-2015-sources-tu-modules", &catalog).unwrap();
    let mut baseline = definition();
    baseline.phases[0].prior_requirements[0].producers = ["part-2-source", "part-3-source"]
        .into_iter()
        .map(|phase| ProducerRef::Installed {
            profile_id: source.definition().id.clone(),
            profile_identity: source.identity().into(),
            phase_id: phase.into(),
            output_context_id: "part-output".into(),
        })
        .collect();
    Profile::new(baseline.clone(), CatalogPin::current(&catalog), &catalog).unwrap();
    for bad in ["pin", "phase", "context"] {
        let mut changed = baseline.clone();
        let ProducerRef::Installed {
            profile_identity,
            phase_id,
            output_context_id,
            ..
        } = &mut changed.phases[0].prior_requirements[0].producers[1]
        else {
            panic!("the declared second path must remain Installed")
        };
        match bad {
            "pin" => *profile_identity = "0".repeat(64),
            "phase" => *phase_id = "missing-phase".into(),
            "context" => *output_context_id = "missing-output".into(),
            _ => unreachable!(),
        }
        assert!(Profile::new(changed, CatalogPin::current(&catalog), &catalog).is_err());
    }
}

#[test]
fn installed_self_alias_and_old_singleton_fields_are_not_current_references() {
    let catalog = Catalog::builtin().unwrap();
    let mut alias = definition();
    alias.phases[0].prior_requirements[0].producers = vec![ProducerRef::Installed {
        profile_id: alias.id.clone(),
        profile_identity: "0".repeat(64),
        phase_id: "path-a".into(),
        output_context_id: "backbone-output".into(),
    }];
    assert!(alias.validate(&catalog).is_err());
    let current_version = definition().schema_version;
    for version in (0..=current_version + 1).filter(|version| *version != current_version) {
        let mut unsupported = definition();
        unsupported.schema_version = version;
        assert!(matches!(
            Profile::from_json(
                &serde_json::to_vec(&unsupported).unwrap(),
                CatalogPin::current(&catalog),
                &catalog
            ),
            Err(Error::UnsupportedVersion)
        ));
    }
    let mut old_fields = serde_json::to_value(definition()).unwrap();
    let prior = &mut old_fields["phases"][0]["prior_requirements"][0];
    prior.as_object_mut().unwrap().remove("producers");
    prior["producer"] = serde_json::json!({"ThisDefinition":{"phase_id":"path-a"}});
    prior["output_context_id"] = serde_json::json!("backbone-output");
    assert!(serde_json::from_value::<Definition>(old_fields).is_err());
}

use collagene_model::{Molecule, Sequence, Topology};
use collagene_recombination::{self as native, Family, Input, Reaction};
#[test]
fn fresh_capture_is_selected_source_bound_and_refusal_preserves_the_reference_report() {
    let profile = native::manufacturer_context_profile().unwrap();
    let site = |family, subtype| {
        profile
            .variants
            .iter()
            .find(|v| v.family == family && v.subtype == subtype)
            .unwrap()
            .sequence
            .clone()
    };
    let rc = |s: String| {
        Sequence::dna(&s)
            .unwrap()
            .reverse_complement()
            .unwrap()
            .as_str()
            .to_owned()
    };
    let inputs = vec![
        Input {
            role: "actual-PCR-occurrence".into(),
            molecule: Molecule::dna(
                "PCR",
                &format!("{}ATGCTAGCTT{}", site(Family::B, 1), rc(site(Family::B, 2))),
                Topology::Linear,
            )
            .unwrap(),
        },
        Input {
            role: "actual-donor-occurrence".into(),
            molecule: Molecule::dna(
                "donor",
                &format!(
                    "{}CCCGGATTA{}AACCTT",
                    site(Family::P, 1),
                    rc(site(Family::P, 2))
                ),
                Topology::Circular,
            )
            .unwrap(),
        },
    ];
    let limits = native::Limits::default();
    let ordinary = native::recombine(&inputs, &profile, Reaction::BP, &limits).unwrap();
    assert!(!ordinary.candidates.is_empty());
    let (with_maps, capture) = native::recombine_with_physical_maps(
        &inputs,
        &profile,
        Reaction::BP,
        &limits,
        0,
        native::physical::Limits::default(),
    )
    .unwrap();
    assert_eq!(
        ordinary, with_maps,
        "same scientific kernel/search counters and products"
    );
    let maps = capture.outcome().unwrap();
    assert_eq!(maps.batch_revision(), ordinary.batch_revision);
    assert_eq!(maps.candidate_id(), 0);
    assert_eq!(maps.products().len(), ordinary.candidates[0].products.len());
    assert_eq!(
        maps.input_roles(),
        ["actual-PCR-occurrence", "actual-donor-occurrence"]
    );
    for map in maps.products() {
        assert_eq!(
            map.product_revision(),
            ordinary.candidates[0].products[map.product_index()]
                .molecule
                .revision()
        );
    }
    let (limited, refusal) = native::recombine_with_physical_maps(
        &inputs,
        &profile,
        Reaction::BP,
        &limits,
        0,
        native::physical::Limits {
            max_segments: 0,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(limited, ordinary);
    assert_eq!(
        refusal.outcome().unwrap_err(),
        native::physical::Unavailable::CaptureLimit
    );
    let mut caller_profile = profile.clone();
    caller_profile.id.push_str("-unverified-declaration");
    let (_, unadmitted) = native::recombine_with_physical_maps(
        &inputs,
        &caller_profile,
        Reaction::BP,
        &limits,
        0,
        native::physical::Limits::default(),
    )
    .unwrap();
    assert_eq!(
        unadmitted.outcome().unwrap_err(),
        native::physical::Unavailable::UnadmittedProfile
    );
}

#[test]
fn multisite_capture_admits_exact_manufacturer_bp_and_lr_facts_without_custom_fallback() {
    let profile = native::multisite::manufacturer_context_profile().unwrap();
    let original = native::manufacturer_context_profile().unwrap();
    assert_eq!(
        serde_json::to_value(&profile).unwrap(),
        serde_json::to_value(&original).unwrap()
    );
    let site = |family, subtype| {
        profile
            .variants
            .iter()
            .find(|v| v.family == family && v.subtype == subtype)
            .unwrap()
            .sequence
            .clone()
    };
    let rc = |s: String| {
        Sequence::dna(&s)
            .unwrap()
            .reverse_complement()
            .unwrap()
            .as_str()
            .to_owned()
    };
    for reaction in [Reaction::BP, Reaction::LR] {
        let (a, b) = match reaction {
            Reaction::BP => (Family::B, Family::P),
            Reaction::LR => (Family::L, Family::R),
        };
        let inputs = vec![
            Input {
                role: "first-occurrence".into(),
                molecule: Molecule::dna(
                    "first",
                    &format!("{}ATGCTAGCTT{}", site(a, 1), rc(site(a, 2))),
                    Topology::Linear,
                )
                .unwrap(),
            },
            Input {
                role: "second-occurrence".into(),
                molecule: Molecule::dna(
                    "second",
                    &format!("{}CCCGGATTA{}AACCTT", site(b, 1), rc(site(b, 2))),
                    Topology::Circular,
                )
                .unwrap(),
            },
        ];
        let request = native::multisite::Request {
            profile: profile.clone(),
            reaction,
            specificities: vec![1, 2],
            limits: Default::default(),
        };
        let ordinary = native::multisite::recombine(&inputs, &request).unwrap();
        assert!(!ordinary.candidates.is_empty());
        let (captured, maps) = native::multisite::recombine_with_physical_maps(
            &inputs,
            &request,
            0,
            Default::default(),
        )
        .unwrap();
        assert_eq!(captured, ordinary);
        assert_eq!(
            maps.outcome().unwrap().products().len(),
            ordinary.candidates[0].products.len()
        );
        let mut edited = request.clone();
        edited.profile.edition.push_str("-caller-edited");
        let (_, unadmitted) = native::multisite::recombine_with_physical_maps(
            &inputs,
            &edited,
            0,
            Default::default(),
        )
        .unwrap();
        assert_eq!(
            unadmitted.outcome().unwrap_err(),
            native::physical::Unavailable::UnadmittedProfile
        );
    }
}

//! A real retained digest, independent target and exact quantity/setup comparison.
use collagene_core::{
    cloning::restriction::{
        catalog,
        conditions::{ChosenFormulation, ReactionConditions, setup},
    },
    documents::{transfer::Candidate, workspace::Workspace},
    material::lineage::{EventBinding, InputEventBinding},
    output::quantities::{self as q, restriction_setup::Status},
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    verification,
};
use collagene_model::{Molecule, Topology};
use q::units::{Mass, MassUnit, Rational, Volume, VolumeUnit};

fn volume(value: u64) -> Volume {
    Volume::from_unit(Rational::integer(value), VolumeUnit::Microliter).unwrap()
}
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn fixture() -> (Workspace, DesignPlan, Molecule, q::Request) {
    let source = Molecule::dna(
        "Exact original digest source",
        "AAGAATTCTT",
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna("Independent EcoRI fragment", "AATTCTT", Topology::Linear).unwrap();
    let mut workspace = Workspace::from_documents(
        "Digest setup and quantities",
        vec![source.clone(), target.clone()],
        1,
    )
    .unwrap();
    let catalogue = catalog::builtin_catalog().unwrap();
    let selected = catalog::select(&catalogue, &["ecori".into()]).unwrap();
    let component = |id: &str, amount, fraction, enzyme| setup::Component {
        id: id.into(),
        label: id.into(),
        volume: Some(volume(amount)),
        glycerol_fraction: Some(fraction),
        enzyme,
    };
    let options = ReactionConditions {
        schema_version: 2,
        formulations: vec![ChosenFormulation {
            enzyme_id: "ecori".into(),
            formulation_id: Some("neb-r0101".into()),
        }],
        buffer: "rCutSmart".into(),
        temperature_milli_c: 37000,
        incubation_minutes: 60,
        minimum_activity_percent: 1,
        activity_context: Some("NEB unit-assay relative activity".into()),
        temperature_context: Some("vendor recommended incubation".into()),
        setup: Some(setup::Context {
            final_volume: Some(volume(20)),
            components_complete: true,
            substrate: Some(setup::Substrate {
                description: "Explicit original plasmid DNA aliquot".into(),
                mass: Some(Mass::from_unit(Rational::ONE, MassUnit::Microgram).unwrap()),
            }),
            components: vec![
                component("dna", 2, Rational::ZERO, None),
                component(
                    "enzyme",
                    1,
                    Rational::new(1, 2).unwrap(),
                    Some(setup::EnzymeStock {
                        enzyme_id: "ecori".into(),
                        formulation_id: "neb-r0101".into(),
                        units_per_microliter: Some(Rational::integer(10)),
                    }),
                ),
                component("water", 17, Rational::ZERO, None),
            ],
        }),
    };
    let plan = DesignPlan {
        standard: None,
        name: "Exact original EcoRI digest".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "source".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![Operation::CatalogDigest {
            template: Source::Input("source".into()),
            selection: selected,
            conditions: Some(options),
            fragment_index: 1,
        }],
    };
    workspace.candidates.push(Candidate::new(plan.clone()));
    workspace.validate().unwrap();
    let request = q::Request {
        name: "Explicit digest quantities".into(),
        plan_source: q::PlanSource::Candidate,
        plan_revision: plan.revision(),
        target: event(&workspace, 1),
        inputs: vec![InputEventBinding {
            input_id: "source".into(),
            event: event(&workspace, 0),
        }],
        reactions: vec![q::Reaction {
            id: "digest".into(),
            step_index: 0,
            final_volume: Some(volume(20)),
            fill: q::FillPolicy::ToFinal {
                component_id: "water".into(),
                label: "Explicit water".into(),
            },
            components: vec![
                q::Component {
                    id: "dna".into(),
                    label: "DNA".into(),
                    source: Some(Source::Input("source".into())),
                    volume: q::VolumeSpec::Direct {
                        volume: Some(volume(2)),
                    },
                },
                q::Component {
                    id: "enzyme".into(),
                    label: "Enzyme".into(),
                    source: None,
                    volume: q::VolumeSpec::Direct {
                        volume: Some(volume(1)),
                    },
                },
            ],
        }],
    };
    (workspace, plan, target, request)
}

#[test]
fn actual_digest_setup_matches_exact_component_and_fill_volumes_and_survives_capture_exports() {
    let (workspace, plan, target, request) = fixture();
    let baseline = verification::engine::verify(&plan, &target);
    assert_eq!(baseline.product(0).unwrap().sequence, target.sequence);
    let captured = q::capture(&workspace, &request).unwrap();
    assert_eq!(captured.preview.restriction_setups.len(), 1);
    let review = &captured.preview.restriction_setups[0];
    assert_eq!(review.status, Status::ExactVolumeMatch);
    assert_eq!(review.components.len(), 3);
    assert!(
        review
            .components
            .iter()
            .all(|c| c.status == Status::ExactVolumeMatch)
    );
    review.conditions.validate().unwrap();
    let opened = q::open(&captured.workspace, &captured.attachment_hash).unwrap();
    assert_eq!(
        opened.preview.restriction_setups,
        captured.preview.restriction_setups
    );
    for format in [
        q::ExportFormat::Html,
        q::ExportFormat::Pdf,
        q::ExportFormat::ProtocolHtml,
        q::ExportFormat::ProtocolPdf,
    ] {
        let exported = q::export(&captured.workspace, &captured.attachment_hash, format).unwrap();
        assert!(!exported.bytes.is_empty());
        if matches!(
            format,
            q::ExportFormat::Html | q::ExportFormat::ProtocolHtml
        ) {
            let text = String::from_utf8(exported.bytes).unwrap();
            assert!(text.contains("ExactVolumeMatch"));
            assert!(text.contains("Setup component enzyme"));
        }
    }
    let after = verification::engine::verify(&plan, &target);
    assert_eq!(after.status, baseline.status);
    assert_eq!(
        after.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
}

#[test]
fn edited_quantity_volumes_cannot_silently_inherit_the_retained_setup_arithmetic() {
    let (workspace, plan, target, mut request) = fixture();
    request.reactions[0].components[1].volume = q::VolumeSpec::Direct {
        volume: Some(volume(2)),
    };
    let preview = q::preview(&workspace, &request).unwrap();
    assert!(
        preview.complete,
        "volume arithmetic remains independently complete"
    );
    let review = &preview.restriction_setups[0];
    assert_eq!(review.status, Status::VolumeMismatch);
    let mut forged = review.clone();
    forged.status = Status::ExactVolumeMatch;
    assert!(forged.protocol_lines().is_err());
    forged = review.clone();
    forged
        .components
        .iter_mut()
        .find(|c| c.component_id == "enzyme")
        .unwrap()
        .status = Status::ExactVolumeMatch;
    assert!(forged.protocol_lines().is_err());
    forged = review.clone();
    forged.step_index = usize::MAX;
    assert!(forged.protocol_lines().is_err());
    assert_eq!(
        review
            .components
            .iter()
            .find(|c| c.component_id == "enzyme")
            .unwrap()
            .status,
        Status::VolumeMismatch
    );
    assert_eq!(
        review
            .components
            .iter()
            .find(|c| c.component_id == "water")
            .unwrap()
            .quantity,
        Some(volume(16))
    );
    assert_eq!(
        verification::engine::verify(&plan, &target)
            .product(0)
            .unwrap()
            .sequence,
        target.sequence
    );
    request.reactions[0].components[1].volume = q::VolumeSpec::Direct { volume: None };
    let missing = q::preview(&workspace, &request).unwrap();
    assert!(!missing.complete);
    assert_eq!(
        missing.restriction_setups[0].status,
        Status::MissingDeclaration
    );
}

#[test]
fn setup_comparison_and_current_quantity_record_cannot_be_relabelled_or_mutated() {
    let (workspace, _, _, request) = fixture();
    let mut preview = q::preview(&workspace, &request).unwrap();
    let original = preview.context_revision.clone();
    let evidence = preview.report_revision.clone();
    preview.restriction_setups[0].components[0].quantity = Some(volume(9));
    assert_eq!(preview.request_revision().unwrap(), original);
    assert_ne!(preview.content_revision().unwrap(), evidence);
    assert!(preview.validate_binding(&original).is_err());
    let mut value = serde_json::to_value(q::preview(&workspace, &request).unwrap()).unwrap();
    value["schema_version"] = serde_json::json!(1);
    assert!(q::load_record(&serde_json::to_vec(&value).unwrap()).is_err());
    value["schema_version"] = serde_json::json!(3);
    value.as_object_mut().unwrap().remove("restriction_setups");
    assert!(q::load_record(&serde_json::to_vec(&value).unwrap()).is_err());
}

#[test]
fn current_format_retained_catalogue_evidence_reopens_without_becoming_a_fresh_assessment() {
    use collagene_core::documents::workspace::WorkspaceAttachment;
    use collagene_core::material::lineage::workspace_fingerprint;
    let (mut workspace, mut plan, target, mut request) = fixture();
    let mut retained = q::preview(&workspace, &request).unwrap();
    // Simulate a prior catalogue edition in the same current record/engine format.
    // Its factual data and source seals remain real; no old decoder is involved.
    let current = catalog::builtin_catalog().unwrap();
    let mut edition = current.edition().clone();
    edition.edition = "fixture-prior-current-format".into();
    let prior =
        catalog::catalog::Catalog::from_edition(catalog::catalog::seal(edition).unwrap()).unwrap();
    let Operation::CatalogDigest {
        selection,
        conditions: Some(options),
        ..
    } = &mut plan.steps[0]
    else {
        panic!("actual digest required")
    };
    *selection = catalog::select(&prior, &["ecori".into()]).unwrap();
    retained.restriction_setups[0].conditions =
        collagene_core::cloning::restriction::conditions::assess(&prior, selection, options)
            .unwrap();
    workspace.candidates = vec![Candidate::new(plan.clone())];
    request.plan_revision = plan.revision();
    retained.request = request.clone();
    retained.source_workspace_fingerprint = workspace_fingerprint(&workspace).unwrap();
    // Fixture identity for the public current format; this is integrity, not authority.
    retained.context_revision = fixture_context(&retained);
    retained.report_revision = retained.content_revision().unwrap();
    assert_eq!(
        q::preview_revision(&workspace, &request).unwrap(),
        retained.context_revision
    );
    retained.validate_for_workspace(&workspace).unwrap();
    let fresh_molecular = verification::engine::verify(&plan, &target);
    assert!(
        fresh_molecular.product(0).is_none(),
        "retained declarations must not authorize a fresh catalogue-bound product"
    );
    assert!(
        q::preview(&workspace, &request).is_err(),
        "fresh assessment must reject a non-installed catalogue pin"
    );
    let bytes = serde_json::to_vec(&retained).unwrap();
    let hash = blake3::hash(&bytes).to_hex().to_string();
    workspace.attachments.insert(
        hash.clone(),
        WorkspaceAttachment {
            kind: q::KIND.into(),
            name: request.name.clone(),
            media_type: "application/json".into(),
            bytes,
        },
    );
    workspace.validate().unwrap();
    let opened = q::open(&workspace, &hash).unwrap();
    assert_eq!(
        opened.preview.restriction_setups[0]
            .conditions
            .catalog_content_hash,
        prior.content_hash()
    );
    assert!(
        !q::export(&workspace, &hash, q::ExportFormat::Html)
            .unwrap()
            .bytes
            .is_empty()
    );
    let mut missing = opened.preview;
    missing.restriction_setups.clear();
    missing.context_revision = fixture_context(&missing);
    missing.report_revision = missing.content_revision().unwrap();
    missing.validate_binding(&missing.context_revision).unwrap();
    assert!(missing.validate_for_workspace(&workspace).is_err());
}

#[test]
fn disjoint_maximum_component_lists_and_explicit_fill_roundtrip_all_comparisons() {
    let (mut workspace, mut plan, _, mut request) = fixture();
    let Operation::CatalogDigest {
        conditions: Some(options),
        ..
    } = &mut plan.steps[0]
    else {
        panic!("actual digest required")
    };
    options.setup.as_mut().unwrap().components = (0..128)
        .map(|i| setup::Component {
            id: format!("declared-{i}"),
            label: format!("Declared {i}"),
            volume: Some(volume(if i == 0 { 20 } else { 0 })),
            glycerol_fraction: Some(Rational::ZERO),
            enzyme: None,
        })
        .collect();
    workspace.candidates = vec![Candidate::new(plan.clone())];
    request.plan_revision = plan.revision();
    request.reactions[0].components = (0..128)
        .map(|i| q::Component {
            id: format!("quantity-{i}"),
            label: format!("Quantity {i}"),
            source: None,
            volume: q::VolumeSpec::Direct {
                volume: Some(volume(0)),
            },
        })
        .collect();
    let captured = q::capture(&workspace, &request).unwrap();
    assert_eq!(captured.preview.restriction_setups[0].components.len(), 257);
    assert_eq!(
        captured.preview.restriction_setups[0].status,
        Status::MissingDeclaration
    );
    let opened = q::open(&captured.workspace, &captured.attachment_hash).unwrap();
    assert_eq!(opened.preview.restriction_setups[0].components.len(), 257);
}

fn fixture_context(preview: &q::Preview) -> String {
    preview.request_revision().unwrap()
}

#[test]
fn modification_aware_checked_digest_setup_copies_and_compares_exact_retained_quantities() {
    use collagene_core::chemistry::{
        methylation::MethylationState,
        tracked_duplex::{GenerationAssumptions, checked_inspection_options},
    };
    let (mut workspace, mut plan, target, mut request) = fixture();
    let Operation::CatalogDigest {
        selection,
        conditions,
        fragment_index,
        ..
    } = plan.steps.remove(0)
    else {
        panic!("literal catalogue digest fixture changed")
    };
    // Explicit original-source generation assumptions are molecular input, not
    // inferred from the declared reaction stock or an imported source marker.
    plan.steps = vec![
        Operation::DeclareSourceModifications {
            template: Source::Input("source".into()),
            assumptions: GenerationAssumptions {
                host: None,
                dam: MethylationState::Unmodified,
                dcm: MethylationState::Unmodified,
                cpg: MethylationState::Unmodified,
            },
        },
        Operation::CheckedDigest {
            template: Source::Step(0),
            selection,
            conditions,
            fragment_index,
            options: checked_inspection_options(),
        },
    ];
    workspace.candidates = vec![Candidate::new(plan.clone())];
    request.plan_revision = plan.revision();
    request.reactions[0].step_index = 1;
    request.reactions[0].components[0].source = Some(Source::Step(0));
    workspace.validate().unwrap();
    let before = verification::engine::verify(&plan, &target);
    assert_eq!(before.product(1).unwrap().sequence.as_str(), "AATTCTT");
    let copied = q::restriction_setup::declared_context(&workspace, &request, 1)
        .unwrap()
        .unwrap();
    assert_eq!(copied.final_volume, Some(volume(20)));
    assert_eq!(
        copied
            .components
            .iter()
            .map(|component| (component.id.as_str(), component.volume))
            .collect::<Vec<_>>(),
        vec![
            ("dna", Some(volume(2))),
            ("enzyme", Some(volume(1))),
            ("water", Some(volume(17)))
        ]
    );
    let captured = q::capture(&workspace, &request).unwrap();
    assert!(captured.preview.complete);
    assert_eq!(captured.preview.restriction_setups.len(), 1);
    let review = &captured.preview.restriction_setups[0];
    assert_eq!(review.step_index, 1);
    assert_eq!(review.status, Status::ExactVolumeMatch);
    assert!(
        review
            .components
            .iter()
            .all(|component| component.status == Status::ExactVolumeMatch)
    );
    assert_eq!(review.conditions.options.setup.as_ref(), Some(&copied));
    let native = before
        .step_reports
        .iter()
        .find(|report| report.step_index == 1)
        .unwrap()
        .reaction_conditions()
        .unwrap();
    assert_eq!(review.conditions, native.report);
    let opened = q::open(&captured.workspace, &captured.attachment_hash).unwrap();
    assert_eq!(
        opened.preview.restriction_setups,
        captured.preview.restriction_setups
    );
    let mut missing = opened.preview.clone();
    missing.restriction_setups.clear();
    missing.context_revision = fixture_context(&missing);
    missing.report_revision = missing.content_revision().unwrap();
    missing.validate_binding(&missing.context_revision).unwrap();
    assert!(
        missing.validate_for_workspace(&captured.workspace).is_err(),
        "CheckedDigest is part of the exact retained setup roster"
    );
    let mut changed = request.clone();
    changed.reactions[0].components[1].volume = q::VolumeSpec::Direct {
        volume: Some(volume(2)),
    };
    let changed = q::preview(&workspace, &changed).unwrap();
    assert!(changed.complete);
    assert_eq!(changed.restriction_setups[0].status, Status::VolumeMismatch);
    assert_eq!(
        changed.restriction_setups[0]
            .components
            .iter()
            .find(|component| component.component_id == "water")
            .unwrap()
            .quantity,
        Some(volume(16))
    );
    let mut stale = request.clone();
    stale.plan_revision = "0".repeat(64);
    assert!(q::restriction_setup::declared_context(&workspace, &stale, 1).is_err());
    let mut wrong_source = request.clone();
    wrong_source.inputs[0].event = request.target.clone();
    assert!(q::restriction_setup::declared_context(&workspace, &wrong_source, 1).is_err());
    let mut no_setup = request;
    no_setup.reactions[0].step_index = 0;
    no_setup.reactions[0].components[0].source = Some(Source::Input("source".into()));
    assert!(
        q::restriction_setup::declared_context(&workspace, &no_setup, 0)
            .unwrap()
            .is_none()
    );
    let after = verification::engine::verify(&plan, &target);
    assert_eq!(after.status, before.status);
    assert_eq!(after.product(1), before.product(1));
}

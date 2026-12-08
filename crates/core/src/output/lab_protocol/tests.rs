use super::*;
use crate::{
    chemistry::{EndRepairMethod, Strand},
    cloning::{
        golden_gate::GoldenGateEnzyme, ligation::tailing::TailingBase,
        overlap::profiles::OverlapMethod, restriction::catalog,
    },
    planning::{
        plan::{OrientedSource, PlanInput},
        workflow::lab_settings::{PcrPolymerase, RestrictionSupplier},
    },
    sequence::analysis::Primer,
    verification::engine::verify,
};
use collagene_model::{Alphabet, Topology, complement};

fn template(length: usize) -> Molecule {
    let mut state = 781u64;
    let bases = (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize] as char
        })
        .collect::<String>();
    Molecule::dna("Template", &bases, Topology::Linear).unwrap()
}
fn plan(molecule: Molecule, steps: Vec<Operation>) -> DesignPlan {
    DesignPlan {
        standard: None,
        name: "Laboratory test".into(),
        target_revision: molecule.revision(),
        inputs: vec![PlanInput {
            id: "dna".into(),
            revision: molecule.revision(),
            molecule,
        }],
        steps,
    }
}
fn operand() -> Source {
    Source::Input("dna".into())
}
fn pcr(molecule: &Molecule) -> Operation {
    let bases = molecule.sequence.as_str();
    let reverse = bases.as_bytes()[bases.len() - 20..]
        .iter()
        .rev()
        .map(|base| complement(*base, Alphabet::Dna) as char)
        .collect::<String>();
    Operation::Pcr {
        binding: None,
        template: operand(),
        forward: Primer::new("Templatef", &bases[..20], "").unwrap(),
        reverse: Primer::new("Templater", &reverse, "").unwrap(),
        template_strand: Strand::Top,
        parental_template_treatment: None,
    }
}
fn workflow(plan: &DesignPlan, settings: &LabSettings) -> crate::planning::workflow::Workflow {
    let mut workflow = crate::planning::workflow::Workflow::new(plan.name.clone());
    workflow.plan = plan.clone();
    workflow.builder = None;
    workflow.lab_settings = settings.clone();
    workflow
}
fn report(plan: &DesignPlan) -> VerificationReport {
    verify(plan, &plan.inputs[0].molecule)
}
#[test]
fn exact_reaction_water_requires_actual_dna_volumes_and_rejects_overfill() {
    let reaction = Reaction::new(
        ul(20).unwrap(),
        vec![
            Reagent::fixed("Master mix", Rational::integer(10), "").unwrap(),
            Reagent::variable("DNA", "50 ng"),
        ],
    )
    .unwrap();
    assert_eq!(reaction.water.available, ul(10).unwrap());
    assert!(reaction.water_for(&[]).is_err());
    assert_eq!(
        reaction
            .water_for(&[("DNA".into(), ul(3).unwrap())])
            .unwrap(),
        ul(7).unwrap()
    );
    assert!(
        reaction
            .water_for(&[("DNA".into(), ul(11).unwrap())])
            .is_err()
    );
    let complete = Reaction::new(
        ul(1).unwrap(),
        vec![Reagent::fixed("Only reagent", Rational::integer(1), "").unwrap()],
    )
    .unwrap();
    assert_eq!(
        complete
            .water_for(&[])
            .unwrap()
            .in_unit(VolumeUnit::Microliter)
            .unwrap(),
        Rational::integer(0)
    );
}
#[test]
fn t4_blunting_preserves_fractional_enzyme_dose_and_mass_balance() {
    let plan = plan(template(800), vec![]);
    let report = report(&plan);
    let stage = ends::repair(&plan, &report, 0, &operand(), EndRepairMethod::Blunt).unwrap();
    let reaction = stage.reaction.unwrap();
    let enzyme = reaction
        .reagents
        .iter()
        .find(|r| r.name.contains("T4 DNA polymerase"))
        .unwrap();
    assert_eq!(
        enzyme
            .volume
            .unwrap()
            .in_unit(VolumeUnit::Microliter)
            .unwrap(),
        Rational::new(1, 3).unwrap()
    );
    assert_eq!(
        reaction
            .water
            .available
            .in_unit(VolumeUnit::Microliter)
            .unwrap(),
        Rational::new(262, 15).unwrap()
    );
    assert_eq!(stage.program[0].steps[0].temperature, "12 °C");
}
#[test]
fn pcr_extension_is_length_derived_and_uses_selected_kit() {
    let molecule = template(2501);
    let operation = pcr(&molecule);
    let plan = plan(molecule, vec![operation]);
    let report = report(&plan);
    assert!(report.product(0).is_some(), "{:?}", report.findings);
    let Operation::Pcr {
        template,
        forward,
        reverse,
        ..
    } = &plan.steps[0]
    else {
        unreachable!()
    };
    let mut settings = LabSettings::default();
    let q5_workflow = workflow(&plan, &settings);
    let q5_analyses = crate::planning::workflow::primer_analysis::Frame::new(&q5_workflow).unwrap();
    let q5 = pcr::stage(&plan, &report, 0, template, forward, reverse, &q5_analyses).unwrap();
    assert_eq!(q5.program[1].steps[2].seconds_min, 51);
    assert_eq!(q5.program[1].steps[2].seconds_max, 76);
    assert_eq!(q5.reaction.unwrap().water.available, ul(20).unwrap());
    settings.pcr_polymerase = PcrPolymerase::KapaHiFiHotStartReadyMix;
    let kapa_workflow = workflow(&plan, &settings);
    let kapa_analyses =
        crate::planning::workflow::primer_analysis::Frame::new(&kapa_workflow).unwrap();
    let kapa = pcr::stage(
        &plan,
        &report,
        0,
        template,
        forward,
        reverse,
        &kapa_analyses,
    )
    .unwrap();
    assert_eq!(kapa.program[1].repeat, 25);
    assert_eq!(kapa.program[1].steps[2].seconds_min, 76);
    assert_eq!(kapa.program.last().unwrap().steps[0].temperature, "4 °C");
    assert_eq!(
        kapa.reaction.unwrap().reagents[1]
            .volume
            .unwrap()
            .in_unit(VolumeUnit::Microliter)
            .unwrap(),
        Rational::new(3, 4).unwrap()
    );
    settings.pcr_polymerase = PcrPolymerase::ThermoPlatinumSuperFiIIMasterMix;
    let superfi_workflow = workflow(&plan, &settings);
    let superfi_analyses =
        crate::planning::workflow::primer_analysis::Frame::new(&superfi_workflow).unwrap();
    let superfi = pcr::stage(
        &plan,
        &report,
        0,
        template,
        forward,
        reverse,
        &superfi_analyses,
    )
    .unwrap();
    assert_eq!(superfi.program[1].steps[1].temperature, "60 °C");
}
#[test]
fn dreamtaq_requires_declared_tails_and_final_extension_uses_same_tube() {
    let molecule = template(700);
    let operation = pcr(&molecule);
    let mut plan = plan(molecule, vec![operation]);
    let settings = LabSettings {
        pcr_polymerase: PcrPolymerase::ThermoDreamTaqMasterMix,
        ..Default::default()
    };
    assert!(settings.validate_for_plan(&plan).is_err());
    plan.steps.push(Operation::Tail3Prime {
        template: Source::Step(0),
        base: TailingBase::A,
    });
    settings.validate_for_plan(&plan).unwrap();
    let report = report(&plan);
    let tail = ends::tail(
        &plan,
        &report,
        1,
        &Source::Step(0),
        TailingBase::A,
        &settings,
    )
    .unwrap();
    assert!(tail.reaction.is_none());
    assert_eq!(tail.program[0].steps[0].seconds_min, 300);
    assert_eq!(tail.program[0].steps[0].seconds_max, 900);
    plan.steps.push(Operation::RepairEnds {
        template: Source::Step(0),
        method: EndRepairMethod::Blunt,
    });
    assert!(
        settings.validate_for_plan(&plan).is_err(),
        "A second direct PCR consumer must not bypass the A-tailed material."
    );
}
#[test]
fn assembly_kit_amounts_are_length_derived_and_methods_are_not_substituted() {
    let mut plan = plan(template(1000), vec![]);
    let second = template(2000);
    plan.inputs.push(PlanInput {
        id: "insert".into(),
        revision: second.revision(),
        molecule: second,
    });
    let report = report(&plan);
    let fragments = vec![
        OrientedSource {
            source: operand(),
            reverse: false,
        },
        OrientedSource {
            source: Source::Input("insert".into()),
            reverse: false,
        },
    ];
    let hifi =
        assembly::overlap(&plan, &report, 0, &fragments, OverlapMethod::HiFi, Some(0)).unwrap();
    let reaction = hifi.reaction.unwrap();
    assert_eq!(reaction.water.available, ul(10).unwrap());
    assert_eq!(reaction.reagents[1].amount, "1/30 pmol (65/3 ng)");
    assert_eq!(reaction.reagents[2].amount, "1/15 pmol (260/3 ng)");
    assert_eq!(hifi.program[0].steps[0].seconds_min, 900);
    let infusion = assembly::overlap(
        &plan,
        &report,
        0,
        &fragments,
        OverlapMethod::InFusion,
        Some(0),
    )
    .unwrap();
    assert!(infusion.unsupported.is_none());
    let reaction = infusion.reaction.unwrap();
    assert_eq!(reaction.total, ul(10).unwrap());
    assert_eq!(reaction.reagents[0].volume, Some(ul(2).unwrap()));
    assert_eq!(infusion.program[0].steps[0].seconds_min, 900);
    assert!(infusion.instructions[0].contains("repair"));
    let gg = assembly::golden_gate(
        &plan,
        &report,
        0,
        &[operand(), Source::Input("insert".into())],
        GoldenGateEnzyme::BsmBI,
    )
    .unwrap();
    assert_eq!(gg.program[0].steps[0].temperature, "42 °C");
    assert!(gg.sources.iter().any(|source| source.catalog_id == "M1100"));
    let sapi = assembly::golden_gate(
        &plan,
        &report,
        0,
        &[operand(), Source::Input("insert".into())],
        GoldenGateEnzyme::SapI,
    )
    .unwrap();
    assert!(sapi.unsupported.is_none());
    assert_eq!(sapi.program[0].steps[0].temperature, "37 °C");
    assert!(sapi.reaction.unwrap().reagents[1].name.contains("R0569"));
}
#[test]
fn fastdigest_uses_exact_product_timing_and_no_invented_heat_step() {
    let plan = plan(template(1000), vec![]);
    let report = report(&plan);
    let catalog = catalog::builtin_catalog().unwrap();
    let settings = LabSettings {
        restriction_supplier: RestrictionSupplier::ThermoFisher,
        ..Default::default()
    };
    let bglii = catalog::select(&catalog, &["bglii".into()]).unwrap();
    let stage =
        restriction::digest(&plan, &report, 0, &operand(), &bglii, None, &settings).unwrap();
    assert!(stage.unsupported.is_none());
    assert_eq!(stage.program.len(), 1);
    assert_eq!(stage.program[0].steps[0].seconds_min, 1200);
    let enzyme = &stage.reaction.as_ref().unwrap().reagents[2];
    assert_eq!(enzyme.amount, "1 FDU");
    assert_eq!(enzyme.volume.unwrap(), ul(1).unwrap());
    let ecori = catalog::select(&catalog, &["ecori".into()]).unwrap();
    let stage =
        restriction::digest(&plan, &report, 0, &operand(), &ecori, None, &settings).unwrap();
    assert_eq!(stage.program[1].steps[0].temperature, "80 °C");
    assert_eq!(stage.program[1].steps[0].seconds_min, 300);
}
#[test]
fn digest_preserves_explicit_fractional_setup_and_temperature() {
    use crate::cloning::restriction::conditions::{ChosenFormulation, ReactionConditions, setup};
    let plan = plan(template(1000), vec![]);
    let report = report(&plan);
    let catalog = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalog, &["ecori".into()]).unwrap();
    let exact = Volume::from_unit(Rational::new(1, 7).unwrap(), VolumeUnit::Microliter).unwrap();
    let declared = ReactionConditions {
        schema_version: 2,
        formulations: vec![ChosenFormulation {
            enzyme_id: "ecori".into(),
            formulation_id: Some("thermo-fd0274".into()),
        }],
        buffer: "FastDigest Buffer".into(),
        temperature_milli_c: 30000,
        incubation_minutes: 17,
        minimum_activity_percent: 75,
        activity_context: None,
        temperature_context: None,
        setup: Some(setup::Context {
            final_volume: Some(ul(23).unwrap()),
            components: vec![setup::Component {
                id: "dna".into(),
                label: "Declared DNA".into(),
                volume: Some(exact),
                glycerol_fraction: None,
                enzyme: None,
            }],
            components_complete: false,
            substrate: None,
        }),
    };
    let stage = restriction::digest(
        &plan,
        &report,
        0,
        &operand(),
        &selection,
        Some(&declared),
        &LabSettings::default(),
    )
    .unwrap();
    let reaction = stage.reaction.unwrap();
    assert_eq!(reaction.total, ul(23).unwrap());
    assert_eq!(reaction.reagents[0].volume, Some(exact));
    assert_eq!(stage.program[0].steps[0].temperature, "30 °C");
    assert_eq!(stage.program[0].steps[0].seconds_min, 1020);
}
#[test]
fn parental_treatment_is_not_omitted_and_fastdigest_traces_prepared_pcr() {
    use crate::cloning::pcr::template_carryover::Treatment;
    let molecule = template(800);
    let mut operation = pcr(&molecule);
    if let Operation::Pcr {
        parental_template_treatment,
        ..
    } = &mut operation
    {
        *parental_template_treatment = Some(Treatment {
            profile: catalog::ProfileRef::dpni_current().unwrap(),
            conditions: None,
        });
    }
    let mut plan = plan(molecule, vec![operation]);
    let report = report(&plan);
    let protocol = build(&plan, &report, &workflow(&plan, &LabSettings::default())).unwrap();
    assert_eq!(protocol.stages.len(), 2);
    assert!(protocol.stages[1].title.contains("DpnI"));
    assert_eq!(protocol.stages[1].step_index, 0);
    plan.steps.push(Operation::RepairEnds {
        template: Source::Step(0),
        method: EndRepairMethod::Blunt,
    });
    let report = verify(&plan, &plan.inputs[0].molecule);
    let catalog = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalog, &["sali".into()]).unwrap();
    let settings = LabSettings {
        restriction_supplier: RestrictionSupplier::ThermoFisher,
        ..Default::default()
    };
    let stage = restriction::digest(
        &plan,
        &report,
        2,
        &Source::Step(1),
        &selection,
        None,
        &settings,
    )
    .unwrap();
    assert_eq!(
        stage.program[0].steps[0].seconds_min, 3600,
        "Prepared PCR DNA retains the PCR-specific SalI incubation."
    );
}

#[test]
fn pcr_cleanup_choice_preserves_explicit_template_treatment() {
    use crate::cloning::{pcr::template_carryover::Treatment, restriction::catalog::ProfileRef};
    use crate::planning::workflow::lab_settings::PcrCleanup;
    let molecule = template(500);
    let mut plan = plan(molecule.clone(), vec![pcr(&molecule)]);
    let gel = LabSettings {
        pcr_cleanup: PcrCleanup::GelExtraction,
        ..Default::default()
    };
    let lab = build(&plan, &report(&plan), &workflow(&plan, &gel)).unwrap();
    assert!(
        lab.stages[0]
            .instructions
            .iter()
            .any(|line| line.contains("500 bp band"))
    );
    let dpni = LabSettings {
        pcr_cleanup: PcrCleanup::DpnI,
        ..Default::default()
    };
    assert!(build(&plan, &report(&plan), &workflow(&plan, &dpni)).is_err());
    let Operation::Pcr {
        parental_template_treatment,
        ..
    } = &mut plan.steps[0]
    else {
        panic!()
    };
    *parental_template_treatment = Some(Treatment {
        profile: ProfileRef::dpni_current().unwrap(),
        conditions: None,
    });
    assert!(build(&plan, &report(&plan), &workflow(&plan, &gel)).is_err());
    let lab = build(&plan, &report(&plan), &workflow(&plan, &dpni)).unwrap();
    assert_eq!(lab.stages.len(), 2);
    assert!(lab.stages[0].purification.is_empty());
    assert!(lab.stages[1].title.contains("DpnI"));
    assert!(!lab.stages[1].purification.is_empty());
}

#[test]
fn expected_digest_bands_keep_selected_identity_and_equal_size_ambiguity() {
    use crate::verification::output::CheckedProtocol;
    let molecule = Molecule::dna(
        "Equal fragments",
        "GAATTCAAAAGAATTCTTTT",
        Topology::Circular,
    )
    .unwrap();
    let catalog = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalog, &["ecori".into()]).unwrap();
    let plan = plan(
        molecule.clone(),
        vec![Operation::CatalogDigest {
            template: operand(),
            selection,
            conditions: None,
            fragment_index: 1,
        }],
    );
    crate::chemistry::tracked_duplex::take_digest_kernel_count();
    let checked = CheckedProtocol::new(&plan, &molecule);
    assert_eq!(
        crate::chemistry::tracked_duplex::take_digest_kernel_count(),
        1
    );
    let mut lab = build(
        &plan,
        checked.report(),
        &workflow(&plan, &LabSettings::default()),
    )
    .unwrap();
    add_digest_bands(&mut lab, &checked).unwrap();
    add_digest_bands(&mut lab, &checked).unwrap();
    assert_eq!(
        crate::chemistry::tracked_duplex::take_digest_kernel_count(),
        0
    );
    let stage = &lab.stages[0];
    assert_eq!(
        stage
            .bands
            .iter()
            .map(|band| band.length)
            .collect::<Vec<_>>(),
        vec![10, 10]
    );
    assert_eq!(stage.bands.iter().filter(|band| band.selected).count(), 1);
    assert!(stage.bands[1].selected);
    assert!(
        stage
            .purification
            .iter()
            .any(|line| line.contains("same size"))
    );
    assert!(
        !stage
            .purification
            .iter()
            .any(|line| line.starts_with("Recover"))
    );
}

#[test]
fn checked_digest_protocol_uses_native_bands_without_recleaving() {
    use crate::verification::{engine, output::CheckedProtocol};
    let molecule = Molecule::dna(
        "Equal fragments",
        "GAATTCAAAAGAATTCTTTT",
        Topology::Circular,
    )
    .unwrap();
    let selection =
        catalog::select(&catalog::builtin_catalog().unwrap(), &["ecori".into()]).unwrap();
    let plan = plan(
        molecule.clone(),
        vec![
            Operation::DeclareSourceModifications {
                template: operand(),
                assumptions: crate::chemistry::tracked_duplex::GenerationAssumptions {
                    host: None,
                    dam: crate::chemistry::methylation::MethylationState::Unmodified,
                    dcm: crate::chemistry::methylation::MethylationState::Unmodified,
                    cpg: crate::chemistry::methylation::MethylationState::Unmodified,
                },
            },
            Operation::CheckedDigest {
                template: Source::Step(0),
                selection,
                options: crate::chemistry::tracked_duplex::checked_inspection_options(),
                conditions: None,
                fragment_index: 1,
            },
        ],
    );
    crate::chemistry::tracked_duplex::take_digest_kernel_count();
    let checked = CheckedProtocol::new(&plan, &molecule);
    assert!(
        checked.report().product(1).is_some(),
        "{:?}",
        checked.report().findings
    );
    assert_eq!(
        crate::chemistry::tracked_duplex::take_digest_kernel_count(),
        1
    );
    let mut lab = build(
        &plan,
        checked.report(),
        &workflow(&plan, &LabSettings::default()),
    )
    .unwrap();
    add_digest_bands(&mut lab, &checked).unwrap();
    assert_eq!(
        crate::chemistry::tracked_duplex::take_digest_kernel_count(),
        0
    );
    let digest_stage = lab
        .stages
        .iter()
        .find(|stage| stage.step_index == 1)
        .unwrap();
    assert_eq!(
        digest_stage
            .bands
            .iter()
            .map(|band| (band.length, band.selected))
            .collect::<Vec<_>>(),
        vec![(10, false), (10, true)]
    );
    assert!(
        digest_stage
            .purification
            .iter()
            .any(|text| text.contains("same size"))
    );

    for change_selected_identity in [true, false] {
        let mut evaluation = engine::verify_with_tracked(&plan, &molecule);
        let bands = evaluation.digest_bands[1].as_mut().unwrap();
        if change_selected_identity {
            bands.selected = 0;
        } else {
            bands.product_revision = "different product".into();
        }
        let checked = CheckedProtocol::from_evaluation(&plan, &molecule, evaluation).unwrap();
        let mut lab = build(
            &plan,
            checked.report(),
            &workflow(&plan, &LabSettings::default()),
        )
        .unwrap();
        assert!(add_digest_bands(&mut lab, &checked).is_err());
    }
}

#[test]
fn overlap_backbone_role_survives_fragment_rotation_and_ties_require_choice() {
    let mut plan = plan(template(1000), vec![]);
    let insert = template(2000);
    plan.inputs.push(PlanInput {
        id: "insert".into(),
        revision: insert.revision(),
        molecule: insert,
    });
    let report = report(&plan);
    let fragments = vec![
        OrientedSource {
            source: operand(),
            reverse: false,
        },
        OrientedSource {
            source: Source::Input("insert".into()),
            reverse: false,
        },
    ];
    let first = assembly::overlap(&plan, &report, 0, &fragments, OverlapMethod::HiFi, Some(0))
        .unwrap()
        .reaction
        .unwrap();
    let mut rotated = fragments.clone();
    rotated.rotate_left(1);
    let second = assembly::overlap(&plan, &report, 0, &rotated, OverlapMethod::HiFi, Some(1))
        .unwrap()
        .reaction
        .unwrap();
    assert_eq!(first.reagents[1].amount, second.reagents[2].amount);
    assert_eq!(first.reagents[2].amount, second.reagents[1].amount);
    let largest =
        assembly::overlap(&plan, &report, 0, &fragments, OverlapMethod::HiFi, None).unwrap();
    assert!(largest.setup.iter().any(|text| text.contains("Backbone:")));
    let tied = vec![fragments[0].clone(), fragments[0].clone()];
    assert!(assembly::overlap(&plan, &report, 0, &tied, OverlapMethod::HiFi, None).is_err());
    for method in [OverlapMethod::Gibson, OverlapMethod::HiFi] {
        let single =
            assembly::overlap(&plan, &report, 0, &fragments[..1], method, Some(0)).unwrap();
        assert!(single.unsupported.is_none());
        assert_eq!(
            single.reaction.unwrap().reagents[1].amount,
            "0.05 pmol (32.5 ng)"
        );
    }
}
#[test]
fn golden_gate_scales_supported_enzyme_profiles_and_cycle_groups() {
    let plan = plan(template(1000), vec![]);
    let report = report(&plan);
    for (count, cycles, seconds) in [(7, 30, 300), (14, 60, 300), (32, 60, 300)] {
        let stage = assembly::golden_gate(
            &plan,
            &report,
            0,
            &vec![operand(); count],
            GoldenGateEnzyme::BbsI,
        )
        .unwrap();
        assert!(stage.unsupported.is_none());
        let reaction = stage.reaction.unwrap();
        assert_eq!(reaction.total, ul(30).unwrap());
        assert_eq!(reaction.reagents[0].volume, Some(ul(10).unwrap()));
        assert!(reaction.reagents[1].name.contains("R3539M"));
        assert_eq!(reaction.reagents[1].amount, "50 U");
        assert_eq!(stage.program[0].repeat, cycles);
        assert_eq!(stage.program[0].steps[0].seconds_min, seconds);
    }
}
#[test]
fn laboratory_source_numbers_follow_expanded_pcr_stages() {
    use crate::cloning::pcr::template_carryover::Treatment;
    let molecule = template(800);
    let mut operation = pcr(&molecule);
    let Operation::Pcr {
        parental_template_treatment,
        ..
    } = &mut operation
    else {
        unreachable!()
    };
    *parental_template_treatment = Some(Treatment {
        profile: catalog::ProfileRef::dpni_current().unwrap(),
        conditions: None,
    });
    let plan = plan(
        molecule,
        vec![
            operation,
            Operation::RepairEnds {
                template: Source::Step(0),
                method: EndRepairMethod::Blunt,
            },
        ],
    );
    let report = report(&plan);
    let lab = build(&plan, &report, &workflow(&plan, &LabSettings::default())).unwrap();
    assert_eq!(lab.stages.len(), 3);
    assert_eq!(laboratory_first_stage(&plan, 0), 1);
    assert_eq!(laboratory_product_stage(&plan, 0), 2);
    assert_eq!(laboratory_first_stage(&plan, 1), 3);
    assert!(
        lab.stages[1]
            .reaction
            .as_ref()
            .unwrap()
            .reagents
            .iter()
            .any(|reagent| reagent.name.contains("(step 1)"))
    );
    assert!(
        lab.stages[2]
            .reaction
            .as_ref()
            .unwrap()
            .reagents
            .iter()
            .any(|reagent| reagent.name.contains("(step 2)"))
    );
    assert_eq!(
        lab.stages
            .iter()
            .map(|stage| stage.step_index)
            .collect::<Vec<_>>(),
        vec![0, 0, 1]
    );
}

#[test]
fn exact_operand_role_distinguishes_two_fragments_of_one_source() {
    let plan = plan(
        template(1000),
        vec![Operation::RepairEnds {
            template: operand(),
            method: EndRepairMethod::Blunt,
        }],
    );
    let report = report(&plan);
    let fragments = vec![
        OrientedSource {
            source: operand(),
            reverse: false,
        },
        OrientedSource {
            source: operand(),
            reverse: true,
        },
    ];
    let stage =
        assembly::overlap(&plan, &report, 0, &fragments, OverlapMethod::HiFi, Some(1)).unwrap();
    let reagents = stage.reaction.unwrap().reagents;
    assert_eq!(reagents[1].amount, "1/15 pmol (130/3 ng)");
    assert_eq!(reagents[2].amount, "1/30 pmol (65/3 ng)");
}

#[test]
fn gateway_bp_kit_uses_selected_actual_donor_after_source_rotation() {
    use crate::{
        cloning::recombination::{self, physical, reference},
        planning::plan::TopoSource,
    };
    let molecules = crate::formats::sequence::import_genbank(include_str!(
        "../../../../../fixtures/recombination-bp-demo.gb"
    ))
    .unwrap()
    .molecules;
    // Put the donor first: its kit dose must follow its attP sites, not its index.
    let inputs = vec![
        reference::Input {
            role: "donor".into(),
            molecule: molecules[1].clone(),
        },
        reference::Input {
            role: "insert".into(),
            molecule: molecules[0].clone(),
        },
    ];
    let exchange = physical::Exchange::TwoParent(recombination::Request::new(
        recombination::ProfileSnapshot::manufacturer_context().unwrap(),
        reference::Reaction::BP,
    ));
    let geometry = physical::discover(&inputs, &exchange).unwrap();
    let selection = geometry
        .selections()
        .into_iter()
        .find(|selection| {
            geometry
                .selected_document(selection)
                .is_ok_and(|product| product.topology == Topology::Circular)
        })
        .unwrap();
    let operation = Operation::PhysicalRecombine {
        sources: inputs
            .iter()
            .map(|input| TopoSource {
                role: input.role.clone(),
                source: Source::Input(input.role.clone()),
            })
            .collect(),
        request: physical::Request {
            exchange,
            selection,
            hypothesis: physical::Hypothesis::completed("Declared active BP substrates").unwrap(),
            capture_limits: Default::default(),
        },
    };
    let target = &molecules[2];
    let plan = DesignPlan {
        standard: None,
        name: "BP kit".into(),
        target_revision: target.revision(),
        inputs: inputs
            .into_iter()
            .map(|input| PlanInput {
                id: input.role,
                revision: input.molecule.revision(),
                molecule: input.molecule,
            })
            .collect(),
        steps: vec![operation],
    };
    let report = verify(&plan, target);
    assert!(
        report
            .step_reports
            .iter()
            .any(|entry| entry.physical_recombination().is_some()),
        "{:?}",
        report.findings
    );
    let lab = build(&plan, &report, &workflow(&plan, &LabSettings::default())).unwrap();
    let stage = &lab.stages[0];
    assert!(stage.unsupported.is_none());
    let reaction = stage.reaction.as_ref().unwrap();
    assert_eq!(reaction.diluent, "TE buffer, pH 8.0");
    assert_eq!(reaction.reagents[1].amount, "150 ng");
    assert_eq!(reaction.reagents[2].amount, "20–50 fmol attB-flanked DNA");
    assert_eq!(stage.program[0].steps[0].seconds_min, 3600);
    assert!(stage.instructions[0].contains("Proteinase K"));
}

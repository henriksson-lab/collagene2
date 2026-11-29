//! Independent deposited-context strand ancestry, not target-selected pairing.
use collagene_core::cloning::recombination::reference::{self, Input, Reaction};
use collagene_model::{Molecule, Sequence, Topology};
use reference::physical::{self, CandidateMaps, Strand};
use std::collections::BTreeSet;
const INSERT: &str = "ACAAGTTTGTACAAAAAAGCAGGCTATGCCGTAAACCCAGCTTTCTTGTACAAAGTGGT";
type Atom = (usize, u8, usize);
fn inputs(reverse_insert: bool, donor_origin: usize) -> Vec<Input> {
    let donor = include_str!("../../../../recombination/tests/fixtures/pdonr221_seq.txt")
        .split_whitespace()
        .collect::<String>();
    let insert = if reverse_insert {
        Sequence::dna(INSERT)
            .unwrap()
            .reverse_complement()
            .unwrap()
            .as_str()
            .to_owned()
    } else {
        INSERT.into()
    };
    vec![
        Input {
            role: "independent-insert".into(),
            molecule: Molecule::dna("Insert", &insert, Topology::Linear).unwrap(),
        },
        Input {
            role: "independent-donor".into(),
            molecule: Molecule::dna(
                "Donor",
                &format!("{}{}", &donor[donor_origin..], &donor[..donor_origin]),
                Topology::Circular,
            )
            .unwrap(),
        },
    ]
}
fn capture(inputs: &[Input]) -> (reference::Report, CandidateMaps) {
    let (report, capture) = reference::recombine_with_physical_maps(
        inputs,
        &reference::manufacturer_context_profile().unwrap(),
        Reaction::BP,
        &Default::default(),
        0,
        physical::Limits::default(),
    )
    .unwrap();
    assert!(report.complete);
    (report, capture.into_outcome().unwrap())
}
fn atoms(map: &physical::ProductMap, strand: Strand) -> Vec<Atom> {
    let mut atoms = vec![];
    for segment in map.segments(strand) {
        assert_eq!(segment.output_start, atoms.len());
        assert_eq!(
            segment.output_end - segment.output_start,
            segment.source_end - segment.source_start
        );
        atoms.extend(
            (segment.source_start..segment.source_end)
                .map(|position| (segment.input, segment.source_strand as u8, position)),
        );
    }
    atoms
}
/// These boundaries are independent arithmetic on the deposited BP fixture.
/// Top crosses at canonical core start, Bottom at core end, with reverse-site
/// strand exchange. Equal core letters therefore have different parent atoms.
fn expected(circle: bool, strand: Strand) -> Vec<Atom> {
    let ranges = match (circle, strand) {
        (true, Strand::Top) => vec![(1, 0, 651), (0, 8, 44), (1, 2895, 4761)],
        (true, Strand::Bottom) => vec![(1, 0, 658), (0, 15, 51), (1, 2902, 4761)],
        (false, Strand::Top) => vec![(0, 0, 8), (1, 651, 2895), (0, 44, 59)],
        (false, Strand::Bottom) => vec![(0, 0, 15), (1, 658, 2902), (0, 51, 59)],
    };
    let mut result = ranges
        .into_iter()
        .flat_map(|(input, start, end)| {
            (start..end).map(move |position| (input, strand as u8, position))
        })
        .collect::<Vec<_>>();
    if strand == Strand::Bottom {
        result.reverse();
        for (input, _, position) in &mut result {
            *position = if *input == 0 { 59 } else { 4761 } - 1 - *position;
        }
    }
    result
}
fn same_cycle(actual: &[Atom], expected: &[Atom], circular: bool) -> bool {
    actual.len() == expected.len()
        && if circular {
            expected
                .iter()
                .position(|a| Some(a) == actual.first())
                .is_some_and(|start| {
                    actual
                        .iter()
                        .enumerate()
                        .all(|(i, a)| *a == expected[(start + i) % expected.len()])
                })
        } else {
            actual == expected
        }
}
#[test]
fn deposited_bp_reciprocals_preserve_literal_strand_atoms_including_identical_seven_base_cores() {
    let input = inputs(false, 0);
    let (report, maps) = capture(&input);
    assert_eq!(maps.products().len(), 2);
    let mut seen = BTreeSet::new();
    for map in maps.products() {
        let product = &report.candidates[0].products[map.product_index()];
        let circle = product.molecule.topology == Topology::Circular;
        assert_eq!(
            product.molecule.sequence.len(),
            if circle { 2553 } else { 2267 }
        );
        for strand in [Strand::Top, Strand::Bottom] {
            let actual = atoms(map, strand);
            assert!(same_cycle(&actual, &expected(circle, strand), circle));
            for atom in actual {
                assert!(seen.insert(atom), "reciprocal output copied a source atom");
            }
        }
    }
    assert_eq!(seen.len(), 2 * (59 + 4761));
    for (input, length) in [(0, 59), (1, 4761)] {
        for strand in [Strand::Top, Strand::Bottom] {
            for position in 0..length {
                assert!(seen.contains(&(input, strand as u8, position)));
            }
        }
    }
}
#[test]
fn reverse_input_and_origin_crossing_sites_retain_the_same_original_atom_cycles() {
    for (reverse, origin) in [(true, 0), (false, 654), (true, 654)] {
        let input = inputs(reverse, origin);
        let (report, maps) = capture(&input);
        for map in maps.products() {
            let circle = report.candidates[0].products[map.product_index()]
                .molecule
                .topology
                == Topology::Circular;
            let normalize = |strand| {
                atoms(map, strand)
                    .into_iter()
                    .map(|(input, s, position)| {
                        if input == 0 && reverse {
                            (
                                input,
                                if s == Strand::Top as u8 {
                                    Strand::Bottom as u8
                                } else {
                                    Strand::Top as u8
                                },
                                position,
                            )
                        } else if input == 1 {
                            (
                                input,
                                s,
                                if s == Strand::Top as u8 {
                                    (position + origin) % 4761
                                } else {
                                    (position + 4761 - origin) % 4761
                                },
                            )
                        } else {
                            (input, s, position)
                        }
                    })
                    .collect::<Vec<_>>()
            };
            let top = normalize(Strand::Top);
            let bottom = normalize(Strand::Bottom);
            let forward = same_cycle(&top, &expected(circle, Strand::Top), circle)
                && same_cycle(&bottom, &expected(circle, Strand::Bottom), circle);
            let reversed = same_cycle(&top, &expected(circle, Strand::Bottom), circle)
                && same_cycle(&bottom, &expected(circle, Strand::Top), circle);
            assert!(
                forward || reversed,
                "reverse/origin transformation changed native source atoms"
            );
        }
    }
}

pub(super) fn physical_fixture() -> (Molecule, collagene_core::planning::plan::DesignPlan) {
    use collagene_core::{
        cloning::recombination::{self, physical as native},
        planning::plan::{DesignPlan, Operation, PlanInput, Source, TopoSource},
    };
    let inputs = inputs(false, 0);
    let donor = inputs[1].molecule.sequence.as_str();
    let target = Molecule::dna(
        "Independently specified physical BP circle",
        &format!("{}{}{}", &donor[..651], &INSERT[8..51], &donor[2902..]),
        Topology::Circular,
    )
    .unwrap();
    let request = recombination::Request::new(
        recombination::ProfileSnapshot::manufacturer_context().unwrap(),
        Reaction::BP,
    );
    let exchange = native::Exchange::TwoParent(request);
    let report = native::discover(&inputs, &exchange).unwrap();
    let native::ReferenceBatch::TwoParent(batch) = &report.batch else {
        panic!("two parent discovery")
    };
    let component_id = batch.reference.candidates[0]
        .products
        .iter()
        .position(|p| p.molecule.topology == Topology::Circular)
        .unwrap();
    let batch_revision = report.geometry_revision().to_owned();
    let physical = native::Request {
        exchange,
        selection: recombination::Selection { batch_revision, candidate_id: 0, component_id },
        hypothesis: native::Hypothesis::completed(
            "Declared completed exchange and activity on these substrates; no reaction success or tolerance is measured",
        ).unwrap(),
        capture_limits: Default::default(),
    };
    let sources = inputs
        .iter()
        .map(|i| TopoSource {
            role: i.role.clone(),
            source: Source::Input(i.role.clone()),
        })
        .collect();
    (
        target.clone(),
        DesignPlan {
            standard: None,
            name: "Actual-strand reciprocal BP exchange".into(),
            target_revision: target.revision(),
            inputs: inputs
                .into_iter()
                .map(|i| PlanInput {
                    id: i.role,
                    revision: i.molecule.revision(),
                    molecule: i.molecule,
                })
                .collect(),
            steps: vec![Operation::PhysicalRecombine {
                sources,
                request: physical,
            }],
        },
    )
}
#[test]
fn physical_plan_keeps_reciprocals_and_replays_genuine_saved_origin_after_binary_reopen() {
    use collagene_core::{
        documents::{
            history::DocumentHistory,
            workspace::{self, Workspace},
        },
        material::{
            lineage::{EventBinding, InputEventBinding},
            outputs,
            run::{self, MaterialSelection},
        },
        planning::plan::{DesignPlan, Operation, PlanInput, Source},
        verification::{self, evidence::Status},
    };
    let (target, plan) = physical_fixture();
    let report = verification::engine::verify(&plan, &target);
    assert_eq!(
        report.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        report.findings
    );
    let actual = report.final_product().unwrap().sequence.as_str();
    assert!(format!("{actual}{actual}").contains(target.sequence.as_str()));
    let native = report
        .step_reports
        .iter()
        .find_map(|s| s.physical_recombination())
        .unwrap();
    assert!(native.complete);
    assert_eq!(native.components.len(), 2);
    for component in &native.components {
        assert_eq!(
            component
                .mappings
                .iter()
                .filter(|m| m.mapping.synthesized)
                .count(),
            0
        );
    }
    let mut docs = plan
        .inputs
        .iter()
        .map(|i| i.molecule.clone())
        .collect::<Vec<_>>();
    docs.push(target.clone());
    let workspace = Workspace::from_documents("Retained physical BP run", docs, 2).unwrap();
    let pin = |index: usize| {
        let d = &workspace.documents[index];
        EventBinding {
            document_id: d.id.clone(),
            event_id: d.head_event.clone().unwrap(),
            revision: d.head.clone(),
        }
    };
    let commit = outputs::finalize(
        &workspace,
        &plan,
        pin(2),
        plan.inputs
            .iter()
            .enumerate()
            .map(|(index, input)| InputEventBinding {
                input_id: input.id.clone(),
                event: pin(index),
            })
            .collect(),
        &outputs::Options {
            name: "Saved physical BP product".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap();
    let mut reopened =
        workspace::load_workspace(&workspace::save_workspace(&commit.workspace).unwrap()).unwrap();
    let choices = run::originating_products(&reopened, &commit.receipt.construct).unwrap();
    assert_eq!(choices.len(), 1);
    let inspected = run::inspect_material(
        &reopened,
        &commit.receipt.construct,
        &Some(MaterialSelection::Run(choices[0].clone())),
    )
    .unwrap();
    let origin = inspected.selected.unwrap();
    let source = reopened.revisions[&commit.receipt.construct.revision].clone();
    let independent = Molecule::dna(
        "Independent downstream saved BP reference",
        target.sequence.as_str(),
        Topology::Circular,
    )
    .unwrap();
    DocumentHistory::new("downstream-independent-target", independent.clone())
        .unwrap()
        .contribute(&mut reopened)
        .unwrap();
    let collagene_core::material::run::MaterialOrigin::Run(origin) = origin else {
        panic!("saved run")
    };
    let continuation = DesignPlan {
        standard: None,
        name: "Use genuine saved exchange material".into(),
        target_revision: independent.revision(),
        inputs: vec![PlanInput {
            id: "saved".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![Operation::ReconstructRunProduct {
            template: Source::Input("saved".into()),
            origin,
        }],
    };
    let replay = verification::engine::verify(&continuation, &independent);
    assert_eq!(
        replay.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        replay.findings
    );
    let actual = replay.final_product().unwrap().sequence.as_str();
    assert!(format!("{actual}{actual}").contains(target.sequence.as_str()));
}
#[test]
fn physical_selection_profile_sources_and_capture_refusals_cannot_release_a_product() {
    use collagene_core::{
        cloning::recombination::physical::Exchange,
        planning::plan::Operation,
        verification::{self, evidence::Status},
    };
    let (target, baseline) = physical_fixture();
    for defect in [
        "source",
        "profile",
        "component",
        "candidate",
        "capture",
        "incomplete",
    ] {
        let mut plan = baseline.clone();
        if defect == "source" {
            let mut changed = INSERT.to_owned();
            changed.replace_range(25..26, "T");
            plan.inputs[0].molecule.sequence = Sequence::dna(&changed).unwrap();
            plan.inputs[0].revision = plan.inputs[0].molecule.revision();
        }
        let Operation::PhysicalRecombine { request, .. } = &mut plan.steps[0] else {
            panic!()
        };
        match defect {
            "profile" => {
                let Exchange::TwoParent(exchange) = &mut request.exchange else {
                    panic!()
                };
                exchange
                    .profile
                    .profile
                    .limitations
                    .push("Altered source profile is not physically admitted".into());
                exchange.profile.revision = exchange.profile.profile.revision().unwrap();
            }
            "component" => request.selection.component_id = 99,
            "candidate" => request.selection.candidate_id = 99,
            "capture" => request.capture_limits.max_segments = 1,
            "incomplete" => {
                let Exchange::TwoParent(exchange) = &mut request.exchange else {
                    panic!()
                };
                exchange.limits.max_comparisons = 1;
            }
            _ => {}
        }
        let result = verification::engine::verify(&plan, &target);
        assert_ne!(
            result.status,
            Status::ConsistentUnderAssumptions,
            "{defect}"
        );
        assert!(
            result.product(0).is_none(),
            "{defect} released a physical product"
        );
    }
}

#[test]
fn discovery_before_execution_binds_actual_generation_and_retained_pcr_sources_without_plan_hash_cycle()
 {
    use collagene_core::{
        chemistry::{Strand, tracked_duplex::GenerationAssumptions},
        documents::workspace::Workspace,
        material::{derivation as material, lineage::EventBinding},
        planning::plan::Operation,
        sequence::analysis::Primer,
        verification::{self, evidence::Status},
    };
    let (target, baseline) = physical_fixture();
    let mut declared = baseline.clone();
    let parents = declared
        .inputs
        .iter()
        .enumerate()
        .map(
            |(index, input)| collagene_core::cloning::recombination::physical::plan::Parent {
                input_id: input.id.clone(),
                role: input.id.clone(),
                origin: None,
                generation: if index == 0 {
                    Some(GenerationAssumptions::default())
                } else {
                    None
                },
            },
        )
        .collect::<Vec<_>>();
    let (mut prefix, sources) =
        collagene_core::cloning::recombination::physical::plan::prepare_sources(
            &declared.inputs,
            &parents,
        )
        .unwrap();
    let Operation::PhysicalRecombine { request, .. } = declared.steps.remove(0) else {
        panic!()
    };
    prefix.push(Operation::PhysicalRecombine { sources, request });
    declared.steps = prefix;
    let report = verification::engine::verify(&declared, &target);
    assert_eq!(
        report.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        report.findings
    );
    let actual = report.final_product().unwrap().sequence.as_str();
    assert!(format!("{actual}{actual}").contains(target.sequence.as_str()));
    let workspace = Workspace::from_documents(
        "Actual retained PCR source for exchange",
        baseline.inputs.iter().map(|i| i.molecule.clone()).collect(),
        0,
    )
    .unwrap();
    let document = &workspace.documents[0];
    let event = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    let forward = Primer::new("Exact BP source F", "ACAAGTTT", "").unwrap();
    let reverse = Primer::new("Exact BP source R", "ACCACTTT", "").unwrap();
    let previews = verification::pcr::simulate_pcr_documents(
        &baseline.inputs[0].molecule,
        &forward,
        &reverse,
        Strand::Top,
    )
    .unwrap();
    assert_eq!(previews.len(), 1);
    let installed = material::prepare_install(
        &workspace,
        &material::Request {
            sources: vec![material::BoundSource {
                role: material::SourceRole::Template,
                event,
                origin: material::SourceOrigin::OriginalReference,
            }],
            derivation: material::Derivation::ExactPcr {
                forward,
                reverse,
                template_strand: Strand::Top,
                selection: material::PcrSelection {
                    selected_index: 0,
                    expected_preview_revision: previews[0].molecule.revision(),
                    geometry: previews[0].geometry.clone(),
                },
            },
            name: "Real retained BP input amplicon".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let saved = installed.receipt.product;
    let origin = material::capsule(&installed.workspace, &saved).unwrap();
    let mut plan = baseline;
    plan.inputs[0].molecule = installed.workspace.revisions[&saved.revision].clone();
    plan.inputs[0].revision = plan.inputs[0].molecule.revision();
    let parents = plan
        .inputs
        .iter()
        .enumerate()
        .map(
            |(index, input)| collagene_core::cloning::recombination::physical::plan::Parent {
                input_id: input.id.clone(),
                role: input.id.clone(),
                origin: if index == 0 {
                    Some(collagene_core::material::run::MaterialOrigin::Derived(
                        origin.clone(),
                    ))
                } else {
                    None
                },
                generation: None,
            },
        )
        .collect::<Vec<_>>();
    let (mut prefix, sources) =
        collagene_core::cloning::recombination::physical::plan::prepare_sources(
            &plan.inputs,
            &parents,
        )
        .unwrap();
    let Operation::PhysicalRecombine { request, .. } = plan.steps.remove(0) else {
        panic!()
    };
    prefix.push(Operation::PhysicalRecombine { sources, request });
    plan.steps = prefix;
    let report = verification::engine::verify(&plan, &target);
    assert_eq!(
        report.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        report.findings
    );
    let actual = report.final_product().unwrap().sequence.as_str();
    assert!(format!("{actual}{actual}").contains(target.sequence.as_str()));
    let physical = report
        .step_reports
        .iter()
        .find_map(|s| s.physical_recombination())
        .unwrap();
    assert_eq!(
        physical.sources[0].reference_revision,
        report.product(0).unwrap().revision()
    );
    assert_ne!(
        physical.sources[0].reference_revision,
        plan.inputs[0].revision
    );
}

#[test]
fn pinned_three_entry_lr_network_keeps_four_exchange_pairs_and_all_reciprocal_atoms() {
    use collagene_core::{
        cloning::recombination::{self, multisite, physical as native},
        planning::plan::{DesignPlan, Operation, PlanInput, Source, TopoSource},
        verification::{self, evidence::Status},
    };
    let profile = reference::multisite::three_entry_source_contexts().unwrap();
    let site = |family, id| {
        profile
            .variants
            .iter()
            .find(|v| v.family == family && v.subtype == id)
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
    let dna = [
        format!(
            "{}CCCCA{}AAAAC",
            site(reference::Family::L, 4),
            site(reference::Family::R, 1)
        ),
        format!(
            "{}GGGGT{}TTTTC",
            site(reference::Family::L, 1),
            rc(site(reference::Family::L, 2))
        ),
        format!(
            "{}AAAAG{}CCCCT",
            rc(site(reference::Family::R, 2)),
            rc(site(reference::Family::L, 3))
        ),
        format!(
            "{}TTTTA{}GGGGA",
            site(reference::Family::R, 4),
            rc(site(reference::Family::R, 3))
        ),
    ];
    let inputs = dna
        .iter()
        .enumerate()
        .map(|(i, s)| reference::Input {
            role: format!("parent-{i}"),
            molecule: Molecule::dna(
                format!("Synthetic body with admitted full contexts {i}"),
                s,
                Topology::Circular,
            )
            .unwrap(),
        })
        .collect::<Vec<_>>();
    let exchange = native::Exchange::MultiSite(multisite::Request {
        reaction: reference::multisite::Request {
            profile,
            reaction: Reaction::LR,
            specificities: vec![4, 1, 2, 3],
            limits: Default::default(),
        },
        annotation_limits: Default::default(),
    });
    let discovered = native::discover(&inputs, &exchange).unwrap();
    let native::ReferenceBatch::MultiSite(report) = &discovered.batch else {
        panic!()
    };
    assert_eq!(report.reference.candidates.len(), 1);
    let component_id = report.reference.candidates[0]
        .products
        .iter()
        .position(|p| p.molecule.sequence.len() == 110)
        .unwrap();
    // Frozen from the four declared bodies and installed scar context facts;
    // the graph output never supplies the expected sequence or pairing.
    let expected = "GTATAGAAAAGTTGCCCCACAAGTTTGTACAAAAAAGCAGGCTGGGGTACCCAGCTTTCTTGTACAAAGTGGAAAAGCAACTTTATTATACATAGTTGGGGGACAACTTT";
    let target = Molecule::dna(
        "Independent four-scar LR construct",
        expected,
        Topology::Circular,
    )
    .unwrap();
    let request = native::Request {
        selection: recombination::Selection {
            batch_revision: discovered.geometry_revision().into(), candidate_id: 0, component_id,
        },
        exchange,
        hypothesis: native::Hypothesis::completed(
            "Declared completed four-pair exchange with active substrates; no commercial kit or function claim",
        ).unwrap(),
        capture_limits: Default::default(),
    };
    let sources = inputs
        .iter()
        .map(|i| TopoSource {
            role: i.role.clone(),
            source: Source::Input(i.role.clone()),
        })
        .collect();
    let plan = DesignPlan {
        standard: None,
        name: "Pinned exact-context MultiSite physical network".into(),
        target_revision: target.revision(),
        inputs: inputs
            .iter()
            .map(|i| PlanInput {
                id: i.role.clone(),
                revision: i.molecule.revision(),
                molecule: i.molecule.clone(),
            })
            .collect(),
        steps: vec![Operation::PhysicalRecombine { sources, request }],
    };
    let verified = verification::engine::verify(&plan, &target);
    assert_eq!(
        verified.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        verified.findings
    );
    let product = verified.final_product().unwrap().sequence.as_str();
    assert!(format!("{product}{product}").contains(expected));
    let report = verified
        .step_reports
        .iter()
        .find_map(|s| s.physical_recombination())
        .unwrap();
    assert_eq!(
        report
            .components
            .iter()
            .map(|c| c.duplex.top_length)
            .sum::<usize>(),
        996
    );
    assert_eq!(
        report
            .components
            .iter()
            .map(|c| c.bonds.len())
            .sum::<usize>(),
        16
    );
    let mut atoms = BTreeSet::new();
    for component in &report.components {
        for source in &component.mappings {
            assert!(!source.mapping.synthesized);
            for index in source.mapping.source_start..source.mapping.source_end {
                assert!(atoms.insert((source.input, source.mapping.source_strand as u8, index)));
            }
        }
    }
    assert_eq!(atoms.len(), 1992);
}

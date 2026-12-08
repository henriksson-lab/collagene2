use super::super::*;
use crate::{
    chemistry::{
        Strand,
        tracked_duplex::{CleavageBudget, TrackedDuplex},
    },
    cloning::{
        golden_gate::{self, GoldenGateEnzyme, GoldenGateOptions, primers},
        pcr::source::Template,
    },
    documents::workspace::Workspace,
    material::lineage::{EventBinding, InputEventBinding},
    planning::plan::{Operation, PlanInput, Source},
    sequence::analysis,
};
use collagene_model::{Molecule, Topology};

pub const A: &str = "AATGACCCGGTTACGATGACTTCA";
pub const B: &str = "GCTTACGAGATCCGTACAGTTCGAA";
pub const C: &str = "GCTTACGTACCTGATCGGACATCC";
const D: &str = "AAAGCGACGTTAGCACCTGATGCA";
const E: &str = "AAACGTCAGAGTTCGCTAGCATGA";
pub const SEVA: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../assembly-standards/tests/fixtures/seva-default-contexts/JX560321.2.dna"
));

pub fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
struct Native {
    reference: Molecule,
    tracked: TrackedDuplex,
}
fn pcr(
    plan: &mut DesignPlan,
    source: Source,
    frame: Template<'_>,
    role: &str,
    outgoing: &str,
) -> (Source, Native) {
    let pair = primers::construct_pair(
        frame,
        &primers::TailConfig {
            enzyme: GoldenGateEnzyme::BsaI,
            clamp: "ATGC",
            spacer: "A",
        },
        &primers::PairGeometry {
            start: 0,
            end: frame.sequence.len(),
            reverse: false,
            forward_length: 8,
            reverse_length: 8,
            right_overhang: outgoing,
            prefix: "",
            inserted: "",
            forward_name: &format!("{role}-forward"),
            reverse_name: &format!("{role}-reverse"),
        },
    )
    .unwrap();
    let (matches, _materialized_bytes) = frame
        .geometries_with_budget(
            &pair.forward,
            &pair.reverse,
            &mut analysis::ExactSearchBudget::default(),
        )
        .unwrap();
    assert_eq!(
        matches.len(),
        1,
        "literal source {role} must have one independent native PCR geometry"
    );
    let sequence = &matches[0].product.sequence;
    let tracked = TrackedDuplex::exact_pcr(sequence).unwrap();
    let reference = tracked
        .duplex
        .molecule(format!("actual PCR {role}"))
        .unwrap();
    let step = plan.steps.len();
    plan.steps.push(Operation::Pcr {
        binding: None,
        template: source,
        forward: pair.forward,
        reverse: pair.reverse,
        template_strand: frame.strand,
        parental_template_treatment: None,
    });
    (Source::Step(step), Native { reference, tracked })
}
fn gate(plan: &mut DesignPlan, parents: &[(Source, &Native)], reverse: bool) -> (usize, Native) {
    gate_path(plan, parents, &[0, 1], reverse)
}
fn gate_path(
    plan: &mut DesignPlan,
    parents: &[(Source, &Native)],
    source_path: &[usize],
    reverse: bool,
) -> (usize, Native) {
    let sources = parents
        .iter()
        .map(|(_, native)| native.reference.clone())
        .collect::<Vec<_>>();
    let actual = parents
        .iter()
        .map(|(_, native)| native.tracked.clone())
        .collect::<Vec<_>>();
    let options = GoldenGateOptions {
        enzyme: GoldenGateEnzyme::BsaI,
        circular: true,
        both_orientations: true,
        min_fragments: 1,
        max_fragments: 4,
        max_products: 128,
        max_states: 10_000,
    };
    let mut budget = CleavageBudget::new(100_000_000).unwrap();
    let discovered =
        golden_gate::simulate_tracked(&sources, &actual, &options, None, &mut budget).unwrap();
    // Select declared physical SOURCE/FRAGMENT occurrences, never target DNA.
    let matching: Vec<_> = discovered
        .report
        .candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| {
            candidate.path.len() == source_path.len()
                && candidate
                    .path
                    .iter()
                    .zip(source_path)
                    .all(|(part, source_index)| {
                        let fragment = &discovered.report.fragments[part.fragment];
                        fragment.source_index == *source_index
                            && fragment.fragment_index == 1
                            && part.reverse == reverse
                    })
        })
        .collect();
    assert_eq!(matching.len(), 1);
    let (index, selected) = matching[0];
    let step = plan.steps.len();
    plan.steps.push(Operation::SelectedGoldenGate {
        templates: parents.iter().map(|(source, _)| source.clone()).collect(),
        options: options.clone(),
        candidate_index: index,
        directed_sequence_key: selected.directed_sequence_key.clone(),
        physical_sequence_key: selected.physical_sequence_key.clone(),
    });
    let mut budget = CleavageBudget::new(100_000_000).unwrap();
    let fresh =
        golden_gate::simulate_tracked(&sources, &actual, &options, Some(index), &mut budget)
            .unwrap();
    let tracked = fresh.selected.unwrap();
    let reference = tracked
        .duplex
        .molecule(format!("actual selected cassette {step}"))
        .unwrap();
    (step, Native { reference, tracked })
}
pub fn fixture() -> (Workspace, Request, [usize; 3]) {
    let originals = [("a", A), ("b", B), ("c", C), ("d", D), ("e", E)]
        .into_iter()
        .map(|(id, dna)| Molecule::dna(id, dna, Topology::Linear).unwrap())
        .collect::<Vec<_>>();
    let target = Molecule::dna(
        "independently declared ABAC",
        &format!("{A}{B}{A}{C}"),
        Topology::Circular,
    )
    .unwrap();
    let mut documents = originals.clone();
    documents.push(
        Molecule::dna(
            "unrelated current deposited SEVA reference",
            SEVA,
            Topology::Circular,
        )
        .unwrap(),
    );
    documents.push(target.clone());
    let workspace =
        Workspace::from_documents("joint reaction source events", documents, 0).unwrap();
    let mut plan = DesignPlan {
        standard: None,
        name: "Two intended cassettes then their actual native hierarchy".into(),
        target_revision: target.revision(),
        inputs: originals
            .iter()
            .enumerate()
            .map(|(index, molecule)| PlanInput {
                id: ["a", "b", "c", "d", "e"][index].into(),
                revision: molecule.revision(),
                molecule: molecule.clone(),
            })
            .collect(),
        steps: Vec::new(),
    };
    let (a, common) = pcr(
        &mut plan,
        Source::Input("a".into()),
        Template::reference(&originals[0]).unwrap(),
        "shared actual producer",
        "GCTT",
    );
    let (b, first) = pcr(
        &mut plan,
        Source::Input("b".into()),
        Template::reference(&originals[1]).unwrap(),
        "first partner",
        "AATG",
    );
    let (d, extra1) = pcr(
        &mut plan,
        Source::Input("d".into()),
        Template::reference(&originals[3]).unwrap(),
        "actual AAAG competitor",
        "AAAG",
    );
    let (first_step, first) = gate(
        &mut plan,
        &[(a.clone(), &common), (b.clone(), &first), (d, &extra1)],
        false,
    );
    assert_eq!(first.reference.sequence.as_str(), format!("{A}{B}"));
    let (c, second) = pcr(
        &mut plan,
        Source::Input("c".into()),
        Template::reference(&originals[2]).unwrap(),
        "second partner",
        "AATG",
    );
    let (e, extra2) = pcr(
        &mut plan,
        Source::Input("e".into()),
        Template::reference(&originals[4]).unwrap(),
        "actual AAAC competitor",
        "AAAC",
    );
    let (second_step, second) = gate(
        &mut plan,
        &[(a.clone(), &common), (c.clone(), &second), (e, &extra2)],
        false,
    );
    assert_eq!(second.reference.sequence.as_str(), format!("{A}{C}"));
    let (first_amplified, first_amplified_material) = pcr(
        &mut plan,
        Source::Step(first_step),
        Template::fresh(&first.reference, &first.tracked, Strand::Top).unwrap(),
        "live first cassette",
        "AATG",
    );
    let (second_amplified, second_amplified_material) = pcr(
        &mut plan,
        Source::Step(second_step),
        Template::fresh(&second.reference, &second.tracked, Strand::Top).unwrap(),
        "live second cassette",
        "AATG",
    );
    let (final_step, assembled) = gate(
        &mut plan,
        &[
            (first_amplified.clone(), &first_amplified_material),
            (second_amplified.clone(), &second_amplified_material),
        ],
        false,
    );
    assert_eq!(assembled.reference.sequence, target.sequence);
    let profile = crate::cloning::ligation::profiles::summaries()
        .unwrap()
        .into_iter()
        .find(|profile| profile.enzyme_formulation == "BsaI-HFv2")
        .unwrap()
        .profile;
    let reactions = [first_step, second_step, final_step]
        .into_iter()
        .enumerate()
        .map(|(index, step)| Reaction {
            assembly_step: step,
            profile: profile.clone(),
            enzyme_formulation: "BsaI-HFv2".into(),
            weight: PositiveWeight::default(),
            windows: if index < 2 {
                vec![fusion_design::Window {
                    junction: 0,
                    min_shift: 0,
                    max_shift: 1,
                }]
            } else {
                Vec::new()
            },
            constraints: fusion_design::Constraints {
                reject_palindromes: false,
                distinct_reverse_complements: false,
                minimum_hamming: 0,
            },
        })
        .collect();
    let input_events = ["a", "b", "c", "d", "e"]
        .into_iter()
        .enumerate()
        .map(|(index, id)| InputEventBinding {
            input_id: id.into(),
            event: event(&workspace, index),
        })
        .collect();
    let mutable_preparations = [a, b, c, first_amplified, second_amplified]
        .into_iter()
        .map(|source| match source {
            Source::Step(step) => step,
            _ => unreachable!(),
        })
        .collect();
    (
        workspace.clone(),
        Request {
            plan,
            target: event(&workspace, 6),
            inputs: input_events,
            reactions,
            mutable_preparations,
            limits: Limits::default(),
        },
        [first_step, second_step, final_step],
    )
}

pub fn reverse_fixture() -> (Workspace, Request, String) {
    let (workspace, mut request, stages) = fixture();
    request.plan.steps.truncate(stages[0]);
    let mut material = Vec::new();
    for step in &request.plan.steps {
        let Operation::Pcr {
            template: Source::Input(id),
            forward,
            reverse,
            ..
        } = step
        else {
            panic!("independent original preparations");
        };
        let input = request
            .plan
            .inputs
            .iter()
            .find(|input| &input.id == id)
            .unwrap();
        let frame = Template::reference(&input.molecule).unwrap();
        let (products, _materialized_bytes) = frame
            .geometries_with_budget(
                forward,
                reverse,
                &mut analysis::ExactSearchBudget::default(),
            )
            .unwrap();
        assert_eq!(products.len(), 1);
        let tracked = TrackedDuplex::exact_pcr(&products[0].product.sequence).unwrap();
        material.push(Native {
            reference: tracked.duplex.molecule("actual original PCR").unwrap(),
            tracked,
        });
    }
    let (step, actual) = gate(
        &mut request.plan,
        &[
            (Source::Step(0), &material[0]),
            (Source::Step(1), &material[1]),
            (Source::Step(2), &material[2]),
        ],
        true,
    );
    // Independent physical Bottom windows: each original source's leading4bp
    // are outside its reverse selected Top; the opposite joining fusion enters
    // at the original Bottom prefix. These literals are not selected by target.
    let reverse = |dna: &str| {
        collagene_model::Sequence::dna(dna)
            .unwrap()
            .reverse_complement()
            .unwrap()
            .as_str()
            .to_string()
    };
    let expected = format!("AAGC{}CATT{}", reverse(&A[4..]), reverse(&B[4..]));
    assert_eq!(actual.reference.sequence.as_str(), expected);
    let target = Molecule::dna(
        "independent reverse physical Bottom-axis target",
        &expected,
        Topology::Circular,
    )
    .unwrap();
    let mut documents = (0..7)
        .map(|index| {
            crate::planning::combinatorial::resolve_event(&workspace, &event(&workspace, index))
                .unwrap()
                .clone()
        })
        .collect::<Vec<_>>();
    documents[6] = target.clone();
    let workspace =
        Workspace::from_documents("actual reversed fragment path", documents, 0).unwrap();
    request.plan.target_revision = target.revision();
    for (index, binding) in request.inputs.iter_mut().enumerate() {
        binding.event = event(&workspace, index);
    }
    request.target = event(&workspace, 6);
    let mut reaction = request.reactions.remove(0);
    reaction.assembly_step = step;
    reaction.windows[0].min_shift = -1;
    reaction.windows[0].max_shift = 1;
    request.reactions = vec![reaction];
    request.mutable_preparations = vec![0, 1];
    (workspace, request, expected)
}

/// A real competing GCTT/GCTT fragment precedes the intended A/B sources.
/// It participates in extra baseline circles, but disconnects when the actual
/// A→B junction moves to CTTA. Thus the unchanged declared source path acquires
/// a different native enumeration ordinal, without any target-based selection.
pub fn reordered_fixture() -> (Workspace, Request) {
    let (workspace, mut request, stages) = fixture();
    request.plan.steps.truncate(stages[0]);
    let mut material = Vec::new();
    for step in &request.plan.steps {
        let Operation::Pcr {
            template: Source::Input(id),
            forward,
            reverse,
            ..
        } = step
        else {
            panic!("original PCR preparations");
        };
        let input = request
            .plan
            .inputs
            .iter()
            .find(|input| &input.id == id)
            .unwrap();
        let frame = Template::reference(&input.molecule).unwrap();
        let (products, _materialized_bytes) = frame
            .geometries_with_budget(
                forward,
                reverse,
                &mut analysis::ExactSearchBudget::default(),
            )
            .unwrap();
        assert_eq!(products.len(), 1);
        let tracked = TrackedDuplex::exact_pcr(&products[0].product.sequence).unwrap();
        material.push(Native {
            reference: tracked
                .duplex
                .molecule("actual declared original PCR")
                .unwrap(),
            tracked,
        });
    }
    let source = request
        .plan
        .inputs
        .iter()
        .find(|input| input.id == "b")
        .unwrap()
        .molecule
        .clone();
    let (decoy_source, decoy) = pcr(
        &mut request.plan,
        Source::Input("b".into()),
        Template::reference(&source).unwrap(),
        "independent competing GCTT circle",
        "GCTT",
    );
    let (step, actual) = gate_path(
        &mut request.plan,
        &[
            (decoy_source, &decoy),
            (Source::Step(0), &material[0]),
            (Source::Step(1), &material[1]),
        ],
        &[1, 2],
        false,
    );
    let expected = format!("{A}{B}");
    assert_eq!(actual.reference.sequence.as_str(), expected);
    let target = Molecule::dna(
        "independent unchanged A-B circular target",
        &expected,
        Topology::Circular,
    )
    .unwrap();
    let mut documents = (0..7)
        .map(|index| {
            crate::planning::combinatorial::resolve_event(&workspace, &event(&workspace, index))
                .unwrap()
                .clone()
        })
        .collect::<Vec<_>>();
    documents[6] = target.clone();
    let workspace = Workspace::from_documents(
        "enumeration order is not a scientific source path",
        documents,
        0,
    )
    .unwrap();
    request.plan.target_revision = target.revision();
    for (index, binding) in request.inputs.iter_mut().enumerate() {
        binding.event = event(&workspace, index);
    }
    request.target = event(&workspace, 6);
    let mut reaction = request.reactions.remove(0);
    reaction.assembly_step = step;
    request.reactions = vec![reaction];
    request.mutable_preparations = vec![0, 1];
    request.limits.max_candidates = 2;
    (workspace, request)
}

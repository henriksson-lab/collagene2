//! Independent capacity fixture:26 explicitly ordered modules plus one receiver.
use collagene_core::{
    cloning::{
        assembly::{intent::Selector, recipe::Preparation},
        golden_gate::{GoldenGateEnzyme, primers},
    },
    documents::workspace::Workspace,
    material::lineage::EventBinding,
    planning::{
        combinatorial::{
            self as design, Bin, Choice, ChoiceSelection, Design, Method, SelectedConstruct,
            SelectedMatrix, TargetDeclaration,
        },
        plan::PlanInput,
    },
    verification::{self, evidence::Status},
};
use collagene_model::{Molecule, Topology};
const SOURCES: [&str; 27] = [
    "AAACCCGTAATGGCATACGA",
    "AAAGCCGTAATGGCATACGA",
    "AAATCCGTAATGGCATACGA",
    "AACACCGTAATGGCATACGA",
    "AACCCCGTAATGGCATACGA",
    "AACGCCGTAATGGCATACGA",
    "AACTCCGTAATGGCATACGA",
    "AAGACCGTAATGGCATACGA",
    "AAGCCCGTAATGGCATACGA",
    "AAGGCCGTAATGGCATACGA",
    "AAGTCCGTAATGGCATACGA",
    "AATACCGTAATGGCATACGA",
    "AATCCCGTAATGGCATACGA",
    "AATGCCGTAATGGCATACGA",
    "ACAACCGTAATGGCATACGA",
    "ACACCCGTAATGGCATACGA",
    "ACAGCCGTAATGGCATACGA",
    "ACATCCGTAATGGCATACGA",
    "ACCACCGTAATGGCATACGA",
    "ACCCCCGTAATGGCATACGA",
    "ACCGCCGTAATGGCATACGA",
    "ACCTCCGTAATGGCATACGA",
    "ACGACCGTAATGGCATACGA",
    "ACGCCCGTAATGGCATACGA",
    "ACGGCCGTAATGGCATACGA",
    "ACTACCGTAATGGCATACGA",
    "ACTCCCGTAATGGCATACGA",
];
// Fixed independently from the preparation planner, including the first source
// (receiver) as the chosen circular reference origin. No reaction-selected target.
const TARGET: &str = concat!(
    "AAACCCGTAATGGCATACGA",
    "AAAGCCGTAATGGCATACGA",
    "AAATCCGTAATGGCATACGA",
    "AACACCGTAATGGCATACGA",
    "AACCCCGTAATGGCATACGA",
    "AACGCCGTAATGGCATACGA",
    "AACTCCGTAATGGCATACGA",
    "AAGACCGTAATGGCATACGA",
    "AAGCCCGTAATGGCATACGA",
    "AAGGCCGTAATGGCATACGA",
    "AAGTCCGTAATGGCATACGA",
    "AATACCGTAATGGCATACGA",
    "AATCCCGTAATGGCATACGA",
    "AATGCCGTAATGGCATACGA",
    "ACAACCGTAATGGCATACGA",
    "ACACCCGTAATGGCATACGA",
    "ACAGCCGTAATGGCATACGA",
    "ACATCCGTAATGGCATACGA",
    "ACCACCGTAATGGCATACGA",
    "ACCCCCGTAATGGCATACGA",
    "ACCGCCGTAATGGCATACGA",
    "ACCTCCGTAATGGCATACGA",
    "ACGACCGTAATGGCATACGA",
    "ACGCCCGTAATGGCATACGA",
    "ACGGCCGTAATGGCATACGA",
    "ACTACCGTAATGGCATACGA",
    "ACTCCCGTAATGGCATACGA",
);
fn binding(workspace: &Workspace, index: usize) -> EventBinding {
    let doc = &workspace.documents[index];
    EventBinding {
        document_id: doc.id.clone(),
        event_id: doc.head_event.clone().unwrap(),
        revision: doc.head.clone(),
    }
}
#[test]
fn twenty_six_modules_and_receiver_compile_through_actual_pcr_digest_and_ligation() {
    let inputs = SOURCES
        .iter()
        .enumerate()
        .map(|(index, dna)| {
            let molecule =
                Molecule::dna(format!("Literal source {index}"), *dna, Topology::Linear).unwrap();
            PlanInput {
                id: format!("source-{index}"),
                revision: molecule.revision(),
                molecule,
            }
        })
        .collect::<Vec<_>>();
    let target = Molecule::dna("Independent27partcircle", TARGET, Topology::Circular).unwrap();
    let preparations = primers::design(
        &inputs,
        &target,
        &primers::Request {
            name: "Explicit27rolePCRandTypeIISpreparations".into(),
            fragments: inputs
                .iter()
                .enumerate()
                .map(|(index, input)| primers::Fragment {
                    role: format!("role-{index}"),
                    input_id: input.id.clone(),
                    start: 0,
                    end: 20,
                    reverse: false,
                    forward_length: 9,
                    reverse_length: 8,
                    right_overhang: String::from(&SOURCES[(index + 1) % SOURCES.len()][..4]),
                })
                .collect(),
            enzyme: GoldenGateEnzyme::BsaI,
            clamp: "ATGC".into(),
            spacer: "A".into(),
        },
    )
    .unwrap();
    let mut documents = inputs
        .iter()
        .map(|input| input.molecule.clone())
        .collect::<Vec<_>>();
    documents.push(target);
    documents.push(
        Molecule::dna(
            "EqualDNA different retained source event",
            SOURCES[0],
            Topology::Linear,
        )
        .unwrap(),
    );
    let workspace = Workspace::from_documents("Actual27partlibrary", documents, 0).unwrap();
    let mut library = Design {
        id: "large-library".into(),
        name: "26modulesplusreceiver".into(),
        circular: true,
        material_bindings: vec![],
        method: Method::OrderedTypeIis {
            enzyme: GoldenGateEnzyme::BsaI,
            allow_nicked: false,
        },
        bins: preparations
            .fragments
            .into_iter()
            .enumerate()
            .map(|(index, fragment)| Bin {
                id: format!("bin-{index}"),
                label: if index == 0 {
                    "Receiver".into()
                } else {
                    format!("Module {index}")
                },
                choices: vec![Choice {
                    id: format!("choice-{index}"),
                    label: format!("Original {index}"),
                    source: binding(&workspace, index),
                    selector: Selector::ReferenceRange {
                        start: 0,
                        end: 20,
                        reverse: false,
                    },
                    preparation_reverse: false,
                    preparation: Some(fragment.preparation),
                    treatment: None,
                    generation: None,
                    anneal_bottom: None,
                }],
            })
            .collect(),
    };
    let mut other = library.bins[0].choices[0].clone();
    other.id = "other-receiver-event".into();
    other.source = binding(&workspace, 28);
    library.bins[0].choices.push(other);
    let construct = |id: &str, other: bool| SelectedConstruct {
        id: id.into(),
        name: id.into(),
        standard: None,
        overrides: None,
        target: TargetDeclaration::Existing(binding(&workspace, 27)),
        choices: library
            .bins
            .iter()
            .enumerate()
            .map(|(index, bin)| ChoiceSelection {
                bin_id: bin.id.clone(),
                choice_id: bin.choices[usize::from(other && index == 0)].id.clone(),
            })
            .collect(),
    };
    let rows = vec![
        construct("first-source-event", false),
        construct("second-source-event", true),
    ];
    let matrix = SelectedMatrix {
        design: library.clone(),
        constructs: rows.clone(),
    };
    matrix.validate().unwrap();
    assert_eq!(library.matrix_size().unwrap(), 2);
    let snapshot = serde_json::to_vec(&workspace).unwrap();
    for row in &rows {
        let resolved = design::resolve(&library, row, &workspace).unwrap();
        assert_eq!(resolved.inputs.len(), 27);
        assert_eq!(resolved.target.sequence.as_str(), TARGET);
        let plan = resolved.compile().unwrap();
        let report = verification::engine::verify(&plan, &resolved.target);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{report:#?}"
        );
        assert_eq!(report.final_product().unwrap().sequence.as_str(), TARGET);
    }
    assert_ne!(
        library.selected_input_bindings(&rows[0]).unwrap()[0].event,
        library.selected_input_bindings(&rows[1]).unwrap()[0].event
    );
    library.bins[0].choices[0].source.revision = "0".repeat(64);
    assert!(design::resolve(&library, &rows[0], &workspace).is_err());
    assert_eq!(serde_json::to_vec(&workspace).unwrap(), snapshot);
}

#[test]
fn thirty_two_generic_paired_rows_keep_sixty_four_explicit_operand_bindings() {
    let workspace = Workspace::from_documents(
        "Exact64oligoroots",
        (0..64)
            .map(|index| {
                Molecule::dna(
                    format!("Original oligo {index}"),
                    "ACGTACGT",
                    Topology::Linear,
                )
                .unwrap()
            })
            .collect(),
        0,
    )
    .unwrap();
    let library = Design {
        id: "paired-library".into(),
        name: "Explicit64operands".into(),
        circular: false,
        material_bindings: vec![],
        method: Method::Ligation {
            allow_nicked: false,
        },
        bins: (0..32)
            .map(|index| Bin {
                id: format!("bin-{index}"),
                label: format!("Pair {index}"),
                choices: vec![Choice {
                    id: format!("choice-{index}"),
                    label: format!("Pair {index}"),
                    source: binding(&workspace, index),
                    anneal_bottom: Some(binding(&workspace, 32 + index)),
                    generation: None,
                    treatment: None,
                    selector: Selector::ReferenceRange {
                        start: 0,
                        end: 8,
                        reverse: false,
                    },
                    preparation_reverse: false,
                    // Binding admission only: no duplex or chemical outcome is inferred.
                    preparation: Some(Preparation::AnnealedOligos {
                        bottom_input_id: "template-bottom".into(),
                        options: Default::default(),
                        candidate_index: 0,
                    }),
                }],
            })
            .collect(),
    };
    let row = SelectedConstruct {
        id: "paired".into(),
        name: "Explicitpairedroles".into(),
        standard: None,
        overrides: None,
        target: TargetDeclaration::OriginalRegions {
            junction_edits: vec![],
            substitutions: vec![],
            edits: vec![],
        },
        choices: library
            .bins
            .iter()
            .map(|bin| ChoiceSelection {
                bin_id: bin.id.clone(),
                choice_id: bin.choices[0].id.clone(),
            })
            .collect(),
    };
    let bindings = library.selected_input_bindings(&row).unwrap();
    assert_eq!(bindings.len(), 64);
    assert_eq!(bindings[0].event, binding(&workspace, 0));
    assert_eq!(bindings[32].event, binding(&workspace, 32));
    assert_eq!(
        bindings
            .iter()
            .map(|binding| &binding.input_id)
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        64
    );
    // A legitimate full operand roster must also survive the proposal summary
    // transport. Unsupported is documentary; this does not assert annealing.
    let summary = design::primer_proposals::Row {
        index: 0,
        construct_id: row.id.clone(),
        name: row.name.clone(),
        state: design::primer_proposals::State::Unsupported,
        row_revision: "a".repeat(64),
        source_bindings: bindings.clone(),
        target_revision: None,
        status: None,
        message: Some("Paired oligos retain their explicit preparation workflow".into()),
        proposal_revision: None,
        report_bytes: 0,
    };
    let mut encoded = serde_json::to_value(&summary).unwrap();
    let decoded: design::primer_proposals::Row = serde_json::from_value(encoded.clone()).unwrap();
    assert_eq!(decoded.source_bindings, bindings);
    let binary = postcard::to_allocvec(&summary).unwrap();
    let decoded: design::primer_proposals::Row = postcard::from_bytes(&binary).unwrap();
    assert_eq!(decoded.source_bindings, bindings);
    encoded["source_bindings"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::to_value(&bindings[0]).unwrap());
    assert!(serde_json::from_value::<design::primer_proposals::Row>(encoded).is_err());
    let mut excessive = library;
    let mut extra = excessive.bins[0].clone();
    extra.id = "bin-extra".into();
    extra.choices[0].id = "choice-extra".into();
    excessive.bins.push(extra);
    assert!(excessive.validate().is_err());
    assert!(design::cartesian_size(&vec![1; 33]).is_err());
}

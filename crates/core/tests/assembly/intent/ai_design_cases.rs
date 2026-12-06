//! Public archived plasmids ground the AI design rubric in real sequence geometry.
//! These tests check reference targets, not model performance or reaction success.
use collagene_core::{
    cloning::assembly::intent,
    formats::sequence::{import_fasta, import_genbank},
    planning::plan::PlanInput,
    protocol,
    sequence::translation::{TranslationOptions, translate},
};
use collagene_model::{Molecule, Sequence, Topology};
use serde::Deserialize;
use std::{collections::BTreeMap, fs, path::PathBuf};

#[derive(Deserialize)]
struct Suite {
    sources: Vec<Source>,
    cases: Vec<Case>,
}
#[derive(Deserialize)]
struct Source {
    source: String,
    name: String,
    length: usize,
}
#[derive(Deserialize)]
struct Case {
    id: String,
    available_sources: Vec<String>,
    target_request: Option<intent::Request>,
    expected_target_length: Option<usize>,
}
fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/ai_design/addgene")
}
fn load() -> (Suite, BTreeMap<String, Molecule>) {
    let suite: Suite =
        serde_json::from_slice(&fs::read(root().join("cases.json")).unwrap()).unwrap();
    let mut sources = BTreeMap::new();
    for source in &suite.sources {
        let text =
            fs::read_to_string(root().join(format!("addgene_{}.gb", source.source))).unwrap();
        let mut report = import_genbank(&text).unwrap();
        assert_eq!(report.molecules.len(), 1);
        let mut molecule = report.molecules.remove(0);
        assert_eq!(molecule.sequence.len(), source.length, "{}", source.name);
        assert_eq!(molecule.topology, Topology::Circular);
        assert_eq!(molecule.original_genbank.as_deref(), Some(text.as_str()));
        molecule.name.clone_from(&source.name);
        molecule.validate().unwrap();
        let native = protocol::save_document(&molecule).unwrap();
        assert_eq!(protocol::load_document(&native).unwrap(), molecule);
        sources.insert(source.source.clone(), molecule);
    }
    (suite, sources)
}

#[test]
fn archived_addgene_targets_match_independent_bases_and_preserve_sources() {
    let (suite, sources) = load();
    let expected =
        import_fasta(&fs::read_to_string(root().join("expected_targets.fasta")).unwrap())
            .unwrap()
            .molecules
            .into_iter()
            .map(|molecule| (molecule.name, molecule.sequence))
            .collect::<BTreeMap<_, _>>();
    let before = sources.clone();
    let mut tested = 0;
    for case in suite.cases {
        let Some(request) = case.target_request else {
            continue;
        };
        let inputs = case
            .available_sources
            .iter()
            .map(|id| {
                let molecule = sources[id].clone();
                PlanInput {
                    id: id.clone(),
                    revision: molecule.revision(),
                    molecule,
                }
            })
            .collect::<Vec<_>>();
        let report = intent::build(&inputs, &request, None).unwrap();
        assert_eq!(report.target.sequence, expected[&case.id], "{}", case.id);
        assert_eq!(
            Some(report.target.sequence.len()),
            case.expected_target_length
        );
        assert_eq!(report.target.topology, Topology::Circular);
        if request.fragments.iter().any(|row| row.input_id == "50005") {
            for label in ["ori", "AmpR"] {
                let original = sources["50005"]
                    .features
                    .iter()
                    .find(|f| f.label() == label)
                    .unwrap();
                let retained = report
                    .target
                    .features
                    .iter()
                    .find(|f| f.label() == label)
                    .unwrap();
                assert_eq!(
                    retained.location.extract(&report.target.sequence).unwrap(),
                    original
                        .location
                        .extract(&sources["50005"].sequence)
                        .unwrap(),
                    "{} must preserve {} across the rotated backbone",
                    case.id,
                    label
                );
            }
        }
        if matches!(
            case.id.as_str(),
            "swap-fluorophore" | "ignore-unused-sources"
        ) {
            let fusion = protein(&report.target, 922, 1714);
            assert_eq!(fusion.len(), 264);
            assert!(fusion.starts_with("MGVADLIKKFESISKEEGDPPVATMVSK"));
            assert!(fusion.ends_with('*'));
            assert_eq!(fusion.matches('*').count(), 1);
        }
        // An independent desired reference is never proof of a physical product.
        assert_eq!(
            report.target.metadata["assembly:intent:reference_only"],
            "true"
        );
        report.validate().unwrap();
        tested += 1;
    }
    assert_eq!(tested, 6);
    assert_eq!(sources, before);
}

fn protein(molecule: &Molecule, start: usize, end: usize) -> String {
    let sequence = Sequence::dna(&molecule.sequence.as_str()[start..end]).unwrap();
    translate(&sequence, &TranslationOptions::default())
        .unwrap()
        .protein
}

#[test]
fn archived_annotations_exercise_origin_frame_stop_and_label_ambiguities() {
    let (_, sources) = load();
    let puc = &sources["50005"];
    let ori = puc.features.iter().find(|f| f.label() == "ori").unwrap();
    assert_eq!(
        ori.location.spans(),
        vec![(2314, 2686, false), (0, 217, false)]
    );
    assert_eq!(ori.location.extract(&puc.sequence).unwrap().len(), 589);

    let lifeact = &sources["67302"];
    assert_eq!(protein(lifeact, 973, 994), "GDPPVAT");
    let fusion = protein(lifeact, 922, 1705);
    assert_eq!(fusion.len(), 261);
    assert!(fusion.starts_with("MGVADLIKKFESISKEEGDPPVATMVSK"));
    assert!(fusion.ends_with('*'));
    assert_eq!(fusion.matches('*').count(), 1);
    let kozak = lifeact
        .features
        .iter()
        .filter(|f| f.label() == "Kozak sequence")
        .map(|f| f.location.spans())
        .collect::<Vec<_>>();
    assert_eq!(
        kozak,
        vec![vec![(916, 926, false)], vec![(988, 998, false)]]
    );

    let green = &sources["54767"];
    assert!(protein(green, 618, 1338).ends_with('*'));
    let markers = green
        .features
        .iter()
        .filter(|f| f.kind == "CDS" && f.label() == "NeoR/KanR")
        .collect::<Vec<_>>();
    assert_eq!(markers.len(), 2);
    assert_eq!(markers[0].location, markers[1].location);
    assert!(green.features.iter().any(|f| f.label() == "AmpR promoter"));
    assert!(
        !green
            .features
            .iter()
            .any(|f| f.kind == "CDS" && f.label() == "AmpR")
    );
    let red = protein(&sources["54563"], 651, 1359);
    assert_eq!(red.len(), 236);
    assert!(!red.contains('*'));
}

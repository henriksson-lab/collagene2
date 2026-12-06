//! High-level requests remain reference intent until native workflow replay.
use collagene_core::{
    cloning::assembly::intent,
    formats::sequence::{import_fasta, import_genbank},
    planning::{
        construct::{self, ChosenMethod, Request},
        plan::{Operation, PlanInput},
        workflow::{AssessmentStatus, BuilderMethod},
    },
};
use collagene_model::{Feature, Location, Molecule, Sequence, Topology};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, fs, path::PathBuf};

fn source(seed: u64) -> PlanInput {
    let mut state = seed;
    let bases = (0..180)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize] as char
        })
        .collect::<String>();
    let molecule = Molecule::dna(format!("Source {seed}"), &bases, Topology::Circular).unwrap();
    PlanInput {
        id: seed.to_string(),
        revision: molecule.revision(),
        molecule,
    }
}
fn request(product: Value) -> Request {
    serde_json::from_value(json!({"name":"Planned construct","product":product})).unwrap()
}
fn part(source: &str, start: usize, end: usize) -> Value {
    json!({"kind":"source","source":source,"selection":{"kind":"range","start":start,"end":end}})
}
fn circle_matches(actual: &str, expected: &str) {
    assert_eq!(actual.len(), expected.len());
    assert!(
        format!("{expected}{expected}").contains(actual),
        "circular reference targets differ"
    );
}
fn feature(location: Location, label: &str) -> Feature {
    Feature {
        kind: "misc_feature".into(),
        location,
        qualifiers: vec![("label".into(), Some(label.into()))],
        needs_review: false,
    }
}

#[test]
fn construct_deletion_uses_one_inverse_pcr_and_independent_target() {
    let input = source(731);
    let report = construct::plan(
        std::slice::from_ref(&input),
        &request(
            json!({"kind":"edit","backbone":"731","region":{"kind":"range","start":40,"end":60}}),
        ),
    )
    .unwrap();
    assert!(matches!(report.method, ChosenMethod::InversePcr));
    assert!(matches!(
        report.resolved.workflow.builder.as_ref().unwrap().method,
        Some(BuilderMethod::Mutagenesis(_))
    ));
    assert_eq!(
        report
            .resolved
            .workflow
            .plan
            .steps
            .iter()
            .filter(|step| matches!(step, Operation::Pcr { .. }))
            .count(),
        1
    );
    let bases = input.molecule.sequence.as_str();
    circle_matches(
        report.target.sequence.as_str(),
        &format!("{}{}", &bases[..40], &bases[60..]),
    );
    assert_eq!(report.contributions.len(), 1);
    assert_eq!(
        (report.contributions[0].start, report.contributions[0].end),
        (60, 220)
    );
    assert_eq!(
        report.resolved.assessment.status,
        AssessmentStatus::MatchesBuilder
    );
    assert!(report.verification.is_some());
}

#[test]
fn construct_adjacent_backbone_rows_and_short_insertion_use_inverse_pcr() {
    let input = source(731);
    let report=construct::plan(std::slice::from_ref(&input),&request(json!({"kind":"assemble","circular":true,"parts":[part("731",0,40),{"kind":"literal","sequence":"GATTACA"},part("731",60,180)]}))).unwrap();
    assert!(matches!(report.method, ChosenMethod::InversePcr));
    let bases = input.molecule.sequence.as_str();
    circle_matches(
        report.target.sequence.as_str(),
        &format!("{}GATTACA{}", &bases[..40], &bases[60..]),
    );
    assert_eq!(report.resolved.workflow.components.len(), 1);
}

#[test]
fn construct_coalesces_adjacent_reverse_donor_rows() {
    let inputs = [source(731), source(879)];
    let mut left = part("879", 50, 100);
    left["reverse"] = json!(true);
    let mut right = part("879", 0, 50);
    right["reverse"] = json!(true);
    let report = construct::plan(
        &inputs,
        &request(json!({"kind":"assemble","circular":true,"parts":[part("731",0,180),left,right]})),
    )
    .unwrap();
    assert_eq!(report.resolved.workflow.components.len(), 2);
    assert_eq!(report.contributions[1].request_parts, vec![1, 2]);
    let reversed = Sequence::dna(&inputs[1].molecule.sequence.as_str()[..100])
        .unwrap()
        .reverse_complement()
        .unwrap();
    circle_matches(
        report.target.sequence.as_str(),
        &format!(
            "{}{}",
            inputs[0].molecule.sequence.as_str(),
            reversed.as_str()
        ),
    );
}

#[test]
fn construct_features_follow_strand_and_reject_ambiguous_splicing() {
    let mut input = source(731);
    input.molecule.features = vec![feature(
        Location::Complement(Box::new(Location::Join(vec![
            Location::range(150, 180),
            Location::range(0, 30),
        ]))),
        "across zero",
    )];
    input.revision = input.molecule.revision();
    let req = request(
        json!({"kind":"assemble","circular":false,"parts":[{"kind":"source","source":"731","selection":{"kind":"named_feature","label":"across zero"}}]}),
    );
    let expected = input.molecule.features[0]
        .location
        .extract(&input.molecule.sequence)
        .unwrap();
    let report = construct::plan(std::slice::from_ref(&input), &req).unwrap();
    assert_eq!(report.target.sequence.as_str(), expected.as_str());
    input
        .molecule
        .features
        .push(input.molecule.features[0].clone());
    input.revision = input.molecule.revision();
    assert!(
        construct::plan(std::slice::from_ref(&input), &req)
            .unwrap_err()
            .to_string()
            .contains("Several")
    );
    input.molecule.features.truncate(1);
    input.molecule.features[0].location =
        Location::Join(vec![Location::range(0, 30), Location::range(50, 80)]);
    input.revision = input.molecule.revision();
    assert!(
        construct::plan(&[input], &req)
            .unwrap_err()
            .to_string()
            .contains("separated")
    );
}

#[test]
fn construct_rejects_stale_sources_and_bounded_request_overflow() {
    let mut input = source(731);
    let req = request(
        json!({"kind":"edit","backbone":"731","region":{"kind":"range","start":40,"end":60}}),
    );
    input.revision = "0".repeat(64);
    assert!(
        construct::plan(&[input], &req)
            .unwrap_err()
            .to_string()
            .contains("revision")
    );
    assert!(serde_json::from_value::<Request>(json!({"name":"x","product":{"kind":"assemble","circular":false,"parts":[{"kind":"literal","sequence":"A".repeat(201)}]}})).is_err());
    assert!(serde_json::from_value::<Request>(json!({"name":"x","product":{"kind":"assemble","circular":false,"parts":vec![part("731",0,40);33]}})).is_err());
}

#[test]
fn construct_explicit_preparations_preserve_constraints() {
    let inputs = [source(731), source(879)];
    let mut digest = part("731", 0, 80);
    digest["preparation"] = json!({"kind":"digest","enzymes":["ecori"],"fragment_index":0});
    let report=construct::plan(&inputs,&request(json!({"kind":"assemble","circular":true,"parts":[digest,part("731",80,180),part("879",0,180)]}))).unwrap();
    assert_eq!(
        report.resolved.workflow.components.len(),
        3,
        "explicit preparation cannot be merged with an unconstrained PCR"
    );
    assert_ne!(
        report.resolved.assessment.status,
        AssessmentStatus::MatchesBuilder,
        "missing cut cannot produce verified digest material"
    );
    let mut saved = part("731", 0, 80);
    saved["preparation"] = json!({"kind":"saved_primers","forward":0,"reverse":1});
    assert!(
        construct::plan(
            &inputs,
            &request(json!({"kind":"assemble","circular":false,"parts":[saved]}))
        )
        .is_err(),
        "unavailable saved primers cannot be invented"
    );
}

#[test]
fn construct_reuses_exact_saved_primer_sequences() {
    let mut input = source(731);
    let forward = input.molecule.sequence.as_str()[..20].to_owned();
    let reverse = Sequence::dna(&input.molecule.sequence.as_str()[160..])
        .unwrap()
        .reverse_complement()
        .unwrap()
        .as_str()
        .to_owned();
    for (name, location, sequence) in [
        ("existing-f", Location::range(0, 20), forward),
        (
            "existing-r",
            Location::Complement(Box::new(Location::range(160, 180))),
            reverse,
        ),
    ] {
        let mut saved = feature(location, name);
        saved.kind = "primer_bind".into();
        saved
            .qualifiers
            .push(("oligo_sequence".into(), Some(sequence)));
        input.molecule.features.push(saved);
    }
    input.revision = input.molecule.revision();
    let mut annotation_only = input.clone();
    for feature in &mut annotation_only.molecule.features {
        feature
            .qualifiers
            .retain(|(key, _)| key != "oligo_sequence");
    }
    annotation_only.revision = annotation_only.molecule.revision();
    let mut selected = part("731", 0, 180);
    selected["preparation"] = json!({"kind":"saved_primers","forward":0,"reverse":1});
    let req = request(json!({"kind":"assemble","circular":false,"parts":[selected]}));
    assert!(
        construct::plan(&[annotation_only], &req)
            .unwrap_err()
            .to_string()
            .contains("only a primer binding site")
    );
    let report = construct::plan(&[input], &req).unwrap();
    assert_eq!(report.resolved.workflow.components.len(), 1);
    let Operation::Pcr {
        forward, reverse, ..
    } = &report.resolved.workflow.plan.steps[0]
    else {
        panic!("expected PCR from the selected saved primer pair")
    };
    assert_eq!(forward.name, "existing-f");
    assert_eq!(reverse.name, "existing-r");
    assert_eq!(
        report.resolved.assessment.status,
        AssessmentStatus::MatchesBuilder
    );
}

#[derive(Deserialize)]
struct Cases {
    sources: Vec<FixtureSource>,
    cases: Vec<Case>,
}
#[derive(Deserialize)]
struct FixtureSource {
    source: String,
    name: String,
}
#[derive(Deserialize)]
struct Case {
    id: String,
    available_sources: Vec<String>,
    target_request: Option<intent::Request>,
    expected_target_length: Option<usize>,
}
fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/ai_design/addgene")
}

#[test]
fn construct_real_addgene_targets_match_independent_fasta() {
    let suite: Cases =
        serde_json::from_slice(&fs::read(fixtures().join("cases.json")).unwrap()).unwrap();
    let sources = suite
        .sources
        .into_iter()
        .map(|row| {
            let mut molecule = import_genbank(
                &fs::read_to_string(fixtures().join(format!("addgene_{}.gb", row.source))).unwrap(),
            )
            .unwrap()
            .molecules
            .remove(0);
            molecule.name = row.name;
            (row.source, molecule)
        })
        .collect::<BTreeMap<_, _>>();
    let expected =
        import_fasta(&fs::read_to_string(fixtures().join("expected_targets.fasta")).unwrap())
            .unwrap()
            .molecules
            .into_iter()
            .map(|m| (m.name, m.sequence))
            .collect::<BTreeMap<_, _>>();
    let mut count = 0;
    for case in suite.cases {
        let Some(target) = case.target_request else {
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
        let parts = target
            .fragments
            .into_iter()
            .map(|row| {
                let intent::Selector::ReferenceRange {
                    start,
                    end,
                    reverse,
                } = row.selector
                else {
                    panic!("fixture must declare reference ranges")
                };
                let mut value = part(&row.input_id, start, end);
                value["reverse"] = json!(reverse);
                value
            })
            .collect::<Vec<_>>();
        let req = if case.id == "delete-lifeact" {
            request(
                json!({"kind":"edit","backbone":"67302","region":{"kind":"range","start":922,"end":994}}),
            )
        } else {
            request(json!({"kind":"assemble","circular":true,"parts":parts}))
        };
        let report = construct::plan(&inputs, &req).unwrap_or_else(|e| panic!("{}: {e}", case.id));
        assert_eq!(
            Some(report.target.sequence.len()),
            case.expected_target_length,
            "{}",
            case.id
        );
        circle_matches(report.target.sequence.as_str(), expected[&case.id].as_str());
        if case.id == "delete-lifeact" {
            assert!(matches!(report.method, ChosenMethod::InversePcr));
            assert_eq!(report.resolved.workflow.components.len(), 1);
        }
        if case.id == "four-required-donors" {
            assert_eq!(report.used_sources.len(), 4);
        }
        if case.id == "ignore-unused-sources" {
            assert_eq!(report.used_sources.len(), 2);
        }
        // Sequence target checks remain independent of primer-specificity failures.
        if report.resolved.assessment.status == AssessmentStatus::MatchesBuilder {
            assert!(report.verification.is_some());
        }
        count += 1;
    }
    assert_eq!(count, 6);
}

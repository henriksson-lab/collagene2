use super::*;
use crate::planning::combinatorial::{
    Bin, ChoiceSelection, Method, SelectedConstruct, TargetDeclaration,
};
use collagene_model::Molecule;

fn fixture() -> (Workspace, Design) {
    let workspace = Workspace::from_documents(
        "source library",
        vec![
            Molecule::dna("independent stock", "ATGCAA", Topology::Linear).unwrap(),
            Molecule::dna("independent stock", "ATGCAA", Topology::Linear).unwrap(),
            Molecule::dna("independent intended target", "CCGGTT", Topology::Linear).unwrap(),
        ],
        0,
    )
    .unwrap();
    let choices = workspace
        .documents
        .iter()
        .take(2)
        .enumerate()
        .map(|(i, d)| Choice {
            id: format!("choice-{i}"),
            label: format!("source {i}"),
            source: EventBinding {
                document_id: d.id.clone(),
                event_id: d.head_event.clone().unwrap(),
                revision: d.head.clone(),
            },
            anneal_bottom: None,
            selector: Selector::ReferenceRange {
                start: 0,
                end: 6,
                reverse: false,
            },
            preparation_reverse: false,
            preparation: None,
            treatment: None,
            generation: None,
        })
        .collect::<Vec<_>>();
    let design = Design {
        id: "library".into(),
        name: "correlated source library".into(),
        circular: false,
        bins: ["left", "right"]
            .into_iter()
            .map(|bin| Bin {
                id: bin.into(),
                label: bin.into(),
                choices: choices
                    .iter()
                    .enumerate()
                    .map(|(i, c)| {
                        let mut choice = c.clone();
                        choice.id = format!("{bin}-choice-{i}");
                        choice
                    })
                    .collect(),
            })
            .collect(),
        method: Method::Ligation {
            allow_nicked: false,
        },
        material_bindings: vec![],
    };
    (workspace, design)
}
fn ids() -> Ids {
    Ids {
        namespace: "https://example.org/native-export/".into(),
    }
}
fn matrix(workspace: &Workspace, design: Design) -> SelectedMatrix {
    let document = &workspace.documents[2];
    let target = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    SelectedMatrix {
        design,
        constructs: (0..2)
            .map(|i| SelectedConstruct {
                id: format!("row-{i}"),
                name: format!("tuple {i}"),
                standard: None,
                overrides: None,
                choices: ["left", "right"]
                    .into_iter()
                    .map(|bin| ChoiceSelection {
                        bin_id: bin.into(),
                        choice_id: format!("{bin}-choice-{i}"),
                    })
                    .collect(),
                target: TargetDeclaration::Existing(target.clone()),
            })
            .collect(),
    }
}
#[test]
fn equal_dna_independent_events_remain_distinct_and_cartesian_design_is_compact() {
    let (workspace, design) = fixture();
    assert_eq!(
        design.bins[0].choices[0].source.revision,
        design.bins[0].choices[1].source.revision
    );
    let export = export_design(&workspace, &design, &ids()).unwrap();
    export
        .validate_binding(&design_revision(&workspace, &design, &ids()).unwrap())
        .unwrap();
    assert_eq!(export.derivations.len(), 1);
    assert_eq!(export.source_events.len(), 2);
    let document = exchange::import(&export.bytes).unwrap();
    let Kind::CombinatorialDerivation(derivation) =
        &document.objects()[&export.derivations[0]].kind
    else {
        panic!()
    };
    assert_eq!(derivation.variables.len(), 2);
    for variable in &derivation.variables {
        let Kind::VariableFeature(v) = &document.objects()[variable].kind else {
            panic!()
        };
        assert_eq!(v.variants.len(), 2);
    }
    assert!(
        !document
            .objects()
            .values()
            .any(|o| matches!(o.kind, Kind::Implementation(_)))
    );
    let activity = document
        .objects()
        .values()
        .find_map(|o| {
            if let Kind::Activity(a) = &o.kind {
                Some(a)
            } else {
                None
            }
        })
        .unwrap();
    assert_eq!(activity.used.len(), 2);
}
#[test]
fn selected_correlation_exports_only_the_two_authored_tuples() {
    let (workspace, design) = fixture();
    let selected = matrix(&workspace, design);
    let export = export_selected(&workspace, &selected, &ids()).unwrap();
    assert_eq!(export.derivations.len(), 2);
    let document = exchange::import(&export.bytes).unwrap();
    assert_eq!(export.source_events.len(), 2);
    assert!(
        !document
            .objects()
            .values()
            .any(|o| matches!(&o.kind,Kind::Sequence(s) if s.elements.as_deref()==Some("CCGGTT")))
    );
    for (index, id) in export.derivations.iter().enumerate() {
        let Kind::CombinatorialDerivation(d) = &document.objects()[id.as_str()].kind else {
            panic!()
        };
        let tuple = d
            .variables
            .iter()
            .map(|v| {
                let Kind::VariableFeature(v) = &document.objects()[v].kind else {
                    panic!()
                };
                assert_eq!(v.variants.len(), 1);
                v.variants[0].clone()
            })
            .collect::<Vec<_>>();
        assert!(tuple[0].ends_with(&format!("choice/0/{index}")));
        assert!(tuple[1].ends_with(&format!("choice/1/{index}")));
    }
}
#[test]
fn stale_sources_and_unrepresented_preparation_refuse_before_export() {
    let (workspace, mut design) = fixture();
    design.bins[0].choices[0].source.event_id = "missing-event".into();
    assert!(export_design(&workspace, &design, &ids()).is_err());
    let (workspace, mut design) = fixture();
    design.bins[0].choices[0].generation = Some(Default::default());
    assert!(export_design(&workspace, &design, &ids()).is_err());
    let mut selected = matrix(&workspace, design);
    selected.constructs[0].overrides = Some(crate::planning::combinatorial::ConstructOverrides {
        preparations: vec![],
        method: None,
        circular: None,
    });
    assert!(export_selected(&workspace, &selected, &ids()).is_err());
}
#[test]
fn reversed_wrapped_reference_interval_keeps_actual_source_locations() {
    let workspace = Workspace::from_documents(
        "circle",
        vec![Molecule::dna("circle", "AAAACCCC", Topology::Circular).unwrap()],
        0,
    )
    .unwrap();
    let (_, mut design) = fixture();
    design.bins.truncate(1);
    design.bins[0].choices.truncate(1);
    let d = &workspace.documents[0];
    let choice = &mut design.bins[0].choices[0];
    choice.source = EventBinding {
        document_id: d.id.clone(),
        event_id: d.head_event.clone().unwrap(),
        revision: d.head.clone(),
    };
    choice.selector = Selector::ReferenceRange {
        start: 6,
        end: 10,
        reverse: true,
    };
    let export = export_design(&workspace, &design, &ids()).unwrap();
    let document = exchange::import(&export.bytes).unwrap();
    let id = format!(
        "https://example.org/native-export/design/{}/choice/0/0/sequence",
        export.context_revision
    );
    let Kind::Sequence(s) = &document.objects()[id.as_str()].kind else {
        panic!()
    };
    assert_eq!(s.elements.as_deref(), Some("TTGG"));
    let source = format!(
        "https://example.org/native-export/design/{}/choice/0/0/source",
        export.context_revision
    );
    let Kind::Feature(f) = &document.objects()[&source].kind else {
        panic!()
    };
    let FeatureKind::SubComponent {
        source_locations, ..
    } = &f.kind
    else {
        panic!()
    };
    assert_eq!(source_locations.len(), 2);
    let Kind::Location(first) = &document.objects()[&source_locations[0]].kind else {
        panic!()
    };
    assert_eq!(first.kind, LocationKind::Range { start: 7, end: 8 });
}
#[test]
fn physical_implementation_is_an_explicit_unverified_retained_event_claim() {
    let (workspace, design) = fixture();
    let mut claim = PhysicalImplementationClaim {
        event: design.bins[0].choices[0].source.clone(),
        statement: String::new(),
    };
    assert!(export_implementation(&workspace, &claim, &ids()).is_err());
    claim.statement = "User declares this retained reference describes the sample.".into();
    let export = export_implementation(&workspace, &claim, &ids()).unwrap();
    let document = exchange::import(&export.bytes).unwrap();
    let object = document
        .objects()
        .values()
        .find(|o| matches!(o.kind, Kind::Implementation(_)))
        .unwrap();
    assert!(
        object
            .identity
            .description
            .as_ref()
            .unwrap()
            .contains("unverified")
    );
    let Kind::Implementation(i) = &object.kind else {
        panic!()
    };
    assert!(i.built.is_some());
    assert!(!export.issues.is_empty());
}

#[test]
fn neutral_whole_reference_overrides_preserve_declared_reverse_and_per_row_topology() {
    use crate::planning::combinatorial::{ConstructOverrides, PreparationOverride};
    let (workspace, mut design) = fixture();
    design.bins[0].choices[0].selector = Selector::ReferenceRange {
        start: 0,
        end: 6,
        reverse: true,
    };
    design.bins[0].choices[0].preparation_reverse = true;
    let mut selected = matrix(&workspace, design);
    selected.constructs[0].overrides = Some(ConstructOverrides {
        preparations: ["left", "right"]
            .into_iter()
            .map(|bin| PreparationOverride {
                bin_id: bin.into(),
                preparation_reverse: bin == "left",
                preparation: Some(Preparation::WholeLinear),
                treatment: None,
                generation: None,
            })
            .collect(),
        method: Some(Method::Ligation {
            allow_nicked: false,
        }),
        circular: Some(true),
    });
    let export = export_selected(&workspace, &selected, &ids()).unwrap();
    let document = exchange::import(&export.bytes).unwrap();
    let Kind::CombinatorialDerivation(first) = &document.objects()[&export.derivations[0]].kind
    else {
        panic!()
    };
    let Kind::Component(template) = &document.objects()[&first.template].kind else {
        panic!()
    };
    assert!(template.types.iter().any(|v| v == CIRCULAR));
    let Kind::VariableFeature(v) = &document.objects()[&first.variables[0]].kind else {
        panic!()
    };
    let Kind::Component(c) = &document.objects()[&v.variants[0]].kind else {
        panic!()
    };
    let Kind::Sequence(s) = &document.objects()[&c.sequences[0]].kind else {
        panic!()
    };
    assert_eq!(s.elements.as_deref(), Some("TTGCAT"));
    assert!(document.objects().values().any(|o| {
        matches!(o.kind, Kind::Plan)
            && o.identity
                .description
                .as_ref()
                .is_some_and(|v| v.contains("Assembly method") && v.contains("independent targets"))
    }));
    let mut tampered = export.clone();
    tampered.bytes.push(b' ');
    assert!(tampered.validate_binding(&export.context_revision).is_err());
}

fn raw_worker(request: &crate::protocol::request::Request) -> Vec<u8> {
    let payload = postcard::to_allocvec(request).unwrap();
    let mut bytes = b"CGQ\0".to_vec();
    bytes.extend_from_slice(&crate::protocol::schema::WORKER_SCHEMA_VERSION.to_le_bytes());
    bytes.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    bytes.extend_from_slice(blake3::hash(&payload).as_bytes());
    bytes.extend(payload);
    bytes
}
#[test]
fn source_bound_sbol_export_crosses_stateless_and_session_binary_routes() {
    use crate::protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult},
        session::AnalysisSession,
    };
    let (workspace, design) = fixture();
    let matrix = matrix(&workspace, design);
    let context = selected_revision(&workspace, &matrix, &ids()).unwrap();
    let request = Request {
        id: 712,
        revision: context.clone(),
        job: AnalysisJob::ExportSbolSelectedLibrary {
            workspace,
            matrix,
            ids: ids(),
        },
    };
    let bytes = request.encode().unwrap();
    let mut session = AnalysisSession::default();
    for encoded in [
        process_request(&bytes).unwrap(),
        session.process_request(&bytes).unwrap(),
    ] {
        let response = Response::decode(&encoded).unwrap();
        assert_eq!(response.id, 712);
        let AnalysisResult::SbolNativeExport(export) = response.result else {
            panic!()
        };
        export.validate_binding(&context).unwrap();
        assert_eq!(export.derivations.len(), 2);
        assert_eq!(export.source_events.len(), 2);
    }
    let mut stale = request.clone();
    stale.revision = "0".repeat(64);
    assert!(
        stale
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
    );
    assert!(process_request(&raw_worker(&stale)).is_err());
    let mut wrong = request;
    let AnalysisJob::ExportSbolSelectedLibrary { matrix, .. } = &mut wrong.job else {
        panic!()
    };
    matrix.design.bins[0].choices[0].source.revision = "0".repeat(64);
    assert!(
        wrong
            .encode()
            .and_then(|bytes| crate::protocol::execution::process_request(&bytes))
            .is_err()
            || process_request(&raw_worker(&wrong)).is_err()
    );
    let AnalysisJob::ExportSbolSelectedLibrary {
        workspace,
        matrix,
        ids,
    } = &wrong.job
    else {
        panic!()
    };
    wrong.revision = selected_revision(workspace, matrix, ids).unwrap();
    assert!(process_request(&wrong.encode().unwrap()).is_err());
    let mut old = bytes;
    let version = crate::protocol::schema::WORKER_SCHEMA_VERSION - 1;
    old[4..6].copy_from_slice(&version.to_le_bytes());
    assert!(process_request(&old).is_err());
}

#[test]
fn full_circle_sources_keep_topology_and_restricted_evidence_cannot_disappear() {
    let circle = Molecule::dna("circle", "AAAACCCC", Topology::Circular).unwrap();
    let frame = Workspace::from_documents("circle", vec![circle.clone()], 0).unwrap();
    let (_, mut design) = fixture();
    design.bins.truncate(1);
    design.bins[0].choices.truncate(1);
    let document = &frame.documents[0];
    let choice = &mut design.bins[0].choices[0];
    choice.source = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    choice.selector = Selector::ReferenceRange {
        start: 0,
        end: 8,
        reverse: false,
    };
    let export = export_design(&frame, &design, &ids()).unwrap();
    let graph = exchange::import(&export.bytes).unwrap();
    let Kind::CombinatorialDerivation(d) = &graph.objects()[&export.derivations[0]].kind else {
        panic!()
    };
    let Kind::VariableFeature(v) = &graph.objects()[&d.variables[0]].kind else {
        panic!()
    };
    let Kind::Component(c) = &graph.objects()[&v.variants[0]].kind else {
        panic!()
    };
    assert!(c.types.iter().any(|t| t == CIRCULAR));
    let mut restricted = circle;
    restricted.metadata.insert(
        "topo:physical_graph_required".into(),
        "retained physical evidence".into(),
    );
    let frame = Workspace::from_documents("restricted", vec![restricted], 0).unwrap();
    let document = &frame.documents[0];
    design.bins[0].choices[0].source = EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    };
    assert!(export_design(&frame, &design, &ids()).is_err());
    let (workspace, design) = fixture();
    let mut selected = matrix(&workspace, design);
    let TargetDeclaration::Existing(event) = &mut selected.constructs[0].target else {
        panic!()
    };
    event.revision = "0".repeat(64);
    assert!(selected_revision(&workspace, &selected, &ids()).is_err());
}

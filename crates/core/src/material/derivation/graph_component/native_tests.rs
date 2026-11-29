use super::*;
use crate::{
    cloning::topo,
    documents::workspace::Workspace,
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
    verification::{
        ancestry::{ProjectionKind, SourceHandle},
        engine,
    },
};
use collagene_model::{Molecule, Topology};
const DNA: &str = "AGTCGCAT";
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn graph(workspace: &Workspace, pcr: bool) -> graph_history::PreparedCapture {
    let material = if pcr {
        topo::MaterialRecipe::ExactPcr {
            material_id: "Full-length template copy".into(),
            template_role: "template".into(),
            forward: Primer::new("F", "AGTC", "").unwrap(),
            reverse: Primer::new("R", "ATGC", "").unwrap(),
            tail: None,
        }
    } else {
        topo::MaterialRecipe::Prepared {
            declaration_id: "Explicit original paired contour".into(),
            assumption: "Complete OH/OH duplex under an explicit reference preparation hypothesis; internal modifications unknown".into(),
            strands: ["template", "bottom"].into_iter().map(|role| topo::PreparedStrand {
                id: role.into(), segments: vec![topo::SourceInterval {source_role: role.into(), start: 0, length: DNA.len(), reverse: false}],
                five_prime: topo::physical::FivePrime::Hydroxyl,
                three_prime: topo::physical::ThreePrime::Hydroxyl,
            }).collect(),
            pairing: vec![topo::physical::PairSpan {strand_a: 0, start_a: 0, strand_b: 1, start_b: 0, length: DNA.len()}],
        }
    };
    graph_history::prepare_capture(
        workspace,
        &graph_history::CaptureRequest {
            name: if pcr {
                "Synthesized graph"
            } else {
                "Unchanged graph"
            }
            .into(),
            bindings: if pcr {
                vec![graph_history::SourceBinding {
                    role: "template".into(),
                    event: event(workspace, 0),
                    origin: None,
                }]
            } else {
                ["template", "bottom"]
                    .into_iter()
                    .enumerate()
                    .map(|(index, role)| graph_history::SourceBinding {
                        role: role.into(),
                        event: event(workspace, index),
                        origin: None,
                    })
                    .collect()
            },
            request: topo::Request {
                recipe: topo::GenerationRecipe {
                    schema_version: 1,
                    materials: vec![material],
                },
                steps: vec![],
                engine_limits: Default::default(),
                projection_options: Default::default(),
            },
        },
    )
    .unwrap()
}
fn selected(workspace: &Workspace, graph: &graph_history::Selection) -> projection::Selection {
    let inspection = graph_history::inspect(workspace, graph).unwrap();
    let map = inspection.report.preparation.maps.iter().find(|map| {
        matches!(&map.origin, topo::Origin::ReferenceCorrespondence(interval) if interval.source_role == "template")
            || matches!(&map.origin, topo::Origin::ExactPcrCopy {template_role, reverse: false, ..} if template_role == "template")
    }).unwrap();
    let call = topo::physical::Call {
        strand: map.strand,
        index: map.strand_start,
    };
    let candidates = inspection
        .report
        .physical
        .product
        .components
        .iter()
        .enumerate()
        .filter(|(_, component)| {
            component.chains.iter().any(|chain| {
                inspection.report.physical.product.chains[*chain]
                    .sources
                    .iter()
                    .any(|range| {
                        range.source_strand == call.strand
                            && range.start <= call.index
                            && call.index < range.end
                    })
            })
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    assert_eq!(candidates.len(), 1);
    projection::Selection {
        source_batch_revision: inspection.report.physical.batch_revision,
        component: candidates[0],
        reference_seed: call,
    }
}
#[test]
fn graph_derived_event_keeps_unchanged_alias_but_not_equal_unknown_state_full_length_pcr_copy() {
    let top = Molecule::dna("Template", DNA, Topology::Linear).unwrap();
    let bottom = Molecule::dna(
        "Bottom",
        top.sequence.reverse_complement().unwrap().as_str(),
        Topology::Linear,
    )
    .unwrap();
    let original = Workspace::from_documents("Actual source events", vec![top, bottom], 0).unwrap();
    let retained = graph(&original, false);
    let synthesized = graph(&retained.workspace, true);
    let workspace = synthesized.workspace;
    let mut states = vec![];
    for (is_pcr, graph) in [
        (false, retained.receipt.selection),
        (true, synthesized.receipt.selection),
    ] {
        let selection = selected(&workspace, &graph);
        let installed = prepare_install(
            &workspace,
            &Request {
                sources: vec![],
                derivation: Derivation::from_topo_graph(
                    &workspace,
                    &graph,
                    selection,
                    Default::default(),
                )
                .unwrap(),
                name: if is_pcr {
                    "Saved synthesized component"
                } else {
                    "Saved unchanged component"
                }
                .into(),
                save_primers: false,
            },
        )
        .unwrap();
        let product = installed.receipt.product;
        let source = installed
            .workspace
            .head(&product.document_id)
            .unwrap()
            .clone();
        let target = Molecule::dna("Independent target", DNA, Topology::Linear).unwrap();
        let plan = DesignPlan {
            name: "Actual derived presentation".into(),
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "stock".into(),
                revision: source.revision(),
                molecule: source,
            }],
            steps: vec![Operation::ReconstructMaterial {
                template: Source::Input("stock".into()),
                origin: capsule(&installed.workspace, &product).unwrap(),
            }],
            standard: None,
        };
        let evaluation = engine::verify_with_ancestry(&plan, &target);
        assert!(
            evaluation.report.product(0).is_some(),
            "{:?}",
            evaluation.report.findings
        );
        states.push(
            evaluation.tracked[0]
                .as_ref()
                .unwrap()
                .state_revision()
                .unwrap(),
        );
        let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
        let consumer = trace.step(0).unwrap().final_snapshot();
        let root = trace.sources().find(|(_, identity)| matches!(&identity.source, SourceHandle::TopoRole(role) if role == "template")).unwrap().0;
        let mut lookup = trace.lookup_session();
        let calls = lookup.at(0, 2, None).unwrap();
        assert!(calls.complete);
        assert!(calls.origins.iter().any(|origin| origin.position == 2 && matches!(&origin.source.source, SourceHandle::TopoRole(role) if role == "template")));
        let has_synthesis = calls
            .origins
            .iter()
            .flat_map(|origin| &origin.path)
            .any(|hop| hop.kind == ProjectionKind::TemplateSynthesis);
        assert_eq!(
            has_synthesis, is_pcr,
            "Actual copied-template calls retain useful sequence ancestry AND their synthesis kind"
        );
        let mut work = 0usize;
        let aliases = trace
            .unchanged_presentation_alias(consumer, root, &product, |amount| {
                work += amount;
                Ok(())
            })
            .unwrap();
        assert_eq!(aliases, !is_pcr);
        assert!(work > 0);
    }
    assert_eq!(
        states[0], states[1],
        "Conservative bridge state equality cannot turn synthesis into identity"
    );
}

#[test]
fn graph_component_subtree_uses_existing_pcr_ledger_and_restores_scope_without_refund() {
    let top = Molecule::dna("Template", DNA, Topology::Linear).unwrap();
    let bottom = Molecule::dna(
        "Bottom",
        top.sequence.reverse_complement().unwrap().as_str(),
        Topology::Linear,
    )
    .unwrap();
    let original = Workspace::from_documents("Shared actual work", vec![top, bottom], 0).unwrap();
    let graph = graph(&original, true);
    let selection = selected(&graph.workspace, &graph.receipt.selection);
    let request = Request {
        sources: vec![],
        derivation: Derivation::from_topo_graph(
            &graph.workspace,
            &graph.receipt.selection,
            selection.clone(),
            Default::default(),
        )
        .unwrap(),
        name: "Bounded source".into(),
        save_primers: false,
    };
    let context = revision(&graph.workspace, &request).unwrap();
    let mut cleavage = modified_duplex::CleavageBudget::new(100_000).unwrap();
    let mut replay = verification::replay_budget::ReplayBudget::plan_local(&mut cleavage);
    replay.pcr = analysis::ExactSearchBudget::new(2).unwrap();
    assert!(!replay.is_shared_job());
    let result = fresh_observed(&[], &request, &context, &mut None, &mut replay);
    assert_eq!(
        replay.pcr.used(),
        2,
        "native exact-search ledger: {result:?}"
    );
    assert!(
        !replay.is_shared_job(),
        "the caller's policy must be restored"
    );
    // ExactSearchBudget refuses unsearched work as Unsupported. TooLarge is
    // reserved for structural/resource admission; it is not this owner's error.
    assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
    let result = fresh_observed(&[], &request, &context, &mut None, &mut replay);
    assert_eq!(
        replay.pcr.used(),
        2,
        "native exact-search ledger: {result:?}"
    );
    assert!(
        !replay.is_shared_job(),
        "the caller's policy must be restored"
    );
    // ExactSearchBudget refuses unsearched work as Unsupported. TooLarge is
    // reserved for structural/resource admission; it is not this owner's error.
    assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");

    // A semantic failure after native template copying still consumes the same
    // actual search work. The next invocation does not receive a new allowance.
    let mut cleavage = modified_duplex::CleavageBudget::new(100_000).unwrap();
    let mut replay = verification::replay_budget::ReplayBudget::plan_local(&mut cleavage);
    replay.pcr = analysis::ExactSearchBudget::new(100_000).unwrap();
    let mut stale = request.clone();
    if let Derivation::TopoGraphComponent { selection, .. } = &mut stale.derivation {
        selection.source_batch_revision = "0".repeat(64);
    }
    assert!(fresh_observed(&[], &stale, &context, &mut None, &mut replay).is_err());
    let after_failure = replay.pcr.used();
    assert!(after_failure > 0);
    assert!(!replay.is_shared_job());
    fresh_observed(&[], &request, &context, &mut None, &mut replay).unwrap();
    assert!(replay.pcr.used() > after_failure);
    assert!(!replay.is_shared_job());
}

#[test]
fn graph_component_saved_digest_subtree_exhausts_the_same_cleavage_ledger() {
    let source = Molecule::dna("Original template", DNA, Topology::Linear).unwrap();
    let workspace =
        Workspace::from_documents("Actual saved digest input", vec![source], 0).unwrap();
    let catalog = catalog_digest::builtin_catalog().unwrap();
    let selection = catalog_digest::select(&catalog, &["ecorv".into()]).unwrap();
    let digest = prepare_install(
        &workspace,
        &Request {
            sources: vec![BoundSource {
                role: SourceRole::Template,
                event: event(&workspace, 0),
                origin: SourceOrigin::OriginalReference,
            }],
            derivation: Derivation::CatalogDigest {
                selection,
                options: InspectionOptions::default(),
                conditions: None,
                fragment_index: 0,
            },
            name: "Exact no-site digest source".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let product = digest.receipt.product;
    let captured = graph_history::prepare_capture(
        &digest.workspace,
        &graph_history::CaptureRequest {
            name: "PCR from exact saved digest".into(),
            bindings: vec![graph_history::SourceBinding {
                role: "template".into(),
                event: product.clone(),
                origin: Some(MaterialOrigin::Derived(
                    capsule(&digest.workspace, &product).unwrap(),
                )),
            }],
            request: topo::Request {
                recipe: topo::GenerationRecipe {
                    schema_version: 1,
                    materials: vec![topo::MaterialRecipe::ExactPcr {
                        material_id: "Full saved-template copy".into(),
                        template_role: "template".into(),
                        forward: Primer::new("F", "AGTC", "").unwrap(),
                        reverse: Primer::new("R", "ATGC", "").unwrap(),
                        tail: None,
                    }],
                },
                steps: vec![],
                engine_limits: Default::default(),
                projection_options: Default::default(),
            },
        },
    )
    .unwrap();
    let selection = selected(&captured.workspace, &captured.receipt.selection);
    let request = Request {
        sources: vec![],
        derivation: Derivation::from_topo_graph(
            &captured.workspace,
            &captured.receipt.selection,
            selection,
            Default::default(),
        )
        .unwrap(),
        name: "Graph component with bounded inherited digest".into(),
        save_primers: false,
    };
    let context = revision(&captured.workspace, &request).unwrap();
    let mut cleavage = modified_duplex::CleavageBudget::new(1).unwrap();
    let mut replay = verification::replay_budget::ReplayBudget::plan_local(&mut cleavage);
    let result = fresh_observed(&[], &request, &context, &mut None, &mut replay);
    assert_eq!(
        replay.cleavage.used(),
        1,
        "native cleavage ledger: {result:?}"
    );
    assert_eq!(replay.cleavage.remaining(), 0);
    assert!(
        !replay.is_shared_job(),
        "the caller's policy must be restored"
    );
    // Bounded physical cleavage cannot establish a reusable fragment. Its
    // failed scan still charges the actual enclosing cleavage ledger.
    assert!(matches!(result, Err(Error::Unsupported(_))), "{result:?}");
    let repeated = fresh_observed(&[], &request, &context, &mut None, &mut replay);
    assert_eq!(replay.cleavage.used(), 1, "no refund/reset: {repeated:?}");
    assert_eq!(replay.cleavage.remaining(), 0);
    assert!(!replay.is_shared_job());
    // The inspection owner represents the exhausted physical digest as
    // undetermined products. Reusable-material reconstruction therefore stays
    // Unsupported on retry, with the SAME exhausted ledger and restored scope.
    assert!(
        matches!(repeated, Err(Error::Unsupported(_))),
        "{repeated:?}"
    );
}

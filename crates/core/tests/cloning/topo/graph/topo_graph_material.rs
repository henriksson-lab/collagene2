//! Selected native graph geometry, never equal DNA or a documentary report,
//! establishes a fresh target-free Derived source.
use collagene_core::{
    chemistry::{self, Strand},
    cloning::{
        restriction::{catalog, inspection::InspectionOptions},
        topo::{graph_history as g, physical as p},
    },
    documents::workspace::Workspace,
    material::{derivation as d, run::MaterialOrigin},
    sequence::analysis::Primer,
};
use collagene_model::Error;

#[path = "../../../common/topo_component.rs"]
mod literal;
use literal::{DNA, event, fixture, reopen};

fn graph_request(
    w: &Workspace,
    graph: &g::Selection,
    selection: &p::projection::Selection,
) -> d::Request {
    d::Request {
        sources: vec![],
        derivation: d::Derivation::from_topo_graph(
            w,
            graph,
            selection.clone(),
            p::projection::Options::default(),
        )
        .unwrap(),
        name: "Chosen graph component".into(),
        save_primers: false,
    }
}
#[test]
fn saved_reopened_graph_component_derives_exact_annotation_geometry_then_pcr_and_digest() {
    let (w, graph, selection) = fixture();
    let request = graph_request(&w, &graph, &selection);
    let expected = d::Derivation::topo_graph_install_revision(
        &w,
        &graph,
        &selection,
        &p::projection::Options::default(),
        &request.name,
    )
    .unwrap();
    assert_eq!(d::revision(&w, &request).unwrap(), expected);
    let installed = d::prepare_install(&w, &request).unwrap();
    let w = reopen(&installed.workspace);
    let product = installed.receipt.product;
    let fresh = d::reconstruct(&w, &product).unwrap();
    assert_eq!(fresh.reference().sequence.as_str(), DNA);
    assert!(
        fresh
            .reference()
            .features
            .iter()
            .any(|feature| feature.label() == "Selected annotation")
    );
    assert!(
        !fresh
            .reference()
            .features
            .iter()
            .any(|feature| feature.label() == "Unselected annotation")
    );
    assert_eq!(
        fresh.tracked().duplex.left.five_prime,
        chemistry::FivePrime::Phosphate
    );
    assert_eq!(
        fresh.tracked().duplex.right.five_prime,
        chemistry::FivePrime::Phosphate
    );
    assert!(fresh.tracked().duplex.nicks.is_empty());
    let record_event = w
        .history
        .iter()
        .find(|entry| entry.id == product.event_id)
        .unwrap();
    assert_eq!(
        record_event.parents.len(),
        4,
        "whole graph source dependencies remain; component choice is not isolation"
    );
    let route = collagene_core::material::route::project(
        &w,
        &collagene_core::material::route::Request {
            root: collagene_core::material::run::MaterialSelection::Derived(product.clone()),
            limits: Default::default(),
        },
    )
    .unwrap();
    assert!(route.complete);
    assert!(!route.fresh_assessment_performed);
    assert!(route.edges.iter().any(|edge| matches!(&edge.relation, collagene_core::material::route::Relation::GraphComponent {component, reference_seed} if *component == selection.component && *reference_seed == selection.reference_seed)));
    assert!(route.nodes.iter().any(|node| matches!(&node.identity, collagene_core::material::route::Identity::SavedGraph {selection} if selection == &graph)));
    let origin = d::SourceOrigin::Saved(MaterialOrigin::Derived(d::capsule(&w, &product).unwrap()));
    let forward = Primer::new("F", "ACGTTAGA", "").unwrap();
    let reverse = Primer::new("R", "GCTAGCAT", "").unwrap();
    let mut previews =
        d::pcr::preview_pcr(fresh.reference(), &origin, &forward, &reverse, Strand::Top).unwrap();
    assert_eq!(previews.len(), 1);
    let preview = previews.remove(0);
    let pcr = d::prepare_install(
        &w,
        &d::Request {
            sources: vec![d::BoundSource {
                role: d::SourceRole::Template,
                event: product,
                origin,
            }],
            derivation: d::Derivation::ExactPcr {
                forward,
                reverse,
                template_strand: Strand::Top,
                selection: d::PcrSelection {
                    selected_index: 0,
                    expected_preview_revision: preview.molecule.revision(),
                    geometry: preview.geometry,
                },
            },
            name: "PCR of saved graph-derived source".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let w = reopen(&pcr.workspace);
    let pcr_event = pcr.receipt.product;
    let pcr_fresh = d::reconstruct(&w, &pcr_event).unwrap();
    assert_eq!(pcr_fresh.reference().sequence.as_str(), DNA);
    assert_eq!(
        pcr_fresh.tracked().duplex.left.five_prime,
        chemistry::FivePrime::Hydroxyl
    );
    let catalog = catalog::builtin_catalog().unwrap();
    let selection = catalog::select(&catalog, &["ecorv".into()]).unwrap();
    let digest = d::prepare_install(
        &w,
        &d::Request {
            sources: vec![d::BoundSource {
                role: d::SourceRole::Template,
                event: pcr_event.clone(),
                origin: d::SourceOrigin::Saved(MaterialOrigin::Derived(
                    d::capsule(&w, &pcr_event).unwrap(),
                )),
            }],
            derivation: d::Derivation::CatalogDigest {
                selection,
                options: InspectionOptions::default(),
                conditions: None,
                fragment_index: 0,
            },
            name: "EcoRV fragment".into(),
            save_primers: false,
        },
    )
    .unwrap();
    let w = reopen(&digest.workspace);
    let fragment = d::reconstruct(&w, &digest.receipt.product).unwrap();
    assert_eq!(fragment.reference().sequence.as_str(), "ACGTTAGAT");
}

#[test]
fn graph_component_stale_state_out_of_component_seed_and_outer_template_are_refused() {
    let (w, graph, selection) = fixture();
    let mut stale = graph.clone();
    stale.state_revision = "0".repeat(64);
    assert!(
        d::Derivation::from_topo_graph(&w, &stale, selection.clone(), Default::default()).is_err()
    );
    let mut request = graph_request(&w, &graph, &selection);
    if let d::Derivation::TopoGraphComponent { selection, .. } = &mut request.derivation {
        selection.reference_seed.strand = 0; // actual separate other component
        selection.reference_seed.index = 0;
    }
    assert!(d::prepare_install(&w, &request).is_err());
    let mut request = graph_request(&w, &graph, &selection);
    request.sources.push(d::BoundSource {
        role: d::SourceRole::Template,
        event: event(&w, 0),
        origin: d::SourceOrigin::OriginalReference,
    });
    assert!(d::preflight(&w, &request).is_err());
}

#[test]
fn graph_component_wrapped_payload_bound_precedes_forged_record_decoding() {
    let (w, graph, selection) = fixture();
    let mut request = graph_request(&w, &graph, &selection);
    if let d::Derivation::TopoGraphComponent { origin, .. } = &mut request.derivation {
        origin.record_bytes.resize(d::MAX_RECORD_BYTES, 0);
    }
    assert!(matches!(d::preflight(&w, &request), Err(Error::TooLarge)));
}

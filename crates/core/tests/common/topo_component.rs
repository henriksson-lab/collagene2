//! Literal two-component graph with equal DNA and independent source annotations.
use collagene_core::{
    cloning::topo::{self as t, graph_history as g, physical as p},
    documents::workspace::{self, Workspace},
    material::lineage::EventBinding,
};
use collagene_model::{Feature, Location, Molecule, Topology};
pub const DNA: &str = "ACGTTAGATATCGGTCGATCCGATGCTAGC";
pub fn event(w: &Workspace, index: usize) -> EventBinding {
    let document = &w.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
pub fn reopen(w: &Workspace) -> Workspace {
    workspace::load_workspace(&workspace::save_workspace(w).unwrap()).unwrap()
}
pub fn fixture() -> (Workspace, g::Selection, p::projection::Selection) {
    let mut models = vec![];
    let mut materials = vec![];
    for (prefix, label) in [
        ("other", "Unselected annotation"),
        ("chosen", "Selected annotation"),
    ] {
        let mut top = Molecule::dna(prefix, DNA, Topology::Linear).unwrap();
        top.features.push(Feature {
            kind: "misc_feature".into(),
            location: Location::Range {
                start: 2,
                end: 8,
                before: false,
                after: false,
            },
            qualifiers: vec![("label".into(), Some(label.into()))],
            needs_review: false,
        });
        let bottom = Molecule::dna(
            format!("{prefix} bottom"),
            top.sequence.reverse_complement().unwrap().as_str(),
            Topology::Linear,
        )
        .unwrap();
        models.extend([top, bottom]);
        let strands = ["top", "bottom"]
            .into_iter()
            .map(|suffix| t::PreparedStrand {
                id: format!("{prefix}-{suffix}"),
                segments: vec![t::SourceInterval {
                    source_role: format!("{prefix}-{suffix}"),
                    start: 0,
                    length: DNA.len(),
                    reverse: false,
                }],
                five_prime: p::FivePrime::Phosphate,
                three_prime: p::ThreePrime::Hydroxyl,
            })
            .collect();
        materials.push(t::MaterialRecipe::Prepared {
            declaration_id: prefix.into(),
            assumption: "Explicit fully paired linear source with P/OH ends; internal modification calls are not measured".into(),
            strands,
            pairing: vec![p::PairSpan {strand_a: 0, start_a: 0, strand_b: 1, start_b: 0, length: DNA.len()}],
        });
    }
    let w = Workspace::from_documents("Two equal-DNA components", models, 0).unwrap();
    let bindings = ["other-top", "other-bottom", "chosen-top", "chosen-bottom"]
        .into_iter()
        .enumerate()
        .map(|(index, role)| g::SourceBinding {
            role: role.into(),
            event: event(&w, index),
            origin: None,
        })
        .collect();
    let captured = g::prepare_capture(
        &w,
        &g::CaptureRequest {
            name: "Two separately declared paired components".into(),
            bindings,
            request: t::Request {
                recipe: t::GenerationRecipe {
                    schema_version: 1,
                    materials,
                },
                steps: vec![],
                engine_limits: p::Limits::default(),
                projection_options: p::projection::Options::default(),
            },
        },
    )
    .unwrap();
    let w = reopen(&captured.workspace);
    let graph = captured.receipt.selection;
    let inspected = g::inspect(&w, &graph).unwrap();
    // Actual native PreparedMap identifies the chosen immutable source Call.
    // Component order and sequence/name equality do not select the product.
    let map = inspected.report.preparation.maps.iter().find(|map| {
        matches!(&map.origin, t::Origin::ReferenceCorrespondence(interval) if interval.source_role == "chosen-top")
    }).unwrap();
    let seed = p::Call {
        strand: map.strand,
        index: map.strand_start,
    };
    let components = inspected
        .report
        .physical
        .product
        .components
        .iter()
        .enumerate()
        .filter(|(_, component)| {
            component.chains.iter().any(|chain| {
                inspected.report.physical.product.chains[*chain]
                    .sources
                    .iter()
                    .any(|source| {
                        source.source_strand == seed.strand
                            && source.start <= seed.index
                            && seed.index < source.end
                    })
            })
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    assert_eq!(components.len(), 1);
    let selection = p::projection::Selection {
        source_batch_revision: inspected.report.physical.batch_revision,
        component: components[0],
        reference_seed: seed,
    };
    (w, graph, selection)
}

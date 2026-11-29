//! Actual installed BP contexts through source-bound combinatorial compilation.
use collagene_core::{
    chemistry::{Strand, tracked_duplex::GenerationAssumptions},
    cloning::{
        assembly::intent::Selector,
        recombination::{self, multisite, physical, reference},
    },
    documents::workspace::Workspace,
    material::{derivation as material, lineage::EventBinding, run::MaterialOrigin},
    planning::{
        combinatorial::{
            self as library, Bin, Choice, ChoiceSelection, Design, Method, MultiSiteSelection,
            SelectedConstruct, TargetDeclaration,
        },
        plan::Operation,
    },
    sequence::analysis::Primer,
    verification::{self, evidence::Status},
};
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn retain_pcr(workspace: &Workspace, name: &str) -> (Workspace, EventBinding, MaterialOrigin) {
    let template = event(workspace, 0);
    let forward = Primer::new("Retained BP substrate F", "ACAAGTTT", "").unwrap();
    let reverse = Primer::new("Retained BP substrate R", "ACCACTTT", "").unwrap();
    let previews = verification::pcr::simulate_pcr_documents(
        &workspace.revisions[&template.revision],
        &forward,
        &reverse,
        Strand::Top,
    )
    .unwrap();
    assert_eq!(previews.len(), 1);
    let commit = material::prepare_install(
        workspace,
        &material::Request {
            sources: vec![material::BoundSource {
                role: material::SourceRole::Template,
                event: template,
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
            name: name.into(),
            save_primers: false,
        },
    )
    .unwrap();
    let product = commit.receipt.product;
    let capsule = material::capsule(&commit.workspace, &product).unwrap();
    (commit.workspace, product, MaterialOrigin::Derived(capsule))
}
pub(super) fn fixture() -> (Workspace, Design, SelectedConstruct) {
    let molecules = collagene_core::formats::sequence::import_genbank(include_str!(
        "../../../../../fixtures/recombination-bp-demo.gb"
    ))
    .unwrap()
    .molecules;
    // The fixture's independently authored target is stored before any search.
    assert_eq!(molecules[2].sequence.len(), 2553);
    let workspace =
        Workspace::from_documents("Physical BP library compilation", molecules, 2).unwrap();
    let (workspace, saved, origin) = retain_pcr(&workspace, "Retained actual BP insert");
    let bins = (0..2)
        .map(|index| Bin {
            id: format!("parent-{index}"),
            label: format!("Whole parent {index}"),
            choices: vec![Choice {
                id: format!("choice-{index}"),
                label: format!("Exact source {index}"),
                source: if index == 0 {
                    saved.clone()
                } else {
                    event(&workspace, 1)
                },
                anneal_bottom: None,
                selector: Selector::ReferenceRange {
                    start: 0,
                    end: if index == 0 { 59 } else { 4761 },
                    reverse: false,
                },
                preparation_reverse: false,
                preparation: None,
                treatment: None,
                generation: if index == 1 {
                    Some(GenerationAssumptions::default())
                } else {
                    None
                },
            }],
        })
        .collect::<Vec<_>>();
    let profile = reference::multisite::manufacturer_context_profile().unwrap();
    let request = multisite::Request {
        reaction: reference::multisite::Request {
            profile,
            reaction: reference::Reaction::BP,
            specificities: vec![1, 2],
            limits: Default::default(),
        },
        annotation_limits: Default::default(),
    };
    let design=Design{id:"physical-bp-library".into(),name:"Independently targeted BP construct".into(),circular:true,bins,
        material_bindings:vec![library::LibraryMaterialBinding{event:saved,origin}],
        method:Method::PhysicalRecombination{request,selection:None,hypothesis:physical::Hypothesis::completed("Declared completed BP exchange on the actual saved PCR insert and generation-declared donor; no yield or isolation claim").unwrap(),capture_limits:Default::default()},
    };
    let construct = SelectedConstruct {
        id: "wanted-bp-circle".into(),
        name: "Independent intended BP circle".into(),
        standard: None,
        choices: (0..2)
            .map(|index| ChoiceSelection {
                bin_id: format!("parent-{index}"),
                choice_id: format!("choice-{index}"),
            })
            .collect(),
        target: TargetDeclaration::Existing(event(&workspace, 2)),
        overrides: None,
    };
    (workspace, design, construct)
}
pub(super) fn pinned() -> (Workspace, Design, SelectedConstruct) {
    let (workspace, mut design, construct) = fixture();
    let inspection = library::inspect_multisite(&design, &construct, &workspace).unwrap();
    assert_eq!(inspection.batch.reference.candidates.len(), 1);
    let component_id = inspection.batch.reference.candidates[0]
        .products
        .iter()
        .position(|product| product.molecule.topology == collagene_model::Topology::Circular)
        .unwrap();
    let selection = inspection.selection(0, component_id).unwrap();
    assert_eq!(selection.batch_revision, inspection.selection_revision);
    assert_ne!(
        selection.batch_revision, inspection.batch.batch_revision,
        "canonical physical geometry and full annotation-source report have distinct identities"
    );
    let Method::PhysicalRecombination { selection: pin, .. } = &mut design.method else {
        panic!()
    };
    *pin = Some(MultiSiteSelection {
        selection,
        source_revision: inspection.source_revision,
    });
    (workspace, design, construct)
}
#[test]
fn installed_bp_method_compiles_real_saved_and_generation_sources_then_verifies_independent_target()
{
    let (workspace, design, construct) = pinned();
    let before = collagene_core::documents::workspace::save_workspace(&workspace).unwrap();
    let compiled = library::compile(&design, &construct, &workspace).unwrap();
    assert_eq!(compiled.plan.steps.len(), 3);
    assert!(matches!(
        compiled.plan.steps[0],
        Operation::ReconstructMaterial { .. }
    ));
    assert!(matches!(
        compiled.plan.steps[1],
        Operation::DeclareSourceModifications { .. }
    ));
    let Operation::PhysicalRecombine { sources, .. } = &compiled.plan.steps[2] else {
        panic!("native physical operation")
    };
    assert!(matches!(
        sources[0].source,
        collagene_core::planning::plan::Source::Step(0)
    ));
    assert!(matches!(
        sources[1].source,
        collagene_core::planning::plan::Source::Step(1)
    ));
    assert_eq!(compiled.plan.target_revision, workspace.documents[2].head);
    let report = verification::engine::verify(&compiled.plan, &compiled.resolved.target);
    assert_eq!(
        report.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        report.findings
    );
    let expected = workspace.revisions[&workspace.documents[2].head]
        .sequence
        .as_str();
    let actual = report.final_product().unwrap().sequence.as_str();
    assert!(format!("{actual}{actual}").contains(expected));
    let receipt = report
        .step_reports
        .iter()
        .find_map(|step| step.physical_recombination())
        .unwrap();
    assert_eq!(receipt.components.len(), 2);
    assert_eq!(
        receipt.sources[0].reference_revision,
        report.product(0).unwrap().revision()
    );
    assert_eq!(
        receipt.sources[1].reference_revision,
        report.product(1).unwrap().revision()
    );
    assert_eq!(
        collagene_core::documents::workspace::save_workspace(&workspace).unwrap(),
        before
    );
}
#[test]
fn hypothesis_target_and_equal_dna_different_saved_origin_changes_refuse_the_old_selection() {
    let (workspace, design, construct) = pinned();
    let mut changed = design.clone();
    let Method::PhysicalRecombination { hypothesis, .. } = &mut changed.method else {
        panic!()
    };
    *hypothesis = physical::Hypothesis::completed("Different explicit activity premise").unwrap();
    assert!(library::compile(&changed, &construct, &workspace).is_err());
    let mut target_workspace = workspace.clone();
    let mut other_target = workspace.revisions[&workspace.documents[2].head].clone();
    other_target.name = "Same independently authored DNA under another exact target event".into();
    collagene_core::documents::history::DocumentHistory::new(
        "another-independent-circle",
        other_target,
    )
    .unwrap()
    .contribute(&mut target_workspace)
    .unwrap();
    let mut changed_target = construct.clone();
    changed_target.target = TargetDeclaration::Existing(event(
        &target_workspace,
        target_workspace.documents.len() - 1,
    ));
    assert!(library::compile(&design, &changed_target, &target_workspace).is_err());
    let (other_workspace, other_event, other_origin) =
        retain_pcr(&workspace, "Different retained BP substrate event");
    assert_eq!(
        other_workspace.revisions[&other_event.revision].sequence,
        workspace.revisions[&design.bins[0].choices[0].source.revision].sequence
    );
    assert_ne!(
        other_event, design.bins[0].choices[0].source,
        "equal DNA must still name another retained origin"
    );
    let mut changed_origin = design.clone();
    changed_origin.bins[0].choices[0].source = other_event.clone();
    changed_origin
        .material_bindings
        .push(library::LibraryMaterialBinding {
            event: other_event,
            origin: other_origin,
        });
    assert!(library::compile(&changed_origin, &construct, &other_workspace).is_err());
    assert!(
        library::compile(&design, &construct, &workspace).is_ok(),
        "refused mutations never retarget the original design"
    );
}

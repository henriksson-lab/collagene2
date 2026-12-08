//! Native-local reopen retains exact documentary bytes without public authority.
use collagene_core::documents::workspace::{self, RevisionEvent, Workspace, WorkspaceAttachment};
use collagene_core::documents::{
    history::transition::Transition, reference_edit::Operation as Edit,
};
use collagene_design_exchange as sbol;
use collagene_library_sharing::{
    self as sharing, Selection,
    import::{self as importer, ImportError, ImportOptions, SelectedPolicy},
};
use collagene_model::{Molecule, Topology};
use serde_json::json;
fn fixture() -> (Workspace, Selection, String) {
    let raw=serde_json::to_vec(&json!({"@context":{"sbol":sbol::SBOL},"@graph":[
 {"@id":"https://example.org/c","@type":"sbol:Component","sbol:hasNamespace":{"@id":"https://example.org/"},"sbol:type":{"@id":sbol::DNA},"sbol:hasSequence":{"@id":"https://example.org/s"}},
 {"@id":"https://example.org/s","@type":"sbol:Sequence","sbol:hasNamespace":{"@id":"https://example.org/"},"sbol:encoding":{"@id":sbol::NUCLEIC_ENCODING},"sbol:elements":"AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA"},
 {"@id":"https://private.invalid/note","@type":"https://private.invalid/Activity","https://private.invalid/note":"EXACT-LOCAL-ORIGINAL-MUST-SURVIVE"}
 ]})).unwrap();
    let hash = blake3::hash(&raw).to_hex().to_string();
    let molecule = sbol::import(&raw)
        .unwrap()
        .project(
            &sbol::Selection {
                component: "https://example.org/c".into(),
                sequence: "https://example.org/s".into(),
                topology: Some(Topology::Linear),
            },
            sbol::ProjectionPolicy::Strict,
        )
        .unwrap()
        .molecule;
    let mut w = Workspace::from_documents(
        "Full private workspace",
        vec![
            molecule,
            Molecule::dna(
                "Unrelated catalog snapshot document",
                "CCCGGGTTTAAA",
                Topology::Circular,
            )
            .unwrap(),
        ],
        0,
    )
    .unwrap();
    w.attachments.insert(
        hash.clone(),
        WorkspaceAttachment {
            kind: sharing::SBOL_SOURCE_ATTACHMENT_KIND.into(),
            name: "Exact local source.jsonld".into(),
            media_type: "application/ld+json".into(),
            bytes: raw,
        },
    );
    let d = &w.documents[0];
    let pin = Selection {
        document_id: d.id.clone(),
        revision: d.head.clone(),
        head_event: d.head_event.clone(),
    };
    (w, pin, hash)
}

#[test]
fn private_record_capture_excludes_global_feature_library_without_losing_selected_history() {
    use collagene_core::sequence::annotations::library::{FeatureLibrary, save_library};
    use collagene_model::{Feature, Location};
    use sharing::service::{Outcome, Request};

    let (mut source, selected, original) = fixture();
    let mut template = Molecule::dna(
        "Library-only template",
        "TTGACACGTATAGCATGCTACGTAG",
        Topology::Linear,
    )
    .unwrap();
    template.features.push(Feature {
        kind: "promoter".into(),
        location: Location::range(0, template.sequence.len()),
        qualifiers: vec![("label".into(), Some("Library-only promoter".into()))],
        needs_review: false,
    });
    let mut library = FeatureLibrary::new("Lab annotation templates", "1").unwrap();
    library.add_feature(&template, 0).unwrap();
    let bytes = save_library(&library).unwrap();
    let library_hash = blake3::hash(&bytes).to_hex().to_string();
    source.attachments.insert(
        library_hash.clone(),
        WorkspaceAttachment {
            kind: "feature-library-v1".into(),
            name: "Lab annotation templates".into(),
            media_type: "application/json".into(),
            bytes,
        },
    );
    source.validate().unwrap();
    let before = workspace::save_workspace(&source).unwrap();
    let Outcome::Captured { archive, selection } = (Request::CapturePrivate {
        workspace: source.clone(),
        selection: selected.clone(),
    })
    .execute()
    .unwrap() else {
        panic!("expected one captured private record");
    };
    let record = workspace::load_workspace(&archive).unwrap();
    assert_eq!(selection, selected);
    assert_eq!(record.documents.len(), 1);
    assert_eq!(record.documents[0].id, selected.document_id);
    assert_eq!(record.documents[0].head, selected.revision);
    assert_eq!(record.documents[0].head_event, selected.head_event);
    assert_eq!(record.history.len(), 1);
    let event = source
        .history
        .iter()
        .find(|event| Some(&event.id) == selected.head_event.as_ref())
        .unwrap();
    assert_eq!(
        serde_json::to_value(&record.history[0]).unwrap(),
        serde_json::to_value(event).unwrap()
    );
    assert_eq!(
        record.revisions[&selected.revision],
        source.revisions[&selected.revision]
    );
    assert_eq!(
        record.attachments[&original].bytes,
        source.attachments[&original].bytes
    );
    assert!(!record.attachments.contains_key(&library_hash));
    assert_eq!(workspace::save_workspace(&source).unwrap(), before);

    source.attachments.get_mut(&library_hash).unwrap().kind = "unknown-feature-library".into();
    assert!(matches!(
        sharing::project_private_document_closure(&source, &selected),
        Err(sharing::Error::UnsupportedAttachment(kind)) if kind == "unknown-feature-library"
    ));
}

#[test]
fn private_reopen_keeps_exact_original_but_restores_only_selected_native_dependency_graph() {
    let (w, pin, hash) = fixture();
    let before = serde_json::to_value(&w).unwrap();
    assert!(sharing::project_document_closure(&w, &pin).is_err());
    let out = sharing::project_private_document_closure(&w, &pin).unwrap();
    assert_eq!(out.workspace.documents.len(), 1);
    assert_eq!(out.workspace.revisions.len(), 1);
    assert_eq!(
        out.workspace.attachments[&hash].bytes,
        w.attachments[&hash].bytes
    );
    assert_eq!(
        out.workspace.revisions[&pin.revision],
        w.revisions[&pin.revision]
    );
    assert_eq!(out.workspace.documents[0].head_event, pin.head_event);
    let mut unrelated = Workspace::from_documents(
        "Live current editor",
        vec![Molecule::dna("Keep editor branch", "GGGGAAAACCCC", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    // Native document IDs are chosen by Workspace deterministically; use a stable
    // independent local document identity to exercise a real union, not a collision.
    let local_id = "independent-current-editor".to_string();
    let local_m = unrelated.revisions[&unrelated.documents[0].head].clone();
    // Rebrand through native history constructor instead of rewriting immutable events.
    let history =
        collagene_core::documents::history::DocumentHistory::new(&local_id, local_m).unwrap();
    unrelated.documents.clear();
    unrelated.history.clear();
    unrelated.revisions.clear();
    unrelated.active_document = local_id.clone();
    history.contribute(&mut unrelated).unwrap();
    let local_before = serde_json::to_value(&unrelated).unwrap();
    let merged = importer::merge_private_document_closure(
        &unrelated,
        &out.workspace,
        &pin,
        &ImportOptions::default(),
    )
    .unwrap();
    assert_eq!(merged.workspace.documents.len(), 2);
    assert!(merged.workspace.documents.iter().any(|d| d.id == local_id));
    assert!(merged.workspace.attachments.contains_key(&hash));
    assert!(
        importer::merge_document_closure(
            &unrelated,
            &out.workspace,
            &pin,
            &ImportOptions::default()
        )
        .is_err()
    );
    assert_eq!(serde_json::to_value(&unrelated).unwrap(), local_before);
    assert_eq!(serde_json::to_value(&w).unwrap(), before);
    let archive = workspace::save_workspace(&merged.workspace).unwrap();
    let reopened = workspace::load_workspace(&archive).unwrap();
    assert_eq!(
        reopened.attachments[&hash].bytes,
        w.attachments[&hash].bytes
    );
}
#[test]
fn private_import_retains_public_collision_head_and_stale_checkout_guards() {
    let (w, pin, _) = fixture();
    let incoming = sharing::project_private_document_closure(&w, &pin)
        .unwrap()
        .workspace;
    let mut local = incoming.clone();
    let actions = vec![Edit::Rename {
        name: "Unpublished local edit".into(),
    }];
    let edited = Edit::apply_all(&local.revisions[&pin.revision], &actions).unwrap();
    let revision = edited.revision();
    let event = RevisionEvent::new(
        &pin.document_id,
        &revision,
        vec![pin.head_event.clone().unwrap()],
        "Local edit",
        Transition::ReferenceEdit {
            source: collagene_core::material::lineage::EventBinding {
                document_id: pin.document_id.clone(),
                event_id: pin.head_event.clone().unwrap(),
                revision: pin.revision.clone(),
            },
            actions,
            supplemental_sources: vec![],
        },
    )
    .unwrap();
    local.revisions.insert(revision.clone(), edited);
    local.history.push(event.clone());
    local.documents[0].head = revision;
    local.documents[0].head_event = Some(event.id);
    let before = serde_json::to_value(&local).unwrap();
    assert!(matches!(
        importer::merge_private_document_closure(
            &local,
            &incoming,
            &pin,
            &ImportOptions::default()
        ),
        Err(ImportError::SelectedConflict { .. })
    ));
    let stale = ImportOptions {
        selected_policy: SelectedPolicy::Checkout {
            expected_local: pin.clone(),
        },
        activate_selected: true,
    };
    assert!(matches!(
        importer::merge_private_document_closure(&local, &incoming, &pin, &stale),
        Err(ImportError::StaleLocal { .. })
    ));
    assert_eq!(serde_json::to_value(&local).unwrap(), before);
}

#[test]
fn private_open_preserves_real_saved_run_and_fresh_capsule_pcr_reuse() {
    use collagene_core::{
        material::{
            lineage::{self as run_lineage, EventBinding, InputEventBinding},
            run as run_material,
        },
        planning::plan::{DesignPlan, Operation, PlanInput, Source},
        sequence::analysis::Primer,
        verification::evidence::Status,
    };
    use collagene_model::Molecule;
    let (mut w, _, original) = fixture();
    let stock = w.revisions[&w.documents[0].head].clone();
    let target = Molecule::dna(
        "Independent PCR target",
        stock.sequence.as_str(),
        Topology::Linear,
    )
    .unwrap();
    // Rebuild only the native document list; the SBOL source hash and original
    // molecule are unchanged and the unrelated graph remains local.
    let attachments = w.attachments.clone();
    w = Workspace::from_documents("Local run", vec![stock.clone(), target.clone()], 0).unwrap();
    w.attachments = attachments;
    let bind = |i: usize| {
        let d = &w.documents[i];
        EventBinding {
            document_id: d.id.clone(),
            revision: d.head.clone(),
            event_id: d.head_event.clone().unwrap(),
        }
    };
    let pcr = |template| Operation::Pcr {
        binding: None,
        template,
        forward: Primer::new("F", "AGTCCGAT", "").unwrap(),
        reverse: Primer::new("R", "TGACGATC", "").unwrap(),
        template_strand: collagene_core::chemistry::Strand::Top,

        parental_template_treatment: None,
    };
    let plan = DesignPlan {
        standard: None,
        name: "Actual PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "stock".into(),
            revision: stock.revision(),
            molecule: stock.clone(),
        }],
        steps: vec![pcr(Source::Input("stock".into()))],
    };
    let recorded = run_lineage::record_run(
        &w,
        &plan,
        bind(1),
        vec![InputEventBinding {
            input_id: "stock".into(),
            event: bind(0),
        }],
        false,
    )
    .unwrap();
    let product = &recorded.receipt.products[0];
    let material = run_material::Selection {
        run_id: recorded.receipt.run_id.clone(),
        step_index: 0,
        event: EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        },
    };
    let s = Selection {
        document_id: product.document_id.clone(),
        revision: product.revision.clone(),
        head_event: Some(product.event_id.clone()),
    };
    let before = run_material::reconstruct(&recorded.workspace, &material).unwrap();
    let out = sharing::project_private_document_closure(&recorded.workspace, &s).unwrap();
    assert!(out.workspace.attachments.contains_key(&original));
    assert_eq!(out.workspace.revisions[&stock.revision()], stock);
    let reopened =
        workspace::load_workspace(&workspace::save_workspace(&out.workspace).unwrap()).unwrap();
    let after = run_material::reconstruct(&reopened, &material).unwrap();
    assert_eq!(before.selection(), after.selection());
    assert_eq!(before.reference(), after.reference());
    assert_eq!(before.tracked(), after.tracked());
    let prepared = reopened.revisions[&material.event.revision].clone();
    let capsule = collagene_core::material::capsule::capsule(&reopened, &material).unwrap();
    let downstream = DesignPlan {
        standard: None,
        name: "Fresh physical reuse".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "prepared".into(),
            revision: prepared.revision(),
            molecule: prepared,
        }],
        steps: vec![
            Operation::ReconstructRunProduct {
                template: Source::Input("prepared".into()),
                origin: capsule,
            },
            pcr(Source::Step(0)),
        ],
    };
    let verified = collagene_core::verification::engine::verify(&downstream, &target);
    assert_eq!(
        verified.status,
        Status::ConsistentUnderAssumptions,
        "{:?}",
        verified.findings
    );
}

#[test]
fn private_batch_capture_projects_selected_graphs_and_keeps_exact_source_attachments() {
    use sharing::service::{Outcome, Request, Response};
    let (source, selected, original) = fixture();
    let selections = source
        .documents
        .iter()
        .map(|document| Selection {
            document_id: document.id.clone(),
            revision: document.head.clone(),
            head_event: document.head_event.clone(),
        })
        .collect::<Vec<_>>();
    let request = Request::CapturePrivateBatch {
        workspace: source.clone(),
        selections: selections.clone(),
    };
    let encoded = request.encode().unwrap();
    let reply = sharing::service::process(&encoded).unwrap();
    let Outcome::CapturedBatch { publications } = Response::decode(&reply, &encoded).unwrap()
    else {
        panic!("expected a complete private source batch")
    };
    assert_eq!(publications.len(), 2);
    for (publication, selection) in publications.iter().zip(&selections) {
        assert_eq!(&publication.selection, selection);
        let workspace = workspace::load_workspace(&publication.archive).unwrap();
        assert_eq!(workspace.documents.len(), 1);
        assert_eq!(workspace.documents[0].id, selection.document_id);
        assert_eq!(workspace.revisions.len(), 1);
        assert_eq!(
            workspace.head(&selection.document_id).unwrap(),
            source.head(&selection.document_id).unwrap()
        );
        if selection == &selected {
            assert_eq!(
                workspace.attachments[&original].bytes,
                source.attachments[&original].bytes
            );
            assert!(sharing::project_document_closure(&workspace, selection).is_err());
        }
    }
    let single = Request::CapturePrivate {
        workspace: source.clone(),
        selection: selected.clone(),
    }
    .execute()
    .unwrap();
    let Outcome::Captured { archive, selection } = single else {
        panic!("expected one private record");
    };
    let record = workspace::load_workspace(&archive).unwrap();
    assert_eq!(record.documents.len(), 1);
    assert_eq!(record.documents[0].id, selected.document_id);
    assert_eq!(selection, selected);
    assert_eq!(
        record.attachments[&original].bytes,
        source.attachments[&original].bytes
    );
    let duplicate = Request::CapturePrivateBatch {
        workspace: source,
        selections: vec![selected.clone(), selected],
    };
    assert!(duplicate.execute().is_err());
}

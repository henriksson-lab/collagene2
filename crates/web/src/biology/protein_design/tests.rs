use super::model::*;
use collagene_core::{
    documents::workspace::Workspace, material::lineage::EventBinding, protein::design as native,
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
#[test]
fn protein_handoff_editor_preserves_exact_source_selection_and_one_based_interval_order() {
    let molecule = Molecule {
        name: "actual protein".into(),
        sequence: Sequence::new(Alphabet::Protein, "MKWVTF").unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let workspace = Workspace::from_document_receipts("editor sources", vec![molecule], 0).unwrap();
    let doc = &workspace.documents[0];
    let event = EventBinding {
        document_id: doc.id.clone(),
        event_id: doc.head_event.clone().unwrap(),
        revision: doc.head.clone(),
    };
    let sources = choices(&workspace).unwrap();
    let mut draft = Draft::new(&sources, &event, Some((1, 3))).unwrap();
    draft.variants.clear();
    draft.rows[0].linker = "GS".into();
    let mut second = Row::new(2, &sources[0]);
    second.start = "5".into();
    second.end = "6".into();
    draft.rows.push(second);
    let request = draft.request(&sources, &[]).unwrap();
    assert_eq!(request.sources.len(), 1);
    assert_eq!(request.sources[0].event, event);
    let report = native::compile(&workspace, &request).unwrap();
    assert_eq!(report.target.sequence.as_str(), "KWGSTF");
    draft.rows.swap(0, 1);
    let changed = draft.request(&sources, &[]).unwrap();
    assert!(report.validate_request(&workspace, &changed).is_err());
    draft.rows[0].start = "0".into();
    assert!(draft.request(&sources, &[]).is_err());
}

#[test]
fn typed_workspace_identity_tracks_active_name_candidate_attachment_and_nonhead_history() {
    use collagene_core::{
        chemistry::Strand,
        documents::{
            history::DocumentHistory, reference_edit::Operation as Edit, transfer::Candidate,
            workspace::WorkspaceAttachment,
        },
        planning::plan::{DesignPlan, Operation, PlanInput, Source},
        sequence::analysis::Primer,
    };
    use std::collections::BTreeMap;
    let protein = Molecule {
        name: "source".into(),
        sequence: Sequence::new(Alphabet::Protein, "MK").unwrap(),
        topology: Topology::Linear,
        features: vec![],
        metadata: Default::default(),
        original_genbank: None,
    };
    let first = DocumentHistory::new("protein:one", protein.clone()).unwrap();
    let second = DocumentHistory::new("protein:two", protein).unwrap();
    let docs = vec![first.clone(), second];
    let empty = BTreeMap::new();
    let original = WorkspaceIdentity::capture(&docs, 0, None, &[], &empty, "workspace");
    assert_ne!(
        original,
        WorkspaceIdentity::capture(&docs, 1, None, &[], &empty, "workspace")
    );
    assert_ne!(
        original,
        WorkspaceIdentity::capture(&docs, 0, None, &[], &empty, "renamed")
    );
    let dna = Molecule::dna("DNA", "ATGGCT", Topology::Linear).unwrap();
    let candidate = Candidate::new(DesignPlan {
        standard: None,
        name: "Explicit PCR intent".into(),
        target_revision: dna.revision(),
        inputs: vec![PlanInput {
            id: "template".into(),
            revision: dna.revision(),
            molecule: dna,
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("template".into()),
            forward: Primer::new("F", "ATG", "").unwrap(),
            reverse: Primer::new("R", "AGC", "").unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        }],
    });
    candidate.validate().unwrap();
    assert_ne!(
        original,
        WorkspaceIdentity::capture(
            &docs,
            0,
            None,
            std::slice::from_ref(&candidate),
            &empty,
            "workspace"
        )
    );
    let stored = WorkspaceIdentity::capture(
        &docs,
        0,
        None,
        std::slice::from_ref(&candidate),
        &empty,
        "workspace",
    );
    assert_ne!(
        stored,
        WorkspaceIdentity::capture(
            &docs,
            0,
            Some(&candidate),
            std::slice::from_ref(&candidate),
            &empty,
            "workspace"
        )
    );
    let mut attachments = BTreeMap::new();
    let bytes = b"documentary attachment".to_vec();
    attachments.insert(
        blake3::hash(&bytes).to_hex().to_string(),
        WorkspaceAttachment {
            kind: "notes".into(),
            name: "note.txt".into(),
            media_type: "text/plain".into(),
            bytes,
        },
    );
    let with_attachment =
        WorkspaceIdentity::capture(&docs, 0, None, &[], &attachments, "workspace");
    assert_ne!(original, with_attachment);
    attachments.values_mut().next().unwrap().name = "renamed.txt".into();
    assert_ne!(
        with_attachment,
        WorkspaceIdentity::capture(&docs, 0, None, &[], &attachments, "workspace")
    );
    let mut branched = first.clone();
    branched
        .commit(
            vec![Edit::Rename {
                name: "abandoned".into(),
            }],
            "Abandoned branch",
        )
        .unwrap();
    assert!(branched.undo().unwrap());
    branched
        .commit(
            vec![Edit::Rename {
                name: "selected".into(),
            }],
            "Selected branch",
        )
        .unwrap();
    let mut direct = first;
    direct
        .commit(
            vec![Edit::Rename {
                name: "selected".into(),
            }],
            "Selected branch",
        )
        .unwrap();
    assert_eq!(branched.binding(), direct.binding());
    assert_eq!(
        branched.navigation_event_ids(),
        direct.navigation_event_ids()
    );
    assert_ne!(
        WorkspaceIdentity::capture(&[branched], 0, None, &[], &empty, "workspace"),
        WorkspaceIdentity::capture(&[direct], 0, None, &[], &empty, "workspace"),
    );
}

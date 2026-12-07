use super::*;
use collagene_core::{
    documents::workspace::{self, Workspace},
    formats::{geneious, migration::*},
};
use collagene_model::{Molecule, Topology};
#[test]
fn detected_geneious_container_uses_existing_atomic_migration_and_original_attachment() {
    let workspace = Workspace::from_documents(
        "existing",
        vec![Molecule::dna("existing", "TTTT", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let bytes = archive(
        "t.geneious",
        &xml(&record(DEFAULT, "foreign", "ACGTAC", "circular", "")),
        true,
        true,
    );
    let mut session = Session::begin(
        &workspace,
        vec![Entry {
            id: "one".into(),
            relative_name: "source.geneious".into(),
            bytes: bytes.clone(),
        }],
        Limits::default(),
    )
    .unwrap();
    let context = session.context_revision().to_owned();
    session.advance(&context, 0, Profile::Detect).unwrap();
    let row = session.inspect(&context, 0).unwrap().row;
    assert_eq!(row.state, State::Ready);
    let applied = session
        .apply(
            &workspace,
            &context,
            &[Decision {
                entry_id: row.id,
                entry_revision: row.entry_revision,
                action: Action::Import,
            }],
        )
        .unwrap();
    assert_eq!(workspace.documents.len(), 1);
    let restored =
        workspace::load_workspace(&workspace::save_workspace(&applied.workspace).unwrap()).unwrap();
    let imported = &applied.receipt.imported[0];
    let molecule = restored.head(&imported.document_id).unwrap();
    assert_eq!(molecule.sequence.as_str(), "ACGTAC");
    assert_eq!(molecule.topology, Topology::Circular);
    assert_eq!(
        geneious::original_geneious_bytes(molecule, &restored.attachments).unwrap(),
        bytes
    );
    assert_eq!(
        restored.attachments[&blake3::hash(&bytes).to_hex().to_string()].bytes,
        bytes
    );
}

//! Receipt capacity must agree across atomic mutation, durable replay and backups.
//! Storage payloads are intentionally opaque; these tests assert no biology.
use collagene_lab_library::{
    Digest, LabAccess, Library, Payload, PayloadKind, TreeDocument,
    backup::{self, Policy},
    mutations::{
        Applied, MAX_RECEIPT_BYTES, Mutation, MutationError, MutationOperation, MutationOutcome,
    },
};
use std::{
    cell::Cell,
    fs,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

struct Temp(PathBuf);
impl Temp {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let root = std::env::temp_dir().join(format!(
            "collagene-receipt-capacity-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            // Clock precision does not distinguish simultaneous test owners.
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(&root).unwrap();
        Self(root)
    }
    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn payload() -> Payload {
    let bytes = b"opaque native storage fixture".to_vec();
    Payload {
        kind: PayloadKind::NativeDocument,
        archive_hash: Digest::parse(blake3::hash(&bytes).to_hex().to_string()).unwrap(),
        bytes,
        selection: None,
        sharing: None,
    }
}
fn open(path: &Path) -> (Library, LabAccess) {
    let mut db = Library::open(path).unwrap();
    let access = db
        .local_repository_access("receipt-capacity", "Receipt capacity")
        .unwrap();
    (db, access)
}
fn tree(db: &Library, documents: Vec<TreeDocument>) -> Mutation {
    Mutation {
        id: db.new_mutation_id().unwrap(),
        operation: MutationOperation::ImportTree {
            folder: None,
            expected_catalog_generation: 0,
            documents,
        },
    }
}

#[test]
fn large_tree_receipt_replays_exactly_and_survives_verified_backup_restore() {
    let temp = Temp::new();
    let source = temp.path("library.sqlite");
    let (mut db, access) = open(&source);
    let request = tree(
        &db,
        (0..500)
            .map(|index| TreeDocument {
                path: vec![],
                name: format!("{}{:06}", "A".repeat(250), index),
                payload: payload(),
            })
            .collect(),
    );
    let result = db.apply_reliable(&access, &request).unwrap();
    assert!(!result.replayed);
    let encoded = serde_json::to_vec(&result.receipt).unwrap();
    assert!(encoded.len() > 128 << 10);
    assert!(encoded.len() < MAX_RECEIPT_BYTES);
    let MutationOutcome::Applied(Applied::ImportedTree(imported)) = &result.receipt.outcome else {
        panic!("tree receipt")
    };
    assert_eq!(imported.documents.len(), 500);
    let first = &imported.documents[0];
    let renamed = db
        .rename_document(&access, &first.id, first.generation, "Later name")
        .unwrap();
    let usage = db.usage(&access).unwrap();
    assert_eq!((usage.documents, usage.revisions), (500, 500));
    drop(db);

    let (mut reopened, reopened_access) = open(&source);
    let replay = reopened.apply_reliable(&reopened_access, &request).unwrap();
    assert!(replay.replayed);
    assert_eq!(replay.receipt, result.receipt);
    assert_eq!(
        reopened.document(&reopened_access, &first.id).unwrap(),
        renamed
    );
    assert_eq!(
        reopened
            .lookup_reliable(
                &reopened_access,
                &request.id,
                &request.intent_digest().unwrap()
            )
            .unwrap(),
        Some(result.receipt.clone())
    );

    let policy = Policy::single_lab(access.lab_id().clone());
    let artifact = temp.path("large-receipt.cglbak");
    let manifest = backup::create(&reopened, &artifact, &policy).unwrap();
    assert_eq!(manifest.table_rows["cg_reliable_mutations"], 1);
    assert_eq!(backup::verify(&artifact, &policy).unwrap(), manifest);
    let destination = temp.path("restored");
    assert_eq!(
        backup::restore_new(&artifact, &destination, &policy).unwrap(),
        manifest
    );
    let (mut restored, restored_access) = open(&destination.join("library.sqlite"));
    let replay = restored.apply_reliable(&restored_access, &request).unwrap();
    assert!(replay.replayed);
    assert_eq!(replay.receipt, result.receipt);
    assert_eq!(restored.usage(&restored_access).unwrap().documents, 500);
    assert_eq!(
        restored.document(&restored_access, &first.id).unwrap(),
        renamed
    );
}

#[test]
fn over_capacity_receipt_rolls_back_documents_folders_quota_and_receipt() {
    let mut db = Library::open_in_memory().unwrap();
    let access = db
        .local_repository_access("receipt-capacity", "Receipt capacity")
        .unwrap();
    let request = tree(
        &db,
        (0..1000)
            .map(|index| TreeDocument {
                // Both names satisfy 256-character/1024-byte limits. Their combined
                // returned metadata exceeds 2 MiB while payload bytes remain tiny.
                path: vec![format!("{}{:06}", "🧬".repeat(250), index)],
                name: "🧪".repeat(256),
                payload: payload(),
            })
            .collect(),
    );
    let finalized = Cell::new(false);
    let result = db.apply_reliable_with(&access, &request, |_| {
        finalized.set(true);
        Ok(vec![])
    });
    assert!(matches!(
        result,
        Err(MutationError::Limit("mutation receipts"))
    ));
    assert!(!finalized.get());
    let usage = db.usage(&access).unwrap();
    assert_eq!(
        (
            usage.documents,
            usage.folders,
            usage.revisions,
            usage.archive_bytes
        ),
        (0, 0, 0, 0)
    );
    assert_eq!(db.lab(&access).unwrap().catalog_generation, 0);
    assert!(
        db.lookup_reliable(&access, &request.id, &request.intent_digest().unwrap())
            .unwrap()
            .is_none()
    );
    assert!(
        db.browse(&access, None, 0, 100, None)
            .unwrap()
            .entries
            .is_empty()
    );
}

#[test]
fn unsupported_reliable_schema_is_rejected_without_rewriting_store_or_backup() {
    for unsupported in [1, 3] {
        let temp = Temp::new();
        let source = temp.path("library.sqlite");
        let (mut db, access) = open(&source);
        let request = tree(
            &db,
            vec![TreeDocument {
                path: vec![],
                name: "One".into(),
                payload: payload(),
            }],
        );
        let original = db.apply_reliable(&access, &request).unwrap().receipt;
        let raw = rusqlite::Connection::open(&source).unwrap();
        raw.execute(
            "UPDATE cg_reliable_schema SET version=?1 WHERE singleton=1",
            [unsupported],
        )
        .unwrap();
        assert!(
            matches!(db.lookup_reliable(&access, &request.id, &request.intent_digest().unwrap()), Err(MutationError::Version(version)) if version == unsupported)
        );
        assert!(
            matches!(db.apply_reliable(&access, &request), Err(MutationError::Version(version)) if version == unsupported)
        );
        assert!(
            matches!(db.local_repository_access("receipt-capacity", "Receipt capacity"), Err(MutationError::Version(version)) if version == unsupported)
        );
        let mut read_only = Library::open_read_only(&source).unwrap();
        assert!(
            matches!(read_only.local_repository_access("receipt-capacity", "Receipt capacity"), Err(MutationError::Version(version)) if version == unsupported)
        );
        let artifact = temp.path("unsupported.cglbak");
        assert!(
            backup::create(&db, &artifact, &Policy::single_lab(access.lab_id().clone())).is_err()
        );
        assert!(!artifact.exists());
        let retained: Vec<u8> = raw
            .query_row(
                "SELECT receipt FROM cg_reliable_mutations WHERE id=?1",
                [request.id.as_str()],
                |row| row.get(0),
            )
            .unwrap();
        assert_eq!(
            serde_json::from_slice::<collagene_lab_library::mutations::Receipt>(&retained).unwrap(),
            original
        );
        let version: u32 = raw
            .query_row(
                "SELECT version FROM cg_reliable_schema WHERE singleton=1",
                [],
                |row| row.get(0),
            )
            .unwrap();
        assert_eq!(version, unsupported);
        assert_eq!(db.usage(&access).unwrap().documents, 1);
    }
}

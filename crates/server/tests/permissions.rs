use collagene_lab_library::collaboration::{ActorId, Author, Role};
use collagene_library_protocol as wire;
use collagene_library_sync as sync;
use collagene_server::AuthenticatedMember;
#[test]
fn reader_permissions_cover_all_current_document_mutations_and_reliable_apply() {
    let reader = AuthenticatedMember {
        author: Author::new(ActorId::parse("reader").unwrap(), "Reader").unwrap(),
        role: Role::Reader,
    };
    let folder = wire::FolderId::new(format!("fld-{}", "a".repeat(32))).unwrap();
    let id = wire::DocumentId::new(format!("doc-{}", "b".repeat(32))).unwrap();
    let rev = wire::RevisionId::new("c".repeat(64)).unwrap();
    let name = wire::Text::new("name").unwrap();
    let payload = wire::Payload {
        kind: wire::PayloadKind::NativeDocument,
        bytes: wire::Blob::new(vec![1]).unwrap(),
        archive_hash: wire::Digest::of(&[1]),
        selection: None,
        sharing: None,
    };
    let mutations = vec![
        wire::Request::CreateFolder {
            parent: None,
            name: name.clone(),
        },
        wire::Request::RenameFolder {
            id: folder.clone(),
            expected_generation: 1,
            name: name.clone(),
        },
        wire::Request::MoveFolder {
            id: folder.clone(),
            expected_generation: 1,
            parent: None,
        },
        wire::Request::DeleteEmptyFolder {
            id: folder,
            expected_generation: 1,
        },
        wire::Request::ImportDocument {
            folder: None,
            name: name.clone(),
            payload: payload.clone(),
        },
        wire::Request::SaveRevision {
            id: id.clone(),
            base_revision: rev,
            payload,
        },
        wire::Request::RenameDocument {
            id: id.clone(),
            expected_generation: 1,
            name: name.clone(),
        },
        wire::Request::MoveDocument {
            id: id.clone(),
            expected_generation: 1,
            folder: None,
        },
    ];
    for request in mutations {
        assert!(!reader.permits_library(&request));
    }
    for request in [
        wire::Request::Browse {
            parent: None,
            page: Default::default(),
        },
        wire::Request::OpenDocument {
            id: id.clone(),
            revision: None,
        },
        wire::Request::Search {
            query: wire::Text::new("p").unwrap(),
            scope: wire::SearchScope::AllFolders,
            page: Default::default(),
        },
        wire::Request::ListRevisions {
            id,
            page: Default::default(),
        },
    ] {
        assert!(reader.permits_library(&request));
    }
    use collagene_library_sync as sync;
    let mutation = sync::Mutation {
        id: sync::MutationId::new(format!("mut-{}", "d".repeat(32))).unwrap(),
        operation: sync::MutationOperation::CreateFolder { parent: None, name },
    };
    assert!(!reader.permits_sync(&sync::Request::Apply {
        mutation: mutation.clone()
    }));
    assert!(reader.permits_sync(&sync::Request::Lookup {
        mutation_id: mutation.id.clone(),
        expected_intent: wire::Digest::of(b"intent")
    }));
    let contributor = AuthenticatedMember {
        author: Author::new(ActorId::parse("contributor").unwrap(), "Contributor").unwrap(),
        role: Role::Contributor,
    };
    assert!(contributor.permits_sync(&sync::Request::Apply { mutation }));
}

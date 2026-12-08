use collagene_core::{
    documents::workspace::{self, Workspace},
    material::{
        lineage::{self as run_lineage, EventBinding, InputEventBinding},
        run as run_material,
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
    verification::evidence::Status,
};
use collagene_desktop_host::{DesktopHost, WindowAccess};
use collagene_desktop_protocol as wire;
use collagene_model::{Molecule, Topology};
use std::{
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};
use wire::library::{self as library, Blob, Digest};
static NEXT: AtomicU64 = AtomicU64::new(1);
struct Disk(PathBuf);
impl Disk {
    fn new() -> Self {
        let root = std::env::temp_dir().join(format!(
            "collagene-desktop-host-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        Self(root)
    }
}
impl Drop for Disk {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}
fn operation(n: u64) -> wire::OperationId {
    wire::OperationId::new(format!("op-{n:032x}")).unwrap()
}
fn request(n: u64, command: wire::Command) -> wire::RequestEnvelope {
    wire::RequestEnvelope {
        request_id: n,
        operation_id: operation(n),
        command,
    }
}
fn call(
    host: &mut DesktopHost,
    window: &WindowAccess,
    n: u64,
    command: wire::Command,
) -> wire::Outcome {
    let request = request(n, command);
    let frame = wire::encode_request(&request).unwrap();
    let reply = host.dispatch_raw(window, &frame).unwrap();
    wire::decode_response_for(&reply, &request).unwrap().outcome
}
fn success(outcome: wire::Outcome) -> wire::Success {
    match outcome {
        wire::Outcome::Success(s) => s,
        other => panic!("{other:?}"),
    }
}
fn archive(name: &str) -> Vec<u8> {
    let molecule = Molecule::dna(
        name,
        "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
        Topology::Linear,
    )
    .unwrap();
    let mut frame =
        Workspace::from_documents("Complete private working state", vec![molecule], 0).unwrap();
    let bytes = format!("{{\"private unfinished draft\":\"{name}\"}}").into_bytes();
    frame.attachments.insert(
        Digest::of(&bytes).as_str().into(),
        workspace::WorkspaceAttachment {
            kind: "test-private-working-state".into(),
            name: "Private draft".into(),
            media_type: "application/json".into(),
            bytes,
        },
    );
    workspace::save_workspace(&frame).unwrap()
}
#[test]
fn preferences_survive_restart_and_stale_window_cannot_overwrite_them() {
    let disk = Disk::new();
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let first = host.authorize_window().unwrap();
    let second = host.authorize_window().unwrap();
    let saved = match success(call(
        &mut host,
        &first,
        1,
        wire::Command::SavePreferences {
            expected_version: None,
            bytes: Blob::new(b"sequence and map".to_vec()).unwrap(),
        },
    )) {
        wire::Success::Preferences(p) => p,
        other => panic!("{other:?}"),
    };
    assert!(
        matches!(call(&mut host,&second,2,wire::Command::SavePreferences{expected_version:None,bytes:Blob::new(b"stale settings".to_vec()).unwrap()}),wire::Outcome::Failure(wire::Failure::Conflict{current:wire::Conflict::Preferences(p)}) if p==saved)
    );
    drop(host);
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let window = host.authorize_window().unwrap();
    assert!(
        matches!(success(call(&mut host,&window,3,wire::Command::ReadPreferences)),wire::Success::Preferences(p) if p==saved)
    );
}
#[test]
fn native_window_scope_cancel_before_dispatch_and_control_lane_do_not_mutate_storage() {
    let disk = Disk::new();
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let a = host.authorize_window().unwrap();
    let b = host.authorize_window().unwrap();
    let control = host.control();
    let target = operation(100);
    let cancel = request(
        1,
        wire::Command::Cancel {
            operation_id: target.clone(),
        },
    );
    let bytes = wire::encode_request(&cancel).unwrap();
    let reply = control.dispatch_raw(&a, &bytes).unwrap().unwrap();
    assert!(matches!(
        wire::decode_response_for(&reply, &cancel).unwrap().outcome,
        wire::Outcome::Success(wire::Success::Cancelled {
            status: wire::OperationState::Cancelled,
            ..
        })
    ));
    let command = wire::Command::SavePreferences {
        expected_version: None,
        bytes: Blob::new(b"cancelled view preferences".to_vec()).unwrap(),
    };
    assert!(matches!(
        call(&mut host, &a, 100, command.clone()),
        wire::Outcome::Failure(wire::Failure::Cancelled)
    ));
    assert!(
        matches!(success(call(&mut host,&a,2,wire::Command::ReadPreferences)),wire::Success::Preferences(p) if p.version.is_none())
    );
    assert!(matches!(
        call(&mut host, &b, 100, command),
        wire::Outcome::Success(_)
    ));
    let big = vec![0u8; wire::MAX_CONTROL_BYTES + 1];
    assert!(control.dispatch_raw(&a, &big).unwrap().is_none());
    control.revoke_window(&a).unwrap();
    assert!(
        host.dispatch_raw(
            &a,
            &wire::encode_request(&request(3, wire::Command::Bootstrap)).unwrap()
        )
        .is_err()
    );
    let other = Disk::new();
    let mut other = DesktopHost::open(&other.0).unwrap();
    assert!(
        other
            .dispatch_raw(
                &b,
                &wire::encode_request(&request(3, wire::Command::Bootstrap)).unwrap()
            )
            .is_err()
    );
}
#[test]
fn local_library_mutations_use_structured_native_rejections_and_private_workspace_loader() {
    let disk = Disk::new();
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    let name = library::Text::new("Local plasmids").unwrap();
    let folder = match success(call(
        &mut host,
        &w,
        1,
        wire::Command::Library(library::Request::CreateFolder {
            parent: None,
            name: name.clone(),
        }),
    )) {
        wire::Success::Library(library::Success::CreatedFolder(f)) => f,
        other => panic!("{other:?}"),
    };
    assert!(matches!(
        call(
            &mut host,
            &w,
            2,
            wire::Command::Library(library::Request::CreateFolder { parent: None, name })
        ),
        wire::Outcome::Failure(wire::Failure::Library(library::Failure {
            code: library::ErrorCode::AlreadyExists,
            ..
        }))
    ));
    let renamed = match success(call(
        &mut host,
        &w,
        3,
        wire::Command::Library(library::Request::RenameFolder {
            id: folder.id.clone(),
            expected_generation: folder.generation,
            name: library::Text::new("Edited locally").unwrap(),
        }),
    )) {
        wire::Success::Library(library::Success::RenamedFolder(f)) => f,
        other => panic!("{other:?}"),
    };
    assert!(matches!(
        call(
            &mut host,
            &w,
            4,
            wire::Command::Library(library::Request::RenameFolder {
                id: folder.id,
                expected_generation: folder.generation,
                name: library::Text::new("Stale").unwrap()
            })
        ),
        wire::Outcome::Failure(wire::Failure::Library(library::Failure {
            code: library::ErrorCode::Conflict,
            ..
        }))
    ));
    assert!(renamed.generation > folder.generation);
    let body = archive("Full private local library archive");
    let loaded = workspace::load_workspace(&body).unwrap();
    let selected = &loaded.documents[0];
    let payload = library::Payload {
        kind: library::PayloadKind::WorkspaceArchive,
        archive_hash: Digest::of(&body),
        bytes: Blob::new(body.clone()).unwrap(),
        selection: Some(library::NativeSelection {
            document_id: library::NativeId::new(&selected.id).unwrap(),
            revision: Digest::new(&selected.head).unwrap(),
            head_event: selected
                .head_event
                .as_ref()
                .map(|id| library::NativeId::new(id).unwrap()),
        }),
        sharing: Some(library::WorkspaceSharing::ExplicitWholeWorkspace),
    };
    let doc = match success(call(
        &mut host,
        &w,
        5,
        wire::Command::Library(library::Request::ImportDocument {
            folder: None,
            name: library::Text::new("Private design").unwrap(),
            payload,
        }),
    )) {
        wire::Success::Library(library::Success::Imported(d)) => d,
        other => panic!("{other:?}"),
    };
    match success(call(
        &mut host,
        &w,
        6,
        wire::Command::Library(library::Request::OpenDocument {
            id: doc.id,
            revision: None,
        }),
    )) {
        wire::Success::Library(library::Success::Opened { payload, .. }) => {
            assert_eq!(payload.bytes.as_slice(), body)
        }
        other => panic!("{other:?}"),
    }
}
fn event(frame: &Workspace, index: usize) -> EventBinding {
    let d = &frame.documents[index];
    EventBinding {
        document_id: d.id.clone(),
        event_id: d.head_event.clone().unwrap(),
        revision: d.head.clone(),
    }
}
#[test]
fn native_run_history_and_fromrun_material_survive_local_record_restart() {
    let disk = Disk::new();
    let source = Molecule::dna(
        "Source",
        "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna(
        "Independent target",
        source.sequence.as_str(),
        Topology::Linear,
    )
    .unwrap();
    let frame = Workspace::from_documents(
        "Private source events",
        vec![source.clone(), target.clone()],
        0,
    )
    .unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Actual original PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "stock".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("stock".into()),
            forward: Primer::new("F", "AGTCCGAT", "").unwrap(),
            reverse: Primer::new("R", "TGACGATC", "").unwrap(),
            template_strand: collagene_core::chemistry::Strand::Top,

            parental_template_treatment: None,
        }],
    };
    let recorded = run_lineage::record_run(
        &frame,
        &plan,
        event(&frame, 1),
        vec![InputEventBinding {
            input_id: "stock".into(),
            event: event(&frame, 0),
        }],
        false,
    )
    .unwrap();
    let product = &recorded.receipt.products[0];
    let origin = run_material::Selection {
        run_id: recorded.receipt.run_id.clone(),
        step_index: 0,
        event: EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        },
    };
    let selection = collagene_library_sharing::Selection {
        document_id: origin.event.document_id.clone(),
        revision: origin.event.revision.clone(),
        head_event: Some(origin.event.event_id.clone()),
    };
    let closure = collagene_library_sharing::project_private_document_closure(
        &recorded.workspace,
        &selection,
    )
    .unwrap();
    let bytes = workspace::save_workspace(&closure.workspace).unwrap();
    let payload = library::Payload {
        kind: library::PayloadKind::WorkspaceArchive,
        archive_hash: Digest::of(&bytes),
        bytes: Blob::new(bytes).unwrap(),
        selection: Some(library::NativeSelection {
            document_id: library::NativeId::new(&selection.document_id).unwrap(),
            revision: Digest::new(&selection.revision).unwrap(),
            head_event: selection
                .head_event
                .as_ref()
                .map(library::NativeId::new)
                .transpose()
                .unwrap(),
        }),
        sharing: Some(library::WorkspaceSharing::PrivateDocumentClosure),
    };
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    let id = match success(call(
        &mut host,
        &w,
        1,
        wire::Command::Library(library::Request::ImportDocument {
            folder: None,
            name: library::Text::new("PCR product").unwrap(),
            payload,
        }),
    )) {
        wire::Success::Library(library::Success::Imported(d)) => d.id,
        other => panic!("{other:?}"),
    };
    drop(host);
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    let body = match success(call(
        &mut host,
        &w,
        2,
        wire::Command::Library(library::Request::OpenDocument { id, revision: None }),
    )) {
        wire::Success::Library(library::Success::Opened { payload, .. }) => {
            payload.bytes.into_vec()
        }
        other => panic!("{other:?}"),
    };
    let loaded = workspace::load_workspace(&body).unwrap();
    assert_eq!(loaded.history.len(), closure.workspace.history.len());
    assert_eq!(
        run_material::reconstruct(&loaded, &origin)
            .unwrap()
            .report()
            .status,
        Status::ConsistentUnderAssumptions
    );
}

#[cfg(unix)]
#[test]
fn unix_new_roots_and_sqlite_files_are_private_and_insecure_existing_storage_is_rejected() {
    use std::os::unix::fs::{MetadataExt, PermissionsExt};
    let disk = Disk::new();
    let host = DesktopHost::open(&disk.0).unwrap();
    let root = std::fs::metadata(&disk.0).unwrap();
    assert_eq!(root.permissions().mode() & 0o777, 0o700);
    assert_eq!(root.uid(), unsafe { libc::geteuid() });
    for name in [
        "repository.sqlite",
        "preferences.sqlite",
        "repository.sqlite-wal",
        "repository.sqlite-shm",
        "preferences.sqlite-wal",
        "preferences.sqlite-shm",
    ] {
        if let Ok(meta) = std::fs::metadata(disk.0.join(name)) {
            assert_eq!(meta.permissions().mode() & 0o777, 0o600, "{name}");
            assert_eq!(meta.uid(), unsafe { libc::geteuid() });
        }
    }
    drop(host);
    std::fs::set_permissions(&disk.0, std::fs::Permissions::from_mode(0o755)).unwrap();
    assert!(DesktopHost::open(&disk.0).is_err());
    std::fs::set_permissions(&disk.0, std::fs::Permissions::from_mode(0o700)).unwrap();
    let file = disk.0.join("repository.sqlite");
    std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o644)).unwrap();
    let paused = DesktopHost::open(&disk.0)
        .expect("unsafe catalog permissions must leave view preferences accessible");
    assert!(
        !paused.catalog_available(),
        "unsafe catalog is never opened as authoritative material"
    );
    drop(paused);
    std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o600)).unwrap();
    assert!(DesktopHost::open(&disk.0).is_ok());
}
#[test]
fn native_mutation_replay_after_restart_retains_original_outcome_and_rejects_intent_reuse() {
    let disk = Disk::new();
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    let molecule = Molecule::dna("Native import", "ACGTACGT", Topology::Linear).unwrap();
    let bytes = collagene_core::protocol::save_document(&molecule).unwrap();
    let payload = library::Payload {
        kind: library::PayloadKind::NativeDocument,
        archive_hash: Digest::of(&bytes),
        bytes: Blob::new(bytes).unwrap(),
        selection: None,
        sharing: None,
    };
    let original = wire::Command::Library(library::Request::ImportDocument {
        folder: None,
        name: library::Text::new("Original free name").unwrap(),
        payload: payload.clone(),
    });
    let first = match success(call(&mut host, &w, 500, original.clone())) {
        wire::Success::Library(library::Success::Imported(d)) => d,
        other => panic!("{other:?}"),
    };
    success(call(
        &mut host,
        &w,
        501,
        wire::Command::Library(library::Request::RenameDocument {
            id: first.id.clone(),
            expected_generation: first.generation,
            name: library::Text::new("Renamed after original commit").unwrap(),
        }),
    ));
    drop(host);
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    match success(call(&mut host, &w, 500, original)) {
        wire::Success::Library(library::Success::Imported(d)) => assert_eq!(d, first),
        other => panic!("{other:?}"),
    }
    match success(call(
        &mut host,
        &w,
        502,
        wire::Command::Library(library::Request::Browse {
            parent: None,
            page: Default::default(),
        }),
    )) {
        wire::Success::Library(library::Success::Browsed(page)) => {
            assert_eq!(page.entries.len(), 1);
            assert!(
                matches!(&page.entries[0],library::Entry::Document(d) if d.id==first.id&&d.name.as_str()=="Renamed after original commit")
            );
        }
        other => panic!("{other:?}"),
    }
    drop(host);
    let mut host = DesktopHost::open(&disk.0).unwrap();
    let w = host.authorize_window().unwrap();
    let changed = wire::Command::Library(library::Request::ImportDocument {
        folder: None,
        name: library::Text::new("Different intent").unwrap(),
        payload,
    });
    assert!(matches!(
        call(&mut host, &w, 500, changed),
        wire::Outcome::Failure(wire::Failure::Invalid { .. })
    ));
}

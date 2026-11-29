use super::*;
use collagene_core::documents::workspace::Workspace;
use collagene_model::{Molecule, Topology};
fn native() -> (Workspace, native::Session) {
    let frame = Workspace::from_documents(
        "source",
        vec![Molecule::dna("source", "ACGT", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let native = native::Session::begin(
        &frame,
        vec![native::Entry {
            id: "one".into(),
            relative_name: "one.fa".into(),
            bytes: b">one\nACGT\n".to_vec(),
        }],
        native::Limits::default(),
    )
    .unwrap();
    (frame, native)
}
#[test]
fn sequence_job_reservation_rolls_back_and_idle_expiry_retires_queued_handles_before_refund() {
    let session = Session::default();
    let (_, native) = native();
    let bytes = native.reservation_bytes().unwrap();
    {
        let _pending = Reservation::begin(&session, bytes).unwrap();
        assert!(Reservation::begin(&session, bytes).is_err());
    }
    assert_eq!(session.store.lock().unwrap().used, 0);
    let reservation = Reservation::begin(&session, bytes).unwrap();
    let id = reservation.id.clone();
    reservation.commit(
        native,
        WorkspaceRef {
            id: "source".into(),
            revision: "source".into(),
        },
    );
    let retained = session.migration_job(&id).unwrap();
    let expiry = retained.lock().unwrap().last_used + IDLE_LIFETIME;
    session.expire_migration(expiry);
    let next = Reservation::begin(&session, bytes).unwrap();
    assert!(retained.lock().unwrap().native.is_none());
    assert_eq!(session.store.lock().unwrap().used, bytes);
    drop(next);
    assert_eq!(session.store.lock().unwrap().used, 0);
    assert!(session.migration_job(&id).is_err());
}

#[test]
fn sequence_job_capacity_refusal_and_stale_scope_preserve_store_inventory() {
    let session = Session::default();
    session.store.lock().unwrap().used = super::super::MAX_STORE_BYTES - 1;
    assert!(Reservation::begin(&session, 2).is_err());
    {
        let store = session.store.lock().unwrap();
        assert_eq!(store.used, super::super::MAX_STORE_BYTES - 1);
        assert!(!store.migration_pending);
        assert!(store.migration.is_none());
        assert!(store.workspaces.is_empty());
        assert!(store.artifacts.is_empty());
    }
    session.store.lock().unwrap().used = 0;
    let (_, native) = native();
    let context = native.context_revision().to_owned();
    let reservation = Reservation::begin(&session, native.reservation_bytes().unwrap()).unwrap();
    let id = reservation.id.clone();
    let reference = WorkspaceRef {
        id: "source".into(),
        revision: "source".into(),
    };
    reservation.commit(native, reference.clone());
    let job = session.migration_job(&id).unwrap();
    {
        let mut guard = job.lock().unwrap();
        assert!(
            guard
                .check(&id, &"0".repeat(64), &reference, Instant::now())
                .is_err()
        );
        assert!(
            guard
                .check(
                    &id,
                    &context,
                    &WorkspaceRef {
                        id: "another".into(),
                        revision: "another".into()
                    },
                    Instant::now()
                )
                .is_err()
        );
        assert!(
            guard
                .check(&id, &context, &reference, Instant::now())
                .is_ok()
        );
    }
    let mut guard = job.lock().unwrap();
    session.retire_migration(&job, &mut guard);
    assert!(guard.native.is_none());
    let store = session.store.lock().unwrap();
    assert_eq!(store.used, 0);
    assert!(store.workspaces.is_empty());
    assert!(store.artifacts.is_empty());
}

#[test]
fn authenticated_sequence_review_renews_idle_lease_but_forged_activity_does_not() {
    let session = Session::default();
    let (_, native) = native();
    let context = native.context_revision().to_owned();
    let bytes = native.reservation_bytes().unwrap();
    let reservation = Reservation::begin(&session, bytes).unwrap();
    let id = reservation.id.clone();
    let workspace = WorkspaceRef {
        id: "source".into(),
        revision: "source".into(),
    };
    reservation.commit(native, workspace.clone());
    let job = session.migration_job(&id).unwrap();
    let born = job.lock().unwrap().last_used;
    let reviewed = born + IDLE_LIFETIME / 2;
    {
        let mut guard = job.lock().unwrap();
        guard.check(&id, &context, &workspace, reviewed).unwrap();
    }
    // Review remains available past the original creation-time expiry.
    session.expire_migration(born + IDLE_LIFETIME);
    assert!(job.lock().unwrap().native.is_some());
    assert_eq!(session.store.lock().unwrap().used, bytes);
    let forged_at = reviewed + IDLE_LIFETIME / 2;
    {
        let mut guard = job.lock().unwrap();
        assert!(
            guard
                .check("forged", &context, &workspace, forged_at)
                .is_err()
        );
        assert!(
            guard
                .check(&id, &"0".repeat(64), &workspace, forged_at)
                .is_err()
        );
        let mut wrong_workspace = workspace.clone();
        wrong_workspace.revision = "changed".into();
        assert!(
            guard
                .check(&id, &context, &wrong_workspace, forged_at)
                .is_err()
        );
        assert_eq!(guard.last_used, reviewed);
    }
    // Actual inactivity retires even a still-held Arc before quota is refunded.
    session.expire_migration(reviewed + IDLE_LIFETIME);
    assert!(job.lock().unwrap().native.is_none());
    assert_eq!(session.store.lock().unwrap().used, 0);
    assert!(session.store.lock().unwrap().migration.is_none());
}

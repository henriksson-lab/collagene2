use super::*;
use collagene_core::{documents::workspace::Workspace, planning::combinatorial::batch};
use collagene_model::{Molecule, Topology};
fn native_session() -> native::Session {
    native::Session::begin(
        Workspace::from_documents(
            "Private source owner",
            vec![Molecule::dna("Source", "ACGT", Topology::Linear).unwrap()],
            0,
        )
        .unwrap(),
        native::Request {
            matrix: batch::Request {
                design: None,
                rows: vec![batch::RowRequest::DraftError {
                    id: "unfinished".into(),
                    name: "Unfinished row".into(),
                    choices: vec![],
                    message: "No parsed construct".into(),
                }],
            },
            options: Default::default(),
            limits: native::Limits {
                max_report_bytes: 4096,
                ..Default::default()
            },
        },
    )
    .unwrap()
}
#[test]
fn failed_start_and_exact_close_release_reservations_without_restoring_old_handles() {
    let session = Session::default();
    {
        let _reservation = Reservation::begin(&session, 8192).unwrap();
        assert_eq!(session.store.lock().unwrap().used, 8192);
    }
    assert_eq!(session.store.lock().unwrap().used, 0);
    assert_eq!(session.store.lock().unwrap().primer_proposal_pending, 0);
    let mut references = vec![];
    for _ in 0..MAX_SESSIONS {
        let native = native_session();
        let context = native.summary().context_revision;
        let reservation = Reservation::begin(&session, 8192).unwrap();
        let id = reservation.id.clone();
        reservation.commit(native);
        references.push((id, context));
    }
    assert!(Reservation::begin(&session, 8192).is_err());
    let (id, context) = references.remove(0);
    let old = session.primer_job(&id).unwrap();
    assert!(session.close_primer_job(&id, &"0".repeat(64)).is_err());
    assert_eq!(session.store.lock().unwrap().used, MAX_SESSIONS * 8192);
    session.close_primer_job(&id, &context).unwrap();
    assert!(old.lock().unwrap().get_mut(&context).is_err());
    assert!(session.primer_job(&id).is_err());
    for (id, context) in references {
        session.close_primer_job(&id, &context).unwrap();
    }
    assert_eq!(session.store.lock().unwrap().used, 0);
}
#[test]
fn close_cannot_reuse_quota_until_the_current_native_borrow_is_released() {
    let session = Session::default();
    let native = native_session();
    let context = native.summary().context_revision;
    let reservation = Reservation::begin(&session, 8192).unwrap();
    let id = reservation.id.clone();
    reservation.commit(native);
    let handle = session.primer_job(&id).unwrap();
    let guard = handle.lock().unwrap();
    let clone = session.clone();
    let close_id = id.clone();
    let close_context = context.clone();
    let (start_tx, start_rx) = std::sync::mpsc::channel();
    let (done_tx, done_rx) = std::sync::mpsc::channel();
    let closer = std::thread::spawn(move || {
        start_tx.send(()).unwrap();
        clone.close_primer_job(&close_id, &close_context).unwrap();
        done_tx.send(()).unwrap();
    });
    start_rx.recv().unwrap();
    assert!(done_rx.try_recv().is_err());
    assert_eq!(session.store.lock().unwrap().used, 8192);
    assert!(guard.get(&context).is_ok());
    drop(guard);
    closer.join().unwrap();
    done_rx.recv().unwrap();
    assert_eq!(session.store.lock().unwrap().used, 0);
    assert!(handle.lock().unwrap().get(&context).is_err());
}

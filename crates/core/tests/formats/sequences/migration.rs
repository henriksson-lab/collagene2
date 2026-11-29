//! Public native lifecycle: literal file bytes and existing archive/history owners.
use collagene_core::{
    documents::workspace::{self, Workspace},
    formats::migration::*,
};
use collagene_model::{Alphabet, Molecule, Topology};
fn frame() -> Workspace {
    Workspace::from_documents(
        "existing",
        vec![Molecule::dna("original", "ACGT", Topology::Circular).unwrap()],
        0,
    )
    .unwrap()
}
fn entry(id: &str, name: &str, bytes: &[u8]) -> Entry {
    Entry {
        id: id.into(),
        relative_name: name.into(),
        bytes: bytes.into(),
    }
}
fn decisions(session: &Session, actions: &[Action]) -> Vec<Decision> {
    let context = session.context_revision();
    actions
        .iter()
        .enumerate()
        .map(|(i, action)| {
            let row = session.inspect(context, i).unwrap().row;
            Decision {
                entry_id: row.id,
                entry_revision: row.entry_revision,
                action: action.clone(),
            }
        })
        .collect()
}
#[test]
fn literal_batch_options_skip_and_atomic_archive_reopen_preserve_distinct_occurrences() {
    let original = frame();
    let raw = b"\xef\xbb\xbf >same\r\n acgt \r\n";
    let mut session = Session::begin(
        &original,
        vec![
            entry("one", "a/source.fa", raw),
            entry("two", "b/source.fa", raw),
            entry("native", "unsupported.cm5", b"\x1aSESunknown"),
        ],
        Limits::default(),
    )
    .unwrap();
    let context = session.context_revision().to_owned();
    session.advance(&context, 0, Profile::Detect).unwrap();
    assert_eq!(
        session.inspect(&context, 0).unwrap().row.state,
        State::NeedsOptions
    );
    session
        .advance(
            &context,
            0,
            Profile::Fasta {
                alphabet: Alphabet::Dna,
            },
        )
        .unwrap();
    session
        .advance(
            &context,
            1,
            Profile::Fasta {
                alphabet: Alphabet::Dna,
            },
        )
        .unwrap();
    session.advance(&context, 2, Profile::Detect).unwrap();
    assert_eq!(
        session.inspect(&context, 2).unwrap().row.state,
        State::Unsupported
    );
    let actions = decisions(&session, &[Action::Import, Action::Import, Action::Skip]);
    let applied = session.apply(&original, &context, &actions).unwrap();
    applied.validate_binding(&context).unwrap();
    assert_eq!(original.documents.len(), 1);
    assert_eq!(applied.workspace.documents.len(), 3);
    assert_ne!(
        applied.receipt.imported[0].document_id,
        applied.receipt.imported[1].document_id
    );
    let source_hash = blake3::hash(raw).to_hex().to_string();
    assert_eq!(applied.workspace.attachments[&source_hash].bytes, raw);
    assert_eq!(applied.workspace.attachments.len(), 2); // one shared original and one receipt
    let reopened =
        workspace::load_workspace(&workspace::save_workspace(&applied.workspace).unwrap()).unwrap();
    assert_eq!(reopened.attachments[&source_hash].bytes, raw);
    for imported in &applied.receipt.imported {
        assert_eq!(
            reopened
                .head(&imported.document_id)
                .unwrap()
                .sequence
                .as_str(),
            "ACGT"
        );
        assert_eq!(
            reopened.head(&imported.document_id).unwrap().topology,
            Topology::Linear
        );
    }
    assert!(
        session
            .apply(&applied.workspace, &context, &actions)
            .is_err()
    );
}
#[test]
fn stale_workspace_options_and_incomplete_decisions_never_publish_partial_imports() {
    let original = frame();
    let mut session = Session::begin(
        &original,
        vec![entry("one", "one.fa", b">one\nAUGC\n")],
        Limits::default(),
    )
    .unwrap();
    let context = session.context_revision().to_owned();
    let old = decisions(&session, &[Action::Skip]);
    session
        .advance(
            &context,
            0,
            Profile::Fasta {
                alphabet: Alphabet::Rna,
            },
        )
        .unwrap();
    assert!(session.apply(&original, &context, &old).is_err());
    assert!(session.apply(&original, &context, &[]).is_err());
    let actions = decisions(&session, &[Action::Import]);
    let mut changed = original.clone();
    changed.name = "changed".into();
    assert!(session.apply(&changed, &context, &actions).is_err());
    assert_eq!(original.documents.len(), 1);
    assert!(original.attachments.is_empty());
    assert_eq!(
        session.inspect(&context, 0).unwrap().records[0].alphabet,
        Alphabet::Rna
    );
}
#[test]
fn shared_parser_and_retained_limits_are_monotonic_and_names_never_grant_paths() {
    let original = frame();
    assert!(
        Session::begin(
            &original,
            vec![entry("bad", "../private.fa", b">x\nACGT\n")],
            Limits::default()
        )
        .is_err()
    );
    let raw = b">x\nACGT\n";
    let mut limits = Limits::default();
    limits.max_parse_bytes = raw.len();
    limits.max_retained_bytes = 1;
    let mut session = Session::begin(&original, vec![entry("one", "one.fa", raw)], limits).unwrap();
    let context = session.context_revision().to_owned();
    session
        .advance(
            &context,
            0,
            Profile::Fasta {
                alphabet: Alphabet::Dna,
            },
        )
        .unwrap();
    assert_eq!(
        session.inspect(&context, 0).unwrap().row.state,
        State::NotEvaluatedLimit
    );
    assert!(
        session
            .advance(
                &context,
                0,
                Profile::Fasta {
                    alphabet: Alphabet::Dna
                }
            )
            .is_err()
    );
    assert_eq!(session.progress().parse_bytes, raw.len());
    assert!(
        session
            .apply(&original, &context, &decisions(&session, &[Action::Import]))
            .is_err()
    );
    let skipped = session
        .apply(&original, &context, &decisions(&session, &[Action::Skip]))
        .unwrap();
    assert_eq!(skipped.workspace.documents.len(), 1);
    assert_eq!(skipped.receipt.imported.len(), 0);
}

#[test]
fn private_worker_roundtrip_binds_current_selectors_options_workspace_and_close() {
    use collagene_core::protocol::{
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        session::AnalysisSession,
    };
    let workspace = frame();
    let entries = vec![entry("one", "one.fa", b">one\nACGT\n")];
    let limits = Limits::default();
    let context = preflight(&workspace, &entries, &limits).unwrap();
    let begin = Request {
        id: 1,
        revision: context.clone(),
        job: AnalysisJob::BeginSequenceMigration {
            workspace: workspace.clone(),
            entries,
            limits,
        },
    };
    let wire = begin.encode().unwrap();
    assert_eq!(
        postcard::take_from_bytes::<(u32, &str, u32)>(&wire[42..])
            .unwrap()
            .0
            .2,
        244
    );
    assert!(collagene_core::protocol::execution::process_request(&wire).is_err());
    let mut old = wire.clone();
    old[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    let mut worker = AnalysisSession::default();
    assert!(worker.process_request(&old).is_err());
    let first = worker.process_request(&wire).unwrap();
    assert_eq!(
        postcard::take_from_bytes::<(u32, &str, u32)>(&first[42..])
            .unwrap()
            .0
            .2,
        231
    );
    let result = Response::decode(&first).unwrap();
    assert!(matches!(
        result.result,
        AnalysisResult::SequenceMigrationProgress(_)
    ));
    let advance = Request {
        id: 2,
        revision: context.clone(),
        job: AnalysisJob::AdvanceSequenceMigration {
            context_revision: context.clone(),
            index: 0,
            profile: Profile::Fasta {
                alphabet: Alphabet::Dna,
            },
        },
    };
    worker.process_request(&advance.encode().unwrap()).unwrap();
    let inspect = Request {
        id: 3,
        revision: context.clone(),
        job: AnalysisJob::InspectSequenceMigration {
            context_revision: context.clone(),
            index: 0,
        },
    };
    let inspected =
        Response::decode(&worker.process_request(&inspect.encode().unwrap()).unwrap()).unwrap();
    let AnalysisResult::SequenceMigrationInspection(inspection) = inspected.result else {
        panic!("inspection")
    };
    let apply = Request {
        id: 4,
        revision: context.clone(),
        job: AnalysisJob::ApplySequenceMigration {
            workspace,
            context_revision: context.clone(),
            decisions: vec![Decision {
                entry_id: inspection.row.id,
                entry_revision: inspection.row.entry_revision,
                action: Action::Import,
            }],
        },
    };
    let applied =
        Response::decode(&worker.process_request(&apply.encode().unwrap()).unwrap()).unwrap();
    let AnalysisResult::SequenceMigrationApplied(applied) = applied.result else {
        panic!("application")
    };
    assert_eq!(applied.workspace.documents.len(), 2);
    applied.validate_binding(&context).unwrap();
    let mut tampered = applied.clone();
    tampered.receipt.imported[0].ordinal = 9;
    assert!(
        Response {
            id: 4,
            revision: context.clone(),
            result: AnalysisResult::SequenceMigrationApplied(tampered)
        }
        .encode()
        .is_err()
    );
    let close = Request {
        id: 5,
        revision: context.clone(),
        job: AnalysisJob::CloseSequenceMigration {
            context_revision: context,
        },
    };
    worker.process_request(&close.encode().unwrap()).unwrap();
    assert!(worker.process_request(&inspect.encode().unwrap()).is_err());
}

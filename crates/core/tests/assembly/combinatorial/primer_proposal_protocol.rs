//! Only a live worker session can apply a native library proposal.
use super::primer_proposals::fixture;
use collagene_core::{
    planning::combinatorial::primer_proposals::{self as native, Action, Decision},
    protocol::{
        execution::process_request,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        session::AnalysisSession,
    },
};

fn request(revision: &str, job: AnalysisJob) -> Vec<u8> {
    Request {
        id: 11,
        revision: revision.into(),
        job,
    }
    .encode()
    .unwrap()
}
fn response(session: &mut AnalysisSession, bytes: &[u8], expected_tag: u32) -> Response {
    let bytes = session.process_request(bytes).unwrap();
    let ((_, _, tag), _) = postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[42..]).unwrap();
    assert_eq!(tag, expected_tag);
    Response::decode(&bytes).unwrap()
}

#[test]
fn private_worker_proposals_preserve_rows_and_apply_only_explicit_decisions() {
    let (workspace, options) = fixture();
    let context = native::revision(&workspace, &options).unwrap();
    let begin = request(
        &context,
        AnalysisJob::BeginLibraryPrimerProposals {
            workspace: workspace.clone(),
            request: options.clone(),
        },
    );
    let ((_, _, tag), _) = postcard::take_from_bytes::<(u32, &str, u32)>(&begin[42..]).unwrap();
    assert_eq!(tag, 215);
    assert!(process_request(&begin).is_err());
    let mut session = AnalysisSession::default();
    let started = response(&mut session, &begin, 206);
    assert!(
        matches!(started.result, AnalysisResult::LibraryPrimerProposalProgress(p) if p.next_index == 0)
    );
    let mut decisions = Vec::new();
    for index in 0..options.matrix.rows.len() {
        let advance = request(
            &context,
            AnalysisJob::AdvanceLibraryPrimerProposals {
                context_revision: context.clone(),
                index,
            },
        );
        let advanced = response(&mut session, &advance, 206);
        let AnalysisResult::LibraryPrimerProposalProgress(p) = advanced.result else {
            panic!("progress")
        };
        let row = p.row.unwrap();
        decisions.push(Decision {
            construct_id: row.construct_id,
            row_revision: row.row_revision,
            action: if index == 0 {
                Action::Accept {
                    acknowledge_incomplete: true,
                }
            } else {
                Action::Skip
            },
        });
    }
    let inspection = request(
        &context,
        AnalysisJob::InspectLibraryPrimerProposal {
            context_revision: context.clone(),
            index: 0,
        },
    );
    assert!(matches!(response(&mut session, &inspection, 207).result,
        AnalysisResult::LibraryPrimerProposalInspection(i) if i.proposal.is_some()));
    let apply = request(
        &context,
        AnalysisJob::ApplyLibraryPrimerProposals {
            workspace,
            request: options.clone(),
            context_revision: context.clone(),
            decisions,
        },
    );
    assert!(AnalysisSession::default().process_request(&apply).is_err());
    let result = response(&mut session, &apply, 208);
    let AnalysisResult::LibraryPrimerProposalsApplied(applied) = result.result else {
        panic!("applied")
    };
    applied.validate_request(&options, &context).unwrap();
    assert_eq!(
        serde_json::to_value(&applied.matrix.rows[1]).unwrap(),
        serde_json::to_value(&options.matrix.rows[1]).unwrap()
    );
    assert_ne!(
        serde_json::to_value(&applied.matrix.rows[0]).unwrap(),
        serde_json::to_value(&options.matrix.rows[0]).unwrap()
    );
}

#[test]
fn rejected_begin_and_out_of_order_requests_leave_original_private_session_intact() {
    let (workspace, options) = fixture();
    let context = native::revision(&workspace, &options).unwrap();
    let mut session = AnalysisSession::default();
    let begin = request(
        &context,
        AnalysisJob::BeginLibraryPrimerProposals {
            workspace: workspace.clone(),
            request: options.clone(),
        },
    );
    session.process_request(&begin).unwrap();
    let mut old = begin.clone();
    old[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(session.process_request(&old).is_err());
    let invalid = Request {
        id: 12,
        revision: "0".repeat(64),
        job: AnalysisJob::BeginLibraryPrimerProposals {
            workspace,
            request: options,
        },
    };
    // Bypass outbound preflight to check the inbound worker's own admission.
    let payload = postcard::to_allocvec(&invalid).unwrap();
    let mut bytes = b"CGQ\0".to_vec();
    bytes.extend_from_slice(&WORKER_SCHEMA_VERSION.to_le_bytes());
    bytes.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    bytes.extend_from_slice(blake3::hash(&payload).as_bytes());
    bytes.extend_from_slice(&payload);
    assert!(session.process_request(&bytes).is_err());
    let skipped = request(
        &context,
        AnalysisJob::AdvanceLibraryPrimerProposals {
            context_revision: context.clone(),
            index: 1,
        },
    );
    assert!(session.process_request(&skipped).is_err());
    let first = request(
        &context,
        AnalysisJob::AdvanceLibraryPrimerProposals {
            context_revision: context.clone(),
            index: 0,
        },
    );
    assert!(matches!(response(&mut session, &first, 206).result,
        AnalysisResult::LibraryPrimerProposalProgress(p) if p.next_index == 1));
}

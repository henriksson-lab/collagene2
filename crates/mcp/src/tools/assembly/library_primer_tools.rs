//! Live native library primer proposals; only explicit complete decisions edit a matrix.
use super::combinatorial_tools::LibraryRequest;
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::{MAX_STORE_BYTES, primer_proposals::Reservation, references::WorkspaceRef},
};
use collagene_core::{
    cloning::overlap::extension::primers::Options,
    planning::combinatorial::primer_proposals as native,
};
use rmcp::{ErrorData, model::CallToolResult};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;

#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SessionRef {
    pub id: String,
    pub context_revision: String,
}
impl SessionRef {
    fn validate(&self) -> Result<(), ErrorData> {
        if self.id.is_empty()
            || self.id.len() > 64
            || self.id.chars().any(char::is_control)
            || self.context_revision.len() != 64
            || !self
                .context_revision
                .bytes()
                .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
        {
            return Err(bad(
                "bounded exact library-primer session reference required",
            ));
        }
        Ok(())
    }
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ProposalQuery {
    pub workspace: WorkspaceRef,
    pub matrix: LibraryRequest,
    pub options: Options,
    pub limits: native::Limits,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RowQuery {
    pub session: SessionRef,
    pub index: usize,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CloseQuery {
    pub session: SessionRef,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ApplyQuery {
    pub session: SessionRef,
    pub current: ProposalQuery,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, native::Decision, 256>")]
    pub decisions: Vec<native::Decision>,
}
impl CollageneServer {
    pub(crate) async fn library_primers_begin(
        &self,
        args: ProposalQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move|| {
            bounded_json_size(&args.matrix,32*1024*1024)?;
            let frame=server.session.restore_workspace(&args.workspace)?;
            let request=native::Request {matrix:args.matrix.into_native(&frame)?,options:args.options,limits:args.limits};
            native::preflight(&frame,&request).map_err(bad)?;
            let owned=bounded_json_size(&(&frame,&request),MAX_STORE_BYTES)?;
            let reserve=owned.checked_add(request.limits.max_report_bytes).ok_or_else(||bad("library-primer retention reservation overflow"))?;
            let reservation=Reservation::begin(&server.session,reserve)?;
            let session=native::Session::begin(frame,request).map_err(bad)?;
            if session.retained_bytes().map_err(bad)?>reserve {
                return Err(bad("native library-primer initialization exceeds reserved retention"));
            }
            let progress=session.summary();
            progress.validate_binding(&progress.context_revision).map_err(bad)?;
            let reference=SessionRef{id:reservation.id.clone(),context_revision:progress.context_revision.clone()};
            let result=output(json!({"session":reference,"progress":progress,"verified":false,"authority":"Private source-bound primer proposal session. Advance each original row; inspect and explicitly accept or skip all rows. No run, product or material is released."}))?;
            reservation.commit(session);
            Ok(result)
        }).await
    }
    pub(crate) async fn library_primers_advance(
        &self,
        args: RowQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            args.session.validate()?;
            let job = server.session.primer_job(&args.session.id)?;
            let mut guard = job.lock().unwrap();
            let progress = guard
                .get_mut(&args.session.context_revision)?
                .advance(&args.session.context_revision, args.index)
                .map_err(bad)?;
            progress
                .validate_binding(&args.session.context_revision)
                .map_err(bad)?;
            output(json!({"session":args.session,"progress":progress,"verified":false}))
        })
        .await
    }
    pub(crate) async fn library_primers_inspect(
        &self,
        args: RowQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move|| {
            args.session.validate()?;
            let job=server.session.primer_job(&args.session.id)?;
            let guard=job.lock().unwrap();
            let inspection=guard.get(&args.session.context_revision)?.inspect(&args.session.context_revision,args.index).map_err(bad)?;
            let text=bounded_json_limit(&inspection,32*1024*1024)?;
            let artifact=server.session.text_artifact(text,"application/json","library-primer-proposal.json")?;
            output(json!({"session":args.session,"row":inspection.row,"artifact_id":artifact,"verified":false,"authority":"Read-only proposal evidence. This artifact cannot recreate a live session or authorize application."}))
        }).await
    }
    pub(crate) async fn library_primers_apply(
        &self,
        args: ApplyQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move|| {
            if args.decisions.len()>256 {return Err(bad("at most256 explicit row decisions"));}
            args.session.validate()?;
            let job=server.session.primer_job(&args.session.id)?;
            let guard=job.lock().unwrap();
            guard.get(&args.session.context_revision)?;
            let frame=server.session.restore_workspace(&args.current.workspace)?;
            let request=native::Request {matrix:args.current.matrix.into_native(&frame)?,options:args.current.options,limits:args.current.limits};
            native::preflight(&frame,&request).map_err(bad)?;
            let applied=guard.get(&args.session.context_revision)?.apply(&frame,&request,&args.session.context_revision,&args.decisions).map_err(bad)?;
            applied.validate_request(&request,&args.session.context_revision).map_err(bad)?;
            let text=bounded_json_limit(&applied,32*1024*1024)?;
            let artifact=server.session.text_artifact(text,"application/json","reviewed-library-primer-matrix.json")?;
            let native::Applied {context_revision, request_revision, matrix, decisions} = applied;
            let matrix = LibraryRequest::from_native(matrix);
            output(json!({"session":args.session,"context_revision":context_revision,"request_revision":request_revision,"matrix":matrix,"decisions":decisions,"artifact_id":artifact,"verified":false,"authority":"Reviewed preparation declarations only. Compile and verify the normal selected constructs against their independent targets; no document, run, oligo order or product was released."}))
        }).await
    }
    pub(crate) async fn library_primers_close(
        &self,
        args: CloseQuery,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || {
            args.session.validate()?;
            server
                .session
                .close_primer_job(&args.session.id, &args.session.context_revision)?;
            output(json!({"closed":true,"session":args.session}))
        })
        .await
    }
}

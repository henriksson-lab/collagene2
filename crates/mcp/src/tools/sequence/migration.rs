//! Typed sequence batch lifecycle over the canonical private native session.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, output},
    },
    session::{migration::Reservation, references::WorkspaceRef},
};
use base64::{Engine as _, engine::general_purpose::STANDARD};
use collagene_core::formats::migration as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
const MAX_SOURCE_BYTES: usize = 8 << 20;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct File {
    pub id: String,
    /// Relative display name only, never a host path or URL.
    pub relative_name: String,
    /// Standard base64. All source files together may decode to at most8MiB.
    pub data_base64: String,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Handle {
    pub id: String,
    pub context_revision: String,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Action {
    Begin {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,File,1000>")]
        files: Vec<File>,
        #[serde(default)]
        limits: native::Limits,
    },
    Advance {
        job: Handle,
        index: usize,
        profile: native::Profile,
    },
    Inspect {
        job: Handle,
        index: usize,
    },
    Apply {
        job: Handle,
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_,native::Decision,1000>"
        )]
        decisions: Vec<native::Decision>,
    },
    Close {
        job: Handle,
    },
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub workspace: WorkspaceRef,
    pub action: Action,
}
impl Handle {
    fn validate(&self) -> Result<(), ErrorData> {
        if self.id.is_empty()
            || self.id.len() > 128
            || self.context_revision.len() != 64
            || !self
                .context_revision
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err(bad("invalid sequence import handle"));
        }
        Ok(())
    }
}
#[tool_router(router=migration_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Review and atomically import an explicit batch of supplied sequence files into one immutable workspace. Begin accepts standard-base64 files (8MiB total), exact relative display names and shared limits; it opens one private native job. Advance evaluates an entry with typed alphabet/profile options; Inspect returns actual bounded names, warnings and record counts. Apply requires the complete original-order Import/Skip roster with exact inspected entry revisions and the original workspace reference. Unsupported files can only be skipped; no CM5 decoding or filesystem/network access. Native source files and a decision receipt remain retained. Imported documents are independent sequence references, never verified physical material. Successful Apply closes the private job; Close releases it without publishing. Inspections/artifacts cannot recreate a job; at most one live/pending job per client session."
    )]
    pub(crate) async fn migrate_sequence_files(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || execute(&server, args)).await
    }
}

fn execute(server: &CollageneServer, args: Query) -> Result<CallToolResult, ErrorData> {
    match args.action {
        Action::Begin { files, limits } => {
            limits.validate().map_err(bad)?;
            if files.is_empty()
                || files.len() > limits.max_entries
                || files.len() > native::MAX_ENTRIES
            {
                return Err(bad("choose one to1000 files"));
            }
            let encoded = files.iter().try_fold(0usize, |n, f| {
                n.checked_add(f.data_base64.len())
                    .ok_or_else(|| bad("source size overflow"))
            })?;
            if encoded > MAX_SOURCE_BYTES.div_ceil(3) * 4 {
                return Err(bad("sequence batch exceeds8MiB decoded"));
            }
            let mut bytes = 0usize;
            let mut entries = Vec::new();
            for file in files {
                let data = STANDARD
                    .decode(file.data_base64)
                    .map_err(|_| bad("source data must be standard base64"))?;
                bytes = bytes
                    .checked_add(data.len())
                    .filter(|n| *n <= MAX_SOURCE_BYTES && *n <= limits.max_source_bytes)
                    .ok_or_else(|| bad("sequence batch exceeds its source limit"))?;
                entries.push(native::Entry {
                    id: file.id,
                    relative_name: file.relative_name,
                    bytes: data,
                });
            }
            let native_budget = bytes
                .checked_add(limits.max_retained_bytes)
                .and_then(|n| n.checked_add(limits.max_report_bytes))
                .ok_or_else(|| bad("sequence import reservation overflow"))?;
            // Source names/IDs remain owned alongside the native row report.
            // Reserve their copies and bounded container/scope overhead too.
            let metadata = entries.iter().try_fold(4096usize, |n, entry| {
                n.checked_add(entry.id.len())
                    .and_then(|n| n.checked_add(entry.relative_name.len()))
                    .and_then(|n| n.checked_add(512))
                    .filter(|n| *n <= native::MAX_REPORT_BYTES)
                    .ok_or_else(|| bad("sequence import metadata exceeds its limit"))
            })?;
            let reserved = native_budget
                .checked_add(metadata)
                .ok_or_else(|| bad("sequence import reservation overflow"))?;
            let reservation = Reservation::begin(&server.session, reserved)?;
            let workspace = server.session.restore_workspace(&args.workspace)?;
            native::preflight(&workspace, &entries, &limits).map_err(bad)?;
            let session = native::Session::begin(&workspace, entries, limits).map_err(bad)?;
            if session.reservation_bytes().map_err(bad)? != native_budget {
                return Err(bad("sequence import reservation changed"));
            }
            let progress = session.progress();
            let id = reservation.id.clone();
            let response = output(
                json!({"job":{"id":id,"context_revision":progress.context_revision},"progress":progress,"workspace":args.workspace}),
            )?;
            reservation.commit(session, args.workspace);
            Ok(response)
        }
        action => {
            let handle = match &action {
                Action::Advance { job, .. }
                | Action::Inspect { job, .. }
                | Action::Apply { job, .. }
                | Action::Close { job } => job,
                Action::Begin { .. } => unreachable!(),
            };
            handle.validate()?;
            let job = server.session.migration_job(&handle.id)?;
            let mut guard = job.lock().unwrap();
            guard.check(
                &handle.id,
                &handle.context_revision,
                &args.workspace,
                std::time::Instant::now(),
            )?;
            match action {
                Action::Advance {
                    job: handle,
                    index,
                    profile,
                } => {
                    let progress = guard
                        .native
                        .as_mut()
                        .ok_or_else(|| bad("closed sequence import"))?
                        .advance(&handle.context_revision, index, profile)
                        .map_err(bad)?;
                    progress
                        .validate_binding(&handle.context_revision)
                        .map_err(bad)?;
                    output(
                        json!({"job":{"id":handle.id,"context_revision":handle.context_revision},"progress":progress}),
                    )
                }
                Action::Inspect { job: handle, index } => {
                    let inspection = guard
                        .native
                        .as_ref()
                        .ok_or_else(|| bad("closed sequence import"))?
                        .inspect(&handle.context_revision, index)
                        .map_err(bad)?;
                    inspection
                        .validate_binding(&handle.context_revision)
                        .map_err(bad)?;
                    output(
                        json!({"job":{"id":handle.id,"context_revision":handle.context_revision},"inspection":inspection}),
                    )
                }
                Action::Apply {
                    job: handle,
                    decisions,
                } => {
                    let workspace = server.session.restore_workspace(&args.workspace)?;
                    let applied = guard
                        .native
                        .as_ref()
                        .ok_or_else(|| bad("closed sequence import"))?
                        .apply(&workspace, &handle.context_revision, &decisions)
                        .map_err(bad)?;
                    applied
                        .validate_binding(&handle.context_revision)
                        .map_err(bad)?;
                    let text = bounded_json_limit(&applied.receipt, native::MAX_REPORT_BYTES)?;
                    let summary = json!({"imported_records":applied.receipt.imported.len(),"entry_count":applied.receipt.rows.len(),"context_revision":handle.context_revision,"receipt_hash":applied.receipt_hash});
                    let result = server.session.commit_workspace_outputs_named(
                        applied.workspace,
                        Some((text, summary)),
                        None,
                        "sequence-migration.json",
                        native::STATEMENT,
                    )?;
                    server.session.retire_migration(&job, &mut guard);
                    Ok(result)
                }
                Action::Close { job: handle } => {
                    let response = output(json!({"closed":true,"job_id":handle.id}))?;
                    server.session.retire_migration(&job, &mut guard);
                    Ok(response)
                }
                Action::Begin { .. } => unreachable!(),
            }
        }
    }
}

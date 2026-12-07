//! Native workflow import under the collection's workspace and account lifetime.
use crate::io::imports::model::ImportPin;
use crate::workflow::view::{Controller, ImportDisposition};
use collagene_core::planning::workflow::MAX_FILE_BYTES;
use collagene_core::protocol::{
    request::Request,
    schema::{AnalysisJob, AnalysisResult},
};
use leptos::prelude::*;

pub(crate) struct ImportTask {
    controller: Controller,
    pin: ImportPin,
}
impl Controller {
    /// Capture authority before the first file read or native decode await.
    pub(crate) fn begin_import(self) -> Result<ImportTask, String> {
        if self.workspace_busy() {
            return Err("Wait for the workspace operation to finish.".into());
        }
        let epoch = self.workspace_epoch().ok_or("Workspace is not ready.")?;
        let connection = untrack(crate::library::library_client::analysis_connection);
        let owner = self.alive.get_value();
        let pin = self
            .imports
            .try_update_value(|imports| imports.start(epoch, connection, owner))
            .ok_or("Workspace is no longer available.")??;
        Ok(ImportTask {
            controller: self,
            pin,
        })
    }

    pub(crate) fn open_existing(self, id: u64) -> Result<(), String> {
        if !self
            .entries
            .with_untracked(|entries| entries.iter().any(|entry| entry.id == id))
        {
            return Err("This workflow has been removed.".into());
        }
        self.tabs.update(|tabs| tabs.open(&Self::document_id(id)));
        Ok(())
    }
}
impl ImportTask {
    pub(crate) fn cancellation(&self) -> std::sync::Arc<std::sync::atomic::AtomicBool> {
        self.pin.run.clone()
    }

    pub(crate) fn current(&self) -> bool {
        // Heap-owned flags must be checked before accessing disposed UI signals.
        self.pin.active()
            && !untrack(|| self.controller.workspace_busy())
            && self
                .controller
                .imports
                .try_with_value(|imports| {
                    imports.current(
                        &self.pin,
                        self.controller.workspace_epoch(),
                        untrack(crate::library::library_client::analysis_connection),
                    )
                })
                .unwrap_or(false)
    }

    /// None means the original owner/source was superseded; never surface stale errors.
    pub(crate) async fn load(
        &self,
        bytes: Vec<u8>,
        disposition: ImportDisposition,
        source_current: impl Fn() -> bool,
    ) -> Result<Option<u64>, String> {
        let current = || self.current() && source_current();
        if !current() {
            return Ok(None);
        }
        if bytes.len() > MAX_FILE_BYTES {
            return Err("Workflow file exceeds 8 MiB.".into());
        }
        let revision = blake3::hash(&bytes).to_hex().to_string();
        let reply = crate::platform::analysis::analyze_cancellable(
            Request {
                id: 0,
                revision,
                job: AnalysisJob::LoadWorkflow { bytes },
            },
            self.pin.run.clone(),
        )
        .await;
        if !current() {
            return Ok(None);
        }
        match reply?.result {
            AnalysisResult::WorkflowLoaded(workflow) => {
                self.controller.insert(workflow, disposition).map(Some)
            }
            AnalysisResult::Error(error) => Err(error),
            _ => Err("Unexpected workflow import response.".into()),
        }
    }
}
impl Drop for ImportTask {
    fn drop(&mut self) {
        let _ = self
            .controller
            .imports
            .try_update_value(|imports| imports.finish(&self.pin));
    }
}

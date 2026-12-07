//! Local scientific execution bound to a native window capability.
use crate::{DesktopExports, HostControl, HostError, HostResult, JobStart, WindowAccess};
use collagene_analysis_transport as wire;
use std::sync::Arc;
#[derive(Clone)]
pub struct DesktopAnalysis {
    host: collagene_analysis_host::Host,
    control: HostControl,
    exports: Arc<DesktopExports>,
}
impl DesktopAnalysis {
    pub(crate) fn new(control: HostControl, exports: Arc<DesktopExports>) -> Self {
        Self {
            host: collagene_analysis_host::Host::default(),
            control,
            exports,
        }
    }
    pub fn metadata_raw(&self, access: &WindowAccess, bytes: &[u8]) -> HostResult<Vec<u8>> {
        self.control.analysis_owner(access)?;
        wire::metadata::decode_request(bytes).map_err(|_| HostError::Wire)?;
        let response =
            collagene_analysis_host::metadata::response().map_err(|_| HostError::Wire)?;
        self.control.analysis_owner(access)?;
        Ok(response.to_vec())
    }
    pub fn dispatch_raw(&self, access: &WindowAccess, bytes: &[u8]) -> HostResult<Vec<u8>> {
        let owner = self.control.analysis_owner(access)?;
        let request = wire::decode_request(bytes).map_err(|_| HostError::Wire)?;
        if let wire::Command::CommitArtifact {
            artifact,
            operation_id,
        } = &request.command
        {
            let job = match self.control.begin_job(
                access,
                operation_id,
                collagene_library_protocol::Digest::of(bytes),
            )? {
                JobStart::Cached(reply) => {
                    wire::decode_response_for(&reply, &request).map_err(|_| HostError::Wire)?;
                    return Ok(reply);
                }
                JobStart::Run(job) => job,
            };
            let outcome = match self.host.artifact(&owner, request.session, artifact) {
                Err(error) => wire::Outcome::Failed(error),
                Ok(value) => match job.accept().and_then(|()| {
                    self.exports
                        .write(operation_id, &value.metadata().filename, value.bytes())
                }) {
                    Ok(collagene_desktop_protocol::Success::Exported { name, hash, bytes })
                        if hash == value.metadata().content_hash
                            && bytes == value.metadata().bytes =>
                    {
                        wire::Outcome::Saved {
                            artifact: artifact.clone(),
                            name,
                            hash,
                            bytes,
                        }
                    }
                    _ => wire::Outcome::Failed(wire::ErrorCode::Unavailable),
                },
            };
            let state = if matches!(outcome, wire::Outcome::Saved { .. }) {
                collagene_desktop_protocol::OperationState::Completed
            } else {
                collagene_desktop_protocol::OperationState::Failed
            };
            let response = wire::Response {
                request_id: request.request_id,
                session: request.session,
                outcome,
            };
            let reply =
                wire::encode_response_for(&response, &request).map_err(|_| HostError::Wire)?;
            let _ = job.finish(state, &reply);
            return Ok(reply);
        }
        let response = self.host.execute(&owner, &request);
        if self.control.check_window(access).is_err() {
            self.host.close_owner(&owner);
            return Err(HostError::Window);
        }
        wire::encode_response_for(&response, &request).map_err(|_| HostError::Wire)
    }
    pub fn close_window(&self, access: &WindowAccess) -> HostResult<()> {
        let owner = self.control.analysis_owner(access)?;
        self.host.close_owner(&owner);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn analysis_requires_this_hosts_live_native_window() {
        let directory = std::env::temp_dir().join(format!(
            "collagene-analysis-window-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let mut desktop = crate::DesktopHost::open(&directory).unwrap();
        let control = desktop.control();
        let access = desktop.authorize_window().unwrap();
        let host = desktop.open_analysis().unwrap();
        let request = wire::Request {
            request_id: 1,
            session: wire::SessionId::new([7; 16]).unwrap(),
            command: wire::Command::Close,
        };
        let frame = wire::encode_request(&request).unwrap();
        let response = host.dispatch_raw(&access, &frame).unwrap();
        assert_eq!(
            wire::decode_response_for(&response, &request)
                .unwrap()
                .outcome,
            wire::Outcome::Closed
        );
        assert!(
            host.dispatch_raw(&HostControl::new().authorize().unwrap(), &frame)
                .is_err()
        );
        control.revoke_window(&access).unwrap();
        assert!(host.dispatch_raw(&access, &frame).is_err());
        drop(host);
        drop(desktop);
        std::fs::remove_dir_all(directory).unwrap();
    }
    #[test]
    fn prepared_export_commits_after_guard_point_and_retries_same_receipt() {
        use collagene_core::{
            formats::sequence::file_service::{ExportProfile, ExportRequest},
            protocol::{request::Request as ScientificRequest, schema::AnalysisJob},
        };
        let directory = std::env::temp_dir().join(format!(
            "collagene-artifact-commit-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let mut desktop = crate::DesktopHost::open(&directory).unwrap();
        let access = desktop.authorize_window().unwrap();
        let host = desktop.open_analysis().unwrap();
        let molecule =
            collagene_model::Molecule::dna("saved", "ACGTACGT", collagene_model::Topology::Linear)
                .unwrap();
        let revision = molecule.revision();
        let export = ExportRequest {
            sources: Default::default(),
            molecule,
            profile: ExportProfile::NativeDocument,
        };
        let scientific = ScientificRequest {
            id: 1,
            revision: export.revision().unwrap(),
            job: AnalysisJob::ExportSequenceFile { request: export },
        }
        .encode()
        .unwrap();
        let session = wire::SessionId::new([4; 16]).unwrap();
        let prepare = wire::Request {
            request_id: 1,
            session,
            command: wire::Command::PrepareArtifact {
                frame: collagene_library_protocol::Blob::new(scientific).unwrap(),
            },
        };
        let reply = host
            .dispatch_raw(&access, &wire::encode_request(&prepare).unwrap())
            .unwrap();
        assert!(reply.len() < 2048);
        let wire::Outcome::Prepared(metadata) =
            wire::decode_response_for(&reply, &prepare).unwrap().outcome
        else {
            panic!("expected prepared export");
        };
        let operation_id =
            collagene_desktop_protocol::OperationId::new("op-aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa")
                .unwrap();
        let filename =
            collagene_desktop_protocol::export_file_name(&operation_id, &metadata.filename)
                .unwrap();
        let path = directory.join("exports").join(filename.as_str());
        assert!(!path.exists());
        let commit = wire::Request {
            request_id: 2,
            session,
            command: wire::Command::CommitArtifact {
                artifact: metadata.id.clone(),
                operation_id,
            },
        };
        let frame = wire::encode_request(&commit).unwrap();
        let first = host.dispatch_raw(&access, &frame).unwrap();
        let retry = host.dispatch_raw(&access, &frame).unwrap();
        assert_eq!(first, retry);
        assert!(
            matches!(wire::decode_response_for(&first,&commit).unwrap().outcome,wire::Outcome::Saved{hash,bytes,..} if hash==metadata.content_hash&&bytes==metadata.bytes)
        );
        let saved = std::fs::read(path).unwrap();
        assert_eq!(
            collagene_core::protocol::load_document(&saved)
                .unwrap()
                .revision(),
            revision
        );
        drop(host);
        drop(desktop);
        std::fs::remove_dir_all(directory).unwrap();
    }
}

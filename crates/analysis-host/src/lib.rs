//! Native, memory-only scientific sessions. Hosts supply identity out of band.
mod artifact;
pub mod metadata;
pub use artifact::Artifact;
use collagene_analysis_transport::{Command, ErrorCode, Outcome, Request, Response, SessionId};
use collagene_core::protocol::session::AnalysisSession;
use collagene_library_protocol::{Blob, Digest};
use std::{
    collections::BTreeMap,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, Instant},
};
#[derive(Clone)]
pub struct Host {
    inner: Arc<Mutex<Registry>>,
}
struct Registry {
    sessions: BTreeMap<(String, SessionId), Entry>,
    retired: BTreeMap<(String, SessionId), Instant>,
    last_sweep: Instant,
}
struct Entry {
    session: Arc<Session>,
    touched: Instant,
    charged: usize,
    artifacts: BTreeMap<Digest, Arc<Artifact>>,
}
struct Session {
    engine: Mutex<AnalysisSession>,
    busy: AtomicBool,
    closed: AtomicBool,
}
const MAX_SESSIONS: usize = 32;
const MAX_OWNER_SESSIONS: usize = 16;
const MAX_ACTIVE: usize = 2;
const MAX_INPUT_BYTES: usize = 512 << 20;
const MAX_SESSION_INPUT: usize = 256 << 20;
const MAX_ARTIFACT_TOTAL: usize = 256 << 20;
const TTL: Duration = Duration::from_secs(300);
#[derive(Clone, Copy)]
enum Task {
    Science,
    PrepareArtifact,
    Library,
}
impl Registry {
    fn sweep(&mut self) {
        if self.last_sweep.elapsed() < Duration::from_secs(1) {
            return;
        }
        self.last_sweep = Instant::now();
        self.retired.retain(|_, time| time.elapsed() <= TTL);
        self.sessions.retain(|_, entry| {
            if entry.touched.elapsed() > TTL {
                entry.session.closed.store(true, Ordering::Release);
            }
            !entry.session.closed.load(Ordering::Acquire)
                || entry.session.busy.load(Ordering::Acquire)
        });
    }
}
impl Default for Host {
    fn default() -> Self {
        Self {
            inner: Arc::new(Mutex::new(Registry {
                sessions: BTreeMap::new(),
                retired: BTreeMap::new(),
                last_sweep: Instant::now(),
            })),
        }
    }
}
impl Host {
    pub fn execute(&self, owner: &str, request: &Request) -> Response {
        let outcome = if owner.is_empty() || owner.len() > 1024 {
            Outcome::Failed(ErrorCode::Invalid)
        } else {
            match &request.command {
                Command::Close => self.close(owner, request.session),
                Command::KeepAlive => self.keep_alive(owner, request.session),
                Command::Execute { frame } => {
                    self.process(owner, request.session, frame.as_slice(), Task::Science)
                }
                Command::Library { frame } => {
                    self.process(owner, request.session, frame.as_slice(), Task::Library)
                }
                Command::PrepareArtifact { frame } => self.process(
                    owner,
                    request.session,
                    frame.as_slice(),
                    Task::PrepareArtifact,
                ),
                Command::FetchArtifact { artifact } => {
                    match self.artifact(owner, request.session, artifact) {
                        Ok(value) => Blob::new(value.bytes().to_vec())
                            .map(|bytes| Outcome::ArtifactBytes {
                                artifact: artifact.clone(),
                                bytes,
                            })
                            .unwrap_or(Outcome::Failed(ErrorCode::Limit)),
                        Err(error) => Outcome::Failed(error),
                    }
                }
                Command::CommitArtifact { .. } => Outcome::Failed(ErrorCode::Invalid),
            }
        };
        Response {
            request_id: request.request_id,
            session: request.session,
            outcome,
        }
    }
    fn keep_alive(&self, owner: &str, id: SessionId) -> Outcome {
        let Ok(mut registry) = self.inner.lock() else {
            return Outcome::Failed(ErrorCode::Unavailable);
        };
        let key = (owner.to_owned(), id);
        let Some(entry) = registry.sessions.get_mut(&key) else {
            return Outcome::Failed(ErrorCode::Expired);
        };
        if entry.session.closed.load(Ordering::Acquire) || entry.touched.elapsed() > TTL {
            entry.session.closed.store(true, Ordering::Release);
            if !entry.session.busy.load(Ordering::Acquire) {
                registry.sessions.remove(&key);
            }
            return Outcome::Failed(ErrorCode::Expired);
        }
        entry.touched = Instant::now();
        Outcome::Alive
    }
    fn close(&self, owner: &str, id: SessionId) -> Outcome {
        let Ok(mut registry) = self.inner.lock() else {
            return Outcome::Failed(ErrorCode::Unavailable);
        };
        registry.sweep();
        let key = (owner.to_owned(), id);
        if !registry.retired.contains_key(&key) {
            if registry.retired.len() >= 32768
                || registry
                    .retired
                    .keys()
                    .filter(|(o, _)| o.as_str() == owner)
                    .count()
                    >= 8192
            {
                if let Some(entry) = registry.sessions.get(&key) {
                    entry.session.closed.store(true, Ordering::Release);
                }
                return Outcome::Failed(ErrorCode::Limit);
            }
            registry.retired.insert(key.clone(), Instant::now());
        }
        if let Some(entry) = registry.sessions.get(&key) {
            entry.session.closed.store(true, Ordering::Release);
            if !entry.session.busy.load(Ordering::Acquire) {
                registry.sessions.remove(&key);
            }
        }
        Outcome::Closed
    }
    pub fn close_owner(&self, owner: &str) {
        if let Ok(mut registry) = self.inner.lock() {
            registry.sessions.retain(|(entry_owner, _), entry| {
                if entry_owner != owner {
                    return true;
                }
                entry.session.closed.store(true, Ordering::Release);
                entry.session.busy.load(Ordering::Acquire)
            });
        }
    }
    pub fn artifact(
        &self,
        owner: &str,
        id: SessionId,
        artifact: &Digest,
    ) -> Result<Arc<Artifact>, ErrorCode> {
        let mut registry = self.inner.lock().map_err(|_| ErrorCode::Unavailable)?;
        let entry = registry
            .sessions
            .get_mut(&(owner.to_owned(), id))
            .ok_or(ErrorCode::Expired)?;
        if entry.touched.elapsed() > TTL || entry.session.closed.load(Ordering::Acquire) {
            return Err(ErrorCode::Expired);
        }
        entry.touched = Instant::now();
        entry
            .artifacts
            .get(artifact)
            .cloned()
            .ok_or(ErrorCode::Expired)
    }
    fn process(&self, owner: &str, id: SessionId, bytes: &[u8], task: Task) -> Outcome {
        let key = (owner.to_owned(), id);
        let session = {
            let Ok(mut registry) = self.inner.lock() else {
                return Outcome::Failed(ErrorCode::Unavailable);
            };
            registry.sweep();
            if registry.retired.contains_key(&key) {
                return Outcome::Failed(ErrorCode::Expired);
            }
            let active = registry
                .sessions
                .values()
                .filter(|e| e.session.busy.load(Ordering::Acquire))
                .count();
            if active >= MAX_ACTIVE {
                return Outcome::Failed(ErrorCode::Busy);
            }
            let charged: usize = registry.sessions.values().map(|e| e.charged).sum();
            if bytes.len() > MAX_INPUT_BYTES.saturating_sub(charged) {
                return Outcome::Failed(ErrorCode::Limit);
            }
            if !registry.sessions.contains_key(&key) {
                if registry.sessions.len() >= MAX_SESSIONS
                    || registry
                        .sessions
                        .keys()
                        .filter(|(o, _)| o.as_str() == owner)
                        .count()
                        >= MAX_OWNER_SESSIONS
                {
                    return Outcome::Failed(ErrorCode::Limit);
                }
                registry.sessions.insert(
                    key.clone(),
                    Entry {
                        session: Arc::new(Session {
                            engine: Mutex::new(AnalysisSession::default()),
                            busy: AtomicBool::new(false),
                            closed: AtomicBool::new(false),
                        }),
                        touched: Instant::now(),
                        charged: 0,
                        artifacts: BTreeMap::new(),
                    },
                );
            }
            let entry = registry.sessions.get_mut(&key).unwrap();
            if entry.session.closed.load(Ordering::Acquire) {
                return Outcome::Failed(ErrorCode::Expired);
            }
            if entry.session.busy.swap(true, Ordering::AcqRel) {
                return Outcome::Failed(ErrorCode::Busy);
            }
            if bytes.len() > MAX_SESSION_INPUT.saturating_sub(entry.charged) {
                entry.session.busy.store(false, Ordering::Release);
                return Outcome::Failed(ErrorCode::Limit);
            }
            entry.charged += bytes.len();
            entry.touched = Instant::now();
            entry.session.clone()
        };
        let admission = if matches!(task, Task::PrepareArtifact) {
            let decoded = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                artifact::Admission::decode(bytes)
            }))
            .unwrap_or_else(|_| {
                session.closed.store(true, Ordering::Release);
                Err(ErrorCode::Unavailable)
            });
            match decoded {
                Ok(value) => Some(value),
                Err(error) => {
                    if let Ok(mut registry) = self.inner.lock() {
                        session.busy.store(false, Ordering::Release);
                        if session.closed.load(Ordering::Acquire) {
                            registry.sessions.remove(&key);
                            return Outcome::Failed(ErrorCode::Cancelled);
                        }
                    }
                    return Outcome::Failed(error);
                }
            }
        } else {
            None
        };
        // Never hold the registry lock during scientific work. Closing marks the
        // session while this lease retains its quota until execution completes.
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if session.closed.load(Ordering::Acquire) {
                return Err(String::new());
            }
            match task {
                Task::Library => {
                    collagene_library_sharing::service::process(bytes).map_err(|_| String::new())
                }
                Task::Science | Task::PrepareArtifact => session
                    .engine
                    .lock()
                    .map_err(|_| String::new())
                    .and_then(|mut engine| {
                        engine.process_request(bytes).map_err(|error| {
                            if matches!(task, Task::PrepareArtifact) {
                                error.to_string()
                            } else {
                                String::new()
                            }
                        })
                    }),
            }
        }));
        let prepared = match (&result, admission) {
            (Ok(Ok(bytes)), Some(admission)) => Some(
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| admission.extract(bytes)))
                    .unwrap_or_else(|_| {
                        session.closed.store(true, Ordering::Release);
                        Err(artifact::Rejection::Code(ErrorCode::Unavailable))
                    }),
            ),
            (Ok(Err(message)), Some(_)) if !message.is_empty() => {
                Some(Err(artifact::Rejection::Message(message.clone())))
            }
            (_, Some(_)) => Some(Err(artifact::Rejection::Code(ErrorCode::Invalid))),
            _ => None,
        };
        let closed;
        let mut artifact_result = None;
        if let Ok(mut registry) = self.inner.lock() {
            closed = session.closed.load(Ordering::Acquire);
            session.busy.store(false, Ordering::Release);
            if closed || result.is_err() {
                registry.sessions.remove(&key);
            } else if let Some(prepared) = prepared {
                artifact_result = Some(match prepared {
                    Err(artifact::Rejection::Code(error)) => Outcome::Failed(error),
                    Err(artifact::Rejection::Message(message)) => {
                        let bounded: String = message
                            .chars()
                            .scan(0usize, |used, c| {
                                *used += c.len_utf8();
                                (*used <= 4096).then_some(c)
                            })
                            .collect();
                        match collagene_library_protocol::Text::new(bounded) {
                            Ok(message) if !message.is_empty() => Outcome::Rejected {
                                code: ErrorCode::Unavailable,
                                message,
                            },
                            _ => Outcome::Failed(ErrorCode::Unavailable),
                        }
                    }
                    Ok(value) => {
                        let stored: usize = registry
                            .sessions
                            .values()
                            .flat_map(|e| e.artifacts.values())
                            .map(|a| a.bytes().len())
                            .sum();
                        let entry = registry.sessions.get_mut(&key).unwrap();
                        let previous = entry
                            .artifacts
                            .get(&value.metadata().id)
                            .map_or(0, |a| a.bytes().len());
                        if (entry.artifacts.len() >= 8 && previous == 0)
                            || value.bytes().len()
                                > MAX_ARTIFACT_TOTAL.saturating_sub(stored - previous)
                        {
                            Outcome::Failed(ErrorCode::Limit)
                        } else {
                            let metadata = value.metadata().clone();
                            entry.artifacts.insert(metadata.id.clone(), Arc::new(value));
                            Outcome::Prepared(metadata)
                        }
                    }
                });
            }
        } else {
            session.busy.store(false, Ordering::Release);
            return Outcome::Failed(ErrorCode::Unavailable);
        }
        if closed {
            return Outcome::Failed(ErrorCode::Cancelled);
        }
        if let Some(result) = artifact_result {
            return result;
        }
        match result {
            Ok(Ok(bytes)) => Blob::new(bytes)
                .map(Outcome::Executed)
                .unwrap_or(Outcome::Failed(ErrorCode::Limit)),
            Ok(Err(_)) => Outcome::Failed(ErrorCode::Invalid),
            Err(_) => Outcome::Failed(ErrorCode::Unavailable),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{
        protocol::{request::Request as ScientificRequest, schema::AnalysisJob},
        tracks::view::{TrackOptions, TrackWindow},
    };
    fn execute(host: &Host, owner: &str, id: SessionId, request: ScientificRequest) -> Outcome {
        host.execute(
            owner,
            &Request {
                request_id: 1,
                session: id,
                command: Command::Execute {
                    frame: Blob::new(request.encode().unwrap()).unwrap(),
                },
            },
        )
        .outcome
    }
    #[test]
    fn retained_sources_are_owner_scoped_and_close_discards_them() {
        let host = Host::default();
        let id = SessionId::new([1; 16]).unwrap();
        let molecule = collagene_model::Molecule::dna(
            "source",
            &"ACGT".repeat(20),
            collagene_model::Topology::Linear,
        )
        .unwrap();
        let revision = molecule.revision();
        assert!(matches!(
            execute(
                &host,
                "lab/member-a",
                id,
                ScientificRequest {
                    id: 1,
                    revision: revision.clone(),
                    job: AnalysisJob::PrepareTracks { molecule }
                }
            ),
            Outcome::Executed(_)
        ));
        let heartbeat = Request {
            request_id: 9,
            session: id,
            command: Command::KeepAlive,
        };
        assert!(matches!(
            host.execute("lab/member-a", &heartbeat).outcome,
            Outcome::Alive
        ));
        assert!(matches!(
            host.execute("unknown", &heartbeat).outcome,
            Outcome::Failed(ErrorCode::Expired)
        ));
        let query = || ScientificRequest {
            id: 2,
            revision: revision.clone(),
            job: AnalysisJob::CachedViewTracks {
                window: TrackWindow { start: 0, end: 10 },
                options: TrackOptions::default(),
            },
        };
        assert!(matches!(
            execute(&host, "lab/member-b", id, query()),
            Outcome::Failed(ErrorCode::Invalid)
        ));
        assert!(matches!(
            execute(&host, "lab/member-a", id, query()),
            Outcome::Executed(_)
        ));
        host.execute(
            "lab/member-a",
            &Request {
                request_id: 3,
                session: id,
                command: Command::Close,
            },
        );
        assert!(matches!(
            execute(&host, "lab/member-a", id, query()),
            Outcome::Failed(ErrorCode::Expired)
        ));
        assert!(matches!(
            host.execute("lab/member-a", &heartbeat).outcome,
            Outcome::Failed(ErrorCode::Expired)
        ));
    }
    #[test]
    fn busy_and_closed_sessions_remain_admitted_until_work_releases_them() {
        let host = Host::default();
        let id = SessionId::new([2; 16]).unwrap();
        let key = ("owner".to_owned(), id);
        let session = Arc::new(Session {
            engine: Mutex::new(AnalysisSession::default()),
            busy: AtomicBool::new(true),
            closed: AtomicBool::new(false),
        });
        host.inner.lock().unwrap().sessions.insert(
            key.clone(),
            Entry {
                session: session.clone(),
                touched: Instant::now(),
                charged: 1,
                artifacts: BTreeMap::new(),
            },
        );
        assert!(matches!(
            host.process("owner", id, &[], Task::Science),
            Outcome::Failed(ErrorCode::Busy)
        ));
        host.close("owner", id);
        assert!(host.inner.lock().unwrap().sessions.contains_key(&key));
        assert!(session.closed.load(Ordering::Acquire));
        session.busy.store(false, Ordering::Release);
        host.close("owner", id);
        assert!(!host.inner.lock().unwrap().sessions.contains_key(&key));
    }
    #[test]
    fn retained_artifacts_are_bound_to_owner_session_and_disposal() {
        use collagene_core::formats::sequence::file_service::{ExportProfile, ExportRequest};
        let host = Host::default();
        let session = SessionId::new([8; 16]).unwrap();
        let molecule = collagene_model::Molecule::dna(
            "native-export",
            "ACGTACGT",
            collagene_model::Topology::Linear,
        )
        .unwrap();
        let export = ExportRequest {
            sources: Default::default(),
            molecule,
            profile: ExportProfile::NativeDocument,
        };
        let frame = ScientificRequest {
            id: 9,
            revision: export.revision().unwrap(),
            job: AnalysisJob::ExportSequenceFile { request: export },
        }
        .encode()
        .unwrap();
        let result = host.execute(
            "lab/owner",
            &Request {
                request_id: 1,
                session,
                command: Command::PrepareArtifact {
                    frame: Blob::new(frame).unwrap(),
                },
            },
        );
        let Outcome::Prepared(metadata) = result.outcome else {
            panic!("expected artifact metadata");
        };
        let fetch = Request {
            request_id: 2,
            session,
            command: Command::FetchArtifact {
                artifact: metadata.id.clone(),
            },
        };
        assert!(matches!(
            host.execute("lab/other", &fetch).outcome,
            Outcome::Failed(ErrorCode::Expired)
        ));
        let Outcome::ArtifactBytes { bytes, .. } = host.execute("lab/owner", &fetch).outcome else {
            panic!("expected artifact bytes");
        };
        assert_eq!(Digest::of(bytes.as_slice()), metadata.content_hash);
        assert_eq!(bytes.len() as u64, metadata.bytes);
        host.execute(
            "lab/owner",
            &Request {
                request_id: 3,
                session,
                command: Command::Close,
            },
        );
        assert!(matches!(
            host.execute("lab/owner", &fetch).outcome,
            Outcome::Failed(ErrorCode::Expired)
        ));
    }
    #[test]
    fn closing_before_queued_execution_prevents_reopening_the_session() {
        let host = Host::default();
        let session = SessionId::new([6; 16]).unwrap();
        host.execute(
            "owner",
            &Request {
                request_id: 1,
                session,
                command: Command::Close,
            },
        );
        assert!(matches!(
            host.process("owner", session, &[], Task::Science),
            Outcome::Failed(ErrorCode::Expired)
        ));
        assert!(host.inner.lock().unwrap().sessions.is_empty());
    }
}

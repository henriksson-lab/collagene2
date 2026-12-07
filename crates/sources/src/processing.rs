//! CPU processing retains its caller's admission lease until the work actually ends.
use crate::SourceError;
use std::sync::Arc;

#[derive(Clone)]
pub struct Processing {
    lease: Arc<dyn Send + Sync>,
}
impl Processing {
    /// A host passes its owned admission permit. Standalone callers pass `()`.
    pub fn new(lease: impl Send + Sync + 'static) -> Self {
        Self {
            lease: Arc::new(lease),
        }
    }

    pub async fn run<T: Send + 'static>(
        &self,
        work: impl FnOnce() -> T + Send + 'static,
    ) -> Result<T, SourceError> {
        let lease = self.lease.clone();
        tokio::task::spawn_blocking(move || {
            let _lease = lease;
            work()
        })
        .await
        .map_err(|_| SourceError::ProcessingFailed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Duration;

    #[tokio::test(flavor = "current_thread")]
    async fn cancellation_keeps_admission_until_cpu_processing_finishes() {
        let gate = Arc::new(tokio::sync::Semaphore::new(1));
        let processing = Processing::new(gate.clone().acquire_owned().await.unwrap());
        let (started, waiting) = tokio::sync::oneshot::channel();
        let (release, blocked) = std::sync::mpsc::channel();
        let task = tokio::spawn(async move {
            processing
                .run(move || {
                    let _ = started.send(());
                    blocked.recv_timeout(Duration::from_secs(5)).unwrap();
                })
                .await
        });
        tokio::time::timeout(Duration::from_secs(2), waiting)
            .await
            .unwrap()
            .unwrap();
        // On this single runtime thread, the heartbeat must run while processing
        // is blocked. A synchronous parser on the runtime would prevent this.
        tokio::time::timeout(
            Duration::from_secs(1),
            tokio::time::sleep(Duration::from_millis(1)),
        )
        .await
        .unwrap();
        task.abort();
        assert!(task.await.unwrap_err().is_cancelled());
        assert!(gate.clone().try_acquire_owned().is_err());
        release.send(()).unwrap();
        let permit = tokio::time::timeout(Duration::from_secs(2), gate.acquire_owned())
            .await
            .unwrap()
            .unwrap();
        drop(permit);
    }
}

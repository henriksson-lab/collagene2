//! The response body owns inference: dropping the connection cancels the future.
use super::*;
use std::{future::Future, pin::Pin};
use tokio::sync::mpsc;
type Answer = Pin<Box<dyn Future<Output = chat::Response> + Send>>;
struct Conversation {
    answer: Option<Answer>,
    events: mpsc::UnboundedReceiver<chat::ToolCall>,
    terminal: Option<chat::Response>,
    finished: bool,
    authorized: Box<dyn Fn() -> bool + Send>,
}
impl Conversation {
    async fn next(mut self) -> Option<(std::result::Result<Vec<u8>, std::io::Error>, Self)> {
        if self.finished {
            return None;
        }
        let event = loop {
            if !(self.authorized)() {
                self.answer = None;
                self.finished = true;
                break chat::Response::Failed {
                    message: "Reconnect to the lab to use AI chat.".into(),
                };
            }
            if let Ok(call) = self.events.try_recv() {
                break chat::Response::ToolCall(call);
            }
            if let Some(terminal) = self.terminal.take() {
                self.finished = true;
                break terminal;
            }
            let answer = self.answer.as_mut()?;
            tokio::select! {
                biased;
                Some(call)=self.events.recv()=>break chat::Response::ToolCall(call),
                terminal=answer=>{self.answer=None;self.terminal=Some(terminal);}
            }
        };
        let event = if !(self.authorized)() {
            self.answer = None;
            self.finished = true;
            chat::Response::Failed {
                message: "Reconnect to the lab to use AI chat.".into(),
            }
        } else {
            event
        };
        let frame = chat::encode_stream_frame(&event).map_err(std::io::Error::other);
        Some((frame, self))
    }
}
pub(super) fn response(
    state: ServerState,
    host: collagene_chat_host::Host,
    molecule: collagene_model::Molecule,
    sources: Vec<chat::Source>,
    selection: Option<(usize, usize)>,
    selected_feature: Option<usize>,
    messages: Vec<chat::Message>,
    selection_model: chat::ModelChoice,
    planning_instruction: std::result::Result<String, String>,
    recording: Option<collagene_chat_history::QueuedTurn>,
    authorized: impl Fn() -> bool + Send + 'static,
    permit: tokio::sync::OwnedSemaphorePermit,
) -> Response {
    let (sender, events) = mpsc::unbounded_channel();
    let answer = Box::pin(async move {
        let _permit = permit;
        let observer: collagene_chat_host::ToolObserver = Arc::new(move |event| {
            let _ = sender.send(event);
        });
        let trace_state = state.clone();
        let trace_turn = recording.clone();
        let trace: collagene_chat_host::TraceObserver = Arc::new(move |event| {
            if let Some(turn) = &trace_turn {
                trace_state
                    .0
                    .chat
                    .history
                    .event(turn, &event.kind, event.payload);
            }
        });
        let response = match planning_instruction {
            Err(message) => chat::Response::Failed { message },
            Ok(planning_instruction) => match tokio::time::timeout(
                collagene_chat_host::CHAT_BUDGET + Duration::from_secs(15),
                host.chat(
                    molecule,
                    sources,
                    selection,
                    selected_feature,
                    messages,
                    selection_model,
                    planning_instruction,
                    observer,
                    trace,
                ),
            )
            .await
            {
                Ok(response) => response,
                Err(_) => chat::Response::Failed {
                    message: "The AI request timed out. Try a shorter question.".into(),
                },
            },
        };
        if let Some(turn) = &recording {
            let status = if matches!(
                response,
                chat::Response::Answer { .. } | chat::Response::NativeProposal { .. }
            ) {
                collagene_chat_history::Status::Complete
            } else {
                collagene_chat_history::Status::Failed
            };
            if let chat::Response::Failed { message } = &response {
                state
                    .0
                    .chat
                    .history
                    .event(turn, "error", serde_json::json!({"message":message}));
            }
            state.0.chat.history.finish(turn, status).await;
        }
        response
    });
    let conversation = Conversation {
        answer: Some(answer),
        events,
        terminal: None,
        finished: false,
        authorized: Box::new(authorized),
    };
    let stream = futures_util::stream::unfold(conversation, Conversation::next);
    let mut response = Response::new(Body::from_stream(stream));
    response.headers_mut().insert(
        header::CONTENT_TYPE,
        HeaderValue::from_static(chat::STREAM_MEDIA_TYPE),
    );
    response
        .headers_mut()
        .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    response
        .headers_mut()
        .insert("x-accel-buffering", HeaderValue::from_static("no"));
    response
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicBool, Ordering};
    struct Dropped(Arc<AtomicBool>);
    impl Drop for Dropped {
        fn drop(&mut self) {
            self.0.store(true, Ordering::SeqCst);
        }
    }
    #[tokio::test]
    async fn progress_arrives_before_the_answer_and_disconnect_drops_inference() {
        let (sender, events) = mpsc::unbounded_channel();
        let (release, _waiting) = tokio::sync::oneshot::channel::<()>();
        let dropped = Arc::new(AtomicBool::new(false));
        let probe = Dropped(dropped.clone());
        let answer = Box::pin(async move {
            let _probe = probe;
            let _release = release;
            sender
                .send(chat::ToolCall {
                    index: 1,
                    name: "translate_cds".into(),
                    stage: chat::ToolStage::Started,
                    details: "Feature: 1".into(),
                })
                .unwrap();
            std::future::pending::<chat::Response>().await
        });
        let conversation = Conversation {
            answer: Some(answer),
            events,
            terminal: None,
            finished: false,
            authorized: Box::new(|| true),
        };
        let (frame, conversation) =
            tokio::time::timeout(Duration::from_secs(1), conversation.next())
                .await
                .unwrap()
                .unwrap();
        let mut decoder = chat::StreamDecoder::default();
        assert!(matches!(
            decoder.push(&frame.unwrap()).unwrap().as_slice(),
            [chat::Response::ToolCall(_)]
        ));
        drop(conversation);
        assert!(dropped.load(Ordering::SeqCst));
    }
}

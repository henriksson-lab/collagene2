use super::*;
use std::{
    collections::VecDeque,
    sync::{Arc, Mutex},
};

async fn gap_fixture() -> (Molecule, String, Session, Catalog, Vec<Value>) {
    let mut state = 731u64;
    let bases = (0..180)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize] as char
        })
        .collect::<String>();
    let mut molecule =
        Molecule::dna("template", &bases, collagene_model::Topology::Circular).unwrap();
    for (name, start, end) in [("Promoter example", 10, 40), ("Reporter example", 60, 100)] {
        molecule.features.push(collagene_model::Feature {
            kind: "misc_feature".into(),
            location: collagene_model::Location::range(start, end),
            needs_review: false,
            qualifiers: vec![("label".into(), Some(name.into()))],
        });
    }
    let permit = Arc::new(tokio::sync::Semaphore::new(1))
        .acquire_owned()
        .await
        .unwrap();
    let session = Session::open(&molecule, &[], permit).await.unwrap();
    let catalog = Catalog::new(session.definitions().await.unwrap()).unwrap();
    let messages = initial_messages(
        &document::context(&molecule, &[], &session.sources, None, None).unwrap(),
        vec![Message {
            role: Role::User,
            content: "Remove the part between promoter and reporter.".into(),
        }],
        "",
    );
    (molecule, bases, session, catalog, messages)
}

#[tokio::test]
async fn native_gap_design_delivers_workflow_without_artifact_paging() {
    let (molecule, bases, session, mut catalog, messages) = gap_fixture().await;
    let provider = ScriptedProvider::new(vec![
        calls(vec![call(
            "design",
            "plan_construct",
            json!({"name":"Gap deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"between_features","upstream":0,"downstream":1},"insert":[]}}),
        )]),
        text("The workflow removes 20 bp and retains the reporter."),
    ]);
    let response = run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|_| {},
        &|_| {},
    )
    .await
    .unwrap();
    let Response::Answer {
        proposal: Some(proposal),
        ..
    } = response
    else {
        panic!("native workflow must reach the app")
    };
    let workflow =
        collagene_core::planning::workflow::Workflow::decode(&proposal.workflow).unwrap();
    assert_eq!(workflow.target().unwrap().sequence.len(), 160);
    let requests = provider.requests();
    assert_eq!(requests.len(), 2);
    let result: Value = serde_json::from_str(
        requests[1]
            .messages
            .iter()
            .find(|row| row["role"] == "tool")
            .unwrap()["content"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    assert_eq!(result["edit"]["removed_bases"], 20);
    assert_eq!(result["affected_feature_count"], 0);
    assert_eq!(result["workflow_attached"], true);
    assert!(result.get("artifact_id").is_none());
    assert_eq!(molecule.sequence.as_str(), bases);
}

#[derive(Clone)]
struct ObservedRequest {
    messages: Vec<Value>,
    tools: Vec<Value>,
}
struct ScriptedProvider {
    responses: Mutex<VecDeque<Value>>,
    requests: Mutex<Vec<ObservedRequest>>,
    valid: std::sync::atomic::AtomicBool,
}
impl ScriptedProvider {
    fn new(responses: Vec<Value>) -> Self {
        Self {
            responses: Mutex::new(responses.into()),
            requests: Mutex::new(Vec::new()),
            valid: std::sync::atomic::AtomicBool::new(true),
        }
    }
    fn requests(&self) -> Vec<ObservedRequest> {
        self.requests.lock().unwrap().clone()
    }
}
impl ChatProvider for ScriptedProvider {
    fn current(&self) -> Result<(), String> {
        if self.valid.load(std::sync::atomic::Ordering::SeqCst) {
            Ok(())
        } else {
            Err("Provider retired.".into())
        }
    }
    fn model(&self) -> &str {
        "scripted-model"
    }
    fn chat<'a>(
        &'a self,
        messages: &'a [Value],
        tools: &'a [Value],
    ) -> impl Future<Output = Result<Value, String>> + Send + 'a {
        async move {
            self.requests.lock().unwrap().push(ObservedRequest {
                messages: messages.to_vec(),
                tools: tools.to_vec(),
            });
            self.responses
                .lock()
                .unwrap()
                .pop_front()
                .ok_or("Unexpected provider request.".into())
        }
    }
}
fn text(answer: &str) -> Value {
    json!({"finish_reason":"stop","message":{"role":"assistant","content":answer}})
}
fn call(id: &str, name: &str, arguments: Value) -> Value {
    json!({"id":id,"type":"function","function":{"name":name,"arguments":arguments.to_string()}})
}
fn calls(calls: Vec<Value>) -> Value {
    json!({"finish_reason":"tool_calls","message":{"role":"assistant","content":null,"tool_calls":calls}})
}
async fn fixture() -> (Session, Catalog, Vec<Value>) {
    let molecule = Molecule::dna(
        "Test source",
        "ATGGCTGAATAA",
        collagene_model::Topology::Circular,
    )
    .unwrap();
    let admission = Arc::new(tokio::sync::Semaphore::new(1))
        .try_acquire_owned()
        .unwrap();
    let session = Session::open(&molecule, &[], admission).await.unwrap();
    let mut catalog = Catalog::new(session.definitions().await.unwrap()).unwrap();
    catalog.set_focused("inspection").unwrap();
    let context = document::context(&molecule, &[], &session.sources, None, None).unwrap();
    let messages = initial_messages(
        &context,
        vec![Message {
            role: Role::User,
            content: "Inspect this plasmid.".into(),
        }],
        "Prefer simple designs.",
    );
    (session, catalog, messages)
}
fn native_tool_messages(request: &ObservedRequest) -> Vec<&Value> {
    request
        .messages
        .iter()
        .filter(|message| message["role"] == "tool")
        .collect()
}
fn assert_paired_calls(request: &ObservedRequest) {
    for (index, message) in request.messages.iter().enumerate() {
        if let Some(calls) = message["tool_calls"].as_array() {
            for (offset, call) in calls.iter().enumerate() {
                let result = &request.messages[index + 1 + offset];
                assert_eq!(result["role"], "tool");
                assert_eq!(result["tool_call_id"], call["id"]);
            }
        }
    }
}

#[tokio::test]
async fn normal_answer_finishes_without_an_extra_provider_request() {
    let (session, mut catalog, messages) = fixture().await;
    let provider = ScriptedProvider::new(vec![text("A plasmid is a DNA molecule.")]);
    let response = run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|_| {},
        &|_| {},
    )
    .await
    .unwrap();
    assert!(
        matches!(response,Response::Answer {message,tools_used,..} if message=="A plasmid is a DNA molecule."&&tools_used.is_empty())
    );
    assert_eq!(provider.requests().len(), 1);
}

#[tokio::test]
async fn exhaustion_reserves_the_twelfth_request_for_a_tools_free_summary() {
    let (session, mut catalog, messages) = fixture().await;
    let mut responses = (0..MAX_WORKING_REQUESTS)
        .map(|index| {
            calls(vec![call(
                &format!("inspect-{index}"),
                "list_documents",
                json!({}),
            )])
        })
        .collect::<Vec<_>>();
    responses.push(text(
        "The source was inspected; an exact cloning design remains unresolved.",
    ));
    let provider = ScriptedProvider::new(responses);
    let events = Mutex::new(Vec::new());
    let response = run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|_| {},
        &|event| events.lock().unwrap().push(event),
    )
    .await
    .unwrap();
    assert!(
        matches!(response,Response::Answer {tools_used,..} if tools_used==vec!["list_documents"])
    );
    let requests = provider.requests();
    assert_eq!(requests.len(), MAX_PROVIDER_REQUESTS);
    let final_request = requests.last().unwrap();
    assert!(final_request.tools.is_empty());
    assert_eq!(
        native_tool_messages(final_request).len(),
        MAX_WORKING_REQUESTS
    );
    assert_eq!(final_request.messages.last().unwrap()["content"], FINALIZE);
    assert_paired_calls(final_request);
    let events = events.lock().unwrap();
    let final_budget = events
        .iter()
        .find(|event| event.kind == "conversation_budget" && event.payload["phase"] == "complete")
        .unwrap();
    assert_eq!(final_budget.payload["native_calls"], MAX_WORKING_REQUESTS);
    assert_eq!(
        final_budget.payload["provider_requests"],
        MAX_PROVIDER_REQUESTS
    );
    assert_eq!(final_budget.payload["discovery_calls"], 0);
}

#[tokio::test]
async fn failure_loop_preserves_prior_evidence_and_pairs_unexecuted_batch_calls() {
    let (session, mut catalog, messages) = fixture().await;
    let provider = ScriptedProvider::new(vec![
        calls(vec![call("confirmed", "list_documents", json!({}))]),
        calls(vec![call("bad-1", "read_sequence_region", json!({}))]),
        calls(vec![
            call("bad-2", "read_sequence_region", json!({})),
            call("declined", "list_documents", json!({})),
        ]),
        text(
            "The source is available, but the requested sequence analysis could not be completed.",
        ),
    ]);
    let tools = Mutex::new(Vec::new());
    let response = run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|tool| tools.lock().unwrap().push(tool),
        &|_| {},
    )
    .await
    .unwrap();
    assert!(
        matches!(response,Response::Answer {tools_used,..} if tools_used==vec!["list_documents"])
    );
    let requests = provider.requests();
    assert_eq!(requests.len(), 4);
    let final_request = requests.last().unwrap();
    assert!(final_request.tools.is_empty());
    assert_paired_calls(final_request);
    let messages = native_tool_messages(final_request);
    assert_eq!(messages.len(), 4);
    let confirmed: Value = serde_json::from_str(messages[0]["content"].as_str().unwrap()).unwrap();
    assert!(confirmed.get("error").is_none());
    let declined: Value = serde_json::from_str(messages[3]["content"].as_str().unwrap()).unwrap();
    assert_eq!(declined["native_attempted"], false);
    assert!(declined["error"].as_str().unwrap().contains("Not run"));
    let tools = tools.lock().unwrap();
    assert_eq!(
        tools
            .iter()
            .filter(|tool| tool.stage == ToolStage::Completed)
            .count(),
        1
    );
    assert_eq!(tools.last().unwrap().stage, ToolStage::Failed);
}

#[tokio::test]
async fn finalizer_rejects_empty_tool_call_and_truncated_answers_without_fake_results() {
    let (session, mut catalog, messages) = fixture().await;
    for invalid in [
        text(""),
        calls(vec![call(
            "invented-final-tool",
            "list_documents",
            json!({}),
        )]),
        json!({"finish_reason":"length","message":{"content":"Unfinished"}}),
        json!({}),
    ] {
        let provider = ScriptedProvider::new(vec![invalid]);
        let mut budget = Budget::new();
        budget.provider_requests = MAX_WORKING_REQUESTS;
        let tools = Mutex::new(Vec::new());
        let result = run(
            &provider,
            &session,
            &mut catalog,
            messages.clone(),
            budget,
            &|tool| tools.lock().unwrap().push(tool),
            &|_| {},
        )
        .await;
        assert!(result.is_err());
        assert!(tools.lock().unwrap().is_empty());
        let requests = provider.requests();
        assert_eq!(requests.len(), 1);
        assert!(requests[0].tools.is_empty());
        assert!(native_tool_messages(&requests[0]).is_empty());
    }
}

#[tokio::test]
async fn discovery_and_native_work_are_counted_separately_and_wire_indices_stay_bounded() {
    let (session, _, messages) = fixture().await;
    let mut catalog = Catalog::new(session.definitions().await.unwrap()).unwrap();
    let provider = ScriptedProvider::new(vec![
        calls(vec![call(
            "discover",
            "discover_tools",
            json!({"category":"inspection"}),
        )]),
        calls(vec![call("native", "list_documents", json!({}))]),
        text("The source was inspected."),
    ]);
    let events = Mutex::new(Vec::new());
    run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|tool| assert!(tool.index as usize <= collagene_chat_protocol::MAX_TOOL_CALLS),
        &|event| events.lock().unwrap().push(event),
    )
    .await
    .unwrap();
    let events = events.lock().unwrap();
    let completed = events
        .iter()
        .find(|event| event.kind == "conversation_budget" && event.payload["phase"] == "complete")
        .unwrap();
    assert_eq!(completed.payload["tool_requests"], 2);
    assert_eq!(completed.payload["discovery_calls"], 1);
    assert_eq!(completed.payload["native_calls"], 1);
}

#[tokio::test]
async fn native_and_total_tool_budgets_leave_a_final_request_without_invalid_indices() {
    let (session, mut catalog, messages) = fixture().await;
    let mut responses = (0..6)
        .map(|round| {
            calls(
                (0..8)
                    .map(|index| call(&format!("{round}-{index}"), "list_documents", json!({})))
                    .collect(),
            )
        })
        .collect::<Vec<_>>();
    responses.push(text(
        "The bounded inspections completed; the remaining question is unresolved.",
    ));
    let provider = ScriptedProvider::new(responses);
    let tools = Mutex::new(Vec::new());
    run(
        &provider,
        &session,
        &mut catalog,
        messages,
        Budget::new(),
        &|tool| tools.lock().unwrap().push(tool),
        &|_| {},
    )
    .await
    .unwrap();
    let tools = tools.lock().unwrap();
    assert_eq!(
        tools
            .iter()
            .filter(|tool| tool.stage == ToolStage::Started)
            .count(),
        48
    );
    assert!(
        tools
            .iter()
            .all(|tool| tool.index as usize <= collagene_chat_protocol::MAX_TOOL_CALLS)
    );
    let requests = provider.requests();
    assert_eq!(requests.len(), 7);
    assert!(requests.last().unwrap().tools.is_empty());
    assert_paired_calls(requests.last().unwrap());
}

#[tokio::test]
async fn expired_work_budget_still_allows_the_reserved_finalizer() {
    let (session, mut catalog, messages) = fixture().await;
    let provider = ScriptedProvider::new(vec![text(
        "No analysis was completed, so the sequence question remains unresolved.",
    )]);
    let mut budget = Budget::new();
    budget.working_deadline = Instant::now();
    let tools = Mutex::new(Vec::new());
    run(
        &provider,
        &session,
        &mut catalog,
        messages,
        budget,
        &|tool| tools.lock().unwrap().push(tool),
        &|_| {},
    )
    .await
    .unwrap();
    assert!(tools.lock().unwrap().is_empty());
    let requests = provider.requests();
    assert_eq!(requests.len(), 1);
    assert!(requests[0].tools.is_empty());
}

#[test]
fn personal_preferences_are_user_context_and_blank_disables_them() {
    let history = vec![Message {
        role: Role::User,
        content: "Use gene synthesis for this design.".into(),
    }];
    let messages = initial_messages(
        &json!({"name":"source"}),
        history.clone(),
        "Avoid gene synthesis unless asked.",
    );
    assert_eq!(messages[0]["role"], "system");
    assert_eq!(messages[0]["content"], SYSTEM);
    assert_eq!(messages[1]["role"], "user");
    assert!(
        messages[1]["content"]
            .as_str()
            .unwrap()
            .contains("Avoid gene synthesis unless asked.")
    );
    assert_eq!(messages.last().unwrap()["content"], history[0].content);
    let blank = initial_messages(&json!({}), history, "");
    assert_eq!(blank.len(), 3);
    assert!(!blank.iter().any(|message| {
        message["content"]
            .as_str()
            .unwrap_or("")
            .contains("standing planning preferences")
    }));
}

#[tokio::test]
async fn native_proposal_survives_failed_final_summary_without_new_assessment() {
    // These are failures of the final model wrapper, after the native design
    // has already completed. Empty scripts simulate a transport failure.
    for response in [
        None,
        Some(text("")),
        Some(calls(vec![call("unexpected", "list_documents", json!({}))])),
        Some(json!({"finish_reason":"length","message":{"content":"Unfinished"}})),
        Some(json!({})),
    ] {
        let (_, _, session, _, mut messages) = gap_fixture().await;
        let native = session.execute("plan_construct", json!({"name":"Gap deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"between_features","upstream":0,"downstream":1},"insert":[]}})).await.unwrap();
        assert_eq!(native["workflow_attached"], true);
        let provider = ScriptedProvider::new(response.into_iter().collect());
        let result = finalize(
            &provider,
            &session,
            &mut messages,
            BTreeSet::from(["plan_construct".into()]),
            &mut Budget::new(),
            StopReason::ProviderRequests,
            &|_| {},
        )
        .await
        .unwrap();
        let Response::NativeProposal {
            proposal,
            tools_used,
            ..
        } = result
        else {
            panic!("completed native proposal was discarded")
        };
        assert_eq!(tools_used, vec!["plan_construct"]);
        assert_eq!(proposal.name, "Gap deletion");
        let workflow =
            collagene_core::planning::workflow::Workflow::decode(&proposal.workflow).unwrap();
        assert_eq!(workflow.target().unwrap().sequence.len(), 160);
        assert!(session.take_proposal().is_none());
    }
}

#[tokio::test]
async fn retired_provider_does_not_deliver_a_completed_native_proposal() {
    let (_, _, session, _, mut messages) = gap_fixture().await;
    session.execute("plan_construct", json!({"name":"Gap deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"between_features","upstream":0,"downstream":1},"insert":[]}})).await.unwrap();
    let provider = ScriptedProvider::new(vec![]);
    provider
        .valid
        .store(false, std::sync::atomic::Ordering::SeqCst);
    assert!(
        finalize(
            &provider,
            &session,
            &mut messages,
            BTreeSet::new(),
            &mut Budget::new(),
            StopReason::ProviderRequests,
            &|_| {}
        )
        .await
        .is_err()
    );
}

struct StalledProvider;
impl ChatProvider for StalledProvider {
    fn model(&self) -> &str {
        "stalled-model"
    }
    fn current(&self) -> Result<(), String> {
        Ok(())
    }
    fn chat<'a>(
        &'a self,
        _: &'a [Value],
        _: &'a [Value],
    ) -> impl Future<Output = Result<Value, String>> + Send + 'a {
        std::future::pending()
    }
}

#[tokio::test]
async fn expired_final_summary_preserves_native_workflow() {
    let (_, _, session, _, mut messages) = gap_fixture().await;
    session.execute("plan_construct", json!({"name":"Gap deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"between_features","upstream":0,"downstream":1},"insert":[]}})).await.unwrap();
    let mut budget = Budget::new();
    budget.deadline = Instant::now();
    let response = finalize(
        &StalledProvider,
        &session,
        &mut messages,
        BTreeSet::new(),
        &mut budget,
        StopReason::Time,
        &|_| {},
    )
    .await
    .unwrap();
    assert!(matches!(response, Response::NativeProposal { .. }));
}

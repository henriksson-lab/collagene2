use super::*;
use serde_json::{Value, json};

#[test]
fn stories_are_owner_scoped_and_clones_share_one_turn_lifetime() {
    let store = Store::in_memory().unwrap();
    let first = store
        .begin_turn(
            "person@university",
            "conversation-a",
            &json!({"model":"qwen"}),
        )
        .unwrap();
    let same = store
        .begin_turn("person@university", "conversation-a", &json!({}))
        .unwrap();
    let other = store
        .begin_turn("other", "conversation-a", &json!({}))
        .unwrap();
    assert_eq!(first.story_id(), same.story_id());
    assert_ne!(first.story_id(), other.story_id());
    first.event("source", &json!({"text":"first"})).unwrap();
    first.event("answer", &json!({"text":"second"})).unwrap();
    let id = first.id();
    let copy = first.clone();
    drop(first);
    assert_eq!(status(&store, id), "running");
    drop(copy);
    assert_eq!(status(&store, id), "cancelled");
    same.finish(Status::Complete).unwrap();
    let id = same.id();
    drop(same);
    assert_eq!(status(&store, id), "complete");
    let mut exported = Vec::new();
    export_story(
        &store,
        other.story_id(),
        &mut exported,
        ExportFormat::Jsonl,
        None,
    )
    .unwrap();
    assert!(
        !String::from_utf8(exported)
            .unwrap()
            .contains("person@university")
    );
}
#[test]
fn recording_limits_are_sticky_and_interrupted_turns_are_explicit() {
    let store = Store::in_memory().unwrap();
    let turn = store.begin_turn("owner", "limited", &json!({})).unwrap();
    store
        .with(|db| {
            db.execute(
                "UPDATE turn SET payload_bytes=?2 WHERE id=?1",
                rusqlite::params![turn.id(), MAX_TURN_BYTES as i64],
            )?;
            Ok(())
        })
        .unwrap();
    assert!(turn.event("answer", &json!({"text":"too much"})).is_err());
    turn.finish(Status::Complete).unwrap();
    assert_eq!(status(&store, turn.id()), "incomplete");
    assert!(crate::json(&json!({"x":"large"}), 3).is_err());
    let abandoned = store.begin_turn("owner", "abandoned", &json!({})).unwrap();
    assert_eq!(store.recover_interrupted().unwrap(), 1);
    assert_eq!(status(&store, abandoned.id()), "interrupted");
    abandoned.finish(Status::Failed).unwrap();
    assert_eq!(status(&store, abandoned.id()), "interrupted");
}
#[test]
fn pruning_skips_active_stories_and_cascades_inactive_events() {
    let store = Store::in_memory().unwrap();
    let old = store.begin_turn("owner", "old", &json!({})).unwrap();
    old.event("answer", &json!({"content":"test"})).unwrap();
    old.finish(Status::Complete).unwrap();
    let active = store.begin_turn("owner", "active", &json!({})).unwrap();
    active.event("source", &json!({})).unwrap();
    store
        .with(|db| {
            db.execute("UPDATE story SET updated_at=1", [])?;
            Ok(())
        })
        .unwrap();
    let result = store.prune(2, Some("owner")).unwrap();
    assert_eq!((result.stories, result.turns, result.events), (1, 1, 1));
    assert!(store.compact().is_err());
    active.finish(Status::Complete).unwrap();
    store.compact().unwrap();
    assert_eq!(store.list(&Filter::default()).unwrap().len(), 1);
}
fn status(store: &Store, id: i64) -> String {
    store
        .with(|db| Ok(db.query_row("SELECT status FROM turn WHERE id=?1", [id], |r| r.get(0))?))
        .unwrap()
}
fn tool(name: &str) -> Value {
    json!({"type":"function","function":{"name":name,"description":"Fixture","parameters":{"type":"object"}}})
}
fn request(messages: Value, tools: Value) -> Value {
    json!({"call_id":1,"request":{"model":"fixture","messages":messages,"tools":tools}})
}
fn response(message: Value) -> Value {
    json!({"call_id":1,"response":{"model":"fixture","choices":[{"finish_reason":"stop","message":message}]}})
}
#[test]
fn training_export_preserves_round_context_tools_ids_and_structured_arguments() {
    let store = Store::in_memory().unwrap();
    let turn = store
        .begin_turn("owner", "training", &json!({"model":"fixture"}))
        .unwrap();
    let prefix = json!([
        {"role":"system","content":"Scientific fixture"},
        {"role":"user","content":"Check translation"},
        {"role":"assistant","tool_calls":[{"id":"discover-id","type":"function","function":{"name":"discover_tools","arguments":"{\"category\":\"translation\"}"}}]},
        {"role":"tool","tool_call_id":"discover-id","content":"tools ready"}
    ]);
    turn.event(
        "provider_request",
        &request(prefix, json!([tool("translate_cds")])),
    )
    .unwrap();
    turn.event("provider_response",&response(json!({"role":"assistant","tool_calls":[{"id":"translation-id","type":"function","function":{"name":"translate_cds","arguments":"{\"start\":2}"}}]}))).unwrap();
    turn.finish(Status::Complete).unwrap();
    let mut output = Vec::new();
    let report = export_story(
        &store,
        turn.story_id(),
        &mut output,
        ExportFormat::TrlSft,
        None,
    )
    .unwrap();
    assert_eq!(
        (report.exported, report.unreviewed, report.rejected),
        (1, 1, 0)
    );
    let value: Value = serde_json::from_slice(&output).unwrap();
    assert_eq!(value["tools"][0]["function"]["name"], "translate_cds");
    assert_eq!(
        value["prompt"][2]["tool_calls"][0]["function"]["arguments"],
        json!({"category":"translation"})
    );
    assert_eq!(value["prompt"][3]["tool_call_id"], "discover-id");
    assert_eq!(
        value["completion"][0]["tool_calls"][0]["id"],
        "translation-id"
    );
    assert_eq!(
        value["completion"][0]["tool_calls"][0]["function"]["arguments"]["start"],
        2
    );
    let mut filtered = Vec::new();
    let report = export_story(
        &store,
        turn.story_id(),
        &mut filtered,
        ExportFormat::TrlSft,
        Some(&Default::default()),
    )
    .unwrap();
    assert_eq!(report.exported, 0);
    assert!(filtered.is_empty());
}
#[test]
fn invalid_targets_are_reported_but_raw_export_remains_faithful() {
    let store = Store::in_memory().unwrap();
    let turn = store.begin_turn("owner", "invalid", &json!({})).unwrap();
    turn.event(
        "provider_request",
        &request(
            json!([{"role":"user","content":"test"}]),
            json!([tool("inspect")]),
        ),
    )
    .unwrap();
    turn.event(
        "provider_response",
        &response(json!({"role":"assistant","content":"Result\u{1b}[2J"})),
    )
    .unwrap();
    let mut incomplete = Vec::new();
    assert_eq!(
        export_story(
            &store,
            turn.story_id(),
            &mut incomplete,
            ExportFormat::TrlSft,
            None
        )
        .unwrap()
        .rejected,
        1
    );
    turn.finish(Status::Complete).unwrap();
    let mut text = Vec::new();
    export_story(&store, turn.story_id(), &mut text, ExportFormat::Text, None).unwrap();
    assert!(!text.contains(&27));
    let mut raw = Vec::new();
    export_story(&store, turn.story_id(), &mut raw, ExportFormat::Jsonl, None).unwrap();
    let raw = String::from_utf8(raw).unwrap();
    let event: Value = serde_json::from_str(raw.lines().last().unwrap()).unwrap();
    assert_eq!(
        event["payload"]["response"]["choices"][0]["message"]["content"],
        "Result\u{1b}[2J"
    );
}
#[test]
fn private_files_and_current_schema_are_enforced() {
    let root = std::env::temp_dir().join(format!(
        "collagene-history-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let mut builder = std::fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.create(&root).unwrap();
    {
        let store = Store::open(&root).unwrap();
        let turn = store.begin_turn("owner", "files", &json!({})).unwrap();
        turn.finish(Status::Complete).unwrap();
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(
            std::fs::metadata(root.join("ai-history.sqlite"))
                .unwrap()
                .permissions()
                .mode()
                & 0o077,
            0
        );
    }
    {
        let db = rusqlite::Connection::open(root.join("ai-history.sqlite")).unwrap();
        db.pragma_update(None, "user_version", 99).unwrap();
    }
    assert!(Store::open(&root).is_err());
    std::fs::remove_dir_all(&root).unwrap();
}

use super::*;
use std::sync::atomic::{AtomicU64, Ordering};
const SETTINGS_FILE: &str = "ai-chat.json";
static NEXT_FILE: AtomicU64 = AtomicU64::new(1);

struct PrivateRoot(std::path::PathBuf);
impl PrivateRoot {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "collagene-ai-settings-{}-{}",
            std::process::id(),
            NEXT_FILE.fetch_add(1, Ordering::Relaxed)
        ));
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        builder.create(&path).unwrap();
        Self(path)
    }
}
impl Drop for PrivateRoot {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn cancelled_configuration_commits_saved_and_live_state_under_owned_admission() {
    let root = PrivateRoot::new();
    let store = Arc::new(ConfigStore::open(&root.0).unwrap());
    let config = Config::default();
    store.save(&config).unwrap();
    let mut chat = Chat::disabled();
    chat.host = Host::new(config).unwrap();
    chat.store = Some(store.clone());
    let chat = Arc::new(chat);
    let runtime = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .max_blocking_threads(1)
        .build()
        .unwrap();
    runtime.block_on(async {
        // Keep the actual storage job queued until its HTTP caller is cancelled.
        let (started, waiting) = tokio::sync::oneshot::channel();
        let (release, blocked) = std::sync::mpsc::channel();
        let occupying = tokio::task::spawn_blocking(move || {
            let _ = started.send(());
            blocked.recv_timeout(Duration::from_secs(5)).unwrap();
        });
        tokio::time::timeout(Duration::from_secs(2), waiting)
            .await
            .unwrap()
            .unwrap();
        let configuring = chat.clone();
        let task =
            tokio::spawn(async move { configuring.configure(vec![], None, false, || true).await });
        tokio::time::timeout(Duration::from_secs(2), async {
            while chat.configuration.clone().try_lock_owned().is_ok() {
                tokio::task::yield_now().await;
            }
        })
        .await
        .unwrap();
        task.abort();
        assert!(matches!(task.await, Err(error) if error.is_cancelled()));
        assert!(chat.configuration.clone().try_lock_owned().is_err());
        release.send(()).unwrap();
        occupying.await.unwrap();
        let committed = tokio::time::timeout(
            Duration::from_secs(2),
            chat.configuration.clone().lock_owned(),
        )
        .await
        .unwrap();
        let current = chat.host.configuration();
        assert!(!current.enabled);
        assert!(current.connections.is_empty());
        drop(committed);
        let saved = store.access(|store| store.load()).await.unwrap().unwrap();
        assert!(!saved.enabled);
        assert!(saved.connections.is_empty());
    });
}

#[test]
fn saved_ai_credentials_are_private_and_internal_versions_are_checked() {
    let root = PrivateRoot::new();
    let store = ConfigStore::open(&root.0).unwrap();
    assert!(store.load().unwrap().is_none());
    let mut config = Config::default();
    config.connections[0].api_key = Some("synthetic-test-key".into());
    store.save(&config).unwrap();
    let loaded = store.load().unwrap().unwrap();
    assert_eq!(loaded.connections[0].api_key, config.connections[0].api_key);
    assert_eq!(
        loaded.connections[0].default_model,
        config.connections[0].default_model
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let metadata = std::fs::metadata(root.0.join(SETTINGS_FILE)).unwrap();
        assert_eq!(metadata.permissions().mode() & 0o077, 0);
    }
    let mut saved: serde_json::Value =
        serde_json::from_slice(&std::fs::read(root.0.join(SETTINGS_FILE)).unwrap()).unwrap();
    saved["version"] = serde_json::json!(1);
    std::fs::write(
        root.0.join(SETTINGS_FILE),
        serde_json::to_vec(&saved).unwrap(),
    )
    .unwrap();
    assert!(store.load().is_err());
}

#[cfg(unix)]
#[test]
fn ai_settings_do_not_follow_symlinks_or_accept_public_credentials() {
    use std::os::unix::fs::{PermissionsExt, symlink};
    let root = PrivateRoot::new();
    let store = ConfigStore::open(&root.0).unwrap();
    store.save(&Config::default()).unwrap();
    let path = root.0.join(SETTINGS_FILE);
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o644)).unwrap();
    assert!(store.load().is_err());
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o600)).unwrap();
    std::fs::rename(&path, root.0.join("actual.json")).unwrap();
    symlink("actual.json", &path).unwrap();
    assert!(store.load().is_err());
}

#[tokio::test]
async fn chat_settings_require_current_lab_membership_and_never_return_credentials() {
    use collagene_account_protocol::CreateUser;
    use collagene_accounts::{Principal, Role, Store};
    use collagene_library_protocol::Text;
    use tower::ServiceExt;

    let assets = PrivateRoot::new();
    let private = PrivateRoot::new();
    std::fs::write(
        assets.0.join("index.html"),
        "<html><head><title>Fixture</title></head><body></body></html>",
    )
    .unwrap();
    let store = Store::open_in_memory().unwrap();
    let admin = store
        .bootstrap_administrator("owner", "Owner", "Fixture password 2026")
        .unwrap();
    let reader = store
        .create_user(
            Principal::Account(admin.id.as_str()),
            &CreateUser {
                username: Text::new("reader").unwrap(),
                display_name: Text::new("Reader").unwrap(),
                role: Role::Reader,
                password: None,
            },
        )
        .unwrap();
    let key = store
        .issue_api_key(
            Principal::Account(admin.id.as_str()),
            reader.id.as_str(),
            reader.generation,
            "Fixture",
            None,
        )
        .unwrap();
    let authorization = format!("Bearer {}", key.key.expose());
    let mut database = Library::open_in_memory().unwrap();
    let lab = database.create_lab("Chat fixture").unwrap();
    let access = database.trusted_host_access(&lab.id).unwrap();
    let mut configuration = Config::default();
    let secret = "provider-key-must-never-be-returned";
    configuration.connections[0].api_key = Some(secret.into());
    configuration.enabled = false;
    let state = ServerState::new(
        database,
        access,
        AccessControl::new(store),
        "https://lab.example",
        AssetSnapshot::load(&assets.0).unwrap(),
        Limits::default(),
    )
    .unwrap()
    .with_chat(configuration, &private.0)
    .unwrap();
    let app = router(state.clone());
    let request = |authenticated: bool, origin: &str, pin: bool, message: &chat::Request| {
        let mut builder = axum::http::Request::builder()
            .method("POST")
            .uri(chat::PATH)
            .header(header::HOST, "lab.example")
            .header(header::ORIGIN, origin)
            .header(header::CONTENT_TYPE, chat::MEDIA_TYPE);
        if authenticated {
            builder = builder.header(header::AUTHORIZATION, authorization.as_str());
        }
        if pin {
            builder = builder.header(EXPECTED_LAB_HEADER, lab.id.as_str());
        }
        builder
            .body(Body::from(chat::encode_request(message).unwrap()))
            .unwrap()
    };
    for (authenticated, origin, pin, expected) in [
        (false, "https://lab.example", true, StatusCode::UNAUTHORIZED),
        (true, "https://other.example", true, StatusCode::FORBIDDEN),
        (
            true,
            "https://lab.example",
            false,
            StatusCode::PRECONDITION_REQUIRED,
        ),
    ] {
        let response = app
            .clone()
            .oneshot(request(
                authenticated,
                origin,
                pin,
                &chat::Request::Settings,
            ))
            .await
            .unwrap();
        assert_eq!(response.status(), expected);
    }
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::Settings,
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    assert_eq!(response.headers()[header::CACHE_CONTROL], "no-store");
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        bytes
            .windows(secret.len())
            .all(|window| window != secret.as_bytes())
    );
    assert!(
        matches!(chat::decode_response(&bytes).unwrap(), chat::Response::Settings(settings) if settings.connections[0].has_api_key)
    );
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::Configure {
                connections: vec![],
                default_connection: None,
                enabled: false,
            },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::FORBIDDEN);
    assert!(!private.0.join(SETTINGS_FILE).exists());
    let input = chat::ConnectionInput {
        id: "own".into(),
        name: "OpenAI".into(),
        kind: chat::ConnectionKind::OpenAi,
        endpoint: "https://api.openai.com/v1".into(),
        default_model: String::new(),
        api_key: Some("reader-private-key".into()),
        clear_api_key: false,
        enabled: true,
    };
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::ConfigurePersonal {
                connections: vec![input.clone()],
                default_connection: None,
                enabled: true,
            },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(!String::from_utf8_lossy(&bytes).contains("reader-private-key"));
    assert!(matches!(
        chat::decode_response(&bytes).unwrap(),
        chat::Response::PersonalSettings(_)
    ));
    let mut unapproved = input;
    unapproved.kind = chat::ConnectionKind::OpenAiCompatible;
    unapproved.endpoint = "http://127.0.0.1:8000/v1".into();
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::ConfigurePersonal {
                connections: vec![unapproved],
                default_connection: None,
                enabled: true,
            },
        ))
        .await
        .unwrap();
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        matches!(chat::decode_response(&bytes).unwrap(),chat::Response::Failed{message} if message.contains("administrator"))
    );

    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::TestConnection {
                selection: chat::ModelChoice {
                    connection_id: "scilifelab".into(),
                    model: "Qwen3-235B-A22B".into(),
                },
            },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::FORBIDDEN);
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::TestConnection {
                selection: chat::ModelChoice {
                    connection_id: "personal-own".into(),
                    model: "model".into(),
                },
            },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let body = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        matches!(chat::decode_response(&body).unwrap(), chat::Response::Failed { message } if message.contains("disabled"))
    );
    for unknown in ["personal-missing", "chatgpt-missing"] {
        let response = app
            .clone()
            .oneshot(request(
                true,
                "https://lab.example",
                true,
                &chat::Request::TestConnection {
                    selection: chat::ModelChoice {
                        connection_id: unknown.into(),
                        model: "model".into(),
                    },
                },
            ))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::FORBIDDEN);
    }
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::Models { refresh: false },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        matches!(chat::decode_response(&bytes).unwrap(),chat::Response::Models(catalog) if catalog.connections.iter().all(|connection|connection.models.is_empty()))
    );
    let custom_instruction = "Reuse suitable existing primers and favour a single PCR.";
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::UserPreferences,
        ))
        .await
        .unwrap();
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        matches!(chat::decode_response(&bytes).unwrap(),chat::Response::UserPreferences{planning_instruction} if planning_instruction==chat::DEFAULT_PLANNING_INSTRUCTION)
    );
    let response = app
        .clone()
        .oneshot(request(
            true,
            "https://lab.example",
            true,
            &chat::Request::SaveUserPreferences {
                planning_instruction: custom_instruction.into(),
            },
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let bytes = to_bytes(response.into_body(), chat::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    assert!(
        matches!(chat::decode_response(&bytes).unwrap(),chat::Response::UserPreferences{planning_instruction} if planning_instruction==custom_instruction)
    );
    let personal = ConfigStore::open(&private.0).unwrap();
    assert_eq!(
        personal.load_user_preferences(reader.id.as_str()).unwrap(),
        custom_instruction
    );
    assert_eq!(
        personal.load_user_preferences(admin.id.as_str()).unwrap(),
        chat::DEFAULT_PLANNING_INSTRUCTION
    );
    assert!(!private.0.join(SETTINGS_FILE).exists());
    let question = chat::Request::Chat {
        molecule: collagene_model::Molecule::dna(
            "Trace fixture",
            "ACGT",
            collagene_model::Topology::Circular,
        )
        .unwrap(),
        sources: vec![chat::Source {
            alias: "donor".into(),
            molecule: collagene_model::Molecule::dna(
                "Donor fixture",
                "GGGCCC",
                collagene_model::Topology::Circular,
            )
            .unwrap(),
        }],
        selection: None,
        selected_feature: None,
        messages: vec![chat::Message {
            role: chat::Role::User,
            content: "What is this plasmid?".into(),
        }],
        selection_model: chat::ModelChoice {
            connection_id: "scilifelab".into(),
            model: "Qwen3-235B-A22B".into(),
        },
        conversation_id: "trace-fixture".into(),
    };
    let response = app
        .oneshot(request(true, "https://lab.example", true, &question))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let bytes = to_bytes(response.into_body(), chat::MAX_STREAM_BYTES)
        .await
        .unwrap();
    let mut decoder = chat::StreamDecoder::default();
    assert!(matches!(
        decoder.push(&bytes).unwrap().as_slice(),
        [chat::Response::Failed { .. }]
    ));
    decoder.finish().unwrap();
    state.0.chat.history.flush_for_test().await;
    let history = collagene_chat_history::Store::open(&private.0).unwrap();
    let stories = history
        .list(&collagene_chat_history::Filter {
            owner: Some(reader.id.as_str().into()),
            status: Some("failed".into()),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(stories.len(), 1);
    assert_eq!(stories[0].turns, 1);
    assert_eq!(stories[0].running, 0);
    let mut exported = Vec::new();
    collagene_chat_history::export_story(
        &history,
        stories[0].id,
        &mut exported,
        collagene_chat_history::ExportFormat::Jsonl,
        None,
    )
    .unwrap();
    let exported = String::from_utf8(exported).unwrap();
    assert!(exported.contains("What is this plasmid?"));
    assert!(exported.contains("Trace fixture"));
    assert!(exported.contains("Donor fixture"));
    assert!(exported.contains("source_roster"));
    assert!(exported.contains(custom_instruction));
    assert!(!exported.contains(secret));
}

#[tokio::test]
async fn changing_a_connection_never_reuses_another_endpoint_credential() {
    let root = PrivateRoot::new();
    let mut config = Config::default();
    config.connections[0].api_key = Some("only-for-scilifelab".into());
    let chat = Chat::open(config, &root.0).unwrap();
    let response = chat
        .configure(
            vec![chat::ConnectionInput {
                id: "scilifelab".into(),
                name: "Local".into(),
                kind: chat::ConnectionKind::OpenAiCompatible,
                endpoint: "http://127.0.0.1:8000/v1".into(),
                default_model: "".into(),
                api_key: None,
                clear_api_key: false,
                enabled: true,
            }],
            Some("scilifelab".into()),
            true,
            || true,
        )
        .await;
    assert!(
        matches!(response,chat::Response::Settings(settings) if !settings.connections[0].has_api_key)
    );
    let persisted = ConfigStore::open(&root.0).unwrap().load().unwrap().unwrap();
    assert_eq!(persisted.connections[0].api_key, None);
    assert_eq!(
        persisted.connections[0].kind,
        chat::ConnectionKind::OpenAiCompatible
    );
}

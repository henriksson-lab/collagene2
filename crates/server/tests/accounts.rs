//! Current human-account HTTP boundary; no listener or production credentials.
use axum::{
    Router,
    body::{Body, to_bytes},
    http::{Request, StatusCode, header},
};
use collagene_account_protocol as account;
use collagene_accounts::{Principal, Store};
use collagene_lab_library::Library;
use collagene_server::{AccessControl, AssetSnapshot, Limits, ServerState};
use std::sync::atomic::{AtomicU64, Ordering};
use tower::ServiceExt;

fn fixture(development: bool) -> (Router, Store) {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let root = std::env::temp_dir().join(format!(
        "collagene-account-http-{}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir(&root).unwrap();
    std::fs::write(
        root.join("index.html"),
        b"<html><head><title>Fixture</title></head><body></body></html>",
    )
    .unwrap();
    let snapshot = AssetSnapshot::load(&root).unwrap();
    std::fs::remove_dir_all(&root).unwrap();
    let store = Store::open_in_memory().unwrap();
    store
        .bootstrap_administrator("alice", "Alice", "Correct fixture password")
        .unwrap();
    let authority = if development {
        AccessControl::development(store.clone())
    } else {
        AccessControl::new(store.clone())
    };
    let mut database = Library::open_in_memory().unwrap();
    let lab = database.create_lab("Accounts fixture").unwrap();
    let access = database.trusted_host_access(&lab.id).unwrap();
    let folder = database
        .create_folder(&access, None, "Shared plasmids")
        .unwrap();
    let molecule = collagene_model::Molecule::dna(
        "pAdminFixture",
        "ACGTACGT",
        collagene_model::Topology::Circular,
    )
    .unwrap();
    let bytes = collagene_core::protocol::save_document(&molecule).unwrap();
    database
        .create_document(
            &access,
            Some(&folder.id),
            "pAdminFixture",
            &collagene_lab_library::Payload {
                kind: collagene_lab_library::PayloadKind::NativeDocument,
                archive_hash: collagene_lab_library::Digest::parse(
                    blake3::hash(&bytes).to_hex().to_string(),
                )
                .unwrap(),
                bytes,
                selection: None,
                sharing: None,
            },
        )
        .unwrap();
    (
        collagene_server::router(
            ServerState::new(
                database,
                access,
                authority,
                "https://lab.example",
                snapshot,
                Limits::default(),
            )
            .unwrap(),
        ),
        store,
    )
}
async fn call(
    app: &Router,
    request: &account::Request,
    cookie: Option<&str>,
) -> (account::Response, Option<String>) {
    let mut http = Request::builder()
        .method("POST")
        .uri(account::PATH)
        .header(header::HOST, "lab.example")
        .header(header::ORIGIN, "https://lab.example")
        .header(header::CONTENT_TYPE, account::MEDIA_TYPE);
    if let Some(cookie) = cookie {
        http = http.header(header::COOKIE, cookie);
    }
    let response = app
        .clone()
        .oneshot(
            http.body(Body::from(account::encode_request(request).unwrap()))
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    assert_eq!(response.headers()[header::CACHE_CONTROL], "no-store");
    let cookie = response
        .headers()
        .get(header::SET_COOKIE)
        .map(|value| value.to_str().unwrap().to_owned());
    let bytes = to_bytes(response.into_body(), account::MAX_RESPONSE_BYTES)
        .await
        .unwrap();
    (account::decode_response(&bytes).unwrap(), cookie)
}
fn login(username: &str, password: &str) -> account::Request {
    account::Request::Login {
        username: collagene_library_protocol::Text::new(username).unwrap(),
        password: account::Secret::new(password).unwrap(),
    }
}

#[tokio::test]
async fn password_login_uses_private_cookie_resume_and_logout_not_a_browser_bearer() {
    let (app, _) = fixture(false);
    let (reply, cookie) = call(&app, &login("alice", "Wrong fixture password"), None).await;
    assert!(matches!(
        reply,
        account::Response::Failure {
            code: account::ErrorCode::Unauthenticated,
            ..
        }
    ));
    assert!(cookie.is_none());
    let (reply, cookie) = call(&app, &login("alice", "Correct fixture password"), None).await;
    let account::Response::SignedIn(session) = reply else {
        panic!("expected authenticated session")
    };
    assert_eq!(session.user.username.as_str(), "alice");
    let set_cookie = cookie.unwrap();
    assert!(set_cookie.contains("; HttpOnly; SameSite=Lax; Secure"));
    assert!(set_cookie.contains("; Path=/;"));
    let cookie = set_cookie.split(';').next().unwrap();
    let token = cookie.split_once('=').unwrap().1;
    let public_bytes = account::encode_response(&account::Response::SignedIn(session)).unwrap();
    assert!(
        !public_bytes
            .windows(token.len())
            .any(|window| window == token.as_bytes())
    );
    assert!(matches!(
        call(&app, &account::Request::Session, Some(cookie)).await.0,
        account::Response::SignedIn(_)
    ));
    let browse = collagene_library_protocol::RequestEnvelope {
        request_id: 4,
        request: collagene_library_protocol::Request::Browse {
            parent: None,
            page: collagene_library_protocol::PageRequest {
                offset: 0,
                limit: 10,
                expected_catalog_generation: None,
            },
        },
    };
    let library = app
        .clone()
        .oneshot(
            Request::builder()
                .method("POST")
                .uri("/api/library")
                .header(header::HOST, "lab.example")
                .header(header::ORIGIN, "https://lab.example")
                .header(header::CONTENT_TYPE, collagene_library_protocol::MEDIA_TYPE)
                .header(header::COOKIE, cookie)
                .body(Body::from(
                    collagene_library_protocol::encode_request(&browse).unwrap(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(library.status(), StatusCode::OK);
    let (reply, expired) = call(&app, &account::Request::Logout, Some(cookie)).await;
    assert!(matches!(reply, account::Response::SignedOut));
    assert!(expired.unwrap().contains("Max-Age=0"));
    assert!(matches!(
        call(&app, &account::Request::Session, Some(cookie)).await.0,
        account::Response::SignedOut
    ));
}

#[tokio::test]
async fn account_administration_requires_current_admin_and_development_is_explicit() {
    let (app, store) = fixture(false);
    let reader = store
        .create_user(
            Principal::Development,
            &account::CreateUser {
                username: collagene_library_protocol::Text::new("reader").unwrap(),
                display_name: collagene_library_protocol::Text::new("Reader").unwrap(),
                password: Some(account::Secret::new("Reader fixture password").unwrap()),
                role: account::Role::Reader,
            },
        )
        .unwrap();
    assert!(matches!(
        call(&app, &account::Request::ListUsers, None).await.0,
        account::Response::Failure {
            code: account::ErrorCode::Unauthenticated,
            ..
        }
    ));
    let (_, cookie) = call(&app, &login("reader", "Reader fixture password"), None).await;
    let cookie = cookie.unwrap();
    let cookie = cookie.split(';').next().unwrap();
    assert!(matches!(
        call(&app, &account::Request::ListUsers, Some(cookie))
            .await
            .0,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    let (_, cookie) = call(&app, &login("alice", "Correct fixture password"), None).await;
    let cookie = cookie.unwrap();
    let cookie = cookie.split(';').next().unwrap();
    let (reply, _) = call(
        &app,
        &account::Request::UpdateUser(account::UpdateUser {
            user_id: reader.id,
            expected_generation: reader.generation,
            display_name: reader.display_name,
            role: reader.role,
            enabled: false,
        }),
        Some(cookie),
    )
    .await;
    assert!(matches!(reply,account::Response::User(user) if !user.enabled));
    let (development, _) = fixture(true);
    assert!(matches!(
        call(&development, &account::Request::Session, None).await.0,
        account::Response::Development
    ));
    assert!(matches!(
        call(&development, &account::Request::ListUsers, None)
            .await
            .0,
        account::Response::Users(_)
    ));
}

#[tokio::test]
async fn account_origin_media_and_cookie_identity_fail_closed() {
    let (app, _) = fixture(false);
    for (origin, media, expected) in [
        (
            "https://evil.example",
            account::MEDIA_TYPE,
            StatusCode::FORBIDDEN,
        ),
        (
            "https://lab.example",
            "application/json",
            StatusCode::UNSUPPORTED_MEDIA_TYPE,
        ),
    ] {
        let response = app
            .clone()
            .oneshot(
                Request::builder()
                    .method("POST")
                    .uri(account::PATH)
                    .header(header::HOST, "lab.example")
                    .header(header::ORIGIN, origin)
                    .header(header::CONTENT_TYPE, media)
                    .body(Body::from(
                        account::encode_request(&account::Request::Config).unwrap(),
                    ))
                    .unwrap(),
            )
            .await
            .unwrap();
        assert_eq!(response.status(), expected);
    }
    let response = app
        .clone()
        .oneshot(
            Request::builder()
                .method("POST")
                .uri(account::PATH)
                .header(header::HOST, "lab.example")
                .header(header::ORIGIN, "https://lab.example")
                .header(header::CONTENT_TYPE, account::MEDIA_TYPE)
                .header(
                    header::COOKIE,
                    format!(
                        "collagene_session={}; collagene_session={}",
                        "0".repeat(64),
                        "1".repeat(64)
                    ),
                )
                .body(Body::from(
                    account::encode_request(&account::Request::ListUsers).unwrap(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::UNAUTHORIZED);
    let response = app
        .clone()
        .oneshot(
            Request::builder()
                .uri("/auth/oidc/callback?state=unknown&code=do-not-reflect-this")
                .header(header::HOST, "lab.example")
                .body(Body::empty())
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::NOT_FOUND);
    let body = String::from_utf8(
        to_bytes(response.into_body(), 65536)
            .await
            .unwrap()
            .to_vec(),
    )
    .unwrap();
    assert!(!body.contains("do-not-reflect-this"));
}

#[tokio::test]
async fn corrupt_browser_cookie_cannot_block_public_sign_in_or_session_recovery() {
    let (app, _) = fixture(false);
    let (reply, cookie) = call(&app, &account::Request::Session, None).await;
    assert!(matches!(reply, account::Response::SignedOut));
    assert!(
        cookie.is_none(),
        "A stale missing-session poll is observational"
    );
    for corrupt in [
        "collagene_session=corrupt".to_owned(),
        format!(
            "collagene_session={}; collagene_session={}",
            "0".repeat(64),
            "1".repeat(64)
        ),
    ] {
        assert!(matches!(
            call(&app, &account::Request::Config, Some(&corrupt))
                .await
                .0,
            account::Response::Config(_)
        ));
        let (reply, cookie) = call(&app, &account::Request::Session, Some(&corrupt)).await;
        assert!(matches!(reply, account::Response::SignedOut));
        assert!(
            cookie.is_none(),
            "Session polling must not erase a concurrently issued login cookie"
        );
        let (reply, expired) = call(&app, &account::Request::Logout, Some(&corrupt)).await;
        assert!(matches!(reply, account::Response::SignedOut));
        assert!(expired.unwrap().contains("Max-Age=0"));
        let (reply, cookie) = call(
            &app,
            &login("alice", "Correct fixture password"),
            Some(&corrupt),
        )
        .await;
        assert!(matches!(reply, account::Response::SignedIn(_)));
        assert!(cookie.unwrap().contains("; HttpOnly;"));
    }
}

#[tokio::test]
async fn development_aliases_bootstrap_accounts_without_granting_other_origins_access() {
    for development in [false, true] {
        let (app, _) = fixture(development);
        for (host, origin, alias) in [
            ("lab.example", "https://lab.example", false),
            ("localhost:18082", "https://localhost:18082", true),
            ("192.0.2.10:8082", "https://192.0.2.10:8082", true),
            ("[::1]:18082", "https://[::1]:18082", true),
            ("lab.example:18082", "https://lab.example:18082", true),
        ] {
            for operation in [account::Request::Config, account::Request::Session] {
                let request = Request::builder()
                    .method("POST")
                    .uri(account::PATH)
                    .header(header::HOST, host)
                    .header(header::ORIGIN, origin)
                    .header(header::CONTENT_TYPE, account::MEDIA_TYPE)
                    .body(Body::from(account::encode_request(&operation).unwrap()))
                    .unwrap();
                let response = app.clone().oneshot(request).await.unwrap();
                if alias && !development {
                    assert_eq!(response.status(), StatusCode::FORBIDDEN, "{host}");
                } else {
                    assert_eq!(response.status(), StatusCode::OK, "{host}");
                    let bytes = to_bytes(response.into_body(), account::MAX_RESPONSE_BYTES)
                        .await
                        .unwrap();
                    match account::decode_response(&bytes).unwrap() {
                        account::Response::Config(config) => {
                            assert_eq!(config.development, development)
                        }
                        account::Response::Development => assert!(development),
                        account::Response::SignedOut => assert!(!development),
                        _ => panic!("unexpected bootstrap response"),
                    }
                }
            }
        }
        for (host, origin) in [
            ("192.0.2.10:8082", "https://foreign.example"),
            ("192.0.2.10:8082", "https://192.0.2.10:8083"),
            ("192.0.2.10:8082", "http://192.0.2.10:8082"),
            ("evil.example", "https://evil.example"),
            (
                "lab.example.evil.invalid",
                "https://lab.example.evil.invalid",
            ),
            ("localhost:18082", "null"),
            ("localhost:18082", "https://localhost:18082/other"),
        ] {
            let response = app
                .clone()
                .oneshot(
                    Request::builder()
                        .method("POST")
                        .uri(account::PATH)
                        .header(header::HOST, host)
                        .header(header::ORIGIN, origin)
                        .header(header::CONTENT_TYPE, account::MEDIA_TYPE)
                        .body(Body::from(
                            account::encode_request(&account::Request::Config).unwrap(),
                        ))
                        .unwrap(),
                )
                .await
                .unwrap();
            assert_eq!(
                response.status(),
                StatusCode::FORBIDDEN,
                "{host} / {origin}"
            );
            assert!(
                response
                    .headers()
                    .get("access-control-allow-origin")
                    .is_none()
            );
        }
    }
}

#[tokio::test]
async fn administration_usage_and_live_settings_require_current_admin_and_cas() {
    let (app, store) = fixture(false);
    store
        .create_user(
            Principal::Development,
            &account::CreateUser {
                username: collagene_library_protocol::Text::new("reader").unwrap(),
                display_name: collagene_library_protocol::Text::new("Reader").unwrap(),
                password: Some(account::Secret::new("Reader fixture password").unwrap()),
                role: account::Role::Reader,
            },
        )
        .unwrap();
    assert!(matches!(
        call(&app, &account::Request::Administration, None).await.0,
        account::Response::Failure {
            code: account::ErrorCode::Unauthenticated,
            ..
        }
    ));
    let (_, reader_cookie) = call(&app, &login("reader", "Reader fixture password"), None).await;
    let reader_cookie = reader_cookie.unwrap();
    let reader_cookie = reader_cookie.split(';').next().unwrap();
    assert!(matches!(
        call(&app, &account::Request::Administration, Some(reader_cookie))
            .await
            .0,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    let (_, admin_cookie) = call(&app, &login("alice", "Correct fixture password"), None).await;
    let admin_cookie = admin_cookie.unwrap();
    let admin_cookie = admin_cookie.split(';').next().unwrap();
    let account::Response::Administration(before) =
        call(&app, &account::Request::Administration, Some(admin_cookie))
            .await
            .0
    else {
        panic!("expected administrator usage");
    };
    assert_eq!(before.usage.documents, 1);
    assert_eq!(before.usage.folders, 1);
    assert_eq!(before.usage.revisions, 1);
    assert!(before.usage.archive_bytes > 0);
    assert_eq!(before.usage.users, 2);
    assert_eq!(before.usage.enabled_users, 2);
    assert_eq!(before.origin.as_str(), "https://lab.example");
    let update = account::Request::UpdateSettings {
        expected_generation: before.settings.generation,
        password_login: true,
        sso_only: false,
    };
    assert!(matches!(
        call(&app, &update, Some(reader_cookie)).await.0,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    let account::Response::Administration(after) = call(&app, &update, Some(admin_cookie)).await.0
    else {
        panic!("expected updated settings");
    };
    assert_eq!(after.settings.generation, before.settings.generation + 1);
    assert!(matches!(
        call(&app, &update, Some(admin_cookie)).await.0,
        account::Response::Failure {
            code: account::ErrorCode::Conflict,
            ..
        }
    ));
    assert!(matches!(
        call(
            &app,
            &account::Request::UpdateSettings {
                expected_generation: after.settings.generation,
                password_login: false,
                sso_only: false
            },
            Some(admin_cookie)
        )
        .await
        .0,
        account::Response::Failure {
            code: account::ErrorCode::Invalid,
            ..
        }
    ));
}

#[tokio::test]
async fn active_sso_only_policy_refuses_direct_credentials_even_when_a_password_is_valid() {
    let (app, store) = fixture(false);
    let admin = store.list_users(Principal::Development).unwrap().remove(0);
    // Native setup represents an already verified, registered institutional
    // administrator. No provider, network request or fake signature is used.
    store
        .configure_identity_issuer("https://identity.example/")
        .unwrap();
    store
        .link_identity(
            Principal::Development,
            admin.id.as_str(),
            admin.generation,
            &account::Identity {
                issuer: collagene_library_protocol::Text::new("https://identity.example/").unwrap(),
                subject: collagene_library_protocol::Text::new("persistent-alice").unwrap(),
            },
        )
        .unwrap();
    let settings = store.authentication_settings().unwrap();
    store
        .update_authentication_settings(Principal::Development, settings.generation, true, true)
        .unwrap();
    let account::Response::Config(config) = call(&app, &account::Request::Config, None).await.0
    else {
        panic!("expected public account configuration");
    };
    assert!(!config.password_login);
    assert!(config.directory_login.is_none());
    let (reply, cookie) = call(&app, &login("alice", "Correct fixture password"), None).await;
    assert!(matches!(
        reply,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    assert!(cookie.is_none());
}

#[tokio::test]
async fn pending_identity_approval_is_admin_only_and_never_grants_a_role_from_the_provider() {
    let (app, store) = fixture(false);
    let reader = store
        .create_user(
            Principal::Development,
            &account::CreateUser {
                username: collagene_library_protocol::Text::new("reader").unwrap(),
                display_name: collagene_library_protocol::Text::new("Reader").unwrap(),
                password: Some(account::Secret::new("Reader fixture password").unwrap()),
                role: account::Role::Reader,
            },
        )
        .unwrap();
    store
        .request_identity_link(account::Identity {
            issuer: collagene_library_protocol::Text::new("https://identity.example/").unwrap(),
            subject: collagene_library_protocol::Text::new("verified-reader").unwrap(),
        })
        .unwrap();
    let pending = store
        .pending_identity_links(Principal::Development)
        .unwrap()
        .remove(0);
    let (_, cookie) = call(&app, &login("reader", "Reader fixture password"), None).await;
    let cookie = cookie.unwrap();
    let cookie = cookie.split(';').next().unwrap();
    let approve = account::Request::ApproveIdentityLink {
        request_id: pending.id.clone(),
        user_id: reader.id,
        expected_generation: reader.generation,
    };
    assert!(matches!(
        call(&app, &approve, Some(cookie)).await.0,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    assert!(matches!(
        call(
            &app,
            &account::Request::RejectIdentityLink {
                request_id: pending.id.clone()
            },
            Some(cookie)
        )
        .await
        .0,
        account::Response::Failure {
            code: account::ErrorCode::Forbidden,
            ..
        }
    ));
    let (_, cookie) = call(&app, &login("alice", "Correct fixture password"), None).await;
    let cookie = cookie.unwrap();
    let cookie = cookie.split(';').next().unwrap();
    let account::Response::User(linked) = call(&app, &approve, Some(cookie)).await.0 else {
        panic!("expected linked registered account");
    };
    assert_eq!(linked.role, account::Role::Reader);
    let account::Response::Administration(view) =
        call(&app, &account::Request::Administration, Some(cookie))
            .await
            .0
    else {
        panic!("expected admin state");
    };
    assert!(view.identity_links.is_empty());
    assert_eq!(view.usage.users, 2);
}

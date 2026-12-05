use super::*;

const PASSWORD: &str = "correct horse battery staple";
fn fixture() -> (Store, User) {
    let store = Store::open_in_memory().unwrap();
    let admin = store
        .bootstrap_administrator("Admin", "Lab administrator", PASSWORD)
        .unwrap();
    (store, admin)
}
fn create(store: &Store, actor: &User, username: &str, role: Role, password: bool) -> User {
    store
        .create_user(
            Principal::Account(actor.id.as_str()),
            &CreateUser {
                username: Text::new(username).unwrap(),
                display_name: Text::new(username).unwrap(),
                role,
                password: password.then(|| Secret::new(PASSWORD).unwrap()),
            },
        )
        .unwrap()
}
fn update(user: &User, role: Role, enabled: bool) -> UpdateUser {
    UpdateUser {
        user_id: user.id.clone(),
        expected_generation: user.generation,
        display_name: user.display_name.clone(),
        role,
        enabled,
    }
}
fn bearer(token: &str) -> Vec<u8> {
    format!("Bearer {token}").into_bytes()
}

#[test]
fn passwords_are_normalized_and_hashes_and_credentials_stay_native() {
    let (store, admin) = fixture();
    let login = store.authenticate_password(" ADMIN ", PASSWORD).unwrap();
    assert_eq!(login.user.id, admin.id);
    assert_eq!(login.user.username.as_str(), "admin");
    assert!(matches!(
        store.authenticate_password("admin", "wrong"),
        Err(Error::Unauthenticated)
    ));
    assert!(matches!(
        store.authenticate_password("missing", PASSWORD),
        Err(Error::Unauthenticated)
    ));
    let database = store.database().unwrap();
    let hash: String = database
        .query_row(
            "SELECT password_hash FROM account WHERE id=?1",
            [admin.id.as_str()],
            |row| row.get(0),
        )
        .unwrap();
    assert!(hash.starts_with("$argon2id$"));
    assert!(!hash.contains(PASSWORD));
    let stored: Vec<u8> = database
        .query_row(
            "SELECT digest FROM credential WHERE user_id=?1",
            [admin.id.as_str()],
            |row| row.get(0),
        )
        .unwrap();
    assert_eq!(stored.len(), 32);
    assert_ne!(stored, login.token.expose().as_bytes());
}

#[test]
fn cookie_and_api_key_credentials_are_distinct_and_password_reset_revokes_both() {
    let (store, admin) = fixture();
    let user = create(&store, &admin, "scientist", Role::Contributor, true);
    let session = store.authenticate_password("scientist", PASSWORD).unwrap();
    let issued = store
        .issue_api_key(
            Principal::Account(admin.id.as_str()),
            user.id.as_str(),
            user.generation,
            "MCP",
            None,
        )
        .unwrap();
    assert!(
        store
            .authenticate_session(session.token.expose())
            .unwrap()
            .is_some()
    );
    assert!(
        store
            .authenticate_bearer(&bearer(session.token.expose()))
            .is_none()
    );
    assert!(
        store
            .authenticate_session(issued.key.expose())
            .unwrap()
            .is_none()
    );
    assert!(
        store
            .authenticate_bearer(&bearer(issued.key.expose()))
            .is_some()
    );
    store
        .reset_password(
            Principal::Account(admin.id.as_str()),
            user.id.as_str(),
            issued.user.generation,
            "new long passphrase for account",
        )
        .unwrap();
    assert!(
        store
            .authenticate_session(session.token.expose())
            .unwrap()
            .is_none()
    );
    assert!(
        store
            .authenticate_bearer(&bearer(issued.key.expose()))
            .is_none()
    );
    assert!(matches!(
        store.authenticate_password("scientist", PASSWORD),
        Err(Error::Unauthenticated)
    ));
    assert!(
        store
            .authenticate_password("scientist", "new long passphrase for account")
            .is_ok()
    );
}

#[test]
fn last_administrator_and_stale_edits_are_rejected_atomically() {
    let (store, admin) = fixture();
    assert!(matches!(
        store.update_user(
            Principal::Account(admin.id.as_str()),
            &update(&admin, Role::Reader, true)
        ),
        Err(Error::Invalid(_))
    ));
    assert!(matches!(
        store.update_user(
            Principal::Account(admin.id.as_str()),
            &update(&admin, Role::Administrator, false)
        ),
        Err(Error::Invalid(_))
    ));
    assert_eq!(
        store
            .enabled_user(admin.id.as_str())
            .unwrap()
            .unwrap()
            .generation,
        admin.generation
    );
    let second = create(&store, &admin, "second", Role::Administrator, true);
    let demoted = store
        .update_user(
            Principal::Account(second.id.as_str()),
            &update(&admin, Role::Reader, true),
        )
        .unwrap();
    assert!(matches!(
        store.create_user(
            Principal::Account(admin.id.as_str()),
            &CreateUser {
                username: Text::new("nope").unwrap(),
                display_name: Text::new("No").unwrap(),
                password: None,
                role: Role::Reader
            }
        ),
        Err(Error::Forbidden)
    ));
    assert!(matches!(
        store.update_user(
            Principal::Account(second.id.as_str()),
            &update(&admin, Role::Contributor, true)
        ),
        Err(Error::Conflict)
    ));
    assert_eq!(
        store
            .enabled_user(admin.id.as_str())
            .unwrap()
            .unwrap()
            .generation,
        demoted.generation
    );
}

#[test]
fn sso_only_matches_an_explicit_registered_exact_identity() {
    let (store, admin) = fixture();
    let user = create(&store, &admin, "sso-person", Role::Contributor, false);
    assert!(matches!(
        store.authenticate_identity("https://id.example/", "unknown"),
        Err(Error::Unauthenticated)
    ));
    assert_eq!(
        store
            .list_users(Principal::Account(admin.id.as_str()))
            .unwrap()
            .len(),
        2
    );
    let identity = Identity {
        issuer: Text::new("https://id.example/").unwrap(),
        subject: Text::new("stable-subject-17").unwrap(),
    };
    let linked = store
        .link_identity(
            Principal::Account(admin.id.as_str()),
            user.id.as_str(),
            user.generation,
            &identity,
        )
        .unwrap();
    let login = store
        .authenticate_identity(identity.issuer.as_str(), identity.subject.as_str())
        .unwrap();
    assert_eq!(login.user.id, user.id);
    assert!(matches!(
        store.authenticate_identity("https://other.example/", identity.subject.as_str()),
        Err(Error::Unauthenticated)
    ));
    assert!(matches!(
        store.link_identity(
            Principal::Account(admin.id.as_str()),
            admin.id.as_str(),
            admin.generation,
            &identity
        ),
        Err(Error::Conflict)
    ));
    store
        .unlink_identity(
            Principal::Account(admin.id.as_str()),
            user.id.as_str(),
            linked.generation,
            &identity,
        )
        .unwrap();
    assert!(
        store
            .authenticate_session(login.token.expose())
            .unwrap()
            .is_none()
    );
    assert!(matches!(
        store.authenticate_identity(identity.issuer.as_str(), identity.subject.as_str()),
        Err(Error::Unauthenticated)
    ));
}

#[test]
fn a_loginless_administrator_does_not_allow_removing_the_last_usable_admin() {
    let (store, admin) = fixture();
    let pending = create(&store, &admin, "pending-sso", Administrator, false);
    assert!(matches!(
        store.update_user(
            Principal::Account(admin.id.as_str()),
            &update(&admin, Role::Reader, true)
        ),
        Err(Error::Invalid(_))
    ));
    assert!(matches!(
        store.update_user(
            Principal::Account(admin.id.as_str()),
            &update(&admin, Administrator, false)
        ),
        Err(Error::Invalid(_))
    ));
    let identity = Identity {
        issuer: Text::new("https://id.example/").unwrap(),
        subject: Text::new("usable-admin-subject").unwrap(),
    };
    let linked = store
        .link_identity(
            Principal::Account(admin.id.as_str()),
            pending.id.as_str(),
            pending.generation,
            &identity,
        )
        .unwrap();
    store
        .update_user(
            Principal::Account(admin.id.as_str()),
            &update(&admin, Role::Reader, true),
        )
        .unwrap();
    let login = store
        .authenticate_identity(identity.issuer.as_str(), identity.subject.as_str())
        .unwrap();
    assert_eq!(login.user.id, linked.id);
    create(&store, &linked, "another-pending-sso", Administrator, false);
    assert!(matches!(
        store.unlink_identity(
            Principal::Account(linked.id.as_str()),
            linked.id.as_str(),
            linked.generation,
            &identity
        ),
        Err(Error::Invalid(_))
    ));
    assert!(
        store
            .authenticate_identity(identity.issuer.as_str(), identity.subject.as_str())
            .is_ok()
    );
}

#[test]
fn disabling_and_role_changes_revoke_active_authority() {
    let (store, admin) = fixture();
    let user = create(&store, &admin, "scientist", Role::Contributor, true);
    let login = store.authenticate_password("scientist", PASSWORD).unwrap();
    let changed = store
        .update_user(
            Principal::Account(admin.id.as_str()),
            &update(&user, Role::Reader, true),
        )
        .unwrap();
    assert!(
        store
            .authenticate_session(login.token.expose())
            .unwrap()
            .is_none()
    );
    let login = store.authenticate_password("scientist", PASSWORD).unwrap();
    let disabled = store
        .update_user(
            Principal::Account(admin.id.as_str()),
            &update(&changed, Role::Reader, false),
        )
        .unwrap();
    assert!(!disabled.enabled);
    assert!(
        store
            .authenticate_session(login.token.expose())
            .unwrap()
            .is_none()
    );
    assert!(store.enabled_user(user.id.as_str()).unwrap().is_none());
    assert!(matches!(
        store.authenticate_password("scientist", PASSWORD),
        Err(Error::Unauthenticated)
    ));
}

#[test]
fn sessions_expire_and_the_per_user_pool_is_bounded() {
    let (store, admin) = fixture();
    let mut first = None;
    for _ in 0..=MAX_SESSIONS_PER_USER {
        let mut database = store.database().unwrap();
        let transaction = database.transaction().unwrap();
        let login = issue_session(&transaction, admin.id.as_str()).unwrap();
        if first.is_none() {
            first = Some(login.token.expose().to_owned());
        }
        transaction.commit().unwrap();
    }
    let count: i64 = store
        .database()
        .unwrap()
        .query_row("SELECT count(*) FROM credential WHERE kind=0", [], |row| {
            row.get(0)
        })
        .unwrap();
    assert_eq!(count, MAX_SESSIONS_PER_USER);
    // Ordering need not preserve insertion order within the same second; expiry
    // and pool size remain deterministic regardless of random credential IDs.
    store
        .database()
        .unwrap()
        .execute("UPDATE credential SET expires_at=1 WHERE kind=0", [])
        .unwrap();
    assert!(
        store
            .authenticate_session(first.as_deref().unwrap())
            .unwrap()
            .is_none()
    );
}

#[test]
fn development_can_create_first_admin_without_fabricating_a_registered_user() {
    let store = Store::open_in_memory().unwrap();
    assert!(store.list_users(Principal::Development).unwrap().is_empty());
    let request = CreateUser {
        username: Text::new("owner").unwrap(),
        display_name: Text::new("Owner").unwrap(),
        role: Administrator,
        password: Some(Secret::new(PASSWORD).unwrap()),
    };
    let admin = store.create_user(Principal::Development, &request).unwrap();
    assert!(store.authenticate_password("owner", PASSWORD).is_ok());
    assert_eq!(
        store
            .list_users(Principal::Account(admin.id.as_str()))
            .unwrap()
            .len(),
        1
    );
    assert!(matches!(
        store.bootstrap_administrator("other", "Other", PASSWORD),
        Err(Error::Conflict)
    ));
}

#[test]
fn account_database_reopens_without_plaintext_credentials_or_schema_fallbacks() {
    let directory =
        std::env::temp_dir().join(format!("collagene-accounts-{}", random_hex(16).unwrap()));
    std::fs::create_dir(&directory).unwrap();
    let path = directory.join("accounts.sqlite3");
    let store = Store::open(&path).unwrap();
    let user = store
        .bootstrap_administrator("owner", "Owner", PASSWORD)
        .unwrap();
    let login = store.authenticate_password("owner", PASSWORD).unwrap();
    drop(store);
    let reopened = Store::open(&path).unwrap();
    assert_eq!(
        reopened
            .authenticate_session(login.token.expose())
            .unwrap()
            .unwrap()
            .user
            .id,
        user.id
    );
    reopened
        .database()
        .unwrap()
        .pragma_update(None, "user_version", 2)
        .unwrap();
    drop(reopened);
    assert!(matches!(Store::open(&path), Err(Error::Invalid(_))));
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn password_length_policy_covers_bootstrap_creation_reset_and_unicode() {
    let store = Store::open_in_memory().unwrap();
    assert_eq!(store.minimum_password_length(), 9);
    assert!(matches!(
        store.bootstrap_administrator("admin", "Admin", "12345678"),
        Err(Error::PasswordTooShort { minimum: 9 })
    ));
    let admin = store
        .bootstrap_administrator("admin", "Admin", "123456789")
        .unwrap();
    store.configure_minimum_password_length(12).unwrap();
    let request = CreateUser {
        username: Text::new("researcher").unwrap(),
        display_name: Text::new("Researcher").unwrap(),
        role: Role::Contributor,
        password: Some(Secret::new("12345678901").unwrap()),
    };
    assert!(matches!(
        store.create_user(Principal::Development, &request),
        Err(Error::PasswordTooShort { minimum: 12 })
    ));
    // SSO accounts do not require a local password.
    let user = store
        .create_user(
            Principal::Development,
            &CreateUser {
                password: None,
                ..request
            },
        )
        .unwrap();
    assert!(matches!(
        store.reset_password(
            Principal::Development,
            user.id.as_str(),
            user.generation,
            "123456789"
        ),
        Err(Error::PasswordTooShort { minimum: 12 })
    ));
    let user = store
        .reset_password(
            Principal::Development,
            user.id.as_str(),
            user.generation,
            "123456789012",
        )
        .unwrap();
    assert!(user.has_password);
    // A changed policy applies to new passwords, without locking out existing accounts.
    assert!(store.authenticate_password("admin", "123456789").is_ok());
    assert_eq!(
        store.enabled_user(admin.id.as_str()).unwrap().unwrap().id,
        admin.id
    );
    store.configure_minimum_password_length(9).unwrap();
    assert!(matches!(
        store.validate_password("é".repeat(8).as_str()),
        Err(Error::PasswordTooShort { minimum: 9 })
    ));
    assert!(store.validate_password("é".repeat(9).as_str()).is_ok());
    assert!(store.validate_password(&"é".repeat(513)).is_err());
    for invalid in [0, 1025, usize::MAX] {
        assert!(store.configure_minimum_password_length(invalid).is_err());
        assert_eq!(store.minimum_password_length(), 9);
    }
}

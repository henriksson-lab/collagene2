//! Own the lifetime of the browser workspace separately from a login attempt.
//! Expiry can freeze an owner's work; explicit logout must discard that UI owner.

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Actor {
    User(String),
    Development,
    Desktop,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Owner {
    pub server: String,
    pub lab: String,
    pub actor: Actor,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Mount {
    pub generation: u64,
    pub owner: Owner,
}

#[derive(Clone, Debug, Default)]
pub(super) struct WorkspaceLifecycle {
    mount: Option<Mount>,
    next_mount: u64,
    attempt: u64,
    connected: bool,
}

impl WorkspaceLifecycle {
    pub fn desktop() -> Self {
        let mut state = Self::default();
        let ticket = state.begin_connection();
        state.confirm(
            ticket,
            Owner {
                server: "collagene-desktop://local".into(),
                lab: "local".into(),
                actor: Actor::Desktop,
            },
        );
        state
    }

    pub fn mount(&self) -> Option<&Mount> {
        self.mount.as_ref()
    }

    pub fn connected(&self) -> bool {
        self.connected
    }

    pub fn begin_connection(&mut self) -> u64 {
        self.attempt = self.attempt.wrapping_add(1);
        self.connected = false;
        self.attempt
    }

    pub fn is_current(&self, ticket: u64) -> bool {
        self.attempt == ticket
    }

    /// Drop a different actor before opening their database. The lab identity
    /// is confirmed separately, after the library handshake succeeds.
    pub fn prepare_actor(&mut self, ticket: u64, server: &str, actor: &Actor) -> bool {
        if !self.is_current(ticket) {
            return false;
        }
        if self
            .mount
            .as_ref()
            .is_some_and(|mount| mount.owner.server != server || &mount.owner.actor != actor)
        {
            self.mount = None;
        }
        true
    }

    pub fn confirm(&mut self, ticket: u64, owner: Owner) -> bool {
        if !self.is_current(ticket) {
            return false;
        }
        if self.mount.as_ref().is_none_or(|mount| mount.owner != owner) {
            self.next_mount = self.next_mount.wrapping_add(1);
            self.mount = Some(Mount {
                generation: self.next_mount,
                owner,
            });
        }
        self.connected = true;
        true
    }

    pub fn freeze(&mut self) {
        self.connected = false;
    }

    pub fn sign_out(&mut self) {
        self.attempt = self.attempt.wrapping_add(1);
        self.connected = false;
        self.mount = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn owner(actor: &str) -> Owner {
        Owner {
            server: "https://lab.example".into(),
            lab: "lab-one".into(),
            actor: Actor::User(actor.into()),
        }
    }

    fn confirmed() -> WorkspaceLifecycle {
        let mut state = WorkspaceLifecycle::default();
        let ticket = state.begin_connection();
        assert!(state.confirm(ticket, owner("alice")));
        state
    }

    #[test]
    fn transient_expiry_preserves_only_the_same_owner_mount() {
        let mut state = confirmed();
        let original = state.mount().cloned();
        state.freeze();
        assert!(!state.connected());
        assert_eq!(state.mount(), original.as_ref());
        let ticket = state.begin_connection();
        assert!(state.prepare_actor(ticket, &owner("alice").server, &owner("alice").actor));
        assert!(state.confirm(ticket, owner("alice")));
        assert!(state.connected());
        assert_eq!(state.mount(), original.as_ref());
    }

    #[test]
    fn another_actor_discards_the_old_mount_before_database_confirmation() {
        let mut state = confirmed();
        let original = state.mount().unwrap().generation;
        let ticket = state.begin_connection();
        let bob = owner("bob");
        assert!(state.prepare_actor(ticket, &bob.server, &bob.actor));
        assert!(state.mount().is_none());
        assert!(!state.connected());
        assert!(state.confirm(ticket, bob));
        assert_ne!(state.mount().unwrap().generation, original);
    }

    #[test]
    fn explicit_logout_discards_even_a_same_actor_workspace() {
        let mut state = confirmed();
        let original = state.mount().unwrap().generation;
        state.sign_out();
        assert!(state.mount().is_none());
        assert!(!state.connected());
        let ticket = state.begin_connection();
        assert!(state.confirm(ticket, owner("alice")));
        assert_ne!(state.mount().unwrap().generation, original);
    }

    #[test]
    fn changing_server_or_lab_requires_a_new_workspace() {
        for change_server in [false, true] {
            let mut state = confirmed();
            let original = state.mount().unwrap().generation;
            let mut changed = owner("alice");
            if change_server {
                changed.server = "https://other.example".into();
            } else {
                changed.lab = "lab-two".into();
            }
            let ticket = state.begin_connection();
            assert!(state.prepare_actor(ticket, &changed.server, &changed.actor));
            if change_server {
                assert!(state.mount().is_none());
            }
            assert!(state.confirm(ticket, changed));
            assert_ne!(state.mount().unwrap().generation, original);
        }
    }

    #[test]
    fn old_authentication_completions_cannot_revive_a_disposed_workspace() {
        let mut state = confirmed();
        let old_ticket = state.begin_connection();
        state.sign_out();
        assert!(!state.prepare_actor(old_ticket, &owner("alice").server, &owner("alice").actor));
        assert!(!state.confirm(old_ticket, owner("alice")));
        assert!(state.mount().is_none());
        let current = state.begin_connection();
        assert!(state.confirm(current, owner("bob")));
        let bob = state.mount().cloned();
        assert!(!state.confirm(old_ticket, owner("alice")));
        assert_eq!(state.mount(), bob.as_ref());
    }

    #[test]
    fn development_and_desktop_are_distinct_from_user_id_strings() {
        let mut state = confirmed();
        let ticket = state.begin_connection();
        assert!(state.prepare_actor(ticket, &owner("alice").server, &Actor::Development));
        assert!(state.mount().is_none());
        let desktop = WorkspaceLifecycle::desktop();
        assert!(desktop.connected());
        assert_eq!(desktop.mount().unwrap().owner.actor, Actor::Desktop);
    }
}
